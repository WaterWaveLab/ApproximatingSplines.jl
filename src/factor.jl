# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Weighted rows never materialise an observations-by-coefficients array.
struct BandRow{T}
    first::Int
    values::Vector{T}
    rhs::T
end

function _band(a::Vector{T},rhs::T=zero(T)) where T
    i = findfirst(!iszero,a)
    isnothing(i) && return BandRow(1,T[],rhs)
    BandRow(i,a[i:findlast(!iszero,a)],rhs)
end

# Folding a cycle in two keeps both the seam and the difference rows local.
_fold(i,n) = i <= (n+1)÷2 ? 2i-1 : 2(n+1-i)
function _compact(b::Basis{T},i,v,rhs=zero(T)) where T
    b.periodic || return BandRow(i,v,rhs)
    n = length(b)
    cols = [_fold(mod1(i+j-1,n),n) for j in eachindex(v)]
    lo,hi = extrema(cols)
    a = zeros(T,hi-lo+1)
    for j in eachindex(v)
        a[cols[j]-lo+1] += v[j]
    end
    BandRow(lo,a,rhs)
end

function _ordered(b,v)
    b.periodic || return v
    a = similar(v)
    for j in eachindex(v)
        a[_fold(j,length(v))] = v[j]
    end
    a
end

_original(b,v) = b.periodic ? [v[_fold(j,length(v))] for j in eachindex(v)] : v

# Sequential banded QR reduction by Givens rotations (Lawson and Hanson, 1995,
# Chapter 27, Sections 1 and 2, pp. 207-218; Björck, 2004, Section 9.1,
# pp. 38-39; Higham, 2002, Section 19.6, p. 365). R[d+1,i] stores entry (i,i+d). Process increasing left
# ends so the incoming row cannot fill beyond its original band during rotations.
# With a data matrix, apply the same rotations to all its columns. Store
# the result transposed so the next axis can use it without a copy.
function _lsq(rows::Vector{BandRow{T}}, n::Int, data=nothing) where T
    m = maximum(r->length(r.values),rows;init=1)
    R = zeros(T,m,n)
    if isnothing(data)
        g = zeros(T,n)
        indices = eachindex(sort!(rows;by=r->r.first))
    else
        g = zeros(T,size(data,2),n)
        zrow = zeros(T,size(data,2))
        indices = sortperm(rows;by=r->r.first)
    end
    a = zeros(T,m)
    for index in indices
        row = rows[index]
        f = row.first
        fill!(a,zero(T))
        copyto!(a,row.values)
        z = row.rhs
        isnothing(data) || copyto!(zrow,view(data,index,:))
        for k in 1:min(m,n-f+1)
            a[k] == 0 && continue
            i = f+k-1
            h = hypot(R[1,i],a[k])
            c,s = R[1,i]/h,a[k]/h
            R[1,i] = h
            for j in k+1:min(m,n-f+1)
                u,v = R[j-k+1,i],a[j]
                R[j-k+1,i],a[j] = c*u+s*v,c*v-s*u
            end
            if isnothing(data)
                g[i],z = c*g[i]+s*z,c*z-s*g[i]
            else
                for j in eachindex(zrow)
                    u,v = g[j,i],zrow[j]
                    g[j,i],zrow[j] = c*u+s*v,c*v-s*u
                end
            end
        end
    end
    pivots = view(R,1,:)
    all(isfinite,R) && all(isfinite,g) || throw(ArgumentError("nonfinite triangular factor"))
    minimum(pivots) > maximum(pivots)*eps(T)*max(m,4) ||
        throw(ArgumentError("rank deficient fit, use fewer knots or add a penalty"))
    # A nearly dependent triangular chain need not have a tiny pivot.
    condition = _condition(R)
    isfinite(condition) && eps(T)*condition < one(T) ||
        throw(ArgumentError("rank deficient at working precision, rescale or use higher precision"))
    if isnothing(data)
        _back!(R,g)
    else
        for rhs in eachrow(g)
            _back!(R,rhs)
        end
    end
    all(isfinite,g) || throw(ArgumentError("nonfinite coefficients, rescale the data"))
    g, R, condition
end

_back(R,y) = _back!(R,copy(y))

function _back!(R,a)
    m,n = size(R)
    for i in n:-1:1
        for j in 1:min(m-1,n-i)
            a[i] -= R[j+1,i]*a[i+j]
        end
        a[i] /= R[1,i]
    end
    a
end

function _forward(R,y)
    a = copy(y)
    m,n = size(R)
    for i in 1:n
        for j in 1:min(m-1,i-1)
            a[i] -= R[j+1,i-j]*a[i-j]
        end
        a[i] /= R[1,i]
    end
    a
end

# Lower estimate for cond₁(R) by Hager's 1-norm power algorithm (Higham, 2002,
# Section 15.3, p. 292, Algorithm 15.3). Probe the inverse and its transpose with
# alternating signs of the iterates, without forming a dense inverse.
function _condition(R::Matrix{T}) where T
    m,n = size(R)
    colnorm = maximum(sum(abs(R[j,i-j+1]) for j in 1:min(m,i)) for i in 1:n)
    x = fill(one(T)/n,n)
    estimate = zero(T)
    for _ in 1:6
        y = _back(R,x)
        estimate = max(estimate,sum(abs,y))
        z = _forward(R,ifelse.(y .< 0,-one(T),one(T)))
        i = argmax(abs.(z))
        abs(z[i]) <= dot(x,z) && break
        fill!(x,zero(T))
        x[i] = one(T)
    end
    colnorm*estimate
end

# Selected inverse within R's band (Duff, Erisman, and Reid, 2017, Section 15.7,
# pp. 337-339, Eqs. (15.7.4)-(15.7.5)). Only the entries of (R'R)^(-1) within R's
# band are needed for the diagonal of the smoother. From R S = R^(-T), fill each
# row right to left.
function _selected(R::Matrix{T}) where T
    S = similar(R)
    m,n = size(R)
    for i in n:-1:1
        last = min(n,i+m-1)
        for j in last:-1:i
            v = i==j ? inv(R[1,i]) : zero(T)
            for k in i+1:last
                v -= R[k-i+1,i]*S[abs(k-j)+1,min(k,j)]
            end
            S[j-i+1,i] = v/R[1,i]
        end
    end
    S
end

function _leverage(S,r,U,inv_s)
    h = zero(eltype(S))
    a,i = r.values,r.first
    for k in eachindex(a), j in eachindex(a)
        h += (a[k]*inv_s)*(a[j]*inv_s)*S[abs(k-j)+1,i+min(k,j)-1]
    end
    for col in axes(U,2)
        u = zero(eltype(S))
        for k in eachindex(a)
            u += (a[k]*inv_s)*U[i+k-1,col]
        end
        h -= abs2(u)
    end
    clamp(h,zero(h),one(h))
end

# A full-rank unpenalised fit is a projection on the free directions.
# Enforce its known trace, especially at saturation where deletion and
# residual variance are undefined. Use triangular solves when the rounded
# entries of the selected inverse could lose accuracy through cancellation.
function _influence(R::Matrix{T},condition,rows,Q,unpenalised) where T
    rank = size(R,2)-size(Q,2)
    if unpenalised && rank == count(r -> !iszero(r.values),rows)
        return [iszero(r.values) ? zero(T) : one(T) for r in rows], T(rank)
    end
    smax = maximum(abs,view(R,1,:))
    inv_s = inv(smax)
    Rs = R .* inv_s
    if condition > inv(sqrt(sqrt(eps(T))))
        a = zeros(T,size(R,2))
        leverage = map(rows) do row
            fill!(a,zero(T))
            _piece(a,row) .= row.values .* inv_s
            v = _forward(Rs,a)
            v -= Q*(Q'v)
            min(one(T),dot(v,v))
        end
    else
        selected = _selected(Rs)
        U = similar(Q)
        for j in axes(Q,2)
            U[:,j] = _back(Rs,view(Q,:,j))
        end
        leverage = [_leverage(selected,row,U,inv_s) for row in rows]
    end
    leverage, unpenalised ? T(rank) : sum(leverage)
end

function _difference(T,k)
    a = [one(T)]
    for _ in 1:k
        a = vcat(zero(T),a) - vcat(a,zero(T))
    end
    a
end

# Gauss--Legendre quadrature for the exact polynomial roughness Gram matrix
# (Dahlquist and Björck, 2008, Section 5.3.2, p. 568; Wood, 2017, Section 5.3.4).
# Nodes on [-1,1] are zeros of P_n. Newton steps use P'_n at the same x.
function _gauss(T,n)
    q = Tuple{T,T}[]
    for i in 1:n
        x = cospi(T(4i-1)/(4n+2))
        for iter in 1:64
            a,d = one(T),x
            for j in 2:n
                a,d = d, ((2j-1)*x*d-(j-1)*a)/j
            end
            dp = n*(a-x*d)/(1-x*x)
            if abs(d/dp) <= 4eps(T)
                push!(q,(x,2/((1-x*x)*dp*dp)))
                break
            end
            iter == 64 && error("quadrature nodes did not converge")
            x -= d/dp
        end
    end
    q
end

function _regularizer(b::Basis{T},lambda,penalty,r) where T
    λ = T(lambda)
    λ >= 0 && isfinite(λ) || throw(ArgumentError("lambda must be finite and nonnegative"))
    r isa Integer && r>=1 || throw(ArgumentError("order must be a positive integer"))
    penalty in (:difference,:roughness) ||
        throw(ArgumentError("penalty must be :difference or :roughness"))
    rows = BandRow{T}[]
    iszero(λ) && return rows
    if penalty == :difference
        r < length(b) || throw(ArgumentError("order must be smaller than the basis size"))
        a = sqrt(λ)*_difference(T,r)
        for i in 1:(b.periodic ? length(b) : length(b)-r)
            push!(rows,_compact(b,i,a))
        end
        return rows
    end
    _quadrature_rows(b,λ,r)
end

# Order zero gives the mass integral along the transverse surface axis.
function _quadrature_rows(b::Basis{T},λ,r) where T
    r <= b.degree || throw(ArgumentError(
        "roughness order $r exceeds degree $(b.degree) on this axis, reduce order or set its lambda to zero"))
    rows = BandRow{T}[]
    nodes = _gauss(T,b.degree-r+1)
    for i in 1:length(b.breaks)-1
        a = b.breaks[i]
        h = (b.breaks[i+1]-a)/2
        for (x,w) in nodes
            v = _triangle(b.t,i+b.degree,b.degree,a,r,h*(1+x))
            push!(rows,_compact(b,i,sqrt(λ) .* (sqrt(h*w) .* v)))
        end
    end
    rows
end
