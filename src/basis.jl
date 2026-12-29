# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# The full (unwrapped) knot vector has p extra sites at each end.
struct Basis{T}
    breaks::Vector{T}
    degree::Int
    periodic::Bool
    t::Vector{T}
end

Base.length(b::Basis) = length(b.breaks) - 1 + (b.periodic ? 0 : b.degree)

function _basis(x::Vector{T}, p::Int, periodic::Bool=false) where T
    p >= 1 || throw(ArgumentError("degree must be positive"))
    all(isfinite, x) && length(x) >= 2 && all(>(0), diff(x)) && isfinite(last(x)-first(x)) ||
        throw(ArgumentError("supply finite strictly increasing knots of finite span"))
    n = length(x) - 1
    if periodic
        L = x[end] - x[1]
        t = [x[mod(i,n)+1] + fld(i,n)*L for i in -p:n+p]
        t[p+1:p+n+1] .= x
        all(isfinite, t) && all(>(0), diff(t)) ||
            throw(ArgumentError("periodic knots cannot be resolved at this precision"))
    else
        t = vcat(fill(x[1],p), x, fill(x[end],p))
    end
    Basis(x, p, periodic, t)
end

# Periodic phase offset in [0, L] relative to a, reducing arguments modulo L
# before subtracting whenever |a| or |u| is large relative to L so small
# coordinates do not lose their phase against a large origin.
function _periodic_offset(u::T, a::T, L::T) where T
    d = u - a
    r = if isfinite(d) && max(abs(u), abs(a)) <= 8L
        mod(d, L)
    else
        mod(mod(u, L) - mod(a, L), L)
    end
    clamp(r, zero(T), L)
end

function _coordinate(b::Basis{T}, x::Real) where T
    a, z = first(b.breaks), last(b.breaks)
    u = T(x)
    isfinite(u) || throw(DomainError(x, "expected a finite coordinate"))
    a <= u <= z && return u
    b.periodic || throw(DomainError(x, "outside the knot interval [$a, $z]"))
    clamp(a + _periodic_offset(u, a, z - a), a, z)
end

# Cox--de Boor evaluation and differentiation triangle (de Boor, 2001, Chapter X,
# p. 110 and Eq. (12)). On span i, each lower-degree piece sends mass to two neighbours.
# Differentiate by taking signed differences for the last k stages.
# For quadrature on tiny spans form the distances before adding the
# local offset. A node between adjacent floats cannot itself be stored.
function _triangle(t::Vector{T}, i, p, x, k, offset=zero(T)) where T
    v = zeros(T, p + 1)
    k > p && return v
    v[1] = one(T)
    for d in 1:p
        carry = zero(T)
        for j in 1:d
            lo, hi = t[i+j-d], t[i+j]
            q = v[j] / (hi-lo)
            if d <= p-k
                v[j] = carry + ((hi-x)-offset)*q
                carry = ((x-lo)+offset)*q
            else
                v[j] = carry - d*q
                carry = d*q
            end
        end
        v[d+1] = carry
    end
    v
end

# Numeric order treats both signs of zero as the same physical knot.
_span(b, x) = min(searchsortedlast(b.breaks,x;lt=(<)),length(b.breaks)-1)

function _local(b::Basis{T}, x, k::Integer=0) where T
    k >= 0 || throw(ArgumentError("derivative order must be nonnegative"))
    a, z = first(b.breaks), last(b.breaks)
    u = T(x)
    isfinite(u) || throw(DomainError(x, "expected a finite coordinate"))
    if b.periodic && !(a <= u <= z)
        ξ = _periodic_offset(u, a, z - a)
        # Find span in offset coordinates so phase is preserved even when a + ξ == a.
        n = length(b.breaks) - 1
        i = n
        for j in 1:n
            if ξ < b.breaks[j+1] - a
                i = j
                break
            end
        end
        off = ξ - (b.breaks[i] - a)
        return i, _triangle(b.t, i + b.degree, b.degree, b.breaks[i], k, off)
    end
    u = _coordinate(b, x)
    i = _span(b, u)
    i, _triangle(b.t, i + b.degree, b.degree, u, k)
end

function _row(b::Basis{T}, x, k=0) where T
    i, v = _local(b,x,k)
    a = zeros(T,length(b))
    for j in eachindex(v)
        a[mod1(i+j-1,length(b))] += v[j]
    end
    a
end

function _area_offset(b::Basis{T}, ξa::T, ξz::T) where T
    r = zeros(T, length(b))
    ξz <= ξa && return r
    lo = first(b.breaks)
    p = b.degree
    n = length(b.breaks) - 1
    nodes = _gauss(T, cld(p + 1, 2))
    for i in 1:n
        di, di1 = b.breaks[i] - lo, b.breaks[i+1] - lo
        l, h = max(ξa, di), min(ξz, di1)
        h > l || continue
        len = h - l
        base_off = l - di
        for (t, w) in nodes
            vals = _triangle(b.t, i + p, p, b.breaks[i], 0, base_off + len * ((1 + t) / 2))
            wt = len * (w / 2)
            for j in eachindex(vals)
                r[mod1(i + j - 1, length(b))] += vals[j] * wt
            end
        end
    end
    r
end

# A primitive of B[j,p] is its support length divided by p+1 times the sum of
# higher-degree B-splines starting one index to its right (de Boor, 2001,
# Chapter X, p. 127, Eqs. (31) and (32)).
function _area_row(b::Basis{T}, left, right) where T
    a, z = T(left), T(right)
    isfinite(a) && isfinite(z) || throw(DomainError((left,right),"nonfinite limits"))
    lo, hi = first(b.breaks), last(b.breaks)
    if b.periodic && !(lo <= a <= hi && lo <= z <= hi)
        L = hi-lo
        a>z && return -_area_row(b,z,a)
        span = z - a
        isfinite(span) || throw(DomainError((left,right),"integration span overflows at this precision"))
        ξa, ξz = _periodic_offset(a, lo, L), _periodic_offset(z, lo, L)
        if ξz < ξa
            rem = (L - ξa) + ξz
            nfull = round((span - rem) / L)
            return nfull*_area_row(b,lo,hi) + _area_offset(b,ξa,L) + _area_offset(b,zero(T),ξz)
        end
        rem = ξz - ξa
        nfull = round((span - rem) / L)
        return nfull*_area_row(b,lo,hi) + _area_offset(b,ξa,ξz)
    end
    _coordinate(b,a)
    _coordinate(b,z)
    r = zeros(T,length(b))
    a == z && return r
    row = _cellrow(b,min(a,z),max(a,z))
    for (j,v) in enumerate(row.values)
        r[mod1(row.first+j-1,length(b))] += (z-a)*v
    end
    r
end

# Cell-mean integral rows for histopolation (Hiemstra et al., 2014, p. 1460, Eq. (47)).
# A cell cannot see any basis function whose support misses its interior.
# Use differences of primitives only on that band. On a very short cell avoid
# subtracting nearly identical primitives by exact Gauss--Legendre quadrature
# (Dahlquist and Björck, 2008, Section 5.3).
function _cellrow(b::Basis{T},a,z) where T
    _coordinate(b,a)
    _coordinate(b,z)
    lo,hi = _span(b,a),searchsortedfirst(b.breaks,z;lt=(<))-1
    p = b.degree
    v = zeros(T,hi-lo+p+1)
    if z-a < (b.t[hi+2p+1]-b.t[lo])/8
        nodes = _gauss(T,cld(p+1,2))
        for i in lo:hi
            l,h = max(a,b.breaks[i]),min(z,b.breaks[i+1])
            for (t,w) in nodes
                values = _triangle(b.t,i+p,p,l,0,(h-l)*((1+t)/2))
                for j in eachindex(values)
                    v[i-lo+j] += values[j]*(w/2)*((h-l)/(z-a))
                end
            end
        end
    else
        # The extra end knots of the primitive are never read by the triangle.
        left = _triangle(b.t,lo+p,p+1,a,0)
        right = _triangle(b.t,hi+p,p+1,z,0)
        for (j,i) in enumerate(lo:hi+p)
            L = j>p+1 ? zero(T) : sum(view(left,j+1:p+2))
            R = i<hi ? one(T) : sum(view(right,i-hi+2:p+2))
            v[j] = (R-L)*((b.t[i+p+1]-b.t[i])/(z-a))/(p+1)
        end
    end
    BandRow(lo,v,zero(T))
end

function _data(x::AbstractVector{<:Real},y::AbstractVector{<:Real},weights)
    length(x)==length(y) || throw(DimensionMismatch("one value per site is required"))
    !isempty(x) || throw(ArgumentError("supply at least one observation"))
    T = float(promote_type(eltype(x),eltype(y)))
    isconcretetype(T) || throw(ArgumentError("use concrete real element types"))
    u, v = collect(T,x), collect(T,y)
    all(isfinite,u) && all(isfinite,v) || throw(ArgumentError("nonfinite sample"))
    w = _weights(T,weights,length(x))
    u,v,w
end

function _weights(T,weights,n)
    isnothing(weights) && return ones(T,n)
    weights isa AbstractVector && length(weights)==n ||
        throw(DimensionMismatch("one weight per observation is required"))
    w = collect(T,weights)
    all(v->isfinite(v) && v>=0,w) && any(>(0),w) ||
        throw(ArgumentError("weights must be finite and nonnegative with positive total"))
    w
end

# Collapse repeated sites for knot placement alone, preserving their
# multiplicities in quantile selection and their weighted means for curvature.
function _sites(x::Vector{T},y,w) where T
    u = T[]
    v = T[]
    mass = T[]
    count = Int[]
    wmax = maximum(w; init=zero(T))
    iszero(wmax) && return u,v,count,mass
    s_loc = zero(T)
    m_loc = zero(T)
    for i in sortperm(x)
        w[i] == 0 && continue
        if isempty(u) || x[i] != last(u)
            s_loc = w[i]
            m_loc = one(T)
            push!(u,x[i]); push!(v,y[i]); push!(mass,w[i]/wmax); push!(count,1)
        else
            if w[i] > s_loc
                m_loc *= s_loc / w[i]
                s_loc = w[i]
            end
            wi = w[i] / s_loc
            m_loc += wi
            v[end] += (wi/m_loc)*(y[i]-v[end])
            mass[end] = m_loc * (s_loc / wmax)
            count[end] += 1
        end
    end
    u,v,count,mass
end

function _breaks(x::Vector{T},y,w,p,periodic,knots,intervals,placement) where T
    placement in (:uniform,:quantile,:curvature) ||
        throw(ArgumentError("placement must be :uniform, :quantile or :curvature"))
    if !isnothing(knots)
        isnothing(intervals) && placement == :uniform ||
            throw(ArgumentError("explicit knots replace both placement and intervals"))
        return collect(T,knots)
    end
    u,v,count,weights = _sites(x,y,w)
    n = length(u)
    n >= 2 || throw(ArgumentError("need two distinct positive-weight sites or explicit knots"))
    # Keep every supplied site in the domain so residuals have the input
    # shape even when a gauge at one end has zero precision.
    lo,hi = extrema(x)
    if isnothing(intervals)
        limit = periodic ? n-1 : n-p
        intervals = min(max(p+1,round(Int,cbrt(n))),max(1,limit))
    end
    intervals isa Integer && intervals>0 || throw(ArgumentError("intervals must be positive"))
    J = Int(intervals)
    if placement == :uniform
        return collect(range(lo,hi;length=J+1))
    end
    if placement == :quantile
        # Quantile gaps avoid selecting one repeated site twice.
        J <= n || throw(ArgumentError("fewer intervals required for distinct quantile gaps"))
        cumulative = cumsum(count)
        out = [lo]
        prev = 0
        for j in 1:J-1
            i = clamp(searchsortedfirst(cumulative,cld(j*cumulative[end],J)),prev+1,n-J+j)
            push!(out,u[i]+(u[i+1]-u[i])/2)
            prev = i
        end
        return push!(out,hi)
    end
    m = diff(u)./(last(u)-first(u))
    # Work in relative units. A bend across a barely resolved gap or
    # through a low-weight reading should not attract most of the knots.
    scale = maximum(abs,v)
    slopes = diff(iszero(scale) ? v : v/scale) ./ max.(m,eps(T))
    bend = abs.(diff(slopes))
    total = sum(bend)
    if total > sqrt(eps(T))*maximum(abs,slopes)
        maxweight = maximum(weights)
        for i in eachindex(bend)
            reliability = min(weights[i],weights[i+1],weights[i+2])/maxweight
            resolution = min(one(T),min(m[i],m[i+1])/sqrt(eps(T)))
            bend[i] *= reliability*resolution/(2total)
        end
        m[1:end-1] .+= bend
        m[2:end] .+= bend
    end
    mass = cumsum(vcat(zero(T),m))
    out = [lo]
    for j in 1:J-1
        goal = last(mass)*j/J
        i = searchsortedfirst(mass,goal)-1
        push!(out,u[i]+(u[i+1]-u[i])*(goal-mass[i])/m[i])
    end
    push!(out,hi)
end
