# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""
    ValueAt(x, value)

Pin the fitted function at a coordinate, in the units of the data.
The linear equality is enforced by orthogonal projection in triangular
coordinates following [Lawson and Hanson (1995)](@cite:Lawson1995), Chapter 20,
on the B-spline row of [de Boor (2001)](@cite:DeBoor2001), Chapter X.

```jldoctest
using ApproximatingSplines
s = fit_spline(0:0.1:1, (0:0.1:1).^2; degree=2,
               intervals=1, constraints=ValueAt(0, 0))
s(0.5) ≈ 0.25

# output
true
```
"""
struct ValueAt{X<:Real,Y<:Real}
    x::X
    value::Y
end

"""
    SlopeAt(x, value, order=1)

Prescribe a derivative of positive order at a coordinate.
Use the right derivative at an interior knot and the left one at the last knot.
The derivative row follows [de Boor (2001)](@cite:DeBoor2001), Chapter X,
Eq. (12), and is imposed by orthogonal projection following
[Lawson and Hanson (1995)](@cite:Lawson1995), Chapter 20.

```jldoctest
using ApproximatingSplines
s = fit_spline(0:0.1:1, (0:0.1:1).^2; degree=2,
               intervals=1, constraints=SlopeAt(0, 0))
s(0.5) ≈ 0.25

# output
true
```
"""
struct SlopeAt{X<:Real,Y<:Real}
    x::X
    value::Y
    order::Int
end
SlopeAt(x,y) = SlopeAt(x,y,1)

"""
    Area(a, b, value)

Prescribe the signed integral from a to b in units of abscissa times ordinate.
The integral row uses the B-spline antiderivative of
[de Boor (2001)](@cite:DeBoor2001), Chapter X, p. 127, Eqs. (31) and (32),
or polynomial-exact Gauss–Legendre quadrature following
[Dahlquist and Björck (2008)](@cite:Dahlquist2008), Section 5.3, on short spans,
and is imposed as a linear equality following
[Lawson and Hanson (1995)](@cite:Lawson1995), Chapter 20.

```jldoctest
using ApproximatingSplines
s = fit_spline(0:0.1:1, (0:0.1:1).^2; degree=2,
               intervals=1, constraints=Area(0, 1, 1/3))
s(0.5) ≈ 0.25

# output
true
```
"""
struct Area{A<:Real,B<:Real,Y<:Real}
    a::A
    b::B
    value::Y
end

"""
    LinearConstraint(row, value)

Set the dot product of a row and the B-spline coefficients to a given value.
Supply one real entry per coefficient in increasing knot order.
Linear equalities are enforced in triangular coordinates following
[Lawson and Hanson (1995)](@cite:Lawson1995), Chapter 20, and
[Nocedal and Wright (2006)](@cite:Nocedal2006), Section 16.4.

```jldoctest
using ApproximatingSplines
s = fit_spline(0:0.1:1, (0:0.1:1).^2; degree=2,
               intervals=1, constraints=LinearConstraint([1,0,0], 0))
s(0.5) ≈ 0.25

# output
true
```
"""
struct LinearConstraint{V<:AbstractVector,Y<:Real}
    row::V
    value::Y
end

_constraint(b,c::ValueAt) = _row(b,c.x)
function _constraint(b,c::SlopeAt)
    1 <= c.order <= b.degree || throw(ArgumentError("invalid slope order"))
    _row(b,c.x,c.order)
end
_constraint(b,c::Area) = _area_row(b,c.a,c.b)
function _constraint(b::Basis{T},c::LinearConstraint) where T
    length(c.row)==length(b) || throw(DimensionMismatch("constraint row has wrong length"))
    collect(T,c.row)
end

function _equalities(b::Basis{T},constraints) where T
    items = constraints isa Union{Tuple,AbstractVector} ? constraints : (constraints,)
    eq = BandRow{T}[]
    for item in items
        a = _ordered(b,_constraint(b,item))
        v = T(item.value)
        na = norm(a)
        isfinite(v) && all(isfinite,a) && isfinite(na) && !iszero(na) ||
            throw(ArgumentError("a hard constraint needs a nonzero finite row and finite target"))
        an, vn = a/na, v/na
        all(isfinite,an) && isfinite(vn) ||
            throw(ArgumentError("a hard constraint needs a nonzero finite row and finite target"))
        push!(eq,_band(an,vn))
    end
    eq
end

# Each row enforces g⋅c ⩾ 0, using Schoenberg's variation-diminishing and
# derivative-difference sufficient conditions (de Boor, 2001, Chapter X, Eq. (12),
# and Chapter XI, pp. 141-142). For a linear spline convexity means increasing slopes.
function _inequalities(b::Basis{T},shape) where T
    shapes = shape isa Symbol ? (shape,) : shape
    rows = BandRow{T}[]
    n,p,t = length(b), b.degree, b.t
    for kind in shapes
        if kind == :nonnegative
            for i in 1:n
                push!(rows,_compact(b,i,T[1]))
            end
        elseif b.periodic
            throw(ArgumentError("periodic monotone or convex functions are constant"))
        elseif kind in (:increasing,:decreasing)
            a = kind == :increasing ? T[-1,1] : T[1,-1]
            for i in 1:n-1
                push!(rows,BandRow(i,a,zero(T)))
            end
        elseif kind in (:convex,:concave)
            for i in 1:n-2
                l,r = t[i+p+1]-t[i+1], t[i+p+2]-t[i+2]
                s = max(l,r)
                ls,rs = l/s, r/s
                v = T[rs,-(ls+rs),ls]
                push!(rows,BandRow(i,kind == :convex ? v : -v,zero(T)))
            end
        else
            throw(ArgumentError("unknown shape $kind"))
        end
    end
    rows
end

_piece(v,r) = view(v,r.first:r.first+length(r.values)-1)
_product(r,v) = dot(r.values,_piece(v,r))

# A row depends only on its support. Adding unrelated observations must
# never make negative depths admissible, especially in single precision.
function _rowtol(r,c,c0)
    x,y = _piece(c,r),_piece(c0,r)
    scale = sum(abs(r.values[i])*max(abs(x[i]),abs(y[i])) for i in eachindex(x))
    32eps(eltype(c))*max(scale,abs(r.rhs))
end

function _normal(R,r)
    a = zeros(eltype(R),size(R,2))
    _piece(a,r) .= r.values
    z = _forward(R,a)
    z/norm(z)
end

# Write z=R(c-c₀). In z space the objective is Euclidean least-distance
# programming (Lawson and Hanson, 1995, Chapter 23, pp. 158-167), with KKT
# optimality conditions as in Nocedal and Wright (2006, Section 16.4,
# pp. 464-465), solved by the Goldfarb-Idnani dual active-set iteration
# (Andrei, 2022, Section 13.2, pp. 456-458, Algorithm 13.8). Only active faces
# need a dense orthogonal factor. The other constraints stay in band storage.
function _project(c0::Vector{T},R,eq,ineq) where T
    n = length(c0)
    independent = eltype(eq)[]
    W = zeros(T,n,0)
    z = zeros(T,n)
    tol = 32eps(T)*sqrt(T(n))
    for r in eq
        h = _normal(R,r)
        d = h-W*(W'h)
        d -= W*(W'd)
        c = c0 + _back(R,z)
        gap = r.rhs-_product(r,c)
        if norm(d) <= tol
            abs(gap) <= _rowtol(r,c,c0) ||
                throw(ArgumentError("incompatible equalities"))
            continue
        end
        d /= norm(d)
        z += d*(gap/_product(r,_back(R,d)))
        push!(independent,r)
        W = hcat(W,d)
    end
    e = size(W,2)
    active = Int[]
    dual = T[]
    c = c0+_back(R,z)
    function _refine_faces!(vec,Wmat,faces)
        k = size(Wmat,2)
        k == 0 && return Wmat, zeros(T,n,0)
        Q = Matrix(qr(Wmat).Q)
        # Householder QR can inject O(eps) noise into rows where Wmat is identically zero;
        # preserve exact structural zeros so untouched zero coefficients never drift.
        for i in 1:n
            if all(iszero, view(Wmat, i, :))
                Q[i, :] .= zero(T)
            end
        end
        V = hcat([_back(R,col) for col in eachcol(Q)]...)
        A = [_product(r,col) for r in faces, col in eachcol(V)]
        for _ in 1:2
            vec .+= V*(A \ [r.rhs-_product(r,vec) for r in faces])
            # After refinement, a large unconstrained datum must not
            # mask conflicting pins or a negative prescribed depth.
            for r in faces
                if length(r.values)==1
                    vec[r.first] = r.rhs/only(r.values)
                end
            end
        end
        Q, V
    end
    _refine_faces!(c,W,independent)
    ceq = copy(c)
    cref = copy(c)
    function _block_info(vec,V,faces)
        pinned = falses(n)
        parent = collect(1:n)
        function find(i)
            while parent[i] != i
                parent[i] = parent[parent[i]]
                i = parent[i]
            end
            i
        end
        function unite(a,b)
            ra, rb = find(a), find(b)
            ra != rb && (parent[rb] = ra)
        end
        for r in faces
            if length(r.values) == 1
                pinned[r.first] = true
            else
                for k in (r.first+1):(r.first+length(r.values)-1)
                    unite(r.first, k)
                end
            end
        end
        comp = zeros(T, n)
        for i in 1:n
            ri = find(i)
            comp[ri] = max(comp[ri], abs(vec[i]), abs(ceq[i]))
        end
        scale = T[comp[find(i)] for i in 1:n]
        # Propagate face scales along nonzero entries of V (from banded R^(-1) Q)
        # without ever mixing unrelated decoupled components.
        if !isempty(faces) && size(V, 2) > 0
            fscale = maximum(r -> maximum(k -> scale[k], r.first:(r.first+length(r.values)-1); init=zero(T)),
                             faces; init=zero(T))
            for i in 1:n
                if !pinned[i] && any(!iszero, view(V, i, :))
                    vnorm = maximum(abs, view(V, i, :))
                    scale[i] = max(scale[i], min(vnorm, one(T)) * fscale)
                end
            end
        end
        pinned, scale
    end
    function final_tol(r,vec,pinned,scale)
        base = _rowtol(r,vec,vec)
        span = r.first:(r.first+length(r.values)-1)
        all(k -> pinned[k], span) && return base
        sblock = maximum(k -> scale[k], span; init=zero(T))
        base + 32eps(T)*eps(T)*sblock*norm(r.values)
    end
    skipped = Int[]
    for _ in 1:10*(length(ineq)+1)
        enter = 0
        worst = zero(T)
        for (j,r) in enumerate(ineq)
            (j in active || j in skipped) && continue
            value = _product(r,c)
            value < -_rowtol(r,c,cref) || continue
            slack = value/norm(r.values)
            if slack < worst
                worst,enter = slack,j
            end
        end
        if enter == 0
            faces = vcat(independent,ineq[active])
            Q, V = _refine_faces!(c,W,faces)
            pinned, scale = _block_info(c,V,faces)
            # Re-check against the tightened post-refinement tolerance in case
            # a larger pre-projection scale masked a genuine violation.
            for (j,r) in enumerate(ineq)
                (j in active || j in skipped) && continue
                value = _product(r,c)
                value < -final_tol(r,c,pinned,scale) || continue
                slack = value/norm(r.values)
                if slack < worst
                    worst,enter = slack,j
                end
            end
            if enter != 0
                cref = copy(c)
            else
                if size(Q,2)>0
                    all(r -> abs(r.rhs-_product(r,c)) <= final_tol(r,c,pinned,scale),eq) ||
                        throw(ArgumentError("incompatible equalities"))
                    all(r -> _product(r,c) >= -final_tol(r,c,pinned,scale),ineq) ||
                        throw(ArgumentError("infeasible shape and equality constraints"))
                end
                return c,Q,length(active),independent
            end
        end
        r = ineq[enter]
        h = _normal(R,r)
        μ = zero(T)
        # A new multiplier can grow until the new face is reached or
        # an old multiplier reaches zero. In the latter case drop that
        # face and continue, retaining the partial new multiplier.
        while true
            α = size(W,2)==0 ? T[] : qr(W) \ h
            d = h-W*α
            step,leave = T(Inf),0
            for j in eachindex(active)
                if α[e+j] > tol && dual[j]/α[e+j] < step
                    step,leave = dual[j]/α[e+j],j
                end
            end
            step_c = _back(R,d)
            rate = _product(r,step_c)
            hit = norm(d) > tol && rate>0 ? max(zero(T),-_product(r,c)/rate) : T(Inf)
            δ = min(hit,step)
            if !isfinite(δ)
                # By Farkas's lemma r⋅c cannot increase on the current cone.
                # Refine c on the active faces to separate rounding drift on an
                # implied zero face from genuine infeasibility.
                faces = vcat(independent,ineq[active])
                _, V = _refine_faces!(c,W,faces)
                pinned, scale = _block_info(c,V,faces)
                if _product(r,c) >= -final_tol(r,c,pinned,scale)
                    push!(skipped,enter)
                    break
                end
                throw(ArgumentError("infeasible shape and equality constraints"))
            end
            μ += δ
            dual .= max.(zero(T),dual .- δ .* view(α,e+1:length(α)))
            z += δ*d
            c += δ*step_c
            empty!(skipped)
            if hit <= step
                push!(dual,μ)
                push!(active,enter)
                W = hcat(W,h)
                break
            end
            deleteat!(dual,leave)
            deleteat!(active,leave)
            W = W[:,setdiff(axes(W,2),e+leave)]
        end
    end
    throw(ArgumentError("shape active set did not converge"))
end
