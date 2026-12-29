# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    SplineCurve

Represent an ordered plane curve by two splines of the same parameter.
Each coordinate uses the B-spline space of [de Boor (2001)](@cite:DeBoor2001),
Chapters IX and X, parameterized along the data sequence as in
[Farouki (2008)](@cite:Farouki2008), Section 14.5.1.
Read `c.parameters` for the parameter values of the fitted points.
Evaluate `c(t)` for position or `derivative(c,t,k)` for its order-`k`
derivative with respect to the dimensionless parameter. Each returns
named components `x` and `y`, as does `diagnostics(c)`.

```jldoctest
using ApproximatingSplines
c = fit_curve([0, 3], [0, 4]; degree=1)
derivative(c, 0.4).y ≈ 4

# output
true
```
"""
struct SplineCurve{T}
    x::Spline{T}
    y::Spline{T}
    parameters::Vector{T}
    closed::Bool
end

(c::SplineCurve)(t::Real) = (x=c.x(t), y=c.y(t))
derivative(c::SplineCurve, t::Real, k::Integer=1) =
    (x=derivative(c.x, t, k), y=derivative(c.y, t, k))
diagnostics(c::SplineCurve) = (x=diagnostics(c.x), y=diagnostics(c.y))

function Base.show(io::IO, c::SplineCurve)
    print(io, c.closed ? "Closed" : "Open", " spline curve of degree ",
          c.x.basis.degree, " fitted to ", length(c.parameters), " points")
end

function _geometry_count(n, name)
    n isa Integer && !(n isa Bool) && 1 <= n < typemax(Int) ||
        throw(ArgumentError("give a positive integer for $name"))
    return Int(n)
end

function _curve_parameters(x::Vector{T}, y, closed, method) where T
    method in (:chord, :centripetal) || throw(ArgumentError(
        "choose :chord or :centripetal for the curve parameterization"))
    n = length(x)
    t = zeros(T, n + closed)
    for i in 2:length(t)
        j = i > n ? 1 : i
        d = hypot(x[j] - x[i-1], y[j] - y[i-1])
        d > 0 || throw(ArgumentError("consecutive points must differ"))
        t[i] = t[i-1] + (method === :chord ? d : sqrt(d))
    end
    isfinite(last(t)) && last(t) > 0 ||
        throw(ArgumentError("the curve needs a positive finite parameter length"))
    t ./= last(t)
    t[end] = one(T)
    all(>(zero(T)), diff(t)) || throw(ArgumentError(
        "consecutive points must have distinct finite parameters, check coordinates and precision"))
    closed && pop!(t)
    return t
end

"""
    fit_curve(x, y; closed=false, parameterization=:chord, degree=3,
              intervals=nothing, knots=nothing, weights=nothing, lambda=0,
              penalty=:difference, order=2)

Fit an open or closed curve to ordered measurements in common length units.
The two coordinates may each turn back. The parameter runs from zero to one
in proportion to accumulated distances (`:chord`), following
[Farouki (2008)](@cite:Farouki2008), Section 14.5.1, Eq. (14.20), or their
square roots (`:centripetal`), following [de Boor (2001)](@cite:DeBoor2001),
Chapter XVI, p. 278, Eq. (21). Consecutive points must differ. Even a point
with zero fitting weight contributes to the parameter distances.

For a closed curve the return segment counts towards the length. The fit
is periodic on the B-spline basis of [de Boor (2001)](@cite:DeBoor2001),
Chapters IX and X. An endpoint that repeats the first point marks closure.
The tolerance is eight machine epsilons times the largest coordinate range.
Give the marker the first weight. The fit counts that observation only once.

Supply `intervals` for uniform spacing or `knots` spanning exactly `[0,1]`.
Automatic spacing starts with the integer square root of the point count.
An open fit caps this at the point count minus the degree, with at least
one interval. A closed fit raises the target to at least one more than
the degree and caps it at the point count.
The weights, penalty strength `lambda`, kind `penalty` (`:difference` or
`:roughness`) and its `order` apply to both coordinates as in
[`fit_spline`](@ref), following [Eilers and Marx (1996)](@cite:Eilers1996),
p. 91, Eq. (5), and [Wahba (1990)](@cite:Wahba1990), Foreword.

```jldoctest
using ApproximatingSplines
c = fit_curve([0, 1, 0], [0, 0, 1]; degree=1, closed=true)
c(0).x ≈ c(1).x

# output
true
```
"""
function fit_curve(x::AbstractVector{<:Real}, y::AbstractVector{<:Real};
                   closed::Bool=false, parameterization=:chord, degree=3,
                   intervals=nothing, knots=nothing, weights=nothing, lambda=0,
                   penalty=:difference, order=2)
    p = _geometry_count(degree, "degree")
    u, v, w = _data(x, y, weights)
    isempty(u) && throw(ArgumentError("the curve needs at least two points"))
    T = eltype(u)
    if closed
        span = max(maximum(u) - minimum(u), maximum(v) - minimum(v))
        isfinite(span) || throw(ArgumentError("rescale coordinates to a finite range"))
        if hypot(u[end] - u[1], v[end] - v[1]) <= 8eps(T) * span
            w[1] == w[end] || throw(ArgumentError("a closing marker needs the first weight"))
            pop!(u)
            pop!(v)
            pop!(w)
        end
    end
    n = length(u)
    n >= (closed ? 3 : 2) || throw(ArgumentError(
        "give at least two points for an open curve or three for a closed curve"))
    t = _curve_parameters(u, v, closed, parameterization)
    if knots !== nothing
        intervals === nothing || throw(ArgumentError("choose either knots or intervals"))
        knots isa AbstractVector{<:Real} && length(knots) >= 2 &&
            first(knots) == 0 && last(knots) == 1 ||
            throw(ArgumentError("curve knots must span [0,1]"))
    else
        count = if intervals !== nothing
            _geometry_count(intervals, "intervals")
        elseif closed
            min(n, max(p + 1, isqrt(n)))
        else
            max(1, min(n - p, isqrt(n)))
        end
        knots = range(zero(T), one(T); length=count+1)
    end
    breaks = collect(T, knots)
    fit(z) = fit_spline(t, z; degree=p, knots=breaks, weights=w,
                        periodic=closed, lambda, penalty, order)
    return SplineCurve(fit(u), fit(v), t, closed)
end

"""
    SplineSurface

Represent a scalar field on a rectangle by a tensor product of splines.
The tensor-product B-spline representation follows
[de Boor (2001)](@cite:DeBoor2001), Chapter XVII, pp. 293–301, with
directional penalties following [Wood (2017)](@cite:Wood2017), Section 5.6.
The first index of `s.coefficients` belongs to the `x` axis. Evaluate with
`s(x,y)`. Read the knots in `s.x.breaks` and `s.y.breaks`. The record
`diagnostics(s)` gives `residuals` (data minus fit in the original shape),
the weighted sum of squares `rss`, the smoother diagonal `leverage` and
its sum `edf`. It reports `intervals`, knot widths `spans`, penalty
strengths `lambda`, kinds `penalty` and orders `order` in `(x,y)` order.
The field `condition` estimates conditioning of the triangular solve.

```jldoctest
using ApproximatingSplines
s = fit_surface(0:1, 0:1, [0 1; 2 3]; degree=1)
size(s.coefficients)

# output
(2, 2)
```
"""
struct SplineSurface{T,D<:NamedTuple}
    x::Basis{T}
    y::Basis{T}
    coefficients::Matrix{T}
    diagnostics::D
end

diagnostics(s::SplineSurface) = s.diagnostics

function Base.show(io::IO, s::SplineSurface)
    nx, ny = size(s.coefficients)
    print(io, "Spline surface of degrees ", (s.x.degree, s.y.degree),
          " with ", nx, " × ", ny, " coefficients")
end

function _axis_pair(value)
    value isa Tuple || return (value, value)
    length(value) == 2 || throw(ArgumentError("give a pair of settings in (x,y) order"))
    return value
end

function _surface_axis(x::Vector{T}, n, degree, intervals, knots) where T
    p = _geometry_count(degree, "degree")
    lo, hi = extrema(x)
    if knots === nothing
        count = intervals === nothing ?
            max(1, min(length(unique(x)) - p, isqrt(n) - p, isqrt(isqrt(n)))) :
            _geometry_count(intervals, "intervals")
        breaks = collect(T, range(lo, hi; length=count+1))
    else
        intervals === nothing || throw(ArgumentError("choose either knots or intervals"))
        knots isa AbstractVector{<:Real} ||
            throw(ArgumentError("supply an increasing vector of knots for this axis"))
        breaks = collect(T, knots)
    end
    b = _basis(breaks, p, false)
    first(breaks) <= lo <= hi <= last(breaks) ||
        throw(ArgumentError("knots must cover the full coordinate range on this axis, from $lo to $hi"))
    return b
end

# The observation at (x,y) multiplies a small rectangular patch of coefficients.
# Pack its rows between the first and last touched entries of the flattened array.
function _surface_observation(x, y, z, scale::T, sx, sy) where T
    u, v = x.values, y.values
    offset = 1 + (x.first-1)*sx + (y.first-1)*sy
    row = zeros(T, 1 + (length(u)-1)*sx + (length(v)-1)*sy)
    for b in eachindex(v), a in eachindex(u)
        row[1 + (a-1)*sx + (b-1)*sy] = scale * u[a] * v[b]
    end
    return BandRow(offset, row, scale*z)
end

# Consecutive differences along one axis have constant stride in the coefficient
# array. Each line of the other axis contributes a copy of the same penalty.
function _surface_penalty!(rows, b, transverse, stride, step, strength::T, order, kind) where T
    iszero(strength) && return
    if kind == :roughness
        derivatives = _quadrature_rows(b,strength,order)
        values = _quadrature_rows(transverse,one(T),0)
        for v in values, u in derivatives
            push!(rows,_surface_observation(u,v,zero(T),one(T),stride,step))
        end
        return
    end
    n,m = length(b),length(transverse)
    order < n || throw(ArgumentError("the difference order needs more coefficients on this axis"))
    row = zeros(T, 1 + stride*order)
    row[1:stride:end] .= sqrt(strength) .* _difference(T, order)
    for j in 0:m-1, i in 1:n-order
        push!(rows, BandRow(1 + (i-1)*stride + j*step, row, zero(T)))
    end
    return
end

function _surface_value(c, i, u, j, v)
    value = zero(eltype(c))
    for b in eachindex(v), a in eachindex(u)
        value += c[i+a-1,j+b-1] * u[a] * v[b]
    end
    return value
end

_surface_site(x, y, k::Integer) = (x[k], y[k])
_surface_site(x, y, k::CartesianIndex{2}) = (x[k[1]], y[k[2]])

function _surface_data(x,y,z,weights)
    T = float(promote_type(eltype(x), eltype(y), eltype(z)))
    isconcretetype(T) || throw(ArgumentError("use concrete real element types"))
    u, v, f = collect(T, x), collect(T, y), collect(T, z)
    all(isfinite, u) && all(isfinite, v) && all(isfinite, f) ||
        throw(ArgumentError("surface coordinates and observations must be finite"))
    if weights !== nothing
        weights isa AbstractArray{<:Real} && size(weights) == size(z) ||
            throw(DimensionMismatch("give one weight per observation with size $(size(z))"))
    end
    w = reshape(_weights(T, isnothing(weights) ? nothing : vec(weights), length(z)), size(z))
    u, v, f, w
end

"""
    fit_surface(x, y, z; degree=3, intervals=nothing, knots=nothing,
                weights=nothing, lambda=0, penalty=:difference, order=2)

Fit a scalar field to scattered observations or a rectangular grid.
The tensor-product spline basis follows [de Boor (2001)](@cite:DeBoor2001),
Chapter XVII, pp. 293–301, and banded QR solves follow
[Lawson and Hanson (1995)](@cite:Lawson1995), Chapter 27, and
[Björck (2004)](@cite:Bjorck2004), Section 9.1.
For a vector `z`, give one triple `(x[i],y[i],z[i])` per observation.
For a matrix, `z[i,j]` is the value at `(x[i],y[j])`. Give nonnegative
weights in the shape of `z`. Use consistent units on each axis.
For averages over rectangular cells, supply edges to `fit_histospline`.

Give `degree`, `intervals`, `lambda`, `penalty` and `order` as single values or
pairs in `(x,y)` order. Separate directional penalties follow
[Wood (2017)](@cite:Wood2017), Section 5.6.2, pp. 229–232: choose `:difference`
for squared coefficient differences as in
[Eilers and Marx (1996)](@cite:Eilers1996), p. 91, Eq. (5), or `:roughness`
for the integral over the knot rectangle of the squared partial derivative
along that axis as in [Wood (2017)](@cite:Wood2017), Section 5.3.4. For each
positive roughness penalty, `order` must be at most the degree on its axis.
A second derivative penalty preserves planes on uneven knots. Specify
`knots=(xs,ys)` for nonuniform spacing. With no knots or interval counts,
uniform spacing uses at most the fourth root of the observation count in
intervals on each axis, rounded down.

The weighted observations and penalties together must determine all
coefficients. Outside the knot rectangle the surface refuses evaluation.
Inside it, estimates far from any observation can still be unreliable.

```jldoctest
using ApproximatingSplines
x = [0, 0, 1, 1]
y = [0, 1, 0, 1]
s = fit_surface(x, y, x .+ 2y; degree=1)
s(0.5, 0.25) ≈ 1

# output
true
```
"""
function fit_surface(x::AbstractVector{<:Real}, y::AbstractVector{<:Real},
                     z::Union{AbstractVector{<:Real},AbstractMatrix{<:Real}};
                     degree=3, intervals=nothing, knots=nothing,
                     weights=nothing, lambda=0, penalty=:difference, order=2)
    isempty(z) && throw(ArgumentError("give at least one observation"))
    if z isa AbstractMatrix
        size(z) == (length(x), length(y)) ||
            throw(DimensionMismatch("the grid needs z[i,j] at (x[i],y[j])"))
    else
        length(x) == length(y) == length(z) ||
            throw(DimensionMismatch("give one x and y per scattered value"))
    end
    u, v, f, w = _surface_data(x,y,z,weights)
    px, py = _axis_pair(degree)
    ix, iy = _axis_pair(intervals)
    kx, ky = _axis_pair(knots)
    bx = _surface_axis(u, length(f), px, ix, kx)
    by = _surface_axis(v, length(f), py, iy, ky)
    X = [_compact(bx,_local(bx,t)...) for t in u]
    Y = [_compact(by,_local(by,t)...) for t in v]
    _surface_fit(bx,by,X,Y,f,w,lambda,penalty,order,nothing)
end

function _surface_fit(bx::Basis{T},by,X,Y,f,w,lambda,penalty,order,total) where T
    kinds = _axis_pair(penalty)
    all(k -> k in (:difference,:roughness),kinds) ||
        throw(ArgumentError("give :difference or :roughness per axis"))
    rx, ry = map(r -> _geometry_count(r, "order"), _axis_pair(order))
    lx, ly = _axis_pair(lambda)
    all(l -> l isa Real && l >= 0 && isfinite(T(l)), (lx, ly)) ||
        throw(ArgumentError("both smoothing parameters must be finite and nonnegative"))
    lx, ly = T(lx), T(ly)
    nx, ny = length(bx), length(by)
    square = size(f) == (nx,ny)
    if f isa Matrix && iszero(lx) && iszero(ly) && (square || all(==(first(w)),w))
        # A square, invertible design can match every cell. One dropped
        # mean may be recovered from an independently enforced total.
        dropped = count(iszero,w)
        (dropped == 0 || (dropped == 1 && !isnothing(total))) ||
            throw(ArgumentError("rank deficient grid, give more weights or use fewer knots"))
        c,leverage,edf,condition = _grid_lsq(X,Y,f,nx,ny,total,square ? w : nothing)
    else
        c,leverage,edf,condition = _joint_lsq(X,Y,f,w,bx,by,lx,ly,rx,ry,kinds,total)
    end
    residuals = similar(f)
    for k in (f isa Matrix ? CartesianIndices(f) : eachindex(f))
        a,b = _surface_site(X,Y,k)
        residuals[k] = f[k] - _surface_value(c,a.first,a.values,b.first,b.values)
    end
    info = (; residuals, rss=_rss(w,residuals), leverage, edf, condition,
            spans=(diff(bx.breaks), diff(by.breaks)), intervals=(nx-bx.degree, ny-by.degree),
            lambda=(lx, ly), penalty=kinds, order=(rx, ry))
    SplineSurface(bx,by,c,info)
end

function _joint_lsq(X,Y,f::AbstractArray{T},w,bx,by,lx,ly,rx,ry,kinds,total) where T
    nx,ny = length(bx),length(by)
    # Choose the narrower of the two band orderings, including penalty rows.
    px = maximum(r -> length(r.values),X)-1
    py = maximum(r -> length(r.values),Y)-1
    dx = iszero(lx) ? 0 : rx
    dy = iszero(ly) ? 0 : ry
    swap = max(py + px*ny, dx*ny, dy) < max(px + py*nx, dx, dy*nx)
    sx, sy = swap ? (ny, 1) : (1, nx)
    sites = f isa AbstractMatrix ? CartesianIndices(f) : eachindex(f)
    rows = BandRow{T}[]
    for k in sites
        iszero(w[k]) && continue
        a, b = _surface_site(X,Y,k)
        push!(rows, _surface_observation(a, b, f[k], sqrt(w[k]), sx, sy))
    end
    count_obs = length(rows)
    _surface_penalty!(rows, bx, by, sx, sy, lx, rx, kinds[1])
    _surface_penalty!(rows, by, bx, sy, sx, ly, ry, kinds[2])
    # The factorization sorts the rows. Preserve observation order for
    # the diagonal of the smoother, including zeros for discarded samples.
    if isnothing(total)
        coeff, R, condition = _lsq(copy(rows), nx*ny)
        Q = zeros(T,nx*ny,0)
    else
        ax,ay,target = total
        row = swap ? vec(ay*ax') : vec(ax*ay')
        scale = norm(row)
        eq = [_band(row/scale,target/scale)]
        coeff,R,condition,Q,_,_ = _constrained_lsq(copy(rows),nx*ny,eq,BandRow{T}[])
    end
    c = swap ? permutedims(reshape(coeff, ny, nx)) : reshape(coeff, nx, ny)
    diagonal,edf = _influence(R,condition,view(rows,1:count_obs),Q,iszero(lx) && iszero(ly))
    leverage = zeros(T, size(f))
    leverage[w .> 0] .= diagonal
    c,leverage,edf,condition
end

_partial(s::SplineSurface, x, y, dx, dy) =
    _surface_value(s.coefficients, _local(s.x,x,dx)..., _local(s.y,y,dy)...)
(s::SplineSurface)(x::Real, y::Real) = _partial(s, x, y, 0, 0)

"""
    gradient(s::SplineSurface, x, y)

Return the two first partial derivatives as named components `x` and `y`.
They are dimensionless slopes for depth and coordinates in metres, computed
by differentiating each factor of the tensor-product spline as in
[de Boor (2001)](@cite:DeBoor2001), Chapter X, Eq. (12), and Chapter XVII.

```jldoctest
using ApproximatingSplines
s = fit_surface(0:1, 0:1, [0 1; 2 3]; degree=1)
gradient(s, 0.2, 0.5).x ≈ 2

# output
true
```
"""
gradient(s::SplineSurface, x::Real, y::Real) =
    (x=_partial(s, x, y, 1, 0), y=_partial(s, x, y, 0, 1))

"""
    hessian(s::SplineSurface, x, y)

Return the symmetric matrix of second partial derivatives in `(x,y)` order.
Partial derivatives differentiate the one-dimensional B-spline factors as in
[de Boor (2001)](@cite:DeBoor2001), Chapter X, Eq. (12), and Chapter XVII.
At a knot the polynomial to the right supplies one-sided derivatives,
except at the upper endpoint where the last piece applies.

```jldoctest
using ApproximatingSplines
s = fit_surface(0:1, 0:1, [0 0; 0 1]; degree=1)
hessian(s, 0.5, 0.5) ≈ [0 1; 1 0]

# output
true
```
"""
function hessian(s::SplineSurface, x::Real, y::Real)
    xy = _partial(s, x, y, 1, 1)
    return [_partial(s, x, y, 2, 0) xy; xy _partial(s, x, y, 0, 2)]
end

"""
    laplacian(s::SplineSurface, x, y)

Sum the pure second partial derivatives in Cartesian coordinates.
Use the same length unit on both axes; each pure derivative evaluates the
differentiated B-spline basis of [de Boor (2001)](@cite:DeBoor2001),
Chapter X, Eq. (12), and Chapter XVII.

```jldoctest
using ApproximatingSplines
s = fit_surface(0:2, 0:2, [x^2 + y^2 for x=0:2, y=0:2]; degree=2)
laplacian(s, 1, 1) ≈ 4

# output
true
```
"""
laplacian(s::SplineSurface, x::Real, y::Real) =
    _partial(s, x, y, 2, 0) + _partial(s, x, y, 0, 2)

"""
    slope_squared(s::SplineSurface, x, y)

Return the squared Euclidean length of the gradient.
Use the same length unit on both axes; first derivatives come from the
tensor-product B-spline differentiation formula of
[de Boor (2001)](@cite:DeBoor2001), Chapter X, Eq. (12), and Chapter XVII.

```jldoctest
using ApproximatingSplines
s = fit_surface(0:1, 0:1, [0 3; 4 7]; degree=1)
slope_squared(s, 0, 0) ≈ 25

# output
true
```
"""
function slope_squared(s::SplineSurface, x::Real, y::Real)
    g = gradient(s, x, y)
    return abs2(g.x) + abs2(g.y)
end
