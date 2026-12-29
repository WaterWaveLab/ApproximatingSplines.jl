# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Apply the transpose of the local basis triangle, starting with the k
# differentiation stages. On x = a + (b-a)u, each remaining affine weight
# is its value at a times (1-u) plus its value at b times u. Multiplying
# Bernstein term m of degree r-1 by those two factors sends it to terms
# m and m+1 of degree r with multipliers (r-m)/r and (m+1)/r respectively.
function _span_controls(s::Spline{T}, i, k, level) where T
    knots, t, p = s.basis.breaks, s.basis.t, s.basis.degree
    a, b, d = knots[i], knots[i+1], p - k
    c = Matrix{T}(undef, p+1, d+1)
    for j in 1:p+1
        c[j,1] = s.coefficients[mod1(i+j-1, length(s.coefficients))]
    end
    for q in p:-1:d+1, j in 1:q
        c[j,1] = (c[j+1,1] - c[j,1]) / (t[i+p+j] - t[i+p+j-q]) * q
    end
    for j in 1:d+1
        c[j,1] -= level
    end
    for q in d:-1:1, j in 1:q
        lo, hi = t[i+p+j-q], t[i+p+j]
        α, β = (a-lo)/(hi-lo), (b-lo)/(hi-lo)
        r = d - q + 1
        for m in r:-1:0
            left = m == r ? zero(T) : (one(T)-α)*c[j,m+1] + α*c[j+1,m+1]
            right = m == 0 ? zero(T) : (one(T)-β)*c[j,m] + β*c[j+1,m]
            c[j,m+1] = (T(r-m)/r)*left + (T(m)/r)*right
        end
    end
    controls = c[1,:]
    all(isfinite, controls) ||
        throw(ArgumentError("Rescale the data or use higher precision for the span polynomial."))
    return controls
end

function _bernstein_value(c, u, work)
    copyto!(work, c)
    for m in (length(c)-1):-1:1, j in 1:m
        work[j] = (one(u) - u) * work[j] + u * work[j+1]
    end
    return first(work)
end

# The two signs differ and the interior contains no critical point.
# A small residual is no stopping criterion on a shallow slope.
function _bracket_root(c::Vector{T}, work, a, b, fa, fb) where T
    while b - a > eps(T) && length(c) > 2
        m = (a + b) / 2
        a < m < b || break
        fm = _bernstein_value(c, m, work)
        iszero(fm) && return m
        if (fm < 0) == (fa < 0)
            a, fa = m, fm
        else
            b, fb = m, fm
        end
    end
    return a + (b - a) * (abs(fa) / (abs(fa) + abs(fb)))
end

# The derivative has control values d Δc. Its roots split the piece into
# monotone arcs. Testing each boundary once catches even multiplicities.
function _unit_roots_cuts(c::Vector{T}, tol, left_tol=tol, right_tol=tol) where T
    roots = T[]
    (length(c) == 1 || minimum(c) > tol || maximum(c) < -tol) && return roots, T[]
    dc = diff(c)
    scale = maximum(abs, dc)
    if iszero(scale)
        cuts = T[]
    else
        dc ./= scale
        cuts = _unit_roots(dc, 8eps(T))
    end
    inner_cuts = copy(cuts)
    push!(cuts, one(T))
    work = similar(c)
    u, fu = zero(T), first(c)
    at_level = abs(fu) <= left_tol
    at_level && push!(roots, u)
    for v in cuts
        v > u || continue
        fv = isone(v) ? last(c) : _bernstein_value(c, v, work)
        next_at_level = abs(fv) <= (isone(v) ? right_tol : tol)
        if next_at_level
            push!(roots, v)
        elseif !at_level && (fu < 0) != (fv < 0)
            push!(roots, _bracket_root(c, work, u, v, fu, fv))
        end
        u, fu, at_level = v, fv, next_at_level
    end
    return roots, inner_cuts
end

_unit_roots(c::Vector{T}, tol, left_tol=tol, right_tol=tol) where T =
    first(_unit_roots_cuts(c, tol, left_tol, right_tol))

# Propagate coefficient perturbations through the differentiation stages.
# Taking absolute values before differencing replaces differences by sums.
# A tiny span can belong to much wider supports. Use their actual lengths.
function _query_tolerances(s::Spline{T}, k, y, atol, rtol) where T
    a, r = T(atol), T(rtol)
    isfinite(y) || throw(ArgumentError("The requested level must be finite."))
    all(v -> isfinite(v) && v >= 0, (a, r)) ||
        throw(ArgumentError("Both tolerances must be finite and nonnegative."))
    t, p, c = s.basis.t, s.basis.degree, s.coefficients
    n = length(s.basis.breaks) - 1
    tol = fill(a, n)
    iszero(r) && return tol
    e = [r * abs(c[mod1(j, length(c))]) for j in 1:n+p]
    for q in p:-1:p-k+1, j in 1:n+q-1
        e[j] = (e[j] + e[j+1]) / (t[j+p+1] - t[j+p+1-q]) * q
    end
    for i in 1:n
        tol[i] += max(r * abs(y), maximum(view(e, i:i+p-k)))
    end
    all(isfinite, tol) ||
        throw(ArgumentError("Rescale the data or give an absolute tolerance with rtol = 0."))
    return tol
end

_span_x(a, b, u) = iszero(u) ? a : isone(u) ? b : clamp(a + (b - a) * u, a, b)

# For a level collect all isolated points and maximal flat intervals. For
# reversals retain instead each nonzero arc and its sign. Consecutive arcs
# can meet at a corner or straddle a plateau of one or more complete spans.
function _level_sets(s::Spline{T}, k, level, atol, rtol; signs = false) where T
    y = T(level)
    tolerances = _query_tolerances(s, k, y, atol, rtol)
    knots = s.basis.breaks
    points, intervals = T[], Tuple{T,T}[]
    arcs = Tuple{T,T,Bool}[]
    for i in eachindex(tolerances)
        a, b = knots[i], knots[i+1]
        c = _span_controls(s, i, k, y)
        tol = lt = rt = tolerances[i]
        n = length(tolerances)
        if k < s.basis.degree
            (i > 1 || s.basis.periodic) && (lt = min(tol, tolerances[mod1(i-1,n)]))
            (i < n || s.basis.periodic) && (rt = min(tol, tolerances[mod1(i+1,n)]))
        end
        scale = maximum(abs, c)
        if scale <= tol && abs(first(c)) <= lt && abs(last(c)) <= rt
            signs && continue
            !isempty(points) && last(points) == a && pop!(points)
            if !isempty(intervals) && last(intervals)[2] == a
                a = pop!(intervals)[1]
            end
            push!(intervals, (a, b))
            continue
        end
        c ./= scale
        rtol_s, ltol_s, rtol_end = tol / scale, lt / scale, rt / scale
        roots, cuts = _unit_roots_cuts(c, rtol_s, ltol_s, rtol_end)
        if signs
            u, work = zero(T), similar(c)
            for v in push!(roots, one(T))
                v > u || continue
                peak = _bernstein_value(c, (u + v) / 2, work)
                if iszero(u) && abs(first(c)) > ltol_s && abs(first(c)) > abs(peak)
                    peak = first(c)
                end
                if isone(v) && abs(last(c)) > rtol_end && abs(last(c)) > abs(peak)
                    peak = last(c)
                end
                for t in cuts
                    if u < t < v
                        val = _bernstein_value(c, t, work)
                        abs(val) > abs(peak) && (peak = val)
                    end
                end
                if abs(peak) <= rtol_s
                    u = v
                    continue
                end
                left, right = _span_x(a, b, u), _span_x(a, b, v)
                left < right && push!(arcs, (left, right, peak > 0))
                u = v
            end
        else
            for u in roots
                x = _span_x(a, b, u)
                !isempty(points) && last(points) == x && continue
                !isempty(intervals) && last(intervals)[2] == x && continue
                push!(points, x)
            end
        end
    end
    if s.basis.periodic && !signs
        a, b = first(knots), last(knots)
        at_start = !isempty(intervals) && first(intervals)[1] == a
        at_end = !isempty(intervals) && last(intervals)[2] == b
        if !isempty(points) && last(points) == b
            pop!(points)
            !at_start && (isempty(points) || first(points) != a) && pushfirst!(points, a)
        end
        at_end && !isempty(points) && first(points) == a && popfirst!(points)
        if at_start && at_end && length(intervals) > 1
            stop = popfirst!(intervals)[2]
            intervals[end] = (last(intervals)[1], stop)
        end
    end
    return (; points, intervals, arcs)
end

"""
    spline_roots(s, level=0; order=0, atol=0, rtol=32eps(T))

Find every position at a given level of the spline or one of its continuous
derivatives. Each polynomial span is converted to Bernstein form and evaluated
with the de Casteljau algorithm following [Farouki (2008)](@cite:Farouki2008),
Sections 11.2, 11.6 and 11.8, using the B-spline derivative recurrence of
[de Boor (2001)](@cite:DeBoor2001), Chapter X, Eq. (12). Choose an integer
`order` from zero through the degree minus one.
The result holds sorted isolated `points` and maximal closed `intervals` as
pairs of abscissae. A periodic endpoint counts once, at the start. A pair
whose first coordinate is larger than its second crosses the periodic seam.

The level and `atol` have units of the quantity queried. The residual
tolerance is `atol + rtol * scale`. Start with the absolute spline coefficients.
For each derivative apply the coefficient difference formula with sums
in place of differences. The scale is the larger of the absolute level and
the largest resulting coefficient active on this span. Shared knots take
the smaller adjacent tolerance.
The scalar type of the fit is `T`. Both tolerances must be finite and
nonnegative. A whole span qualifies when every Bernstein coefficient of its
residual is within tolerance. Give a physical `atol` when a nominally zero
stretch contains only noise.

The search tests knots and stationary points, then brackets crossings between
them. A near tangency can hide two nearby crossings or register a near miss.
A perturbation of size `δ` near a double root can move it by order `√δ`,
matching the multiple-root conditioning bound in
[Farouki (2008)](@cite:Farouki2008), Section 12.4.2, Eq. (12.34).
Refit at higher precision to resolve close roots.

```jldoctest
using ApproximatingSplines
s = fit_spline([0, 1, 2], [0, 2, 0]; degree=1, intervals=2)
Tuple(spline_roots(s, 1).points)
# output
(0.5, 1.5)
```
"""
function spline_roots(s::Spline{T}, level::Real = 0; order::Integer = 0,
                      atol::Real = 0, rtol::Real = 32eps(T)) where T
    0 <= order < s.basis.degree || throw(ArgumentError("Use a continuous derivative order from 0 to $(s.basis.degree - 1)."))
    r = _level_sets(s, Int(order), level, atol, rtol)
    return (points = r.points, intervals = r.intervals)
end

"""
    invert(s, level; atol=0, rtol=32eps(T))

Return the single abscissa where the fitted curve reaches `level`.
Isolation uses the piecewise Bernstein root finder following
[Farouki (2008)](@cite:Farouki2008), Section 11.8. A missing level raises
`DomainError`. Multiple points or a plateau raise `ArgumentError`. Use
[`spline_roots`](@ref) to see all branches and the tolerance convention.

```jldoctest
using ApproximatingSplines
s = fit_spline([0, 1, 2], [0, 2, 8]; degree=2, intervals=1)
round(invert(s, 4); digits=4)
# output
1.4142
```
"""
function invert(s::Spline{T}, level::Real; atol::Real = 0, rtol::Real = 32eps(T)) where T
    r = spline_roots(s, level; atol, rtol)
    isempty(r.points) && isempty(r.intervals) && throw(DomainError(level, "The spline never reaches this level."))
    isempty(r.intervals) && length(r.points) == 1 || throw(ArgumentError("The inverse is ambiguous. Use spline_roots for all solutions."))
    return only(r.points)
end

function _reversals(s::Spline{T}, k, atol, rtol) where T
    arcs = _level_sets(s, k, 0, atol, rtol; signs = true).arcs
    maxima, minima = T[], T[]
    flat_maxima, flat_minima = Tuple{T,T}[], Tuple{T,T}[]
    a, b = first(s.basis.breaks), last(s.basis.breaks)
    for i in eachindex(arcs)
        if i == length(arcs) && !s.basis.periodic
            break
        end
        _, left, positive = arcs[i]
        right, _, next_positive = arcs[mod1(i + 1, length(arcs))]
        positive == next_positive && continue
        if i == length(arcs)
            if left == b
                left = a
            elseif right == a
                right = b
            end
        end
        if left == right
            push!(positive ? maxima : minima, left)
        else
            push!(positive ? flat_maxima : flat_minima, (left, right))
        end
    end
    return (maxima = sort!(maxima), minima = sort!(minima),
            flat_maxima = sort!(flat_maxima), flat_minima = sort!(flat_minima))
end

"""
    turning_points(s; atol=0, rtol=32eps(T))

Locate crests and troughs by changes of slope sign, including corners of a
piecewise linear fit. Slope arcs are isolated in Bernstein form following
[Farouki (2008)](@cite:Farouki2008), Sections 11.2 and 11.8, from the
differentiated B-spline of [de Boor (2001)](@cite:DeBoor2001), Chapter X,
Eq. (12). The fields `maxima` and `minima` give isolated abscissae. The fields
`flat_maxima` and `flat_minima` give pairs delimiting plateaus. A horizontal
tangent alone does not imply a turn. The endpoints of an open curve are
excluded. Periodic pairs and tolerances follow [`spline_roots`](@ref), with
`atol` in slope units.

```jldoctest
using ApproximatingSplines
s = fit_spline(0:3, [0, 2, 2, 0]; degree=1, intervals=3)
only(turning_points(s).flat_maxima)
# output
(1.0, 2.0)
```
"""
function turning_points(s::Spline{T}; atol::Real = 0, rtol::Real = 32eps(T)) where T
    return _reversals(s, 1, atol, rtol)
end

"""
    inflections(s; atol=0, rtol=32eps(T))

Locate changes of curvature sign, including jumps of the second derivative
of a quadratic spline. Second-derivative sign arcs are isolated in Bernstein
form following [Farouki (2008)](@cite:Farouki2008), Sections 11.2 and 11.8,
using [de Boor (2001)](@cite:DeBoor2001), Chapter X, Eq. (12). The fields
`points` and `intervals` give isolated abscissae and straight stretches
separating opposite signs. A piecewise linear spline has neither. Open
endpoints are excluded. Periodic pairs and tolerances follow
[`spline_roots`](@ref), with `atol` in units of the second derivative.

```jldoctest
using ApproximatingSplines
s = fit_spline(0:4, (-2:2).^3; degree=3, intervals=1)
round(only(inflections(s).points); digits=4)
# output
2.0
```
"""
function inflections(s::Spline{T}; atol::Real = 0, rtol::Real = 32eps(T)) where T
    if s.basis.degree == 1
        _query_tolerances(s, 0, zero(T), atol, rtol)
        return (points = T[], intervals = Tuple{T,T}[])
    end
    r = _reversals(s, 2, atol, rtol)
    return (points = sort!(vcat(r.maxima, r.minima)),
            intervals = sort!(vcat(r.flat_maxima, r.flat_minima)))
end
