# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""
    SplineDiagnostics

Inspect fit residuals (data minus fit in input order), weighted sum of
squares `rss`, smoother diagonal `leverage`, effective degrees of freedom
`edf`, condition estimate `condition`, knot widths `spans`, active shape
count `active`, loss name `loss`, iteration count `iterations` and
convergence flag `converged`. For shape or robust fits the leverages
describe the last linear problem with active faces fixed. Leverages use the
selected inverse of [Duff, Erisman, and Reid (2017)](@cite:Duff2017),
Section 15.7, effective degrees of freedom follow
[Wood (2017)](@cite:Wood2017), Section 6.1.2, and `condition` is the one-norm
lower estimate of [Higham (2002)](@cite:Higham2002), Section 15.3, Algorithm 15.3.

```jldoctest
using ApproximatingSplines
s = fit_spline(1:6, 1:6; intervals=1)
diagnostics(s) isa SplineDiagnostics
# output
true
```
"""
struct SplineDiagnostics{T}
    residuals::Vector{T}
    rss::T
    leverage::Vector{T}
    edf::T
    condition::T
    spans::Vector{T}
    active::Int
    loss::Symbol
    iterations::Int
    converged::Bool
end

# For a total inferred from the observations, the final equality moves
# with them. Keep the response to one unit of area and its noise weights.
struct _MeasuredArea{T}
    response::Vector{T}
    widths::Vector{T}
end

"""
    Spline

Evaluate a fitted spline with `s(x)` or `s.(xs)`. The field `coefficients`
uses the order of the B-splines defined in [de Boor (2001)](@cite:DeBoor2001),
Chapters IX and X. The field `basis.breaks` includes both endpoints. Treat
the stored arrays as read-only. A nonperiodic fit throws `DomainError`
outside the closed interval. Periodic fits wrap coordinates.

```jldoctest
using ApproximatingSplines
s = fit_spline(1:5, (1:5).^2; degree=2, intervals=1)
s isa Spline && s(2.5) ≈ 6.25
# output
true
```
"""
struct Spline{T}
    basis::Basis{T}
    coefficients::Vector{T}
    diagnostics::SplineDiagnostics{T}
    factor::Matrix{T}
    normals::Matrix{T}
    observations::Int
    shaped::Bool
    penalised::Bool
    data_rows::Vector{BandRow{T}}
    rootweights::Vector{T}
    measured_area::Union{Nothing,_MeasuredArea{T}}
end

function Base.show(io::IO,s::Spline{T}) where T
    b,d = s.basis,s.diagnostics
    n = length(d.spans)
    print(io,"Spline{",T,"}(",b.periodic ? "periodic, " : "",
          "degree ",b.degree,", ",n,n == 1 ? " span, " : " spans, ",d.loss,
          ", EDF ",round(d.edf;sigdigits=5),d.converged ? ")" : ", unconverged)")
end
Base.show(io::IO,d::SplineDiagnostics) =
    print(io,"SplineDiagnostics(RSS ",d.rss,", EDF ",d.edf,", converged ",d.converged,")")

"""
    diagnostics(s)

Read the fit diagnostics. For curves the result has a field for each
coordinate. Surface residuals follow the shape and order of the observations,
reporting smoother leverages and effective degrees of freedom as in
[Wood (2017)](@cite:Wood2017), Section 6.1.2.

```jldoctest
using ApproximatingSplines
s = fit_spline(1:5, 1:5; intervals=1)
diagnostics(s).edf ≈ 4
# output
true
```
"""
diagnostics(s::Spline) = s.diagnostics

"""
    derivative(s, x, k=1)

Evaluate the analytical derivative of order `k` in ordinate units divided
by abscissa units to power `k`. The recurrence follows
[de Boor (2001)](@cite:DeBoor2001), Chapter X, Eq. (12). Choose the right
polynomial at an interior knot and the left polynomial at the final endpoint.
The result is zero above the degree, in this piecewise sense. Order zero gives
the value.

```jldoctest
using ApproximatingSplines
s = fit_spline(0:6, (0:6).^3; intervals=1)
derivative(s, 2, 2) ≈ 12
# output
true
```
"""
function derivative(s::Spline{T},x::Real,k::Integer=1) where T
    i,v = _local(s.basis,x,k)
    out = zero(T)
    for j in eachindex(v)
        out += v[j]*s.coefficients[mod1(i+j-1,length(s.basis))]
    end
    out
end
(s::Spline)(x::Real) = derivative(s,x,0)

"""
    integral(s, a, b)
    integral(surface, xa, xb, ya, yb)

Compute the signed area using a spline antiderivative or polynomial-exact
quadrature for short intervals. The B-spline antiderivative follows
[de Boor (2001)](@cite:DeBoor2001), Chapter X, p. 127, Eqs. (31) and (32),
and short intervals use Gauss–Legendre quadrature following
[Dahlquist and Björck (2008)](@cite:Dahlquist2008), Section 5.3. Periodic
fits include complete cycles. For a surface, integrate over the rectangle,
using the same rule on each axis. Reversing either pair of limits changes
the sign. With depth and coordinates in metres, the results are in square
and cubic metres respectively.

```jldoctest
using ApproximatingSplines
s = fit_spline(0:4, (0:4).^2; intervals=1)
integral(s, 0, 3) ≈ 9
# output
true
```
"""
integral(s::Spline,a::Real,b::Real) = dot(_area_row(s.basis,a,b),s.coefficients)

function _relabel(s::Spline, loss::Symbol, iterations::Int, converged::Bool,
                  residuals=s.diagnostics.residuals, rss=s.diagnostics.rss)
    d = s.diagnostics
    info = SplineDiagnostics(residuals,rss,d.leverage,d.edf,d.condition,d.spans,
                             d.active,loss,iterations,converged)
    Spline(s.basis,s.coefficients,info,s.factor,s.normals,s.observations,s.shaped,
           s.penalised,s.data_rows,s.rootweights,s.measured_area)
end

_rss(w,r) = sum(i -> iszero(w[i]) ? zero(eltype(w)) : abs2(sqrt(w[i])*r[i]),eachindex(w))

function _constrained_lsq(augmented,n,eq,ineq)
    c0,R,condition = try
        _lsq(augmented,n)
    catch err
        # Adding equality rows changes the objective by zero on the
        # feasible set and can supply directions missing from the data.
        err isa ArgumentError || rethrow()
        isempty(eq) && rethrow()
        # Match the scale of the objective rows. Multiplying every
        # statistical weight by the same factor must not change rank.
        T = eltype(first(eq).values)
        scale = maximum(r -> maximum(abs,r.values;init=zero(T)),augmented;init=zero(T))
        iszero(scale) && (scale = one(T))
        extra = [BandRow(r.first,scale*r.values,scale*r.rhs) for r in eq]
        _lsq(vcat(augmented,extra),n)
    end
    c,Q,active,independent = _project(c0,R,eq,ineq)
    c,R,condition,Q,active,independent
end

function _fit(b::Basis{T},design,y,w,penalties,eq,ineq; widths=nothing) where T
    n = length(b)
    rows = [BandRow(r.first,sqrt(w[i])*r.values,sqrt(w[i])*y[i])
            for (i,r) in enumerate(design)]
    c,R,condition,Q,active,pins = _constrained_lsq(vcat(rows,penalties),n,eq,ineq)
    residuals = [y[i]-_product(r,c) for (i,r) in enumerate(design)]
    leverage,edf = _influence(R,condition,rows,Q,isempty(penalties))
    d = SplineDiagnostics(residuals,_rss(w,residuals),leverage,edf,
                          condition,diff(b.breaks),active,:square,1,true)
    measured = if !isnothing(widths) && isempty(ineq)
        if any(iszero,w) || isempty(pins) || last(pins) !== last(eq)
            # An observation without a variance or a redundant area pin
            # precludes independent perturbations of the measured total.
            _MeasuredArea(T[],T[])
        else
            u = _back(R,view(Q,:,size(Q,2)))
            area = sum(widths[i]*_product(design[i],u) for i in eachindex(widths))
            _MeasuredArea(u/area,widths ./ sqrt.(w))
        end
    end
    data = isempty(ineq) ? rows : BandRow{T}[]
    roots = isempty(ineq) && isempty(penalties) ? sqrt.(w) : T[]
    Spline(b,_original(b,c),d,R,Q,count(>(0),w),!isempty(ineq),!isempty(penalties),
           data,roots,measured)
end

"""
    fit_spline(x, y; degree=3, intervals=nothing, knots=nothing, weights=nothing,
               placement=:uniform, periodic=false, lambda=0, penalty=:difference,
               order=2, constraints=(), shape=(), loss=:square, level=0.5,
               tuning=nothing, scale=nothing, weighting=:case, maxiter=200, tol=nothing)

Fit unordered, possibly repeated, finite measurements. Nonnegative weights
multiply squared residuals directly on the B-spline space of
[de Boor (2001)](@cite:DeBoor2001), Chapters IX to XI, and
[Fenton (2018)](@cite:Fenton2018), pp. 752–753, solved by sequential banded
Givens QR reduction following [Lawson and Hanson (1995)](@cite:Lawson1995),
Chapter 27, and [Björck (2004)](@cite:Bjorck2004), Section 9.1. Supply the
full sequence of distinct breaks or choose the number of intervals. Automatic
limits span all sites, including those of zero weight. Only positive weights
enter the automatic count and the interior quantile and curvature rules. The
choices are `:uniform`, `:quantile` and `:curvature`. For a period supply both
limits as knots or use the observed range. The default count starts at the
larger of degree plus one and the rounded cube root of the distinct count,
capped by the available observations. A deficient fit raises `ArgumentError`.

Use nonnegative `lambda` with coefficient differences `:difference`, following
[Eilers and Marx (1996)](@cite:Eilers1996), p. 91, Eq. (5), or with the
integrated squared derivative `:roughness`, following
[Wahba (1990)](@cite:Wahba1990), Foreword, and
[Wood (2017)](@cite:Wood2017), Section 5.3.4, of the given `order`.
For a positive roughness penalty the order must be at most the degree.
Pass one hard constraint or a tuple or vector of constraints. For `shape`
choose one or more of `:nonnegative`, `:increasing`, `:decreasing`,
`:convex` and `:concave`. These are sufficient coefficient inequalities
following [de Boor (2001)](@cite:DeBoor2001), Chapter XI, pp. 141–142,
allowing equality, enforced by dual active-set projection following
[Lawson and Hanson (1995)](@cite:Lawson1995), Chapter 23, and
[Andrei (2022)](@cite:Andrei2022), Section 13.2, Algorithm 13.8, with KKT
optimality as in [Nocedal and Wright (2006)](@cite:Nocedal2006), Section 16.4.

Robust choices are `:huber`, `:tukey` and `:l1`, following
[Huber and Ronchetti (2009)](@cite:Huber2009), Sections 4.5, 5.2 and 7.8.3,
and [Maronna et al. (2019)](@cite:Maronna2019), pp. 26–31, 100 and 104.
The first two take a positive instrument `scale` or estimate one from the
weighted median absolute residual of a pilot fit, and dimensionless `tuning`
(defaults 1.345 and 4.685). For these two losses `weighting=:case` multiplies
each loss by its weight. For inverse-variance weights, `weighting=:precision`
clips residuals after multiplying by the square root of the weight. Give `scale` in those same units. Use `:quantile`, following
[Wüthrich and Merz (2023)](@cite:Wuthrich2023), p. 202, Eq. (5.81), and
solved by primal-dual interior-point linearisation following
[Nocedal and Wright (2006)](@cite:Nocedal2006), Section 14.1, or `:expectile`,
following [Yang, Zhang, and Zou (2018)](@cite:Yang2018), p. 27, Eq. (3),
with a level strictly between zero and one. Inspect `diagnostics(s).converged`
before using iterative fits. The relative tolerance defaults to eps raised to 3/4.

```jldoctest
using ApproximatingSplines
s = fit_spline([2,0,1,1], [4,0,0,2]; degree=2, intervals=1)
s(1) ≈ 1
# output
true
```
"""
function fit_spline(x,y;degree::Integer=3,intervals=nothing,knots=nothing,weights=nothing,
                    placement=:uniform,periodic::Bool=false,lambda=0,penalty=:difference,
                    order=2,constraints=(),shape=(),loss=:square,level=0.5,
                    tuning=nothing,scale=nothing,weighting=:case,maxiter=200,tol=nothing)
    u,v,w = _data(x,y,weights)
    weighting === :case || (weighting === :precision && loss in (:huber,:tukey)) ||
        throw(ArgumentError("weighting=:precision applies only to Huber and Tukey losses"))
    p = Int(degree)
    breaks = _breaks(u,v,w,p,periodic,knots,intervals,placement)
    b = _basis(breaks,p,periodic)
    design = [_compact(b,_local(b,t)...) for t in u]
    penaltyrows = _regularizer(b,lambda,penalty,order)
    eq,ineq = _equalities(b,constraints),_inequalities(b,shape)
    if isempty(penaltyrows) && length(unique(u[w .> 0]))+length(eq) < length(b)
        throw(ArgumentError("rank deficient fit, too few distinct positive-weight sites"))
    end
    refit(weight,target=v) = _fit(b,design,target,weight,penaltyrows,eq,ineq)
    if loss == :square
        isnothing(tuning) && isnothing(scale) && level == 0.5 ||
            throw(ArgumentError("tuning, scale and asymmetric levels require a matching loss"))
        return refit(w)
    end
    s,it,ok = _robust(refit,u,v,w;loss,level,tuning,scale,weighting,maxiter,tol,
                      centre=isempty(eq) && isempty(ineq))
    r = v .- s.(u)
    _relabel(s,loss,it,ok,r,_rss(w,r))
end

"""
    fit_histospline(edges, means; degree=3, intervals=nothing, knots=nothing,
                    weights=nothing, lambda=0, penalty=:difference, order=2,
                    preserve=true, constraints=(), shape=())
    fit_histospline(xedges, yedges, means; degree=3, intervals=nothing,
                    knots=nothing, weights=nothing, lambda=0, penalty=:difference,
                    order=2, preserve=true)

Fit observed cell averages on strictly increasing edges using analytical
cell integrals. Area-matching histopolation rows follow
[de Boor (2001)](@cite:DeBoor2001), Chapter VIII, pp. 79–81, and
[Hiemstra et al. (2014)](@cite:Hiemstra2014), p. 1460, Eq. (47). The default
space has one coefficient per cell and requires more cells than the degree on
each axis. With fewer intervals or smoothing, individual averages can move.
The signed total area stays fixed by default, including cells of zero
statistical weight. Set `preserve=false` to drop that constraint. For a
profile with an independently known area, use `preserve=false` and give
`constraints=Area(a,b,value)` instead of preserving the measured area.

Automatic interior knots average consecutive cell centres and can be
unevenly spaced. Penalising second coefficient differences as in
[Eilers and Marx (1996)](@cite:Eilers1996), p. 91, Eq. (5), can then bend
a line or a plane. To preserve linear trends, choose `penalty=:roughness`
and `order=2` with degree at least two on each smoothed axis, following
[Wood (2017)](@cite:Wood2017), Section 5.3.4.

For both profiles and grids, leverage and `edf` treat the total as fixed.
For a profile, `confidence_band` allows for an observed total when estimating
the noise scale. Supply `sigma` if the fit can match every cell mean.

For a rectangular survey, `means[i,j]` belongs to cell `i` along x and
cell `j` along y. Give one more edge than cells on each axis. The result
is a `SplineSurface` on the tensor-product space of
[de Boor (2001)](@cite:DeBoor2001), Chapter XVII, with directional penalties
as in [Wood (2017)](@cite:Wood2017), Section 5.6.2. The default preserves the
signed volume over the survey rectangle. Use `cell_means` to transfer the fit
to a new grid. The degree, interval count, penalty strength, kind and order
accept pairs as in `fit_surface`. Smoothing and weighted regression can
require a much wider band. Choose coarser intervals for large smoothed grids.

```jldoctest
using ApproximatingSplines
s = fit_histospline(0:4, [1,2,3,4])
integral(s,0,4) ≈ 10
# output
true
```
"""
function fit_histospline(edges,means;degree::Integer=3,intervals=nothing,knots=nothing,
                         weights=nothing,lambda=0,penalty=:difference,order=2,
                         preserve::Bool=true,constraints=(),shape=())
    length(edges)==length(means)+1 || throw(DimensionMismatch("supply one more edge than mean"))
    T = float(promote_type(eltype(edges),eltype(means)))
    isconcretetype(T) || throw(ArgumentError("use concrete real element types"))
    e,y = collect(T,edges),collect(T,means)
    all(isfinite,y) || throw(ArgumentError("cell observations must be finite"))
    w = _weights(T,weights,length(y))
    b = _cell_axis(e,degree,intervals,knots)
    design = _cell_design(b,e)
    eq = _equalities(b,constraints)
    widths = nothing
    if preserve
        g,dx = _axis_mean(b,e)
        target = dot(dx,y)
        isfinite(target) || throw(ArgumentError("rescale depths to a finite mean"))
        append!(eq,_equalities(b,LinearConstraint(g,target)))
        widths = dx
    end
    _fit(b,design,y,w,_regularizer(b,lambda,penalty,order),eq,_inequalities(b,shape);
         widths)
end
