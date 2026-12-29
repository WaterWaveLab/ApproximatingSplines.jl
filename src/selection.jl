# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# A candidate with leverage one cannot predict the corresponding observation
# by deletion. Candidate knots stay fixed throughout the deletion experiment.
function _criterion(deleted,s::Spline{T},w,rule,σ,log_floor) where T
    d = diagnostics(s)
    n,h,rss = s.observations,d.edf,d.rss
    gap = n-h
    gap > 16eps(T)*n || return T(Inf)
    if rule == :morozov
        return abs(rss-n*σ^2)
    elseif rule == :gcv
        return rss/n/(gap/n)^2
    elseif rule == :loocv
        score = zero(T)
        for i in eachindex(w)
            iszero(w[i]) && continue
            a = 1-d.leverage[i]
            # Near unit leverage the quotient can lose all its digits.
            r = a > sqrt(eps(T)) ? d.residuals[i]/a : deleted(i)
            isfinite(r) || return T(Inf)
            score += abs2(sqrt(w[i])*r)
        end
        return score/n
    end
    k = h+1
    # Guard exact noiseless fits against degenerate log(0) = -Inf deviance
    # without flattening tiny positive residuals via a fixed absolute floor.
    log_rss = rss > zero(T) ? max(log(rss), log_floor) : log_floor
    deviance = n*(log_rss - log(T(n)))
    rule == :bic && return deviance+k*log(T(n))
    n-k-1 > 16eps(T)*n ? deviance+2k*n/(n-k-1) : T(Inf)
end

"""
    select_spline(x, y; intervals=nothing, lambdas=nothing, criterion=:gcv,
                  sigma=nothing, degree=3, weights=nothing, placement=:uniform,
                  knots=nothing, periodic=false, penalty=:difference, order=2,
                  constraints=())

Search the Cartesian product of interval counts and nonnegative penalties,
or search `lambdas` on a fixed break vector supplied via `knots`.
Return `fit`, `intervals`, `lambda`, `score` and all `trials` in input order.
The default searches up to 20 uniform intervals on a finite logarithmic
penalty grid including zero. Set `placement` to `:uniform`, `:quantile` or
`:curvature` when `knots` is omitted. Singular or saturated fits,
unsupported quantile counts and incompatible equalities receive infinite scores.
Ties go to the first candidate. An entirely invalid search raises an error.

Use `:gcv` following [Golub, Heath, and Wahba (1979)](@cite:Golub1979),
Eq. (1.4), `:loocv` at fixed knots via the deletion identity of
[Wahba (1990)](@cite:Wahba1990), Chapter 4, Theorem 4.2.1, and
[Wood (2017)](@cite:Wood2017), Section 6.2.2, `:aicc` following the small-sample bias-corrected criterion of
[Seber and Lee (2003)](@cite:Seber2003a), Section 12.3.3, pp. 408–409 (extended
to effective degrees of freedom alongside [Wood (2017)](@cite:Wood2017),
Section 6.11, pp. 301–304),
`:bic` following [Schwarz (1978)](@cite:Schwarz1978), p. 461, or `:morozov`
following the discrepancy principle of
[Engl, Hanke, and Neubauer (1996)](@cite:Engl1996), Section 4.3, Eq. (4.57).
For discrepancy selection supply a positive noise scale `sigma`, so that
each observation has variance sigma squared divided by its weight.
Selection is for linear least squares with fixed equality constraints.

```jldoctest
using ApproximatingSplines
r = select_spline(0:10, (0:10).^2; intervals=1:2, lambdas=[0,1])
length(r.trials)
# output
4
```
"""
function select_spline(x,y;intervals=nothing,lambdas=nothing,criterion=:gcv,sigma=nothing,
                       degree::Integer=3,weights=nothing,placement=:uniform,knots=nothing,
                       periodic::Bool=false,penalty=:difference,order=2,constraints=())
    u,v,w = _data(x,y,weights)
    T = eltype(u)
    criterion in (:gcv,:loocv,:aicc,:bic,:morozov) ||
        throw(ArgumentError("unknown selection criterion"))
    placement in (:uniform,:quantile,:curvature) ||
        throw(ArgumentError("placement must be :uniform, :quantile or :curvature"))
    if !isnothing(knots)
        isnothing(intervals) && placement == :uniform ||
            throw(ArgumentError("explicit knots replace both placement and intervals"))
    end
    σ = criterion == :morozov ? _positive(T,sigma,"sigma") : zero(T)
    n = length(unique(u[w .> 0]))
    limit = min(20,max(1,periodic ? n-1 : n-degree))
    counts = if !isnothing(knots)
        length(knots) >= 2 || throw(ArgumentError("supply finite strictly increasing knots of finite span"))
        (length(knots)-1,)
    elseif isnothing(intervals)
        1:limit
    elseif intervals isa Integer
        (intervals,)
    else
        intervals
    end
    grid = isnothing(lambdas) ? vcat(zero(T),T(10) .^ (-6:1:6)) : collect(T,lambdas)
    all(λ->isfinite(λ) && λ>=0,grid) || throw(ArgumentError("invalid penalty grid"))
    trials = NamedTuple{(:intervals,:lambda,:score,:edf,:rss),Tuple{Int,T,T,T,T}}[]
    ymax = maximum(i -> iszero(w[i]) ? zero(T) : sqrt(w[i])*abs(v[i]), eachindex(w); init=zero(T))
    log_floor = if iszero(ymax)
        zero(T)
    else
        unit_e = sum(i -> iszero(w[i]) ? zero(T) : abs2((sqrt(w[i])*v[i])/ymax), eachindex(w))
        2*(log(eps(T)) + log(ymax)) + log(unit_e)
    end
    best, chosen = T(Inf),nothing
    for j in counts, λ in grid
        j isa Integer && j>0 || throw(ArgumentError("invalid interval count"))
        # A difference of this order has no rows in the requested space.
        s = if λ>0 && penalty == :difference && order >= (periodic ? j : j+degree)
            nothing
        else
            try
                if isnothing(knots)
                    fit_spline(u,v;intervals=j,lambda=λ,degree,weights=w,placement,periodic,
                               penalty,order,constraints)
                else
                    fit_spline(u,v;knots=knots,lambda=λ,degree,weights=w,periodic,
                               penalty,order,constraints)
                end
            catch err
                err isa ArgumentError && (startswith(err.msg,"rank deficient") ||
                    err.msg == "incompatible equalities" ||
                    err.msg == "fewer intervals required for distinct quantile gaps") || rethrow()
                nothing
            end
        end
        if isnothing(s)
            push!(trials,(intervals=j,lambda=λ,score=T(Inf),edf=T(NaN),rss=T(NaN)))
            continue
        end
        score = _criterion(s,w,criterion,σ,log_floor) do i
            remaining = copy(w)
            remaining[i] = zero(T)
            any(>(0),remaining) || return T(Inf)
            try
                other = fit_spline(u,v;knots=s.basis.breaks,degree,weights=remaining,
                                   periodic,lambda=λ,penalty,order,constraints)
                v[i]-other(u[i])
            catch err
                err isa ArgumentError && startswith(err.msg,"rank deficient") || rethrow()
                T(Inf)
            end
        end
        d = diagnostics(s)
        push!(trials,(intervals=j,lambda=λ,score=score,edf=d.edf,rss=d.rss))
        if score < best
            best,chosen = score,(fit=s, intervals=Int(j), lambda=λ, score=score, trials=trials)
        end
    end
    isnothing(chosen) && throw(ArgumentError("no estimable candidate with a defined score"))
    chosen
end

# The trace of the residual covariance is the expected RSS for unit
# variance and no bias. A measured area generally gives an oblique
# projection, with one extra rank-one term orthogonal to the fixed fit.
function _residual_dof(s)
    ν = s.observations - s.diagnostics.edf
    area = s.measured_area
    (isnothing(area) || isempty(area.response)) && return ν
    ν -= 1
    if !s.penalised && ν > 0
        v = [_product(r,area.response) for r in s.data_rows]
        ν += max(zero(ν),dot(v,v)*dot(area.widths,area.widths)-1)
    end
    ν
end

function _adjusted_errors(s::Spline{T}) where T
    s.diagnostics.loss == :square && !s.shaped && !s.penalised &&
        isnothing(s.measured_area) || throw(ArgumentError(
        "leverage adjustment needs unpenalised least squares with fixed equalities"))
    d = diagnostics(s)
    all(h -> 1-h > sqrt(eps(T)),d.leverage) ||
        throw(ArgumentError("a leverage too close to one leaves no local error estimate"))
    d.residuals ./ sqrt.(1 .- d.leverage)
end

function _band_point(s::Spline{T},x,deriv::Integer,covariance::Symbol,moving::Bool,
                     area_response::Vector{T},area_widths::Vector{T},
                     scales::Vector{T},σ::T,width::T,noise::T) where T
    if x isa Tuple{Real,Real}
        iszero(deriv) || throw(ArgumentError("integrals do not take deriv"))
        row = _area_row(s.basis,x...)
    else
        row = _row(s.basis,x,deriv)
    end
    estimate = dot(row,s.coefficients)
    l = _ordered(s.basis,row)
    if covariance == :hc2 || (covariance == :sampling && (s.penalised || moving))
        # Apply the observation rows only. Subtracting the penalty
        # variance from a conditional variance can lose all digits.
        # Scale both R and l to avoid squaring extreme factors in R^(-1) R^(-T) l.
        smax = maximum(abs,view(s.factor,1,:))
        inv_s = inv(smax)
        lmax = maximum(abs,l; init=zero(T))
        if iszero(lmax)
            v = zeros(T,length(s.data_rows))
        else
            Rs = s.factor .* inv_s
            vs = _forward(Rs, l ./ lmax)
            vs -= s.normals*(s.normals'vs)
            u = _back(Rs, vs)
            if covariance == :hc2
                v = T[dot(r.values .* inv_s, _piece(u,r))*(lmax*(scales[idx]*inv_s))
                      for (idx,r) in enumerate(s.data_rows)]
            else
                v = T[dot(r.values .* inv_s, _piece(u,r))*(lmax*inv_s) for r in s.data_rows]
            end
        end
        covariance == :sampling && moving && (v .+= dot(l,area_response) .* area_widths)
    else
        v = _forward(s.factor,l)
        v -= s.normals*(s.normals'v)
    end
    stderr = hypot(σ*norm(v),noise)
    (;estimate,stderr,lower=estimate-width*stderr,upper=estimate+width*stderr)
end

"""
    confidence_band(s::Spline, at; deriv=0, sigma=nothing, z=1.96,
                    prediction=nothing, covariance=:conditional)

For a one-dimensional linear fit, return `estimate`, `stderr`, `lower`
and `upper` at a site, at a vector of sites or for the integral on a
pair of limits. Use `deriv` for derivatives. A pair denotes integration
limits on a profile. Surface uncertainty is outside this interface.
The default multiplier gives approximate pointwise 95 percent normal limits.
Set `prediction` to the independent standard deviation of a future reading
in the units of the requested quantity to obtain prediction limits.

Assume independent errors with variance sigma squared divided by weight.
The default estimates this scale from residuals using residual degrees
of freedom. Supply `sigma` for a saturated fit. The default `:conditional`
uses the inverse penalised precision on the constraint plane, matching the
Bayesian posterior covariance of [Wahba (1990)](@cite:Wahba1990), Section 5.1,
and [Wood (2017)](@cite:Wood2017), Section 6.10, Eq. (6.26), treating every
target as fixed. Choose `:sampling` for the frequentist sampling covariance
across independent repetitions with the same weights, knots and penalty, as in
[Wood (2017)](@cite:Wood2017), Section 6.10.1. This propagates noise
in the area computed by `fit_histospline` with `preserve=true`. It needs
positive cell weights and an area free to change under the other pins.
Use `preserve=false` and an explicit `Area` constraint to keep a known
total fixed across surveys. For independent errors of unknown
unequal variances use `:hc2` without `sigma`. This computes the leverage-adjusted
heteroskedasticity-consistent sandwich variance following
[Ghysels and Marcellino (2018)](@cite:Ghysels2018), Section 2.3, p. 64,
Eq. (2.3.1), and [Davison and Hinkley (1997)](@cite:Davison1997), pp. 259–260,
Eq. (6.9), and requires unpenalised least squares, fixed constraints and
leverages away from one. No mode accounts for bias or model selection. Use `bootstrap_band`
for nonlinear point fits.

```jldoctest
using ApproximatingSplines
s = fit_spline(0:5, 0:5; degree=1, intervals=1)
confidence_band(s, 2.5; sigma=1).stderr ≈ 1/sqrt(6)
# output
true
```
"""
function confidence_band(s::Spline{T},at;deriv::Integer=0,sigma=nothing,z=1.96,
                         prediction=nothing,covariance=:conditional) where T
    d = diagnostics(s)
    d.loss == :square && !s.shaped || throw(ArgumentError(
        "confidence_band requires linear least squares without shape restrictions. " *
        "Use bootstrap_band for nonlinear point fits or refit cell means under your survey error model."))
    covariance in (:conditional,:sampling,:hc2) ||
        throw(ArgumentError("use :conditional, :sampling or :hc2 covariance"))
    area = s.measured_area
    moving = !isnothing(area) && !isempty(area.response)
    if covariance == :sampling && !isnothing(area) && !moving
        throw(ArgumentError("a sampled total needs positive cell weights and an independent area row"))
    end
    area_response = moving ? area.response : T[]
    area_widths = moving ? area.widths : T[]
    scales = if covariance == :hc2
        isnothing(sigma) || throw(ArgumentError("HC2 estimates its own scales, omit sigma"))
        errors = _adjusted_errors(s)
        T[iszero(w) ? zero(T) : w*r for (w,r) in zip(s.rootweights,errors)]
    else
        T[]
    end
    σ = if covariance == :hc2
        one(T)
    elseif isnothing(sigma)
        ν = _residual_dof(s)
        ν > 16eps(T)*s.observations || throw(ArgumentError("supply sigma for a saturated fit"))
        sqrt(d.rss/ν)
    else
        _positive(T,sigma,"sigma")
    end::T
    width = _positive(T,z,"z")
    noise = isnothing(prediction) ? zero(T) : _positive(T,prediction,"prediction")
    if !(at isa AbstractVector)
        return _band_point(s,at,deriv,covariance,moving,area_response,area_widths,scales,σ,width,noise)
    end
    isempty(at) && throw(ArgumentError("supply at least one coordinate"))
    n = length(at)
    estimate = Vector{T}(undef,n)
    stderr = Vector{T}(undef,n)
    lower = Vector{T}(undef,n)
    upper = Vector{T}(undef,n)
    for (k,x) in enumerate(at)
        o = _band_point(s,x,deriv,covariance,moving,area_response,area_widths,scales,σ,width,noise)
        estimate[k] = o.estimate
        stderr[k] = o.stderr
        lower[k] = o.lower
        upper[k] = o.upper
    end
    (;estimate,stderr,lower,upper)
end

# The insertion matrix A has rows (1-αᵢ, αᵢ). Its range is a hyperplane.
# A left null vector w gives the exact distance in coefficient max norm.
function _remove(s::Spline{T},j) where T
    b = _basis(deleteat!(copy(s.basis.breaks),j),s.basis.degree)
    x,p = s.basis.breaks[j],b.degree
    # The outer rows copy a coefficient. Their knot differences can be zero.
    α = vcat(one(T),[(x-b.t[i])/(b.t[i+p]-b.t[i]) for i in j:j+p-1],zero(T))
    w = ones(T,p+2)
    for i in 1:p+1
        w[i+1] = -w[i]*α[i]/(1-α[i+1])
        if abs(w[i+1])>1
            w[1:i+1] ./= abs(w[i+1])
        end
    end
    distance = abs(dot(w,view(s.coefficients,j-1:j+p)))/sum(abs,w)
    (;distance,b,α)
end

function _change(s,candidate,j,α)
    v = candidate.coefficients
    a = s.coefficients
    bound = zero(eltype(a))
    for i in eachindex(a)
        t = clamp(i-j+2,1,length(α))
        inserted = (1-α[t])*v[max(i-1,1)]+α[t]*v[min(i,length(v))]
        bound = max(bound,abs(inserted-a[i]))
    end
    bound
end

"""
    adaptive_spline(x, y; degree=3, intervals=1, maxintervals=12, weights=nothing,
                    target=0, prune=nothing, kwargs...)

Refine an open spline at the midpoint of the largest weighted residual
span that permits a full-rank refit. Stop at the target weighted root
mean square residual, the interval limit or exhaustion of usable spans.
Pass other choices such as `lambda` to `fit_spline`.

Supply `prune` in ordinate units to remove interior knots in order of
increasing coefficient distance following
[Lyche and Mørken (1988)](@cite:LYCHE1988), Sections 3 and 4, using the knot
insertion map of [de Boor (2001)](@cite:DeBoor2001), Chapter XI, pp. 136–137.
The cumulative bound on the change from the refined fit cannot exceed this
budget. Return `fit`, the lists `inserted` and `removed`, `bound` and the
final weighted `rmse`.

```jldoctest
using ApproximatingSplines
r = adaptive_spline(0:9, 0:9; target=1e-8)
isempty(r.inserted)
# output
true
```
"""
function adaptive_spline(x,y;degree::Integer=3,intervals::Integer=1,
                         maxintervals::Integer=12,weights=nothing,target=0,
                         prune=nothing,kwargs...)
    u,v,w = _data(x,y,weights)
    T = eltype(u)
    1 <= intervals <= maxintervals || throw(ArgumentError("invalid interval limits"))
    isfinite(target) && target>=0 || throw(ArgumentError("invalid error target"))
    isnothing(prune) || (isfinite(prune) && prune>=0) || throw(ArgumentError("invalid budget"))
    any(k->haskey(kwargs,k),(:periodic,:placement,:knots,:loss)) &&
        throw(ArgumentError("adaptation requires open least squares and an interval count"))
    s = fit_spline(u,v;degree,intervals,weights=w,kwargs...)
    function refit(t)
        # A coarser space can lose a required direction or have too few
        # coefficients for the selected difference penalty.
        if get(kwargs,:lambda,0)>0 && get(kwargs,:penalty,:difference)==:difference &&
                get(kwargs,:order,2) >= length(t)-1+degree
            return nothing
        end
        try
            fit_spline(u,v;degree,knots=t,weights=w,kwargs...)
        catch err
            err isa ArgumentError && (startswith(err.msg,"rank deficient") ||
                err.msg in ("incompatible equalities","infeasible shape and equality constraints")) ||
                rethrow()
            nothing
        end
    end
    inserted,removed = T[],T[]
    bound = zero(T)
    while length(s.basis.breaks)-1 < maxintervals && s.diagnostics.rss > sum(w)*target^2
        t = s.basis.breaks
        cost = zeros(T,length(t)-1)
        for i in eachindex(u)
            iszero(w[i]) && continue
            cost[_span(s.basis,u[i])] += abs2(sqrt(w[i])*s.diagnostics.residuals[i])
        end
        changed = false
        for j in sortperm(cost;rev=true)
            xnew = t[j]+(t[j+1]-t[j])/2
            t[j]<xnew<t[j+1] || continue
            fit = refit(insert!(copy(t),j+1,xnew))
            isnothing(fit) && continue
            s = fit
            push!(inserted,xnew)
            changed = true
            break
        end
        changed || break
    end
    while !isnothing(prune) && length(s.basis.breaks)>2
        t = s.basis.breaks
        changed = false
        for j in sort(collect(2:length(t)-1);by=i->_remove(s,i).distance)
            candidate = _remove(s,j)
            candidate.distance > prune-bound && break
            fit = refit(candidate.b.breaks)
            isnothing(fit) && continue
            change = _change(s,fit,j,candidate.α)
            change > prune-bound && continue
            bound += change
            push!(removed,t[j])
            s = fit
            changed = true
            break
        end
        changed || break
    end
    (;fit=s,inserted,removed,bound,rmse=sqrt(s.diagnostics.rss/sum(w)))
end
