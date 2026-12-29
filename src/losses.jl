# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

function _positive(T, value, name)
    value isa Real && isfinite(T(value)) && T(value)>0 ||
        throw(ArgumentError("$name must be finite and positive"))
    T(value)
end

# Case weights enter the pilot scale as well as the fit. Average the two
# middle readings at an exact half to agree with integer replication.
function _weighted_median(v,w)
    order = sortperm(v)
    half = sum(w)/2
    isfinite(half) && half > 0 || return _weighted_median(v,w/maximum(w))
    mass = zero(eltype(w))
    for (j,i) in enumerate(order)
        mass += w[i]
        mass > half && return v[i]
        if mass == half && j < length(order)
            return v[i]/2 + v[order[j+1]]/2
        end
    end
    v[last(order)]
end

# Split each residual as u - v with u, v positive. For the quantile q,
# the scaled dual score q-a = b-(1-q) has positive slacks a+b=1.
# A Newton step for u*a = v*b = μ gives the new score
# q-a + (r_new - μ*(1/a - 1/b))/h, where h = u/a + v/b.
# Thus each step is a weighted fit with a shifted response. This avoids
# dividing by a zero residual and retains the original penalty and constraints.
function _pinball(refit, s, x, y::Vector{T}, w, q, limit, tol, unit) where T
    r = s.diagnostics.residuals
    u = max.(r,zero(T)) .+ unit
    v = max.(-r,zero(T)) .+ unit
    a = fill(q,length(y))
    b = fill(1-q,length(y))
    du, dv, da = similar(y), similar(y), similar(y)
    h, target, weights = similar(y), copy(y), copy(w)
    active = findall(>(0),w)
    wmax = maximum(i -> w[i], active)
    wn = w ./ wmax
    mass = sum(i -> wn[i], active)
    # At large h the nominal target may be many orders of magnitude
    # larger than the data. Add a quadratic centred at the old fit, with
    # curvature w*max(0, 1/cap - 1/h). Its score must vanish at convergence.
    # Keep a single large residual reachable when the median magnitude is zero.
    cap = max(unit/sqrt(sqrt(eps(T))),maximum(i->abs(y[i]),active))
    for k in 1:limit
        μ = sum(wn[i]*(u[i]*a[i]+v[i]*b[i]) for i in active)/(8mass)
        μ = max(μ,tol*unit/8)
        for i in active
            h[i] = u[i]/a[i]+v[i]/b[i]
            H = min(h[i],cap)
            ratio = H/h[i]
            weights[i] = w[i]/H
            target[i] = y[i]+(q-a[i])*H-μ*(1/a[i]-1/b[i])*ratio-(1-ratio)*(u[i]-v[i])
        end
        s = refit(weights,target)
        fraction = T(2)
        gap = worst = violation = drift = zero(T)
        for i in active
            rnew = y[i]-s(x[i])
            da[i] = (μ*(1/a[i]-1/b[i])-rnew)/h[i]
            du[i] = (μ-u[i]*da[i])/a[i]-u[i]
            dv[i] = (μ+v[i]*da[i])/b[i]-v[i]
            # At the trial point test complementarity and dual feasibility.
            localgap = abs(rnew)*abs(rnew>=0 ? a[i]+da[i] : b[i]-da[i])
            gap += wn[i]*localgap
            worst = max(worst,localgap)
            drift = max(drift,abs(rnew-u[i]+v[i])*max(zero(T),1/cap-1/h[i]))
            violation = max(violation,-a[i]-da[i],-b[i]+da[i])
            du[i]<0 && (fraction = min(fraction,-u[i]/du[i]))
            dv[i]<0 && (fraction = min(fraction,-v[i]/dv[i]))
            da[i]<0 && (fraction = min(fraction,-a[i]/da[i]))
            da[i]>0 && (fraction = min(fraction,b[i]/da[i]))
        end
        # A single very precise reading can mask failure to settle the
        # slope on the remaining observations in the weighted mean gap.
        gap <= tol*unit*mass && worst <= 16tol*unit &&
            violation <= tol && drift <= tol && return s,k,true
        step = min(one(T),(T(99)/100)*fraction)
        for i in active
            u[i] += step*du[i]
            v[i] += step*dv[i]
            a[i] += step*da[i]
            b[i] -= step*da[i]
        end
    end
    s,limit,false
end

function _robust(refit,x,y::Vector{T},w; centre=false, kwargs...) where T
    # A constant shift leaves both penalties unchanged. Keep the original
    # datum in the presence of constraints, which may pin an absolute value.
    keep = w .> 0
    offset = centre ? _weighted_median(y[keep],w[keep]) : zero(T)
    s,k,ok = _iterate_loss(refit,x,y .- offset,w; kwargs...)
    s.coefficients .+= offset
    # The caller recomputes residuals against the original observations.
    s,k,ok
end

# A basic absolute-deviation fit can interpolate one observation per
# free coefficient. Omit those structural zeros from the scale estimate.
# Extra exact ties are evidence of repeated values and retain their mass.
function _pilot_scale(s,x,y,active,w,precision,unit,tol)
    T = eltype(y)
    deviations = [abs(y[i]-s(x[i])) for i in active]
    weights = w[active]
    if precision
        # Decide which residuals vanish in the units used by the loss.
        # A tiny raw difference can be large for a precise instrument.
        scale = sqrt.(weights)
        deviations .*= scale
        fill!(weights,one(T))
        unit *= _weighted_median(scale,weights)
    end
    floor = sqrt(eps(T))*unit
    use = deviations .> max(floor,16tol*unit)
    free = length(s.basis)-size(s.normals,2)
    if count(!,use) > free || !any(use)
        fill!(use,true)
    end
    max(_weighted_median(deviations[use],weights[use])*T(1000)/675,floor)
end

function _iterate_loss(refit, x::Vector{T}, y::Vector{T}, w::Vector{T};
                       loss, level, tuning, scale, weighting, maxiter, tol) where T
    loss in (:huber,:tukey,:l1,:quantile,:expectile) ||
        throw(ArgumentError("unknown loss function"))
    maxiter isa Integer && maxiter>0 || throw(ArgumentError("maxiter must be positive"))
    limit = Int(maxiter)
    ε = isnothing(tol) ? sqrt(sqrt(eps(T)))^3 : _positive(T,tol,"tol")
    q = _positive(T,level,"level")
    q < 1 || throw(ArgumentError("level must lie strictly between zero and one"))
    asymmetric = loss in (:quantile,:expectile)
    asymmetric || q == T(1)/2 ||
        throw(ArgumentError("only :quantile and :expectile take a level"))
    if !(loss in (:huber,:tukey)) && !(isnothing(tuning) && isnothing(scale))
        throw(ArgumentError("only :huber and :tukey take tuning or scale"))
    end

    s = refit(w,y)
    active = findall(>(0),w)
    magnitudes = abs.(y[active])
    # Use all active magnitudes for the numerical stopping scale, even
    # when one exact observation carries more than half the total weight.
    sort!(magnitudes)
    m = cld(length(magnitudes),2)
    typical = isodd(length(magnitudes)) ? magnitudes[m] :
        magnitudes[m] + (magnitudes[m+1]-magnitudes[m])/2
    unit = max(typical,sqrt(eps(T))*last(magnitudes))
    if iszero(unit)
        unit = maximum(abs,s.diagnostics.residuals[active])
        iszero(unit) && (unit = one(T))
    end
    if loss in (:l1,:quantile)
        return _pinball(refit,s,x,y,w,q,limit,ε,unit)
    end

    # Start the redescending loss near the bulk of the data. When no
    # instrument scale is given, estimate it once from the same median fit.
    pilot = 0
    cutoff = zero(T)
    precision = weighting == :precision
    if loss != :expectile
        c = isnothing(tuning) ? T(loss == :huber ? 1345 : 4685)/1000 :
            _positive(T,tuning,"tuning")
        if (isnothing(scale) || loss == :tukey) && limit>1
            pilot_weights = precision ? sqrt.(w) : w
            s,pilot,_ = _pinball(refit,s,x,y,pilot_weights,T(1)/2,limit÷2,ε,unit)
        end
        if isnothing(scale)
            σ = _pilot_scale(s,x,y,active,w,precision,unit,ε)
        else
            σ = _positive(T,scale,"scale")
        end
        cutoff = _positive(T,c*σ,"tuning times scale")
    end

    weights = copy(w)
    for k in pilot+1:limit
        for i in active
            r = y[i]-s(x[i])
            precision && (r *= sqrt(w[i]))
            f = if loss == :expectile
                2*(r>0 ? q : 1-q)
            elseif loss == :huber
                abs(r)<=cutoff ? one(T) : cutoff/abs(r)
            else
                abs(r)<cutoff ? (1-(r/cutoff)^2)^2 : zero(T)
            end
            weights[i] = w[i]*f
        end
        any(>(0),weights) ||
            throw(ArgumentError("no observations left, increase the robust cutoff"))
        next = refit(weights,y)
        change = maximum(abs(next.coefficients[i]-s.coefficients[i])
                         for i in eachindex(s.coefficients))
        s = next
        change <= ε*max(unit,maximum(abs,s.coefficients)) && return s,k,true
    end
    s,limit,false
end

"""
    fit_envelope(x, y; side=:upper, method=:peel, passes=2, endpoints=:all,
                 level=nothing, weights=nothing, kwargs...)

Estimate an upper or lower trend through scattered data.
Set `side=:lower` for a lower envelope. The result is a spline in the units
of `y`. An envelope need not bound every measurement.

The first pass of `:peel` fits all observations, as used for grain-motion
thresholds in [Fenton and Abbott (1977)](@cite:Fenton1977), Figure 5. Each
further pass drops points below the current curve for an upper envelope, or
above it for a lower one. The knots stay fixed. Ties and observations at both
extreme sites stay in the fit. With `endpoints=:extreme` protect only the lowest
reading at each end for a lower fit or the highest for an upper fit,
including ties. Too few surviving data may cause a rank error.
The residuals refer to all observations and the weighted sum of squares
to the survivors.

With `method=:quantile` or `:expectile`, choose the actual `level` above
one half for an upper envelope (default 0.9) or below it for a lower
one (default 0.1). Quantile pinball losses follow
[Wüthrich and Merz (2023)](@cite:Wuthrich2023), p. 202, Eq. (5.81), solved by
primal-dual interior-point linearisation following
[Nocedal and Wright (2006)](@cite:Nocedal2006), Section 14.1, and expectile
losses follow [Yang, Zhang, and Zou (2018)](@cite:Yang2018), p. 27, Eq. (3).
Other options pass to [`fit_spline`](@ref).

```jldoctest
using ApproximatingSplines
s = fit_envelope([-1, 0, 0, 1], [0, -3, 3, 0]; degree=1, intervals=1)
println(s(0) ≈ 1)
# output
true
```
"""
function fit_envelope(x,y; side=:upper, method=:peel, passes=2, endpoints=:all,
                      level=nothing, weights=nothing, kwargs...)
    side in (:lower,:upper) || throw(ArgumentError("use :lower or :upper"))
    haskey(kwargs,:loss) && throw(ArgumentError("choose method instead of loss"))
    upper = side == :upper
    endpoints === :all || (method == :peel && endpoints === :extreme) ||
        throw(ArgumentError("use :all or, for peeling, :extreme endpoints"))
    if method in (:quantile,:expectile)
        passes == 2 || throw(ArgumentError("passes applies only to :peel"))
        q = isnothing(level) ? (upper ? 9//10 : 1//10) : level
        q isa Real && (upper ? 1//2<q<1 : 0<q<1//2) ||
            throw(ArgumentError("level must agree with the chosen side"))
        return fit_spline(x,y; weights, loss=method, level=q, kwargs...)
    end
    method == :peel || throw(ArgumentError("use :peel, :quantile or :expectile"))
    isnothing(level) || throw(ArgumentError("peeling has no quantile level"))
    passes isa Integer && passes>0 || throw(ArgumentError("passes must be positive"))
    u,v,w = _data(x,y,weights)
    s = fit_spline(u,v; weights=w, kwargs...)
    lo,hi = extrema(u[w .> 0])
    protected = (u .== lo) .| (u .== hi)
    if endpoints == :extreme
        for t in (lo,hi)
            at = (u .== t) .& (w .> 0)
            limit = (upper ? maximum : minimum)(v[at])
            protected[at] .= v[at] .== limit
        end
    end
    T = eltype(v)
    for pass in 2:passes
        threshold = 16eps(T)*maximum(abs,s.coefficients)
        for i in eachindex(w)
            !protected[i] && w[i]>0 || continue
            r = s.diagnostics.residuals[i]
            (upper ? r < -threshold : r > threshold) && (w[i] = zero(T))
        end
        s = fit_spline(u,v; kwargs..., weights=w, knots=s.basis.breaks,
                       placement=:uniform, intervals=nothing)
    end
    _relabel(s,:peel,Int(passes),true)
end

function _band_values(s,at,deriv)
    if at isa Tuple{Real,Real}
        deriv == 0 || throw(ArgumentError("an integral does not take deriv"))
        return [integral(s,at...)]
    elseif at isa AbstractVector{<:Real}
        isempty(at) && throw(ArgumentError("give at least one evaluation site"))
        return [derivative(s,t,deriv) for t in at]
    elseif at isa Real
        return [derivative(s,at,deriv)]
    end
    throw(ArgumentError("give a site, a vector of sites or two integration limits"))
end

function _percentile(v,p)
    t = 1 + p*(length(v)-1)
    i = floor(Int,t)
    i == length(v) ? v[i] : v[i]+(t-i)*(v[i+1]-v[i])
end

"""
    bootstrap_band(x, y, at; fit=fit_spline, resampling=:auto, adjust_leverage=false,
                   samples=199, confidence=0.95, deriv=0, rng=nothing, kwargs...)

Estimate pointwise percentile intervals by repeatedly fitting synthetic
point observations. Supply one ordinate per site. The routine does not
resample cell averages or survey grids. Percentile confidence intervals follow
[Efron and Hastie (2016)](@cite:Efron2016), Section 11.2, and regression
resampling schemes follow [Davison and Hinkley (1997)](@cite:Davison1997),
pp. 264 and 271–272, Algorithms 6.2 and 6.3.
Give a site or a vector of sites and set `deriv` for a derivative. Give
`at=(a,b)` for the integral from `a` to `b`. The fields `estimate`, `lower`
and `upper` have the units and shape of the quantity requested. Pass
`fit=fit_envelope` for an envelope. The default uses `:pairs` for peeling
and `:residual` otherwise. Pairs resample whole positive-weight observations
with their weights, keeping the original knots. Use independent cases.
Peeling protects endpoint readings. Reusing interior residuals at those
sites can shift the fitted endpoints, so prefer pairs for this method.
Supply a seeded Julia generator as `rng` to reproduce the draws.

Fixed-site residual resampling assumes independent, exchangeable errors after scaling
by the square roots of positive precision weights. It centres the scaled
residuals for squared error only. Wild resampling (`resampling=:wild`)
flips residual signs independently and assumes symmetry about the fit.
It is unavailable for peeling or asymmetric quantiles and expectiles.
For unpenalised least squares with fixed constraints, `adjust_leverage=true`
divides residuals by the square root of one minus leverage as in
[Davison and Hinkley (1997)](@cite:Davison1997), pp. 259–260. Near-unit
leverage prevents this adjustment. The limits omit smoothing bias and
have no simultaneous coverage guarantee. A deficient or unconverged
refit stops the calculation. Reduce the knot count if resamples lose rank.

```jldoctest
using ApproximatingSplines
b = bootstrap_band(0:4, [1, 3, 5, 7, 9], 2; degree=1, samples=9)
println(b.lower ≈ 5 && b.upper ≈ 5)
# output
true
```
"""
function bootstrap_band(x,y,at; fit=fit_spline, resampling=:auto, adjust_leverage::Bool=false,
                        samples=199, confidence=0.95, deriv=0, rng=nothing, kwargs...)
    fit === fit_histospline && throw(ArgumentError(
        "bootstrap_band needs point observations. For cell means, refit perturbed surveys with the original edges."))
    resampling in (:auto,:residual,:wild,:pairs) ||
        throw(ArgumentError("use :auto, :residual, :wild or :pairs"))
    samples isa Integer && samples>=2 || throw(ArgumentError("give at least two draws"))
    deriv isa Integer && deriv>=0 || throw(ArgumentError("deriv must be nonnegative"))
    u,v,w = _data(x,y,get(kwargs,:weights,nothing))
    T = eltype(v)
    c = _positive(T,confidence,"confidence")
    c<1 || throw(ArgumentError("confidence must lie strictly between zero and one"))
    s = fit(u,v; kwargs...)
    s.diagnostics.converged || throw(ArgumentError("the initial fit did not converge"))
    loss = s.diagnostics.loss
    if resampling == :auto
        resampling = loss == :peel ? :pairs : :residual
    end
    # A point fit defaults to the centre. An envelope defaults to a tail.
    level = get(kwargs,:level,fit === fit_spline ? 0.5 : nothing)
    asymmetric = loss in (:quantile,:expectile) && level != 0.5
    resampling == :wild && (loss == :peel || asymmetric) &&
        throw(ArgumentError("sign flips change an asymmetric target, use resampling=:pairs"))
    resampling == :pairs && adjust_leverage &&
        throw(ArgumentError("pairs resample observations, not residuals"))
    estimate = _band_values(s,at,deriv)
    active = findall(>(0),w)
    if resampling != :pairs
        fitted = s.(u)
        residuals = adjust_leverage ? _adjusted_errors(s) : v .- fitted
        scaled = residuals .* sqrt.(w)
        if loss == :square
            scaled .-= sum(view(scaled,active))/length(active)
        end
        ystar = copy(v)
    end
    draws = Matrix{T}(undef,samples,length(estimate))
    draw(pool) = isnothing(rng) ? rand(pool) : rand(rng,pool)
    for j in 1:samples
        sample = if resampling == :pairs
            idx = [draw(active) for _ in active]
            fit(u[idx],v[idx];kwargs...,weights=w[idx],knots=s.basis.breaks,
                intervals=nothing,placement=:uniform)
        else
            for i in active
                noise = resampling == :wild ?
                    (draw(Bool) ? residuals[i] : -residuals[i]) :
                    scaled[draw(active)]/sqrt(w[i])
                ystar[i] = fitted[i]+noise
            end
            if fit === fit_spline || fit === fit_envelope
                fit(u,ystar; kwargs..., knots=s.basis.breaks,
                    intervals=nothing, placement=:uniform)
            else
                fit(u,ystar; kwargs...)
            end
        end
        sample.diagnostics.converged ||
            throw(ArgumentError("bootstrap fit $j did not converge"))
        draws[j,:] = _band_values(sample,at,deriv)
    end
    lower,upper = similar(estimate),similar(estimate)
    for (i,col) in enumerate(eachcol(draws))
        sort!(col)
        lower[i] = _percentile(col,(1-c)/2)
        upper[i] = _percentile(col,(1+c)/2)
    end
    result(z) = at isa AbstractVector ? z : only(z)
    (;estimate=result(estimate),lower=result(lower),upper=result(upper))
end
