# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ApproximatingSplines
using Random: Xoshiro
datum_h0 = 0.5
power_h = collect(0.5:0.25:4.5)
power_q = @. 4.0 * (power_h - datum_h0)^2
power_fit = fit_spline(power_h, sqrt.(power_q); degree=2,
    intervals=1, constraints=ValueAt(datum_h0, 0))
power_q25 = power_fit(2.5)^2
power_inv36 = invert(power_fit, sqrt(36.0))
@assert abs(power_fit(datum_h0)) < 1e-14
@assert abs(power_q25 - 16.0) < 1e-12
@assert abs(power_inv36 - 3.5) < 1e-12
println("Exact power-law Q(2.5 m) (m³/s): ",
        round(power_q25; digits=4))
println("Exact stage at Q = 36 m³/s (m): ",
        round(power_inv36; digits=4))
##
river_h = vcat(collect(0.60:0.08:2.20), collect(2.40:0.25:3.40),
               [3.65, 3.95, 4.25, 4.50])
true_flow(h) = 4.0 * (h - datum_h0)^2 * (1 + 0.12 * (h - datum_h0))
river_rng = Xoshiro(31)
river_q = [max(0.01, true_flow(h) * (1 + 0.07 * randn(river_rng)))
           for h in river_h]
rating_knots = [0.5, 1.3, 2.2, 3.2, 4.5]
raw_q_fit = fit_spline(river_h, river_q; degree=3,
    knots=rating_knots, constraints=ValueAt(datum_h0, 0))
root_q_fit = fit_spline(river_h, sqrt.(river_q); degree=3,
    knots=rating_knots, constraints=ValueAt(datum_h0, 0))
low_stages = collect(0.60:0.05:1.20)
raw_low_err = maximum(abs(raw_q_fit(h) - true_flow(h)) /
                      true_flow(h) for h in low_stages)
root_low_err = maximum(abs(root_q_fit(h)^2 - true_flow(h)) /
                       true_flow(h) for h in low_stages)
raw_min_q = minimum(raw_q_fit.(0.5:0.01:1.2))
@assert raw_min_q < 0 && root_low_err < raw_low_err / 20
println("Low-stage min raw Q (m³/s): ", round(raw_min_q; digits=4))
println("Low-stage max rel error (raw Q vs sqrt Q): ",
        round.([raw_low_err, root_low_err]; digits=4))
##
flood_q = copy(river_q)
flood_q[end - 1] *= 0.62
dense_knots = [0.5, 1.2, 1.9, 2.6, 3.4, 4.0, 4.5]
free_rating = fit_spline(river_h, sqrt.(flood_q); degree=3,
    knots=dense_knots, constraints=ValueAt(datum_h0, 0))
stage_grid = collect(0.5:0.01:4.5)
free_min_slope = minimum(derivative.(Ref(free_rating), stage_grid))
flood_target = 53.0
free_roots = spline_roots(free_rating, sqrt(flood_target)).points
invert_failed = try
    invert(free_rating, sqrt(flood_target)); false
catch err
    err isa ArgumentError
end
@assert free_min_slope < -1.0
@assert length(free_roots) == 3 && invert_failed
println("Unconstrained min slope (m³/s)^(1/2)/m: ",
        round(free_min_slope; digits=3))
println("Ambiguous stages at Q = 53 m³/s (m): ",
        round.(free_roots; digits=3))
##
mono_rating = fit_spline(river_h, sqrt.(flood_q); degree=3,
    knots=dense_knots, constraints=ValueAt(datum_h0, 0),
    shape=:increasing, loss=:huber, scale=0.2, tuning=1.345)
@assert diagnostics(mono_rating).converged
mono_min_slope = minimum(derivative.(Ref(mono_rating), stage_grid))
mono_stage53 = invert(mono_rating, sqrt(flood_target))
@assert abs(mono_rating(datum_h0)) < 1e-12
@assert minimum(mono_rating.(stage_grid)) >= -1e-12
@assert mono_min_slope >= -1e-12
env_lower = fit_envelope(river_h, sqrt.(flood_q); side=:lower,
    method=:quantile, level=0.1, degree=2, knots=rating_knots,
    constraints=ValueAt(datum_h0, 0), shape=:increasing)
env_upper = fit_envelope(river_h, sqrt.(flood_q); side=:upper,
    method=:quantile, level=0.9, degree=2, knots=rating_knots,
    constraints=ValueAt(datum_h0, 0), shape=:increasing)
@assert diagnostics(env_lower).converged
@assert diagnostics(env_upper).converged
@assert env_lower(3.5) <= mono_rating(3.5) <= env_upper(3.5)
band_refused = try
    confidence_band(mono_rating, 3.5); false
catch err
    err isa ArgumentError
end
@assert band_refused
mono_boot = bootstrap_band(river_h, sqrt.(flood_q), 3.5; degree=3,
    knots=dense_knots, constraints=ValueAt(datum_h0, 0),
    shape=:increasing, loss=:huber, scale=0.2, tuning=1.345,
    resampling=:residual, samples=199, rng=Xoshiro(41))
lin_root = fit_spline(river_h, sqrt.(river_q); degree=2,
    knots=rating_knots, constraints=ValueAt(datum_h0, 0))
lin_band = confidence_band(lin_root, 3.5)
@assert mono_boot.estimate ≈ mono_rating(3.5)
@assert mono_boot.lower < mono_boot.estimate < mono_boot.upper
@assert lin_band.lower < lin_band.estimate < lin_band.upper
println("Monotone min slope and stage at 53 m³/s (m): ",
        round.([mono_min_slope, mono_stage53]; digits=4))
println("Envelopes at 3.5 m, Q10 / fit / Q90 (m³/s): ",
        round.([env_lower(3.5)^2, mono_rating(3.5)^2,
                env_upper(3.5)^2]; digits=2))
println("Bootstrap 95% Q at 3.5 m (m³/s): ",
        round.([mono_boot.lower^2, mono_boot.upper^2]; digits=2))
##
bench_h = collect(0.5:0.05:4.5)
bench_root = [sqrt(4.0 * (h - datum_h0)^2 +
              18.0 * max(0.0, h - 2.5)^2) for h in bench_h]
bench_adapt = adaptive_spline(bench_h, bench_root; degree=2,
    intervals=2, maxintervals=10, prune=0.02,
    constraints=ValueAt(datum_h0, 0))
n_adapt = length(bench_adapt.fit.basis.breaks) - 1
bench_unif = fit_spline(bench_h, bench_root; degree=2,
    intervals=n_adapt, constraints=ValueAt(datum_h0, 0))
unif_rmse = sqrt(diagnostics(bench_unif).rss / length(bench_h))
extrap_stopped = try
    mono_rating(5.0); false
catch err
    err isa DomainError
end
@assert bench_adapt.bound <= 0.02
@assert bench_adapt.rmse < unif_rmse / 10 && extrap_stopped
println("Adaptive spans and breaks (m): ", n_adapt, " ",
        round.(bench_adapt.fit.basis.breaks; digits=2))
println("RMSE adaptive vs uniform (m³/s)^(1/2): ",
        round.([bench_adapt.rmse, unif_rmse]; digits=5))
println("Extrapolation at 5.0 m refused (DomainError): ",
        extrap_stopped)
