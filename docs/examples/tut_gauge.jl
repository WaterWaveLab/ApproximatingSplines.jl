# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ApproximatingSplines
using Random: Xoshiro
gauge_t = collect(0.0:1/16:6.0)
gauge_clean = @. cospi((gauge_t - 3) / 3)
pulse_fit = fit_spline(gauge_t, gauge_clean; intervals=12)
pulse_crest = only(turning_points(pulse_fit).maxima)
pulse_cross = spline_roots(pulse_fit, 0.5).points
pulse_slope = derivative(pulse_fit, 2.0)
pulse_area = integral(pulse_fit, 0, 6)
crest_area = integral(pulse_fit, 1.5, 4.5)
@assert abs(pulse_crest - 3) < 1e-12
@assert maximum(abs.(pulse_cross .- [2.0, 4.0])) < 1e-4
@assert abs(pulse_slope - π * sqrt(3) / 6) < 4e-4
@assert abs(pulse_area) < 1e-5 && abs(crest_area - 6 / π) < 1e-4
println("Clean crest (s): ", round(pulse_crest; digits=4))
println("Crossings at 0.5 m (s): ", round.(pulse_cross; digits=4))
println("Face slope at 2 s (m/s): ", round(pulse_slope; digits=4))
println("Signed and crest area (m s): ",
        round.([pulse_area, crest_area]; digits=4) .+ 0.0)
##
gauge_sigma = 0.03
gauge_noisy = gauge_clean .+
    gauge_sigma .* randn(Xoshiro(11), length(gauge_t))
true_slopes = @. -(π / 3) * sinpi((gauge_t[2:end-1] - 3) / 3)
fd_slopes = (gauge_noisy[3:end] .- gauge_noisy[1:end-2]) ./ (2 / 16)
rms_err(a, b) = sqrt(sum(abs2, a .- b) / length(a))
fd_rms = rms_err(fd_slopes, true_slopes)
lam_grid = 10.0 .^ (-5:0.5:1)
sel_gcv = select_spline(gauge_t, gauge_noisy; intervals=4:12,
    lambdas=lam_grid, penalty=:roughness, criterion=:gcv)
sel_mor = select_spline(gauge_t, gauge_noisy; intervals=4:12,
    lambdas=lam_grid, penalty=:roughness, criterion=:morozov,
    sigma=gauge_sigma)
gcv_rms = rms_err(derivative.(Ref(sel_gcv.fit), gauge_t[2:end-1]),
                  true_slopes)
mor_rms = rms_err(derivative.(Ref(sel_mor.fit), gauge_t[2:end-1]),
                  true_slopes)
@assert gcv_rms < fd_rms / 5 && mor_rms < fd_rms / 4
println("GCV choice (spans, lambda): ",
        (sel_gcv.intervals, round(sel_gcv.lambda; sigdigits=3)))
println("Morozov choice (spans, lambda): ",
        (sel_mor.intervals, round(sel_mor.lambda; sigdigits=3)))
println("Slope RMS (m/s) FD, GCV, Morozov: ",
        round.([fd_rms, gcv_rms, mor_rms]; digits=4))
##
gauge_sd = @. 0.012 + 0.078 * max(0.0, cospi((gauge_t - 3) / 3))^2
het_record = gauge_clean .+
    gauge_sd .* randn(Xoshiro(17), length(gauge_t))
spiked_record = copy(het_record)
spiked_record[43] += 0.90
spiked_ols = fit_spline(gauge_t, spiked_record; intervals=10,
                        lambda=0.02, penalty=:roughness)
ols_crest = only(turning_points(spiked_ols).maxima)
ols_area = integral(spiked_ols, 0, 6)
ols_slope = derivative(spiked_ols, 2.0)
het_linear = fit_spline(gauge_t, het_record; intervals=8)
cond_crest = confidence_band(het_linear, 3.0)
hc2_crest = confidence_band(het_linear, 3.0; covariance=:hc2)
cond_trough = confidence_band(het_linear, 0.5)
hc2_trough = confidence_band(het_linear, 0.5; covariance=:hc2)
@assert abs(ols_crest - 3) > 0.08 && abs(ols_area) > 0.05
@assert cond_crest.stderr < 0.6 * hc2_crest.stderr
@assert cond_trough.stderr > 3.0 * hc2_trough.stderr
println("Spiked OLS crest (s), slope (m/s), area (m s): ",
        round.([ols_crest, ols_slope, ols_area]; digits=4))
println("Crest SE (m) conditional vs HC2: ",
        round.([cond_crest.stderr, hc2_crest.stderr]; digits=4))
println("Trough SE (m) conditional vs HC2: ",
        round.([cond_trough.stderr, hc2_trough.stderr]; digits=4))
##
inv_var = 1 ./ gauge_sd .^ 2
huber_opts = (; intervals=10, lambda=10.0, penalty=:roughness,
              weights=inv_var, loss=:huber, weighting=:precision,
              scale=1, tuning=1.345)
spiked_huber = fit_spline(gauge_t, spiked_record; huber_opts...)
@assert diagnostics(spiked_huber).converged
hub_crest = only(turning_points(spiked_huber).maxima)
hub_area = integral(spiked_huber, 0, 6)
hub_slope = derivative(spiked_huber, 2.0)
@assert abs(hub_crest - 3) < abs(ols_crest - 3) / 3
@assert abs(hub_area) < abs(ols_area) / 10
@assert abs(hub_slope - π * sqrt(3) / 6) <
        abs(ols_slope - π * sqrt(3) / 6) / 3
huber_refused = try
    confidence_band(spiked_huber, 3.0); false
catch err
    err isa ArgumentError
end
@assert huber_refused
boot_crest = bootstrap_band(gauge_t, spiked_record, 3.0;
    huber_opts..., resampling=:residual, samples=199, rng=Xoshiro(23))
boot_area = bootstrap_band(gauge_t, spiked_record, (0.0, 6.0);
    huber_opts..., resampling=:residual, samples=199, rng=Xoshiro(23))
@assert boot_crest.lower <= 1.0 <= boot_crest.upper
@assert boot_area.lower <= 0.0 <= boot_area.upper
println("Huber crest (s), slope (m/s), area (m s): ",
        round.([hub_crest, hub_slope, hub_area]; digits=4))
println("Huber 95% crest height (m): ",
        round.([boot_crest.lower, boot_crest.upper]; digits=4))
println("Huber 95% signed area (m s): ",
        round.([boot_area.lower, boot_area.upper]; digits=4))
##
end_record = copy(het_record)
end_record[1] += 0.90
end_ols = fit_spline(gauge_t, end_record; intervals=10)
end_huber_free = fit_spline(gauge_t, end_record; intervals=10,
    weights=inv_var, loss=:huber, weighting=:precision,
    scale=1, tuning=1.345)
end_huber_pen = fit_spline(gauge_t, end_record; huber_opts...)
end_lev_ols = diagnostics(end_ols).leverage[1]
mid_lev_ols = diagnostics(end_ols).leverage[49]
end_lev_pen = diagnostics(end_huber_pen).leverage[1]
@assert diagnostics(end_huber_free).converged
@assert diagnostics(end_huber_pen).converged
@assert end_lev_ols > 4 * mid_lev_ols
@assert end_lev_pen < end_lev_ols / 10
@assert abs(end_huber_pen(0.0) + 1) < abs(end_ols(0.0) + 1) / 50
println("Leverage at t=0 vs t=3 (unpenalised OLS): ",
        round.([end_lev_ols, mid_lev_ols]; digits=3))
println("Leverage at t=0 (penalised Huber): ",
        round(end_lev_pen; digits=3))
println("Height at t=0 (exact -1 m) OLS, free Huber, pen Huber: ",
        round.([end_ols(0.0), end_huber_free(0.0),
                end_huber_pen(0.0)]; digits=4))
