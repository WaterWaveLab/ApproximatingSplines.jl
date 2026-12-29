# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ApproximatingSplines
using Random: Xoshiro
cell_mids(e) = e[1:end-1] .+ diff(e) ./ 2
plane_x = [0.0, 0.5, 1.5, 3.5, 6.5, 10.0]
plane_y = [0.0, 0.6, 2.0, 4.5, 8.0]
plane_bed(x, y) = 2.0 + 0.15x + 0.08y
plane_means = [plane_bed(xm, ym)
               for xm in cell_mids(plane_x), ym in cell_mids(plane_y)]
plane_fit = fit_histospline(plane_x, plane_y, plane_means; degree=2)
plane_vol = integral(plane_fit, 0, 10, 0, 8)
plane_grad = gradient(plane_fit, 4.0, 3.0)
plane_lap = laplacian(plane_fit, 4.0, 3.0)
plane_sq = slope_squared(plane_fit, 4.0, 3.0)
@assert cell_means(plane_fit, plane_x, plane_y) ≈ plane_means
@assert abs(plane_vol - 245.6) < 1e-11
@assert hypot(plane_grad.x - 0.15, plane_grad.y - 0.08) < 1e-12
@assert abs(plane_lap) < 1e-12 && abs(plane_sq - 0.0289) < 1e-12
println("Plane volume (m³): ", round(plane_vol; digits=4))
println("Gradient (dx, dy) and slope²: ",
        round.([plane_grad.x, plane_grad.y, plane_sq]; digits=4))
##
ux_grid = range(0.0, 1.0; length=9)
uy_grid = range(0.0, 1.0; length=7)
shoal_x = @. 12ux_grid + 2.4ux_grid * (1 - ux_grid)
shoal_y = @. 8uy_grid - 1.6uy_grid * (1 - uy_grid)
sin_avg(e, L) = (-L / π) .* diff(cospi.(e ./ L)) ./ diff(e)
shoal_means = [4.0 + 0.05xm for xm in cell_mids(shoal_x),
               ym in cell_mids(shoal_y)] .-
    1.2 .* (sin_avg(shoal_x, 12) * transpose(sin_avg(shoal_y, 8)))
shoal_fit = fit_histospline(shoal_x, shoal_y, shoal_means)
fine_x, fine_y = collect(0.0:0.5:12.0), collect(0.0:0.5:8.0)
fine_means = cell_means(shoal_fit, fine_x, fine_y)
shoal_vol_exact = 412.8 - 460.8 / π^2
shoal_vol_fine = sum(fine_means .* diff(fine_x) .*
                     transpose(diff(fine_y)))
shoal_grad = gradient(shoal_fit, 3.0, 4.0)
shoal_gx_true = -1.2 * (π / 12) * cospi(3 / 12) + 0.05
scat_rng = Xoshiro(61)
scat_x = vcat(0.0, 12.0, 0.0, 12.0, 12.0 .* rand(scat_rng, 140))
scat_y = vcat(0.0, 0.0, 8.0, 8.0, 8.0 .* rand(scat_rng, 140))
scat_z = @. 4.0 - 1.2 * sinpi(scat_x / 12) * sinpi(scat_y / 8) +
            0.05 * scat_x
scat_fit = fit_surface(scat_x, scat_y, scat_z; intervals=(5, 4),
    lambda=0.01, penalty=:roughness)
scat_grad = gradient(scat_fit, 3.0, 4.0)
@assert abs(shoal_vol_fine - shoal_vol_exact) < 1e-11
@assert abs(shoal_grad.x - shoal_gx_true) < 1e-3
@assert abs(shoal_grad.y) < 1e-3
@assert abs(scat_grad.x - shoal_gx_true) < 5e-3
println("Fine-mesh volume (m³) and error: ",
        (round(shoal_vol_fine; digits=4),
         round(abs(shoal_vol_fine - shoal_vol_exact); sigdigits=2)))
println("Shoal gradient at (3, 4) m (cells vs scattered): ",
        round.([shoal_grad.x, scat_grad.x]; digits=5))
##
bent_plane = fit_histospline(plane_x, plane_y, plane_means;
    degree=2, lambda=5.0, penalty=:difference)
bent_err = maximum(abs(bent_plane(x, y) - plane_bed(x, y))
                   for x in 0:0.5:10, y in 0:0.5:8)
bent_grad = gradient(bent_plane, 4.0, 3.0)
bent_lap = laplacian(bent_plane, 4.0, 3.0)
transect_x = [0.0, 1.0, 2.5, 5.0, 8.0, 12.0]
transect_m = [0.62, 1.18, 1.92, 2.81, 3.96]
transect_fit = fit_histospline(transect_x, transect_m; degree=2,
    lambda=0.5, penalty=:roughness)
cond_area_se = confidence_band(transect_fit, (0, 12);
                               sigma=0.08).stderr
@assert bent_err > 0.15 && abs(bent_lap) > 0.005
@assert cond_area_se < 1e-12
println("Difference penalty max depth err (m) and lap (1/m): ",
        round.([bent_err, bent_lap]; digits=4))
println("Bent plane gradient at (4, 3) m: ",
        round.([bent_grad.x, bent_grad.y]; digits=4))
println("1D conditional area SE (m²): ",
        round(cond_area_se; sigdigits=2))
##
rough_plane = fit_histospline(plane_x, plane_y, plane_means;
    degree=2, lambda=5.0, penalty=:roughness)
rough_err = maximum(abs(rough_plane(x, y) - plane_bed(x, y))
                    for x in 0:0.5:10, y in 0:0.5:8)
rough_grad = gradient(rough_plane, 4.0, 3.0)
noisy_shoal = shoal_means .+
    0.06 .* randn(Xoshiro(53), size(shoal_means))
unpen_shoal = fit_histospline(shoal_x, shoal_y, noisy_shoal)
smooth_shoal = fit_histospline(shoal_x, shoal_y, noisy_shoal;
    lambda=0.5, penalty=:roughness)
smooth_fine = cell_means(smooth_shoal, fine_x, fine_y)
meas_vol = sum(noisy_shoal .* diff(shoal_x) .*
               transpose(diff(shoal_y)))
trans_vol = sum(smooth_fine .* diff(fine_x) .*
                transpose(diff(fine_y)))
shoal_gx(x, y) = -1.2 * (π / 12) * cospi(x / 12) * sinpi(y / 8) + 0.05
shoal_gy(x, y) = -1.2 * (π / 8) * sinpi(x / 12) * cospi(y / 8)
probe_pts = [(x, y) for x in 1.0:1.0:11.0 for y in 1.0:1.0:7.0]
grad_rms(f) = sqrt(sum(hypot(gradient(f, p...).x - shoal_gx(p...),
    gradient(f, p...).y - shoal_gy(p...))^2
    for p in probe_pts) / length(probe_pts))
unpen_grms = grad_rms(unpen_shoal)
smooth_grms = grad_rms(smooth_shoal)
smooth_lap = laplacian(smooth_shoal, 6.0, 4.0)
smooth_sq = slope_squared(smooth_shoal, 3.0, 4.0)
samp_area_se = confidence_band(transect_fit, (0, 12);
    sigma=0.08, covariance=:sampling).stderr
exact_area_se = 0.08 * sqrt(sum(abs2, diff(transect_x)))
@assert rough_err < 1e-11 && abs(trans_vol - meas_vol) < 1e-11
@assert smooth_grms < unpen_grms / 2 && smooth_lap > 0 && smooth_sq > 0
@assert abs(samp_area_se - exact_area_se) < 1e-12
println("Roughness penalty plane error (m): ",
        round(rough_err; sigdigits=2))
println("Noisy shoal gradient RMS (unpen vs roughness): ",
        round.([unpen_grms, smooth_grms]; digits=4))
println("Shoal crest laplacian (1/m) and slope² at (3, 4): ",
        round.([smooth_lap, smooth_sq]; digits=4))
println("1D sampling area SE vs exact (m²): ",
        round.([samp_area_se, exact_area_se]; digits=4))
##
graded_breaks = [0.0, 1e-6, 3e-6, 0.02, 0.2, 1.0, 4.0, 10.0]
dense_on(b) = vcat([collect(range(b[i], b[i + 1]; length=6))[1:end-1]
                    for i in 1:length(b)-1]..., last(b))
bed_poly(x) = 2 + x / 10 + (x / 10)^3 - (x / 10)^4 / 2
bed_d2(x) = 6x / 1000 - 6x^2 / 10000
x_f64 = dense_on(graded_breaks)
fit_f64 = fit_spline(x_f64, bed_poly.(x_f64);
                     degree=4, knots=graded_breaks)
x_bf = dense_on(BigFloat.(graded_breaks))
fit_bf = fit_spline(x_bf, bed_poly.(x_bf);
                    degree=4, knots=BigFloat.(graded_breaks))
pt_f64 = 5e-7
pt_bf = BigFloat(5) / BigFloat(10)^7
err_d2_f64 = abs(derivative(fit_f64, pt_f64, 2) - bed_d2(pt_f64))
err_d2_bf = abs(derivative(fit_bf, pt_bf, 2) - bed_d2(pt_bf))
@assert fit_bf isa Spline{BigFloat}
@assert err_d2_f64 > 1e-3 && err_d2_bf < 1e-60
println("Nearshore condition (Float64): ",
        round(diagnostics(fit_f64).condition; sigdigits=3))
println("log10 curvature error Float64 vs BigFloat: ",
        round.([log10(err_d2_f64), log10(Float64(err_d2_bf))];
               digits=1))
