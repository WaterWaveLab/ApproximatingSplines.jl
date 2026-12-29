<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial on a noisy wave gauge

Recover crest time, face slope, signed area and honest local uncertainty from a noisy wave-gauge record containing a single electrical spike and unequal variance.

Start Julia as in [the first example](index.md) and run all five parts in order within one session. Only `ApproximatingSplines` and Julia’s standard `Random` module are needed. The complete program lives at `docs/examples/tut_gauge.jl` under `pkgdir(ApproximatingSplines)`. See [tutorial-gauge](@manual) for the printed edition with full equations.

## Verify the clean wave baseline

Consider a single wave cycle of elevation `η(t) = cos(π (t − 3) / 3)` metres sampled sixteen times a second over six seconds. Before adding noise, predict four exact quantities by hand: the crest occurs at `3` s, the wave crosses `0.5` m at `2` s and `4` s, the upward face slope at `2` s is `π √3 / 6 ≈ 0.9069` m/s, the signed area over `[0, 6]` s is `0` m s, and the positive crest area over `[1.5, 4.5]` s is `6 / π ≈ 1.9099` m s.

[tut_gauge-1](@example)

[The two crossings of the half-metre level bracket the crest of the synthetic wave. The shaded lobe contributes positive area even though the signed area over a cycle nearly vanishes.](@drawing:gauge_cycle)

Fitting twelve uniform cubic spans matches every analytical quantity through [`turning_points`](@ref), [`spline_roots`](@ref), [`derivative`](@ref) and [`integral`](@ref), combining the B-spline calculus of [DeBoor2001](@cite), Chapters IX and X, with the piecewise Bernstein root finder of [Farouki2008](@cite), Sections 11.2, 11.6 and 11.8. Establishing this clean baseline separates approximation error from measurement noise in the steps that follow. See [levels](@manual) for the piecewise Bernstein root finder.

## Smooth noisy readings and check slopes

Real gauges carry measurement noise, and raw finite differences amplify that noise in proportion to the sampling rate. Add independent Gaussian noise of standard deviation `σ = 0.03` m at every sample, compare central finite differences against roughness-penalised splines following [Wahba1990](@cite), Foreword, and [Wood2017](@cite), Section 5.3.4, chosen by [`select_spline`](@ref), and test generalised cross-validation `:gcv` for an unknown noise level, following [Golub1979](@cite), Eq. (1.4), beside Morozov’s discrepancy principle `:morozov` for a known `σ`, following [Engl1996](@cite), Section 4.3, Eq. (4.57).

[tut_gauge-2](@example)

Raw central differences yield a root mean square slope error of `0.316` m/s, more than a third of the peak wave-face slope. Both selected roughness-penalised splines use five spans and reduce the slope error by more than a factor of five, reaching `0.0221` m/s under `:gcv` and `0.0584` m/s under `:morozov`. See [smooth](@manual) and [selection](@manual) for the penalty units and selection criteria.

## Break the fit with a spike and unequal variance

Wave gauges near a breaking or aerated crest often exhibit larger scatter at the crest than in quiet troughs, alongside isolated electrical spikes. Let the local noise standard deviation rise from `0.012` m in the troughs to `0.090` m at the crest, and inject a single `+0.90` m spike at `t = 2.625` s. Fit the spiked record by penalised least squares. For the uncertainty comparison, remove the spike and fit an eight-span cubic without a penalty. Compare its `:conditional` and `:hc2` standard errors.

[tut_gauge-3](@example)

Penalised least squares pulls the crest more than `0.10` s early to `2.8951` s, raises the face slope at `2` s to `1.1066` m/s, and biases the full-cycle signed area away from zero to `0.0649` m s. Meanwhile, the naive `:conditional` band, described in [Wood2017](@cite), Section 6.10, pools quiet troughs and noisy crests into one constant variance: at the crest (`t = 3` s) its standard error `0.0138` m is half the honest leverage-adjusted heteroskedastic `:hc2` value `0.0276` m following [Ghysels2018](@cite), Section 2.3, p. 64, Eq. (2.3.1), and [Davison1997](@cite), pp. 259–260, whereas in the quiet trough (`t = 0.5` s) it over-reports `0.0148` m against `0.0038` m.

[The left panel shows how a spike pulls the least squares peak to the left. The right panel uses the record without the spike. The reference standard error propagates the known noise variances through the fitted spline. The HC2 estimate follows its rise near the crest.](@drawing:tut_gauge)

Download the [synthetic gauge samples](@data:tut_gauge_samples), the [fitted wave curves](@data:tut_gauge_fits) and the [pointwise standard errors](@data:tut_gauge_se) as CSV files.

## Recover with Huber loss and resampling

To handle both unequal variance and the spike cleanly, pass inverse-variance weights `1 / σ_i²` (in `m⁻²`) with `loss = :huber`, `weighting = :precision`, and dimensionless `scale = 1` (since residuals are already divided by `σ_i`). Scale the roughness penalty `lambda = 10` `s³/m²` to match the magnitude and units of the precision weights (since the integrated squared second time derivative carries `m²/s³`), check `diagnostics(spiked_huber).converged`, and compute uncertainty with [`bootstrap_band`](@ref) because linear [`confidence_band`](@ref) rightly refuses nonlinear robust fits.

[tut_gauge-4](@example)

[Only the reading at 2.625 s changes. The markers track the fitted peaks as the added spike grows. The dotted line marks the true crest time of 3 s, where the program evaluates the height interval.](@animation:gauge_spike)

The precision-weighted Huber fit, using the clipped M-estimator of [Huber2009](@cite), Sections 4.5 and 7.8.3, and [Maronna2019](@cite), pp. 26–30, brings the crest back to `2.9738` s, the face slope to `0.9392` m/s, and the signed area to `0.004` m s, more than an order of magnitude closer to zero than the least squares fit. Pointwise residual resampling over 199 draws, following [Efron2016](@cite), Section 11.2, and [Davison1997](@cite), pp. 271–272, gives 95 per cent intervals `[0.9666, 1.0512]` m for elevation at the fixed time `t = 3` s and `[−0.0468, 0.0427]` m s for signed area, both covering the true values. See [resistance](@manual) for Huber clipping and [resampling](@manual) for `:hc2` and bootstrap conditions.

## Test a boundary spike and check real gauges

Move the same `+0.90` m electrical spike from the interior to the very first sample (`t = 0` s, exact elevation `−1.0` m). Endpoint observations carry far higher leverage than interior samples, which can weaken outlier resistance if the boundary is left unpenalised.

[tut_gauge-5](@example)

In unpenalised ordinary least squares the first sample carries leverage `0.665`, more than five times the mid-record value `0.126`, pulling the fitted start up to `−0.4141` m. Adding precision-weighted Huber loss alone moves the endpoint to `−0.9407` m, and combining it with the roughness penalty lowers endpoint leverage to `0.029` and restores `−0.9973` m.

Before reporting crest times, slopes or areas from a field gauge, keep time in seconds and elevation in metres so derivatives carry m/s and integrals carry m s. Verify `diagnostics(s).converged` on every robust fit, inspect `diagnostics(s).leverage` at record boundaries, confirm whether a spike appears on a second probe before clipping it, and use `:hc2` only on unpenalised linear fits with leverages well below one, switching to [`bootstrap_band`](@ref) for robust or penalised nonlinear models.
