// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#pagebreak(weak:true)
= Four worked tutorials <tutorials>

Each tutorial below centres on one concrete physical and numerical decision. Start Julia as in @quickstart and run the five parts of any tutorial in order within a single session. Only `ApproximatingSplines` and Julia’s standard `Random` module are required.

== Recover a wave crest from a noisy gauge <tutorial-gauge>

*Check the clean baseline.* Consider one wave cycle of elevation $η(t) = cos(π(t - 3)/3)$ metres sampled sixteen times a second over $[0, 6]$ seconds. Before introducing noise, compute four exact benchmarks by hand: the crest occurs at $t = 3$ s, the trace crosses $0.5$ m at $t = 2$ s and $t = 4$ s, the upward face slope at $t = 2$ s is $π sqrt(3)/6 approx 0.9069$ m/s, the full-cycle signed area is $0$ m s, and the positive crest area over $[1.5, 4.5]$ s is $6/π approx 1.9099$ m s.

#example("tut_gauge-1")

#drawing("gauge_cycle", placement:none, width:98%, caption:[The two crossings of the half-metre level bracket the crest of the synthetic wave. The shaded lobe contributes positive area even though the signed area over a cycle nearly vanishes.]) <fig-gauge_cycle>

Twelve uniform cubic spans recover every analytical benchmark through #name("turning_points"), #name("spline_roots"), #name("derivative") and #name("integral"), combining the B-spline calculus of @DeBoor2001, Chapters IX and X, with the piecewise Bernstein root finder of @Farouki2008, Sections 11.2, 11.6 and 11.8. See @levels for the piecewise Bernstein root finder.

*Smooth noisy readings.* Add independent Gaussian noise of standard deviation $σ = 0.03$ m at every sample. Raw central finite differences divide noise by $2 Δ t = 0.125$ s, producing large slope errors. Compare central differences against roughness-penalised splines following @Wahba1990, Foreword, and @Wood2017, Section 5.3.4, chosen by #name("select_spline") under generalised cross-validation `:gcv` for unknown $σ$, following @Golub1979, Eq. (1.4), and Morozov’s discrepancy criterion `:morozov` for known $σ$, following @Engl1996, Section 4.3, Eq. (4.57).

#example("tut_gauge-2")

Central differences incur a root mean square slope error of $0.316$ m/s. Both selected five-span splines cut that error sharply, to $0.0221$ m/s under `:gcv` and $0.0584$ m/s under `:morozov`. See @smooth and @selection for the selection scores and roughness units.

*Trigger a spike and unequal variance.* Near an aerated crest a wave gauge often displays wider scatter than in quiet troughs, alongside isolated electrical spikes. Let the local noise standard deviation vary as
$ σ(t) = 0.012 + 0.078 max(0, cos(π(t - 3)/3))^2 " m", $
and add a single $+0.90$ m spike at $t = 2.625$ s. Fit the spiked record by penalised least squares. For the uncertainty comparison, remove the spike and fit an eight-span cubic without a penalty. Compare its `:conditional` and `:hc2` standard errors.

#example("tut_gauge-3")

Penalised least squares pulls the crest early to $2.8951$ s, raises the slope at $2$ s to $1.1066$ m/s, and shifts the signed area to $0.0649$ m s. On the cubic fit without the spike, `:conditional`, described in @Wood2017, Section 6.10, pools quiet troughs with the noisy crest: its crest standard error $0.0138$ m is half of the leverage-adjusted heteroskedastic `:hc2` estimate $0.0276$ m following @Ghysels2018, Section 2.3, p. 64, Eq. (2.3.1), and @Davison1997, pp. 259–260, while its trough standard error $0.0148$ m is nearly four times `:hc2` ($0.0038$ m).

#drawing("tut_gauge", width:100%, placement:none, caption:[The left panel shows how a spike pulls the least squares peak to the left. The right panel uses the record without the spike. The reference standard error propagates the known noise variances through the fitted spline. The HC2 estimate follows its rise near the crest.]) <fig-tut_gauge>

*Recover with Huber loss and resampling.* Pass inverse-variance weights $w_i = 1/σ_i^2$ (in $"m"^(-2)$) with `loss = :huber`, `weighting = :precision`, and dimensionless `scale = 1`, scaling `lambda = 10` $"s"^3/"m"^2$ to match the precision weights (since the integrated squared second derivative has units $"m"^2/"s"^3$). Verify convergence, confirm that linear #name("confidence_band") refuses the nonlinear fit, and compute pointwise 95 per cent intervals with #name("bootstrap_band").

#example("tut_gauge-4")

#animation("gauge_spike", placement:none, width:98%, caption:[Only the reading at 2.625 s changes. The markers track the fitted peaks as the added spike grows. The dotted line marks the true crest time of 3 s, where the program evaluates the height interval. (Animated on the online tutorial page.)]) <fig-gauge_spike>

Precision-weighted Huber fitting, using the clipped M-estimator of @Huber2009, Sections 4.5 and 7.8.3, and @Maronna2019, pp. 26–30, moves the crest back to $2.9738$ s, the slope to $0.9392$ m/s, and the signed area to $0.004$ m s. Residual resampling across 199 draws, following @Efron2016, Section 11.2, and @Davison1997, pp. 271–272, brackets the elevation at the fixed time $t=3$ s ($1$ m) inside $[0.9666, 1.0512]$ m and the true signed area ($0$ m s) inside $[-0.0468, 0.0427]$ m s. See @resistance and @resampling for Huber clipping and bootstrap assumptions.

*Test a boundary spike.* Shift the $+0.90$ m spike to the first sample at $t = 0$ s, where the exact elevation is $-1$ m. Because boundary observations carry much higher leverage than interior samples, unpenalised fits can bend strongly toward a boundary fault.

#example("tut_gauge-5")

In unpenalised ordinary least squares the first sample has leverage $0.665$ against $0.126$ at mid-record, lifting the starting value to $-0.4141$ m. Precision-weighted Huber alone recovers $-0.9407$ m, and adding the roughness penalty lowers boundary leverage to $0.029$ and restores $-0.9973$ m.

*Checklist for a real gauge.* Keep time in seconds and elevation in metres so slopes carry m/s and areas carry m s. Always inspect `diagnostics(s).converged` on iterative fits and `diagnostics(s).leverage` near record ends. Corroborate an isolated spike against a second probe before clipping it, reserve `:hc2` for unpenalised linear fits with leverages well below one, and use #name("bootstrap_band") for robust or penalised nonlinear models.

#pagebreak(weak:true)
== Keep a river rating curve monotone <tutorial-rating>

*Check the exact power-law baseline.* Near a stable river control, discharge often follows a power law $Q(h) = c (h - h_0)^2$, where $h$ is stage in metres, $h_0 = 0.5$ m is the zero-flow bed datum, $Q$ is discharge in m³/s, and $c = 4$ m/s. Taking the square root gives the linear relation $sqrt(Q)(h) = 2 (h - 0.5)$ in $("m"^3/"s")^(1/2)$. By hand, $Q(2.5) = 16$ m³/s and $Q = 36$ m³/s inverts to $h = 3.5$ m.

#example("tut_rating-1")

Pinning the bed datum with #name("ValueAt") reproduces both values to machine precision through #name("invert"). Always ensure that the knot interval includes $h_0$ so the datum constraint lies within the fitted domain.

*Compare square-root and raw coordinates.* Routine hydrometric gaugings cluster at low water and become sparse during floods, with absolute errors proportional to flow. Generate dense low-flow gaugings ($0.60$ to $2.20$ m) and sparse flood gaugings ($3.65$ to $4.50$ m) from
$ Q(h) = 4 (h - 0.5)^2 (1 + 0.12 (h - 0.5)) " m"^3/"s" $
perturbed by 7 per cent relative scatter, and compare fitting raw $Q$ against fitting $sqrt(Q)$ as in @Fenton2018, Figure 4f.

#example("tut_rating-2")

#drawing("rating_datum", placement:none, width:98%, caption:[The shaded region shows negative discharge just above the bed datum. Fitting the square root and squaring the result keeps the predicted flow close to the synthetic law at low stages.]) <fig-rating_datum>

Fitting raw $Q$ lets large flood residuals overwhelm small low-water flows: the raw cubic drops to $-0.1275$ m³/s near the bed and incurs a low-stage relative error of $4.1091$. Fitting $sqrt(Q)$ stabilises variance across two decades of discharge, guarantees nonnegative squared flows, and lowers the low-stage relative error by more than fifty-fold to $0.075$.

*Break uniqueness at high water.* Bias one flood gauging at $h = 4.25$ m low by 38 per cent and fit a six-span cubic spline in $sqrt(Q)$ coordinates. Pin the datum but leave the slope free. Inspect its minimum slope and try to invert $Q = 53$ m³/s.

#example("tut_rating-3")

The spline with free slope develops a negative slope of $-4.678$ $("m"^3/"s")^(1/2)/"m"$. Calling #name("spline_roots") at $Q = 53$ m³/s isolates three stages ($3.602$, $4.065$, and $4.352$ m) in Bernstein form following @Farouki2008, Section 11.8, and #name("invert") raises `ArgumentError` to prevent an ambiguous flood stage.

#drawing("tut_rating", width:100%, placement:none, caption:[Left: stage–discharge measurements with one anomalous flood gauging; the unconstrained cubic dips near four metres and crosses 53 m³/s three times, whereas the monotone Huber fit rises smoothly from the datum at $0.5$ m. Right: the same gaugings in square-root discharge coordinates with monotone 10 and 90 per cent quantile envelopes.]) <fig-tut_rating>

*Restore monotonicity, envelopes and uncertainty.* On the same six spans, impose `shape = :increasing` with `ValueAt(0.5, 0)` and `loss = :huber` (`scale = 0.2`, `tuning = 1.345`). Pinning the left coefficient to zero together with nondecreasing coefficients ($c_j gt.eq.slant c_1 = 0$) ensures monotonicity and nonnegativity automatically by @DeBoor2001, Chapter XI, pp. 141–142, without adding a redundant active face at the datum; the constrained projection follows @Lawson1995, Chapter 23, and the dual active-set quadratic-programming iteration of @Andrei2022, Section 13.2, Algorithm 13.8, and the clipped loss follows @Huber2009, Section 4.5, and @Maronna2019, p. 26. Add lower and upper quantile envelopes via #name("fit_envelope"), following @Wuthrich2023, p. 202, Eq. (5.81), and obtain 95 per cent discharge limits via #name("bootstrap_band"), following @Efron2016, Section 11.2, and @Davison1997, p. 271, noting that #name("confidence_band") rejects shape-constrained fits.

#example("tut_rating-4")

#animation("rating_stages", placement:none, width:98%, caption:[The dotted line sweeps through target discharges for the same synthetic flood measurements. At 53 m³/s the free fit gives three stages, marked by squares. The circle gives the unique stage on the monotone fit. (Animated on the online tutorial page.)]) <fig-rating_stages>

The constrained Huber rating maintains positive slope ($0.9249$ $("m"^3/"s")^(1/2)/"m"$ minimum) and inverts $Q = 53$ m³/s uniquely to $3.7202$ m. At $h = 3.5$ m the 10 and 90 per cent quantile envelopes bracket the Huber discharge of $46.35$ m³/s between $36.53$ and $47.39$ m³/s, and residual resampling over 199 draws yields $[43.64, 48.03]$ m³/s. See @shape and @envelopes for active-set projection and quantile fitting.

*Adapt to a floodplain bench and guard extrapolation.* Overbank flow above a bench at $h = 2.5$ m changes the curvature while keeping the slope continuous in $Q(h) = 4 (h - 0.5)^2 + 18 max(0, h - 2.5)^2$. Run #name("adaptive_spline") with Lyche–Mørken pruning (`prune = 0.02`, @LYCHE1988, Sections 3 and 4), compare against five uniform spans, and query an unmeasured stage of $5.0$ m.

#example("tut_rating-5")

Adaptation and pruning place five spans with breaks at $[0.5, 2.5, 2.75, 3.0, 3.5, 4.5]$ m, landing directly on the bankfull bench and lowering root mean square error from $0.02569$ to $0.00145$ $("m"^3/"s")^(1/2)$ within the uniform bound $0.02$. On the earlier monotone fit, the call `mono_rating(5.0)` outside $[0.5, 4.5]$ m raises `DomainError`.

*Checklist for field hydrometry.* Keep stage in metres above a surveyed datum $h_0$ and discharge in m³/s, include $h_0$ in the knot vector, fit in $sqrt(Q)$ whenever flow spans more than a decade, confirm convergence and nonnegative derivative before inverting, and treat any `DomainError` beyond the highest gauging as a prompt for hydraulic analysis rather than polynomial extrapolation.

#pagebreak(weak:true)
== Transfer a coastal bed between survey grids <tutorial-bathymetry>

*Verify a tilted plane on unequal cells.* Take a sloping plane $d(x, y) = 2.0 + 0.15 x + 0.08 y$ m on unequal rectangular cells covering $[0, 10] times [0, 8]$ m. Each cell mean equals the plane depth at the cell centre, the total water volume is $80 times d(5, 4) = 245.6$ m³, the gradient is $(0.15, 0.08)$ everywhere, the squared slope is $0.0289$, and the Laplacian vanishes.

#example("tut_bathymetry-1")

A biquadratic fit from #name("fit_histospline") combines area-matching spline reconstruction from @DeBoor2001, Chapter VIII, pp. 79–81, with the tensor-product space of @DeBoor2001, Chapter XVII, reproducing every cell mean, total volume via #name("integral"), constant #name("gradient"), zero #name("laplacian") and #name("slope_squared") to working precision. The first matrix axis runs east ($x$) and the second runs north ($y$).

*Transfer a submerged shoal to a fine mesh.* Define the smooth shoal $d(x, y) = 4.0 - 1.2 sin(π x / 12) sin(π y / 8) + 0.05 x$ m over $[0, 12] times [0, 8]$ m, whose exact volume is $412.8 - 460.8/π^2 approx 366.1112$ m³. Fit exact means on an unequal $8 times 6$ survey, transfer them to a fine $24 times 16$ wave-model mesh via #name("cell_means"), and compare the eastward slope at $(3, 4)$ m against #name("fit_surface") applied to 144 scattered soundings.

#example("tut_bathymetry-2")

#drawing("shoal_cells", placement:none, width:98%, caption:[The synthetic survey and the finer grid show mean depth on a common scale. A shallow patch spans several unequal cells. Integrating the fitted surface over the new cells preserves the water volume.]) <fig-shoal_cells>

The transferred fine cells conserve total water volume to machine precision (within $2 times 10^(-13)$ m³), and both the cell histospline ($-0.17198$) and the scattered surface ($-0.17194$) closely match the exact slope $-0.17214$. See @cells, @transfer and @Hiemstra2014, Eq. (47).

*Trigger the uneven-knot and measured-area traps.* Smooth the exact unequal-cell tilted plane with `lambda = 5.0` and the default second-order `penalty = :difference` of @Eilers1996, p. 91, Eq. (5). Because automatic histospline breaks track unequal cell centres, a linear function lacks zero second coefficient differences and the penalty bends the plane. Separately, fit a smoothed one-dimensional cross-shore transect histospline with $σ = 0.08$ m and inspect the default `covariance = :conditional` area standard error, described in @Wood2017, Section 6.10.

#example("tut_bathymetry-3")

Coefficient differences distort the flat plane by $0.2168$ m, reduce the eastward slope at $(4, 3)$ m from $0.15$ to $0.0964$, and introduce a spurious Laplacian of $0.0095$ m⁻¹. On the transect, conditioning on the measured total reduces the area standard error to roundoff (below $10^(-15)$ m² here), masking the survey uncertainty.

#drawing("tut_bathymetry", width:100%, placement:none, caption:[Left: conservative transfer of a noisy $8 times 6$ coastal shoal survey onto a fine $24 times 16$ wave-model mesh using roughness smoothing. Right: cross-shore slice of a tilted plane on unequal cells smoothed with $λ = 5$; coefficient differences bend the plane whereas the second-derivative roughness penalty preserves it to machine precision.]) <fig-tut_bathymetry>

*Recover with roughness smoothing and sampling covariance.* Switch to `penalty = :roughness` (order two), which integrates squared physical second derivatives as in @Wood2017, Sections 5.3.4 and 5.6.2, and assigns zero penalty to any plane regardless of knot spacing. Apply `penalty = :roughness` (`lambda = 0.5` m²) to noisy unequal shoal cells ($σ = 0.06$ m), transfer conservatively to the fine mesh, evaluate #name("laplacian") and #name("slope_squared"), and switch the one-dimensional transect band to `covariance = :sampling`.

#example("tut_bathymetry-4")

#animation("shoal_sections", placement:none, width:98%, caption:[Successive eastward sections move north across the same fixed bed. Elevation is the negative of depth. Smoothing reduces the excursions near the edges of the noisy survey. The dotted curve shows the known bed. (Animated on the online tutorial page.)]) <fig-shoal_sections>

Roughness smoothing preserves the tilted plane to within $10^(-14)$ m even at `lambda = 5.0`. On the noisy shoal it lowers interior gradient root mean square error from $0.1279$ to $0.0463$ while conserving total measured volume on the fine mesh to machine precision. On the transect, `covariance = :sampling` recovers the exact standard error $0.4699$ m² ($0.08 sqrt(sum_i h_i^2)$); for an independently known basin total, pass `preserve = false` with #name("Area"). See @surfaces, @measured and @shore.

*Check nearshore curvature in extended precision.* Graded coastal meshes often place tiny cells near the shoreline beside wide offshore cells. Fit a smooth quartic bed profile across breaks spanning six orders of magnitude, from $10^(-6)$ m at the shore to $6$ m offshore, in `Float64` and in `BigFloat`. Even with a well-conditioned triangular factor, two stages of coefficient differentiation (@slopes and @DeBoor2001, Chapter X) divide roundoff across the micrometre span by $10^(-12)$.

#example("tut_bathymetry-5")

While the `Float64` factor reports one-norm condition estimate $28.4$, computed by Algorithm 15.3 of @Higham2002, Section 15.3, its second-derivative error at $x = 5 times 10^(-7)$ m reaches $5.68 times 10^(-3)$ m⁻¹ ($log_10$ error $-2.2$). Passing `BigFloat` inputs to the same #name("fit_spline") call returns `Spline{BigFloat}` and reduces the curvature error past $10^(-63)$ m⁻¹ ($log_10$ error $-63.8$) without extra packages.

*Checklist for coastal bathymetry.* Project geographic coordinates to local Cartesian metres before calling #name("gradient"), #name("laplacian") or #name("slope_squared") so horizontal axes share one length unit. Never equate volume conservation on a coarse mesh with resolved slopes, use `penalty = :roughness` (order two) whenever smoothing unequal cells, distinguish measured totals (`preserve = true`, `covariance = :sampling`) from prescribed totals (`preserve = false` with #name("Area")), and verify high-order nearshore derivatives in `BigFloat` whenever span ratios span many decades.

#pagebreak(weak:true)
== Trace an overturning crest and a closed contour <tutorial-overturning-curve>

A vertical line cuts a plunging crest twice. Keep the points in tracing order to recover both heights. The same #name("fit_curve") call can follow a closed shoreline. Both traces here are synthetic and both coordinates are in metres.

*Predict the fold.* Trace $x=1-u^2$ and $z=1-(u+0.4)^2$ for $-1.4 lt.eq.slant u lt.eq.slant 0.6$. The highest point occurs at $u=-0.4$. At $u=0$ the derivative is $(0,-0.8)$, so the tangent points straight down. The end returns from $x=1$ to $x=0.64$, leaving a $0.36$ m overhang.

#animation("overturning_crest", placement:none, width:90%, caption:[The dashed graph loses the lower branch. The circle marks the vertical tangent and the band spans the overhang. The signed curvature follows the rightmost point, initially the endpoint. The online animation ends at the synthetic fold.]) <fig-overturning_crest>

The frames vary a shape parameter $b$ from zero to one. They show $x_b=(1-b)(u+0.4)+b x$ and $z_b=(0.45+0.55b)z$. At the end of the trace $dif x_b/dif u=1-2.2b$, so the fold first enters at $b=5/11$. The sequence has no physical time scale.

*Check the measuring tools.* A counterclockwise circle of radius one metre has perimeter $2π$ m, area $π$ m² and signed curvature $+1$ m⁻¹. The dimensionless parameter $t$ of a #name("SplineCurve") runs from zero to one. The field `.y` holds the northing here and the elevation on the crest. For $d=c'(t)$, $a=c''(t)$ and speed $v=norm(d)>0$, the unit tangent is $T=d/v$. Differentiating with respect to arc length $s$ gives
$ κ=det(T,(dif T)/(dif s)) = (d_x a_y-d_y a_x)/v^3, $
since $dif s=v dif t$ and the term parallel to $d$ drops out of the determinant. See @Farouki2008, Section 14.5.2, p. 338.

#pagebreak(weak:true)
#example("tut_overturning_curve-1")

Integrate $v$ for length. Green’s theorem in @Oprea2000, p. 69, with $P=x$ and $Q=0$ gives the signed area $integral.cont x dif y$. The three-point Gauss–Legendre rule of @Dahlquist2008, pp. 569 and 572, integrates $x(t)y'(t)$ exactly up to rounding on each cubic span because the product has degree at most five. The speed involves a square root, so we check the subdivision separately.

An open trace has length but encloses no area by itself. For the crest put $w=u+0.2$. Completing the square gives $dif s/dif u=2 sqrt(2) sqrt(w^2+0.04)$. Direct differentiation verifies the primitive
$ F(w) = sqrt(2) (w sqrt(w^2+0.04) + 0.04 op("asinh")(5w)). $
The exact arc length is $F(0.8)-F(-1.2) approx 3.25696156$ m.

#pagebreak(weak:true)
*Ask for both heights.* At $x=0.84$ m the two values $u=±0.4$ give heights of $1.00$ and $0.36$ m. Any single number misses at least one by half the separation or more. The eight-span graph accepts the points and gives $0.6525$ m. No choice of span count lets a graph return two heights.

#example("tut_overturning_curve-2")

The 64-span trace recovers the arc length within $2 times 10^(-7)$ m. The calls #name("spline_roots") and #name("turning_points") locate both crossings and the horizontal maximum (@levels). Although $dif x/dif s=0$ there, #name("derivative") gives a nonzero vector. The fitted curvature is within $0.005$ m⁻¹ of $-1.6/0.8^3=-3.125$ m⁻¹.

*Choose the spacing near the lip.* Take 29 unevenly spaced samples from the same crest. Use eight uniform cubic spans for both fits. Chord length accumulates successive distances as in @Farouki2008, Section 14.5.1, formula (14.20). Eugene Lee’s centripetal rule takes their square roots as in @DeBoor2001, Chapter XVI, p. 278, formula (21). This gives the short steps more of the parameter interval (@curves).

Equal values of $t$ need not describe the same place. Compare each fitted point with the exact arc on the line of constant $x-z$. Subtracting the defining quadratics gives $u=(x-z-0.16)/0.8$. Both coordinate errors on that line are equal, so the distance is $sqrt(2)$ times the absolute horizontal error. The exact signed curvature follows from $d=(-2u,-2u-0.8)$ and $a=(-2,-2)$ with derivatives now taken in $u$.

#pagebreak(weak:true)
#example("tut_overturning_curve-3")

#drawing("overturning_fold", placement:none, width:100%, caption:[The circles at $0.84$ m mark the two heights and the square marks the graph estimate. At the fold the arrows give the downward tangent $T$ and rightward normal $N$. The close view shows the dashed chord fit bulging above the tip samples.]) <fig-overturning_fold>

Probe each fit at 2,001 equally spaced values of $t$. For $-0.55<u<0.35$ the largest sampled gap drops from $35.3$ to $7.68$ mm and the largest curvature error from $4.21$ to $0.569$ m⁻¹. On another photograph, compare both rules against points left out of the fit.

#pagebreak(weak:true)
*Smooth a noisy contour without losing its area.* Return to the unit circle. Add two artificial radial ripples of six and three centimetres at 13 and seven cycles per turn. Give #name("fit_curve") the 64 distinct points once with `closed=true`. Both coordinates use a periodic cubic basis with 32 spans. Check $C^2$ closure at the seam by comparing position and the first two derivatives at zero and one.

#example("tut_overturning_curve-4")

The derivative penalty of @Wood2017, Section 5.3.4, p. 207, adds
$ λ integral_0^1 (x''(t)^2 + y''(t)^2) dif t $
to the sum of squared position errors. With unit weights and dimensionless $t$, the strength $λ$ is dimensionless. A larger value can reduce the area even when both ends match perfectly.

At $λ=2 times 10^(-5)$ the root mean square radial error over 1,024 sites falls from $0.0447$ to $0.0115$ m. The area and perimeter errors stay below $0.2$ and $0.4$ per cent respectively. Doubling the subdivisions per span from four to eight changes the perimeter by less than $10^(-8)$ m. At $λ=0.001$ the fit loses more than four per cent of the area.

#pagebreak(weak:true)
*Decide between more points and more digits.* Double the point and span counts together on the clean circle. Equal chords give the exact comparison angle $2π t$. Check position and unit tangent at 2,049 sites and repeat the 64-span fit in `BigFloat`.

#example("tut_overturning_curve-5")

The last doubling reduces the maximum position error from $2.43 times 10^(-7)$ to $1.51 times 10^(-8)$ m. The unit tangent error falls from $7.59 times 10^(-6)$ to $9.39 times 10^(-7)$. These maxima concern the test sites. They give no bound between samples or for the noisy contour.

#pagebreak(weak:true)
#drawing("closed_contour_fit", placement:none, width:100%, caption:[The diamond marks the seam of the noisy contour and the arrows point outward. On the separate clean circle, doubling the span count cuts position and area errors about sixteenfold and unit tangent error about eightfold.]) <fig-closed_contour_fit>

The curvature error at the seam remains about $0.0008$ m⁻¹ at 64 spans in both precisions. The two computed curvatures agree to within $10^(-11)$ m⁻¹. Refine the trace to resolve the bend. More digits alone cannot supply the missing geometric detail.

*Checklist for photographs and boundary meshes.* Calibrate both axes in metres and convert image rows to upward elevation. Follow the surface in order. Remove consecutive duplicates or #name("fit_curve") raises `ArgumentError`. Leave the ends free unless the trace actually closes.

Before passing a contour to a boundary integral solver, check for self-intersections and vanishing speed. For a simple counterclockwise boundary the outward unit normal is $(T_y,-T_x)$. Reversing the trace reverses the signed area and the choice of normal. Recheck length, area and curvature under refinement.
