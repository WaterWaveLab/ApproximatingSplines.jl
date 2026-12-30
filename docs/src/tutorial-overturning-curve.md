<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial on overturning crests and closed contours

A vertical line cuts a plunging crest twice. Keep the points in tracing order to recover both heights, then use the same curve fit to measure a noisy closed shoreline.

Start Julia as in [the first example](index.md) and run the five parts in order in one session. Only `ApproximatingSplines` is needed. The program is `docs/examples/tut_overturning_curve.jl` under `pkgdir(ApproximatingSplines)`. See [tutorial-overturning-curve](@manual) for the derivations and [curves](@manual) for the parameter and closure conventions. Both traces are synthetic, with Cartesian coordinates in metres.

## Predict the fold and check a circle

Trace `x = 1 − u²` and `z = 1 − (u + 0.4)²` from `u = −1.4` to `0.6`. The highest point is at `u = −0.4`. The rightmost point comes later, at `u = 0`, where the tangent points straight down. The tip reaches `x = 1` m and the end returns to `x = 0.64` m. The overhang is therefore `0.36` m.

First check the measuring tools on a counterclockwise circle of radius one metre. Predict a perimeter of `2π` m, area of `π` m² and signed curvature of `+1` m⁻¹. The call [`fit_curve`](@ref) returns a [`SplineCurve`](@ref) with a dimensionless parameter `t` from zero to one. For a curve `c`, the call `c(t)` returns `.x` and `.y`. The second field holds elevation `z` on the crest and northing on the circle.

For a regular trace, divide the vector `d = c′(t)` by its length to obtain the unit tangent. With `a = c″(t)` the signed curvature is `(d.x a.y − d.y a.x) / ‖d‖³`, as in [Farouki2008](@cite), Section 14.5.2, p. 338. Integrate the speed for length and use Green’s theorem in [Oprea2000](@cite), p. 69, to integrate `x dy` for signed area.

[tut_overturning_curve-1](@example)

The three-point Gauss–Legendre rule in [Dahlquist2008](@cite), pp. 569 and 572, integrates the degree-five product `x(t) y′(t)` exactly on each cubic span up to rounding. The speed generally involves a square root. The program subdivides each span into four parts and later doubles that count to check the perimeter.

## Ask for both heights at one position

An open trace encloses no area by itself, so the program returns `nothing` for its area. To predict its arc length put `w = u + 0.2`. The speed with respect to `u` is `2√2 √(w² + 0.04)`. Its primitive `F(w) = √2 (w √(w² + 0.04) + 0.04 asinh(5w))` gives `F(0.8) − F(−1.2) ≈ 3.25696156` m.

At `x = 0.84` m, the two values `u = −0.4` and `u = 0.4` give heights of `1.00` and `0.36` m. Any single answer must miss one or both heights by at least `0.32` m. The call [`fit_spline`](@ref) accepts the data, so a successful fit alone gives no warning.

[tut_overturning_curve-2](@example)

The eight-span graph gives `0.6525` m. Adding spans cannot make a graph return two heights. The 64-span trace recovers the arc length within `2 × 10⁻⁷` m. On that trace [`spline_roots`](@ref) finds both crossings of the horizontal coordinate and [`turning_points`](@ref) locates its maximum. The vertical tangent has `dx/ds = 0` for arc length `s`, yet [`derivative`](@ref) still gives a nonzero vector. The signed curvature there is within `0.005` m⁻¹ of `−3.125` m⁻¹. See [levels](@manual) for the root search.

[The dashed graph loses the lower branch as the crest turns back. The circle marks the vertical tangent and the band spans the overhang. The curvature readout follows the rightmost point, initially the endpoint.](@animation:overturning_crest)

The frames show a change of shape, with no physical time scale. The horizontal coordinate moves linearly from `u + 0.4` to `1 − u²` while the height scale rises from `0.45` to `1`. The last frame uses the fit above.

## Choose the spacing near the lip

Take [29 unevenly spaced points](@data:tut_overturning_curve) from the same crest. Keep eight uniform cubic spans in both fits. For each distance `d` between consecutive points, chord length accumulates `d` as in [Farouki2008](@cite), Section 14.5.1, formula (14.20). Eugene Lee’s centripetal rule accumulates `√d` as in [DeBoor2001](@cite), Chapter XVI, p. 278, formula (21). The shorter steps then occupy more of the parameter interval.

Compare each fitted point with the exact arc on a physical cross-section. Each line of constant `x − z` meets the exact arc at `u = (x − z − 0.16) / 0.8`. A fitted point and its match differ equally in both coordinates, so their distance is `√2` times the horizontal error. This measures the gap along that line. Equal values of `t` on the two fits need not describe the same place.

[tut_overturning_curve-3](@example)

[The two circles at 0.84 m mark the traced heights and the square marks the graph estimate. At the fold the arrows show the downward tangent and rightward normal. In the close view the dashed chord fit bulges above the tip samples.](@drawing:overturning_fold)

Each fit has 2,001 equally spaced probes in `t`. Among those with `−0.55 < u < 0.35` the largest gap falls from `35.3` to `7.68` mm and the largest curvature error falls from `4.21` to `0.569` m⁻¹. These are sampled maxima on this particular crest. On another photograph, compare both choices against points left out of the fit.

## Smooth a noisy contour without losing its area

Return to the unit circle. Add two artificial radial ripples with amplitudes of six and three centimetres at 13 and seven cycles per turn. Pass the 64 distinct points once, with `closed=true`. Both coordinates use a periodic cubic basis on 32 spans. A smooth seam requires agreement at `t = 0` and `t = 1` in position and the first two derivatives.

[tut_overturning_curve-4](@example)

The roughness penalty of [Wood2017](@cite), Section 5.3.4, p. 207, acts on the second derivatives of both coordinates with respect to `t`. With unit weights, `lambda` is dimensionless here. At `2 × 10⁻⁵` the root mean square radial error drops from `0.0447` to `0.0115` m. The area and perimeter errors stay below `0.2%` and `0.4%` respectively. At `0.001` the fit loses more than `4%` of the area. Periodic closure alone cannot preserve it.

## Decide between more points and more digits

Double the clean circle’s point count and span count together. Equal chords give the exact comparison angle `2πt`. Check position and unit tangent at 2,049 sites, then repeat the 64-span fit in `BigFloat`.

[tut_overturning_curve-5](@example)

[The diamond marks the smooth seam of the noisy contour and the arrows point outward. On the clean circle, doubling the number of spans cuts position and area errors about sixteenfold and tangent error about eightfold.](@drawing:closed_contour_fit)

The [unrounded errors](@data:tut_contour) show the effect of refinement. With 64 spans the curvature error at the seam remains about `0.0008` m⁻¹ even in extended precision. More digits cannot supply the missing geometric detail.

For a photograph, calibrate both axes in metres, turn image rows into upward elevation and follow the surface in order. Remove consecutive duplicate points or [`fit_curve`](@ref) raises `ArgumentError`. Leave a free surface open unless it actually closes. Before passing a contour to a boundary integral solver, check for self-intersections and vanishing speed. For a simple counterclockwise boundary the outward unit normal is `(ty, −tx)`. Reversing the trace reverses the signed area and the choice of normal. Check length, area and curvature again after refinement.
