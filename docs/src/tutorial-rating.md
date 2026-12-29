<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial on a monotone river rating curve

Construct a physically admissible stage–discharge rating curve that stays nonnegative and increasing from a known bed datum, inverts flood discharges uniquely, and bounds asymmetric scatter.

Start Julia as in [the first example](index.md) and run all five parts in order within one session. Only `ApproximatingSplines` and Julia’s standard `Random` module are needed. The complete program lives at `docs/examples/tut_rating.jl` under `pkgdir(ApproximatingSplines)`. See [tutorial-rating](@manual) for the printed edition and [hydraulics](@manual) for the published Noxubee River comparison.

## Check the exact power-law baseline

Hydrometric rating relations near a stable control often behave like a power law `Q(h) = c (h − h_0)²`, where `h` is stage in metres, `h_0 = 0.5` m is the zero-flow bed datum, `Q` is discharge in m³/s, and `c = 4` m/s. Taking the square root turns the relation into a straight line `√Q(h) = 2 (h − 0.5)` in `(m³/s)½`. Predict by hand that `Q(2.5) = 16` m³/s and that a flood discharge of `36` m³/s (`√Q = 6`) corresponds to stage `h = 3.5` m.

[tut_rating-1](@example)

Pinning the bed datum with [`ValueAt`](@ref) reproduces both the discharge at `2.5` m and the unique inverted stage from [`invert`](@ref) to working precision. Notice that the knot interval must start at or below `h_0 = 0.5` m so the datum lies inside the fitted domain.

## Compare square-root against raw discharge coordinates

Field gauging records almost always cluster tightly at routine low flows and leave sparse gaps during floods, while current-meter errors scale roughly in proportion to discharge. Generate dense low-stage readings (`0.60` to `2.20` m) and sparse flood readings (`3.65` to `4.50` m) from the compound law `Q(h) = 4 (h − 0.5)² (1 + 0.12 (h − 0.5))` with 7 per cent relative scatter, then compare fitting raw `Q` directly against fitting `√Q` following [Fenton2018](@cite), Figure 4f.

[tut_rating-2](@example)

[The shaded region shows negative discharge just above the bed datum. Fitting the square root and squaring the result keeps the predicted flow close to the synthetic law at low stages.](@drawing:rating_datum)

In raw `Q` coordinates, flood residuals of several cubic metres per second dominate the squared objective and overwhelm low-flow measurements of tenths of a cubic metre per second: the raw cubic fit dips to a negative discharge of `−0.1275` m³/s near the bed and incurs a low-stage relative error above `4.1` (over 400 per cent). Fitting `√Q` stabilises the variance across two decades of flow, keeps every squared prediction nonnegative, and cuts the low-stage relative error by more than fifty-fold to `0.075`.

## Break uniqueness with sparse noisy flood gaugings

Suppose one flood measurement at `h = 4.25` m is biased low by 38 per cent because debris fouled the meter, and a hydrologist fits a six-span cubic spline in `√Q` coordinates. Pin the datum but leave the slope free. Inspect the minimum derivative across `[0.5, 4.5]` m and attempt to invert a flood discharge of `53` m³/s back to its stage.

[tut_rating-3](@example)

Between the sparse high-stage points the spline with free slope plunges to a slope of `−4.678` `(m³/s)½/m`, creating a non-monotone loop. A flood discharge of `53` m³/s now matches three distinct stages (`3.602`, `4.065`, and `4.352` m) isolated in Bernstein form by [`spline_roots`](@ref) following [Farouki2008](@cite), Section 11.8, and [`invert`](@ref) stops with `ArgumentError` rather than silently returning an arbitrary branch.

[Left: stage–discharge measurements with one biased flood gauging; the unconstrained cubic dips near four metres and crosses 53 cubic metres per second three times, while the monotone Huber fit rises smoothly from the bed datum at 0.5 metres. Right: the same gaugings in square-root discharge coordinates with monotone 10 and 90 per cent quantile envelopes.](@drawing:tut_rating)

Download the [stage–discharge gaugings](@data:tut_rating_obs) and the [fitted rating curves and envelopes](@data:tut_rating_curves) as CSV files.

## Restore monotonicity, envelopes and uncertainty

On the exact same six-span knot vector, impose `shape = :increasing` alongside `constraints = ValueAt(0.5, 0)` and `loss = :huber` (`scale = 0.2`, `tuning = 1.345`). Because the first B-spline coefficient is pinned to zero at the left endpoint, nondecreasing coefficients (`c_j ⩾ c_1 = 0`) automatically guarantee monotonicity and nonnegativity everywhere by [DeBoor2001](@cite), Chapter XI, pp. 141–142, without adding a redundant active face at the origin; the constrained projection follows [Lawson1995](@cite), Chapter 23, and the dual active-set quadratic-programming iteration of [Andrei2022](@cite), Section 13.2, Algorithm 13.8, while the clipped loss follows [Huber2009](@cite), Section 4.5, and [Maronna2019](@cite), p. 26. Next, build lower and upper flood envelopes at the 10 and 90 per cent levels with [`fit_envelope`](@ref), following [Wuthrich2023](@cite), p. 202, Eq. (5.81), and quantify uncertainty with [`bootstrap_band`](@ref), following [Efron2016](@cite), Section 11.2, and [Davison1997](@cite), p. 271, after verifying that linear [`confidence_band`](@ref) refuses shape-constrained fits.

[tut_rating-4](@example)

[The dotted line sweeps through target discharges for the same synthetic flood measurements. At 53 m³/s the free fit gives three stages, marked by squares. The circle gives the unique stage on the monotone fit.](@animation:rating_stages)

The recovered curve stays strictly increasing (minimum slope `0.9249` `(m³/s)½/m`), remains zero at the bed datum, and inverts `Q = 53` m³/s uniquely to `3.7202` m. At `h = 3.5` m the monotone quantile envelopes bracket the Huber discharge of `46.35` m³/s between `36.53` and `47.39` m³/s, while 199 residual bootstrap draws give a 95 per cent discharge interval of `[43.64, 48.03]` m³/s. See [shape](@manual) for the active-set projection and [envelopes](@manual) for asymmetric quantile and peeling trends.

## Adapt to a floodplain bench and guard extrapolation

When a river overtops its main channel onto a floodplain bench at `h = 2.5` m, the following law changes curvature while keeping the stage–discharge slope continuous. Test [`adaptive_spline`](@ref) with Lyche–Mørken knot pruning (`prune = 0.02`) on a compound bench rating law `Q(h) = 4 (h − 0.5)² + 18 max(0, h − 2.5)²`, compare against uniform spans of the same count, and check what happens when querying an unmeasured flood stage of `5.0` m.

[tut_rating-5](@example)

Starting from two spans, adaptive refinement and pruning settle on five spans with breaks at `[0.5, 2.5, 2.75, 3.0, 3.5, 4.5]` m, placing a knot directly on the bankfull bench and achieving root mean square error `0.00145` `(m³/s)½` against `0.02569` for five uniform spans, nearly an eighteen-fold improvement while respecting the uniform pruning bound `0.02`. On the earlier monotone fit, the call `mono_rating(5.0)` outside the observed `[0.5, 4.5]` m range raises `DomainError`, blocking silent extrapolation into an unmeasured flood regime. See [adapt](@manual) for the coefficient-distance pruning bound of [LYCHE1988](@cite), Sections 3 and 4.

In operational hydrometry, always record stage in metres above a verified local datum `h_0` and discharge in m³/s, ensure the knot vector includes `h_0` before calling [`ValueAt`](@ref), fit in `√Q` coordinates when discharge spans more than one decade, check `diagnostics(s).converged` and `minimum(derivative.(Ref(s), grid)) ⩾ 0` before calling [`invert`](@ref), and treat any `DomainError` above the highest gauging as a call for hydraulic modelling rather than polynomial extrapolation.
