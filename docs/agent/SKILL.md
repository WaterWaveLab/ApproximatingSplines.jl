---
name: approximating-splines
description: Fit observations in Julia with ApproximatingSplines and verify the resulting values, derivatives, levels and integrals.
---
<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Fit and check measurements

Use Julia 1.10 or later with `ApproximatingSplines` installed (see [README.md](../../README.md)). Consult the [worked programs](../examples), the [numerical checks](../../VALIDATION.md), and the [mathematical manual](../manual/manual.typ) (or the online pages at `https://waterwavelab.org/docs/ApproximatingSplines/`).

## Identify the observations

Use `fit_spline(x,y)` for finite point measurements. Order and repetition are allowed. Weights multiply squared residuals. For a periodic signal give the two ends of a full cycle in the break vector, even if there is no reading at the final endpoint. Use `fit_curve` for an ordered trace that folds. Use `fit_surface` for scattered triples or a matrix with entry `z[i,j]` at `(x[i],y[j])`.

Use `fit_histospline` for successive cell means. Check the total and, when all cell means are intended to match, each cell separately. This example uses edges in metres and mean depths in metres. Each area is in square metres.

```julia
using ApproximatingSplines
e = [0., 0.5, 1., 2., 4.]
m = [1., 2., 3., 4.]
s = fit_histospline(e, m)
areas = [integral(s, a, b) for (a, b) in zip(e, e[2:end])]
@assert areas ≈ m .* diff(e)
@assert integral(s, first(e), last(e)) ≈ 12.5
```

For rectangular cells supply two edge vectors. Rows run along the first coordinate. The default preserves measured volume even with smoothing. For a missing measurement supply a finite placeholder, zero weight and `preserve=false` when the volume is unknown. Choose fewer intervals or smoothing to determine the missing information.

```julia
using ApproximatingSplines
east, north = [0., 1., 3.], [0., 1., 2.]
depth = [1. 2.; 3. 4.]
bed = fit_histospline(east, north, depth; degree=1)
@assert cell_means(bed, east, north) ≈ depth
@assert integral(bed, 0, 3, 0, 2) ≈ 17
```

## Interpret uncertainty

Use `confidence_band(s, (0,4); sigma=0.1, covariance=:sampling)` to include the survey error in a measured area. Use `:conditional` when the total is known independently. With fixed pins and unpenalised least squares, `:hc2` estimates the unequal variances of independent errors. It rejects near-unit leverages. For independent envelope cases use `bootstrap_band` with `resampling=:pairs`. Sign flips distort an asymmetric target.

## Check the answer

Use `Float64` first and `Float32` only after comparing the quantities of interest. For a sensitive slope or nearly coincident roots repeat the fit with `Double64` from DoubleFloats or with `BigFloat`. Form observations in the target type before fitting. Raising precision afterwards cannot recover digits lost in the data.

Inspect `diagnostics(s)`. Residuals are data minus fit in input order. Check `converged` on iterative fits. For deficient rank inspect repeated sites, weights and unsupported spans, then reduce the number of intervals or justify a penalty. The condition estimate is a lower estimate. Compare predictions under a change of precision or knot count. For an inverse call `spline_roots` first and check for flat intervals. A reported tangency can split under a small perturbation.
