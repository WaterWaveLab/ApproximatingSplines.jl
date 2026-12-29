<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Verify a fit

Check the meaning of a measurement before comparing errors. The integrals of a reconstructed bed can agree with every cell mean even when the slope is poorly resolved. All programs here run from the library directory, and the [test instructions](AGENTS.md) cover the optional plotting environment.

## A reference calculation

Give time in seconds and height in metres. The polynomial `s(t) = 1 − (t − 2)²/4` belongs to the space of quadratics on one span. It has two crossings of 0.75 m and just one contact with 1 m. The signed integral is 8/3 metre seconds. The following check also measures the maximum value error at 201 sites between zero and four seconds.

```julia
using ApproximatingSplines
t = collect(0.0:0.25:4.0)
signal(t) = 1 - (t - 2)^2 / 4
s = fit_spline(t, signal.(t); degree=2, intervals=1)
grid = range(0, 4; length=201)
err = maximum(abs(s(u) - signal(u)) for u in grid)
@assert err < 1e-13
@assert spline_roots(s, 0.75).points ≈ [1, 3]
@assert invert(s, 1) ≈ 2
@assert abs(integral(s, 0, 4) - 8/3) < 1e-13
println((max_error_m=err, crest_s=only(turning_points(s).maxima)))
```

## Reproduce the measurements

Run `julia --project=. test/runtests.jl basis fitting selection queries losses geometry grids hydraulics` for the independent checks that need only Julia. Run `make measure docs check` to regenerate the tables and figures and execute the short examples separately and in sequence. The profiles use 8,193 comparison sites. The rectangular survey checks 20 × 15 transferred means and gradients on a separate 129 × 97 mesh.

| Experiment | Quantity to check | Reference or tolerance |
|---|---|---|
| [Synthetic gauge](docs/examples/gauge.jl) | Crest time after one injected spike | Ordinary 1.9241 s and Huber 1.9970 s, rounded to four decimals |
| [Smooth cosine](docs/data/convergence.csv) | Maximum errors with 128 cubic spans | Height below 9 × 10⁻⁹ m, first derivative below 2 × 10⁻⁶ m/s and second derivative below 7 × 10⁻⁴ m/s² |
| [Unequal cells](docs/data/survey.csv) | Absolute area errors in individual cells | Below 10⁻¹² m² at all four resolutions |
| [Noisy shoreline](docs/data/slopes.csv) | Slope at 2 m and its sampling standard error | Within 10⁻⁴ of 0.3806 and 0.0789 at penalty 0.01 m³ |
| [Rectangular cells](docs/data/raster.csv) | Total volume after transfer from four surveys | Within 5 × 10⁻¹³ m³ of 36 m³ |
| [Noxubee River](test/hydraulics.jl) | Sum of squared residuals in square-root discharge | Within 0.0001 of 13.2350 m³/s |
| [Rough pipes](test/hydraulics.jl) | Root mean square error against inverse grain Reynolds number | Within 0.0001 of 0.0336 |
| [Drag-crisis transition](test/hydraulics.jl) | Root mean square error for 20 equal-count spans | Below 0.006 (against above 0.01 for uniform spans) |
| [Adaptive drag crisis](test/hydraulic_regression.jl) | Root mean square error after pruning | Below 0.001 with a uniform change bound of 0.01 |
| [Onset of motion](test/hydraulics.jl) | Third lower fit at zero relative protrusion | Within 0.0003 of 0.1003 |

The [observation notes](test/fixtures/README.md) document the public-domain USGS and NACA sources, the factual measurements of Fenton and Abbott (1977) and the analytical drag-crisis curve. The river, pipe and drag-crisis comparisons include an independent fit in truncated powers by singular value decomposition. The [hydraulic regression tests](test/hydraulic_regression.jl) also compare all 101 river deletions with the fixed-knot score, solve the shape optimality equations, and check the uncertainty under age weighting. The resampling tests check numerical results and reproducibility. They do not establish coverage for field data.

The [grid checks](test/grids.jl) use elementary polynomial moments, dense equality-constrained fits and integrated roughness matrices. The [uncertainty checks](test/selection.jl) propagate independent changes to each cell mean, including the resulting change in the total, and verify type stability across evaluation, calculus, root queries, bands and grid transfers.
