<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# ApproximatingSplines.jl

A wave gauge records heights at particular instants. The crest can fall between two readings. Fit a piecewise polynomial to the observations and use that same curve for the crest time, water level, slope and area.

![Synthetic wave heights, a spike and two fitted curves.](docs/figures/gauge.svg)

The [mathematical manual](https://waterwavelab.org/docs/ApproximatingSplines/manual.pdf) derives the Cox–de Boor basis, banded QR factorisation, smoothing scores, active-set shape projection, robust losses, Bernstein root isolation, uncertainty bands and conservative grid transfers. The [online pages](https://waterwavelab.org/docs/ApproximatingSplines/) provide searchable examples, data tables and plain-text copies.

## Install

Use Julia 1.10 or later. Start Julia in any folder and paste these lines once.

```julia
using Pkg
Pkg.activate("WaterWaveLab"; shared = true)
Pkg.add("ApproximatingSplines")
```

From then on start Julia with `julia --project=@WaterWaveLab`. The library depends only on the standard library `LinearAlgebra`. Sibling WaterWaveLab libraries not yet in `General` are available by also adding `https://github.com/WaterWaveLab/WaterWaveRegistry.git`.

## Find a crest

Time is in seconds and height in metres. A quadratic arch reaches the same level twice. The top is a single contact.

```julia
using ApproximatingSplines
times = collect(0.0:0.25:4.0)
heights = @. 1 - (times - 2)^2 / 4
crest = fit_spline(times, heights; degree=2, intervals=1)
crossings = spline_roots(crest, 0.75)
peak = only(turning_points(crest).maxima)
@assert crossings.points ≈ [1, 3]
@assert peak ≈ invert(crest, 1) ≈ 2
@assert integral(crest, 0, 4) ≈ 8/3
```

## Choose a fit

Use `fit_spline` for point readings. Supply `weights` as multipliers of squared residuals and `knots` as increasing breaks including both endpoints. A fixed set of knots gives one linear least-squares problem. The penalty `:difference` acts on coefficients and `:roughness` acts on a physical derivative. Use `select_spline` for an explicit grid of candidate smoothings (over uniform, quantile, curvature or fixed knots) or `adaptive_spline` to concentrate knots where a curve changes rapidly. For outliers, start with `loss=:huber` and a known measurement `scale`. Check `diagnostics(s).converged`. A shape restriction such as `shape=(:nonnegative,:increasing)` acts on the whole fitted interval.

Use `fit_curve` when a profile turns back and `fit_surface` for point soundings in two horizontal coordinates. Outside the fitted interval a nonperiodic spline raises a domain error. A periodic one wraps. Call `s.(x)` for a vector of sites. With `Makie` loaded use `lines(s)` for a spline or curve and `surface(bed)`, `heatmap(bed)`, `contour(bed)`, `contourf(bed)` or `wireframe(bed)` for a surface. The `RecipesBase` extension provides corresponding path and surface recipes.

## Move a depth survey to another grid

Use `fit_histospline` when each measurement is a mean over an interval or rectangle. Here the first index runs east. The survey covers a rectangle three metres by two metres. Change the cell widths and check the volume in cubic metres.

```julia
using ApproximatingSplines
east, north = [0., 1., 3.], [0., 1., 2.]
depth = [1. 2.; 3. 4.]
bed = fit_histospline(east, north, depth; degree=1)
@assert cell_means(bed, east, north) ≈ depth
fine = cell_means(bed, 0:0.5:3, 0:0.5:2)
@assert 0.25sum(fine) ≈ integral(bed, 0, 3, 0, 2) ≈ 17
```

A smoothed fit can move individual means while keeping their measured total. The [survey examples](https://waterwavelab.org/docs/ApproximatingSplines/geometry.html) compare grids and check the resulting slopes. Unequal cells can produce uneven automatic knots. With degree at least two on each smoothed axis, use `penalty=:roughness` with order two to preserve linear trends. The degree-one example above uses no smoothing.

For a profile, `confidence_band` treats prescribed quantities as fixed by default. Use `covariance=:sampling` when repeating the observations also changes the measured total. The [uncertainty guide](https://waterwavelab.org/docs/ApproximatingSplines/levels.html) distinguishes instrument precision from other weights. For an envelope, `bootstrap_band` can resample complete observations with `resampling=:pairs`.

## The manual

The [online documentation](https://waterwavelab.org/docs/ApproximatingSplines/) and [mathematical manual](https://waterwavelab.org/docs/ApproximatingSplines/manual.pdf) (built from [docs/manual/manual.typ](docs/manual/manual.typ)) share measured tables, figures and [runnable examples](docs/examples). See [docs/README.md](docs/README.md) for the exact commands to build `docs/build/manual.pdf` and the searchable web pages (`make docs check`) and to repeat every experiment and figure (`make measure`).

## Checks and licence

The [working notes](AGENTS.md) give the test commands and numerical conventions, and the [validation guide](VALIDATION.md) lists reproducible numerical targets. To run the full test suite from this directory with Julia 1.10 or later, run:

```sh
julia --project=. -e 'using Pkg; Pkg.test()'
```

Dr. Denys Dutykh releases ApproximatingSplines under the [GNU Affero General Public License, version 3 only](LICENSE), free for academic, educational, open-source and non-commercial research use. Organizations wishing to embed or deploy this library inside proprietary commercial software or cloud services without `AGPL-3.0-only` source-disclosure obligations may request a commercial licence through Eudaemonic Enterprises Inc., as described in [COMMERCIAL.md](COMMERCIAL.md). See [SUPPORT.md](SUPPORT.md) for voluntary support, [CITATION.cff](CITATION.cff) for citation details and [CONTRIBUTORS.md](CONTRIBUTORS.md) for acknowledgements.
