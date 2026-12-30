<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Working with ApproximatingSplines

Keep numerical work in the promoted floating type of the input coordinates and values. Weights and controls convert to it. The only runtime dependency is `LinearAlgebra`. A periodic basis has one coefficient per span. An open basis has that many plus the degree. The first and last break delimit the fitted domain. The evaluation convention at a knot is the right limit except at the final endpoint.

## A quick check

A cell mean is an integral divided by the width. Check the total over the physical interval when changing any basis or boundary rule.

```julia
using ApproximatingSplines
edges = [0., 1., 2., 3., 5.]
means = [2., 3., 4., 5.]
bed = fit_histospline(edges, means)
@assert integral(bed, 0, 5) ≈ 19
@assert derivative(bed, 1, 0) ≈ bed(1)
@assert cell_means(bed, edges) ≈ means
```

## Verify changes

Use Julia 1.10 or later. From the repository root prepare the test environment once per Julia version and run all checks (including doctests, Aqua, ExplicitImports and all pasted examples).

```sh
julia --startup-file=no --project=test -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate()'
make test
make tutorials
julia --startup-file=no --project=. test/runtests.jl basis fitting selection grids hydraulics
julia --startup-file=no --project=test/plots -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate()'
julia --startup-file=no --project=test/plots test/plots/runtests.jl
make measure docs check
```

Run each changed example alone and in reading order. The four worked five-act tutorials live in `docs/examples/tut_gauge.jl`, `docs/examples/tut_rating.jl`, `docs/examples/tut_bathymetry.jl` and `docs/examples/tut_overturning_curve.jl`, paired with `docs/src/tutorial-*.md` and `docs/manual/tutorials.typ`. A change to a measured number must come from `docs/measure.jl`. The shared documentation tool checks Julia help, both versions of each page and the page numbers in the manual. Regenerate the diagrams with Python 3, NumPy, Matplotlib and the bundled `docs/plots/house_style.py` module.

Compare the banded factor with an independent dense problem. Check both signs of an integral, a crossing at a knot, an exactly flat interval, the closing seam and a rank failure. A synthetic perturbation must be identified as such. Keep the published hydraulic data separate from synthetic cases and preserve their units and source locators. Do not use or translate any legacy implementation.

For grids, check both axis orders, directional penalties and total volume after transfer to unequal cells. For sampling errors, perturb one observation at a time and compare with the fitted response. Distinguish a fixed integral from a total calculated from noisy cell means.
