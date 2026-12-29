<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Read and repeat the examples

Start in the ApproximatingSplines directory. Clone [WaterWaveDocs](https://github.com/WaterWaveLab/WaterWaveDocs) beside this library or export `TOOL` with its absolute path. The build uses GNU Make, Julia 1.10 or later, Documenter 1.20.0, Pandoc 3.7.0.2 and Typst 0.15.1.

## Build the book and the pages

Prepare the documentation tool environment once per Julia version, instantiate this library, and build both editions locally.

```sh
julia --startup-file=no --project="${TOOL:-../WaterWaveDocs}" -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --project=. -e 'using Pkg; Pkg.instantiate()'
make docs
make check
```

Open `build/manual.pdf`, `build/index.html`, `build/index.md` or `build/llms.txt`. Each HTML page has a plain-text Markdown twin and a matching plain-text reading list. The build executes every program in `docs/examples` both independently and sequentially in a single Julia session, runs all Julia docstring doctests, compiles the Typst manual with `manual.typ`, and verifies every cross-reference, anchor, link and shared number or table.

## Repeat the measurements and figures

Run `make measure` before `make docs check` to regenerate all twenty-nine CSV tables in `docs/data` and redraw all twelve SVG figures in `docs/figures` from scratch. Redrawing the figures requires Python 3 with NumPy and Matplotlib and uses the bundled `docs/plots/house_style.py` module with zero external style dependencies.

```sh
make measure
make docs
make check
```

The saved tables in `docs/data` cover the synthetic gauge and Huber comparison (`gauge.csv`, `fits.csv`, `basis.csv`), smoothing selection (`smooth.csv`), cosine derivative refinement (`convergence.csv`), constrained low-water rating curve (`rating.csv`, `discharge.csv`), unequal-cell histospline profile and slope refinement (`cells.csv`, `profile.csv`, `survey.csv`), noisy beach smoothing (`shore.csv`, `slopes.csv`), folded curve and quadratic bed surface (`curve.csv`, `bed.csv`), conservative rectangular survey transfer and refinement (`source.csv`, `mapped.csv`, `raster.csv`), the USGS Noxubee River discharge curve (`noxubee.csv`, `river.csv`, `breaks.csv`), and the three worked five-act tutorials (`tut_gauge_samples.csv`, `tut_gauge_fits.csv`, `tut_gauge_se.csv`, `tut_rating_obs.csv`, `tut_rating_curves.csv`, `tut_bathy_cells.csv`, `tut_bathy_coarse_edges.csv`, `tut_bathy_fine.csv`, `tut_bathy_plane.csv`).
