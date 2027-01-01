<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Changelog

## 0.1.3

- Update `README.md` installation instructions for Julia's `General` registry and link documentation and examples to the rendered pages on `https://waterwavelab.org/docs/ApproximatingSplines/`.
- Collect Linux stable test coverage with Codecov upload in automated GitHub checks.

## 0.1.2

- Add a fourth five-act worked tutorial (`tutorial-overturning-curve`, synchronized between the online documentation and the Typst manual) teaching parametric overturning wave crests and closed coastal contours with `fit_curve`, contrasting chord-length versus centripetal parameterization, verifying `C²` seam closure and Green's theorem enclosed area, and adding two static vector illustrations (`overturning_fold` and `closed_contour_fit`) plus a synchronized 46-frame animation (`overturning_crest`).

## 0.1.1

- Add three new static SVG illustrations (`gauge_cycle`, `rating_datum`, and `shoal_cells`) and three synchronized animations (`gauge_spike`, `rating_stages`, and `shoal_sections`) as looping GIFs for the online documentation paired with static multi-panel key-frame SVG montages in the Typst manual across all three tutorials (`tutorial-gauge`, `tutorial-rating`, and `tutorial-bathymetry`).

## 0.1.0

- Fit open and periodic B-splines of arbitrary degree `p ⩾ 1` to unordered, repeated and unevenly weighted point observations with `fit_spline`, using banded Givens QR factorisation in generic scalar precision (`Float32`, `Float64`, `Double64`, `BigFloat`) with `LinearAlgebra` as the sole runtime dependency.
- Evaluate exact analytical derivatives and signed integrals with `derivative` and `integral`, and inspect input-ordered residuals, weighted sum of squares, smoother leverages, effective degrees of freedom, one-norm condition estimate, knot spans and convergence status with `diagnostics`.
- Select smoothing penalties and interval counts automatically over finite candidate grids using generalised cross-validation (`:gcv`), fixed-knot leave-one-out (`:loocv`), corrected Akaike (`:aicc`), Bayesian (`:bic`) and Morozov discrepancy (`:morozov`) criteria with `select_spline`, supporting uniform, quantile, curvature and fixed-knot grids.
- Adapt knots locally by residual-driven midpoint refinement and backward Lyche–Mørken pruning under a uniform change bound with `adaptive_spline`.
- Impose exact linear equalities (`ValueAt`, `SlopeAt`, `Area`, `LinearConstraint`) and sufficient shape constraints (`:nonnegative`, `:increasing`, `:decreasing`, `:convex`, `:concave`) through active-set projection in triangular coordinates.
- Resist outliers and estimate upper or lower envelopes with Huber, Tukey biweight, `L¹`, quantile, expectile and repeated-peeling fits via `fit_spline` and `fit_envelope`, distinguishing case weights from inverse-variance precision weights.
- Locate all crossings, tangencies, flat intervals, unique inverses, crests, troughs and inflections span by span in Bernstein coordinates with `spline_roots`, `invert`, `turning_points` and `inflections`.
- Compute pointwise confidence and prediction bands for values, derivatives and integrals with `confidence_band` (supporting `:conditional`, repeated-survey `:sampling` and leverage-adjusted `:hc2` variance estimates) and percentile resampling intervals with `bootstrap_band` (`:residual`, `:wild` and `:pairs`).
- Fit open and closed parametric plane curves with `fit_curve`, scattered or gridded two-dimensional tensor-product surfaces with `fit_surface` (providing `gradient`, `hessian`, `laplacian` and `slope_squared`), and area- or volume-preserving one- and two-dimensional cell-average reconstructions and conservative grid transfers with `fit_histospline` and `cell_means`.
- Supply optional plotting extensions for `Makie` (`lines`, `surface`, `heatmap`, `contour`, `contourf`, `wireframe`) and `RecipesBase` (`plot`) without adding runtime dependencies, together with a complete Typst mathematical manual and matching searchable web pages under `AGPL-3.0-only` (with an optional commercial licence via EE Inc).
