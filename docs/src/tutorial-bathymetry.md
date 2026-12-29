<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial on conservative bathymetry transfer

Reconstruct a two-dimensional coastal bed from coarse unequal survey cells and scattered soundings, transfer it conservatively to a fine wave-model mesh, avoid uneven-knot bias, and check extended precision.

Start Julia as in [the first example](index.md) and run all five parts in order within one session. Only `ApproximatingSplines` and Julia’s standard `Random` module are needed. The complete program lives at `docs/examples/tut_bathymetry.jl` under `pkgdir(ApproximatingSplines)`. See [tutorial-bathymetry](@manual) for the printed edition, [surfaces](@manual) for tensor penalties and [transfer](@manual) for exact cell transfers.

## Verify a tilted plane on unequal cells

Begin with a flat sloping seabed `d(x, y) = 2.0 + 0.15 x + 0.08 y` metres over `[0, 10] × [0, 8]` m, partitioned into unequal rectangular survey cells. For any plane, the exact mean over a rectangle equals its value at the cell centre, the total water volume is `80 × d(5, 4) = 245.6` m³, the gradient is `(0.15, 0.08)` everywhere, the squared slope is `0.0289`, and the Laplacian vanishes identically.

[tut_bathymetry-1](@example)

Fitting a biquadratic histospline with [`fit_histospline`](@ref) combines area-matching spline reconstruction from [DeBoor2001](@cite), Chapter VIII, pp. 79–81, with the tensor-product space of [DeBoor2001](@cite), Chapter XVII, reproducing every unequal cell mean, total volume via [`integral`](@ref), constant [`gradient`](@ref), zero [`laplacian`](@ref) and [`slope_squared`](@ref) to working precision. Note that the first matrix index runs east (`x`) and the second runs north (`y`).

## Transfer a submerged shoal to a fine mesh

Consider a smooth coastal shoal on a sloping shelf, `d(x, y) = 4.0 − 1.2 sin(π x / 12) sin(π y / 8) + 0.05 x` m over `[0, 12] × [0, 8]` m, whose exact total volume is `412.8 − 460.8 / π² ≈ 366.1112` m³. Compute exact cell averages on a coarse unequal `8 × 6` survey grid, transfer the fitted histospline to a fine `24 × 16` wave-model mesh of half-metre square cells using [`cell_means`](@ref), and compare its slope at `(3, 4)` m with a [`fit_surface`](@ref) reconstruction from 144 scattered soundings.

[tut_bathymetry-2](@example)

[The synthetic survey and the finer grid show mean depth on a common scale. A shallow patch spans several unequal cells. Integrating the fitted surface over the new cells preserves the water volume.](@drawing:shoal_cells)

The transferred fine-mesh cells preserve the exact water volume to machine precision (within `2 × 10⁻¹³` m³). Both the cell-mean histospline (`−0.17198`) and the scattered-sounding surface (`−0.17194`) match the analytical eastward slope `−0.17214` at `(3, 4)` m closely. See [cells](@manual) and [Hiemstra2014](@cite), Eq. (47), for the integral basis rows.

## Trigger the uneven-knot and measured-area traps

Two subtle pitfalls appear as soon as smoothing and uncertainty enter an unequal survey. First, smooth the exact uneven-cell tilted plane from the first step using `lambda = 5.0` and the default second-order `penalty = :difference` of [Eilers1996](@cite), p. 91, Eq. (5). Because automatic histospline breaks follow unequal cell centres, linear functions do not have zero second B-spline coefficient differences, so the difference penalty bends a completely flat plane. Second, fit a smoothed one-dimensional cross-shore transect histospline with `sigma = 0.08` m and query the area uncertainty with the default `covariance = :conditional`, as in [Wood2017](@cite), Section 6.10.

[tut_bathymetry-3](@example)

Coefficient differences distort the flat plane by `0.2168` m, cut the eastward slope at `(4, 3)` m from `0.15` to `0.0964`, and invent a spurious curvature of `0.0095` m⁻¹. On the transect, conditioning on the preserved measured area reduces its reported standard error to roundoff (below `10⁻¹⁵` m² here), concealing the real survey noise in the total cross-section.

[Left: conservative transfer of a noisy 8 by 6 coastal shoal survey onto a fine 24 by 16 wave-model mesh using roughness smoothing. Right: cross-shore slice of a tilted plane on unequal cells smoothed with penalty 5; coefficient differences bend the plane while the second-derivative roughness penalty preserves it to machine precision.](@drawing:tut_bathymetry)

Download the [transferred fine-mesh cells](@data:tut_bathy_fine), the [uneven-knot plane profiles](@data:tut_bathy_plane) and the [coarse cell means](@data:tut_bathy_cells) as CSV files.

## Recover with roughness smoothing and sampling covariance

Switch the uneven-knot penalty to `penalty = :roughness` (order two), which integrates squared physical second derivatives as in [Wood2017](@cite), Sections 5.3.4 and 5.6.2, and therefore assigns zero penalty to any plane regardless of knot spacing. Apply the same roughness penalty (`lambda = 0.5` m²) to a noisy `8 × 6` shoal survey (`σ = 0.06` m), transfer conservatively to the `24 × 16` mesh, inspect [`laplacian`](@ref) and [`slope_squared`](@ref), and switch the one-dimensional transect band to `covariance = :sampling`.

[tut_bathymetry-4](@example)

[Successive eastward sections move north across the same fixed bed. Elevation is the negative of depth. Smoothing reduces the excursions near the edges of the noisy survey. The dotted curve shows the known bed.](@animation:shoal_sections)

Roughness smoothing restores the tilted plane on uneven knots to within `10⁻¹⁴` m even at `lambda = 5.0`. On the noisy shoal, roughness smoothing reduces interior gradient root mean square error from `0.1279` to `0.0463` while conserving the total measured volume on the fine mesh to machine precision. On the cross-shore transect, `covariance = :sampling` recovers the exact area standard error `0.4699` m², matching `0.08 √(Σ h_i²)`; if a basin volume were instead known independently of the cell survey, one would pass `preserve = false` with an explicit [`Area`](@ref) constraint. See [measured](@manual) and [shore](@manual) for the exact variance formula.

## Check nearshore curvature in extended precision

Coastal meshes often place tiny cells near the shoreline beside wide cells offshore. Consider a smooth quartic bed profile on graded knots spanning six orders of magnitude, from `10⁻⁶` m at the shore to `6` m offshore. Even when the banded triangular factor stays well conditioned, differentiating twice across a micrometre span divides roundoff by `10⁻¹²`. Because `ApproximatingSplines` computes in the promoted floating type of its inputs, passing `BigFloat` coordinates and values runs the entire calculation in extended precision with no extra packages.

[tut_bathymetry-5](@example)

Although the `Float64` factor has one-norm condition estimate `28.4`, computed by Algorithm 15.3 of [Higham2002](@cite), Section 15.3, its second-derivative error at `x = 5 × 10⁻⁷` m reaches `5.68 × 10⁻³` m⁻¹ (`log10` error `−2.2`). Repeating the identical call on `BigFloat` inputs returns `Spline{BigFloat}` and drops the curvature error by more than sixty orders of magnitude (`log10` error `−63.8`). See [calculus](@manual) for the coefficient differentiation recurrence of [DeBoor2001](@cite), Chapter X.

For real bathymetry, always project longitude and latitude into local Cartesian metres before computing [`gradient`](@ref), [`laplacian`](@ref) or [`slope_squared`](@ref) so both horizontal axes share one length unit. Remember that volume conservation on a coarse survey guarantees nothing about unresolved shoal slopes, use `penalty = :roughness` with order two whenever smoothing across unequal cells, distinguish measured totals (`preserve = true`, `covariance = :sampling`) from known totals (`preserve = false` with [`Area`](@ref)), and verify delicate high-order nearshore derivatives in `BigFloat` whenever span ratios span many decades.
