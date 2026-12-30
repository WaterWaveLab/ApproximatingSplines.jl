<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Choose a cell, a curve or a surface

A depth averaged over a cell, two coordinates on an overturning profile and a sounding at a horizontal position each call for a different observation equation.

## Keep a cross-sectional area

[cells](@example)

[Each rectangle has the same area as the integral of the spline over its cell. The unequal widths enter the calculation.](@drawing:cells)

Compare the [edges and cell means](@data:cells) with the [fitted depths](@data:profile).

A coarser fit can redistribute the area between cells. See [cells](@manual) for the rows of exact cell means, [DeBoor2001](@cite), Chapter VIII, pp. 79–81, for area-matching spline reconstruction, and [Hiemstra2014](@cite), Eq. (47), for the interpolation of integrals. To distinguish measured and prescribed areas see [area uncertainty](levels.md).

Automatic knots can have unequal spacing because they come from the cell centres. When smoothing, second differences of the coefficients as in [Eilers1996](@cite), p. 91, Eq. (5), can then bend a straight profile. To retain straight profiles use `penalty=:roughness, order=2` with degree at least two, following [Wood2017](@cite), Section 5.3.4. The derivative order cannot exceed the degree on a smoothed axis. For example, with `degree=(2,1)` choose `lambda=(1,0)` to penalise the second derivative only along the first axis. With lengths in metres and dimensionless weights, this second-derivative roughness penalty strength has units of square metres in two dimensions (or cubic metres on a one-dimensional profile).

```@docs
fit_histospline
```

## Check the reconstructed slope

Use cell means of a known sinusoidal depth on an unequal mesh. The table gives maximum depth and slope errors at 8,193 sites and the maximum error in the area of any cell. See [survey](@manual) for the mesh and exact depth.

[unequal](@example)

[survey](@table)

The [unrounded errors](@data:survey) include area differences close to the working precision.

## Choose smoothing on a noisy beach

The true beach has constant slope 0.4. Pin zero depth at the shoreline, keep the measured area and try five penalties on the integrated squared second derivative. Choose the one whose weighted residual sum of squares comes closest to the expected squared noise, applying the discrepancy principle of [Engl1996](@cite), Section 4.3, Eq. (4.57). See [shore](@manual) for the assumptions and [measured](@manual) for the uncertainty of a measured area.

[shore](@example)

[The eight changes of mean depth cancel in the total area. The filled dot marks the chosen slope estimate. Each vertical bar gives one sampling standard error, with the penalty treated as fixed. The dashed line is the known slope.](@drawing:shore)

Compare the [changes in mean depth](@data:shore) with the [residual sums, slopes and standard errors](@data:slopes). The largest penalty favours straight lines, which would be a poor assumption for a shelf break.

## Follow a fold

[curve](@example)

[Two points on the arc have the same horizontal position. A bed map assigns one depth to each pair of horizontal coordinates.](@drawing:geometry)

The files give [points along the folded profile](@data:curve) and [the full grid of fitted depths](@data:bed).

Use a common length unit on both axes. The parameter runs from zero to one and need not be proportional to physical time; chord-length parameterization follows [Farouki2008](@cite), Section 14.5.1, Eq. (14.20), and centripetal parameterization follows [DeBoor2001](@cite), Chapter XVI, p. 278, Eq. (21). See [curves](@manual) for closed contours. The [overturning crest tutorial](tutorial-overturning-curve.md) shows how to recover both heights at a fold and check the area inside a noisy contour.

```@docs
fit_curve
SplineCurve
```

## Evaluate a bed

[surface](@example)

Use `fit_surface` for point soundings. The first index of a gridded depth matrix belongs to the first coordinate. For scattered soundings pass three equal-length vectors. The tensor-product spline space follows [DeBoor2001](@cite), Chapter XVII, pp. 293–301, and see [surfaces](@manual) for tensor derivatives and the two directional penalties of [Wood2017](@cite), Section 5.6.2, pp. 229–232. Coefficient differences can bend a plane on uneven knots. To retain a plane, choose `penalty=:roughness, order=2` following [Wood2017](@cite), Section 5.3.4.

```@docs
fit_surface
SplineSurface
gradient
hessian
laplacian
slope_squared
```

## Transfer cell means to a different grid

Start with an 8 × 6 survey of a synthetic shoal in metres. The edges of each cell specify the rectangle over which depth was averaged. Fit those averages, then integrate the same surface over 20 × 15 new cells. Both grids cover the full rectangle and give a volume of 36 m³.

[raster](@example)

[The unequal survey cells and the new square cells have the same total volume. Both maps show a shoal to the west and deeper water to the east on a common depth scale.](@drawing:raster)

Compare the [survey cells](@data:source) with the [transferred means](@data:mapped). Use `integral(bed, xa, xb, ya, yb)` for a single rectangle. On a complete equally weighted grid the separable cell-mean rows of [Hiemstra2014](@cite), Eq. (47), factor by sequential thin QR reductions following [Lawson1995](@cite), Chapter 27, and [Bjorck2004](@cite), Section 9.1. The default `preserve=true` keeps the total over the survey, including any zero-weight cells, with or without smoothing. Use `preserve=false` when those cells have unknown depths. The fit still requires finite placeholders and enough information to determine every coefficient.

## How much detail survives the transfer?

Refine the input survey while keeping the 20 × 15 target grid fixed. Each row gives the largest target mean error, the largest gradient error on a 129 × 97 mesh and the absolute volume error. See [raster](@manual) and [transfer](@manual) for the equations, mesh and calculation.

[raster](@table)

The [unrounded errors](@data:raster) show how the slope improves even when the total already agrees to rounding accuracy. Transfer to a finer grid gives no independent evidence for new detail.

```@docs
cell_means
```

## Draw the results

With Makie loaded use `lines(arc)` for a spline or curve and `surface(bed)`, `heatmap(bed)`, `contour(bed)`, `contourf(bed)` or `wireframe(bed)` for a surface. A plotting package using RecipesBase can draw either fit with `plot`. Each span is divided into sixteen steps. See [drawing-tools](@manual) for the grid and its limits.
