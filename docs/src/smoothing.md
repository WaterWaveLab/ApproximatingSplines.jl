<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Choose knots and smoothing

Use generalised cross-validation to estimate prediction error when the noise scale is unknown. The following smooth readings contain the small oscillation from the gauge example without its isolated spike.

## Search a grid

[smooth](@example)

[Three candidates from the search show how penalisation changes prediction error and the effective number of coefficients. The legend gives span counts.](@drawing:smoothing)

The [scores and degrees of freedom](@data:smooth) cover every pair of span count and penalty in the search.

The search selects [spans](@number) spans. Compare a wider grid if the best choice falls on its edge. Supply `placement` (`:uniform`, `:quantile` or `:curvature`) to change how candidate breaks are placed, or supply a fixed `knots` vector to search penalties alone. The difference penalty of [Eilers1996](@cite), p. 91, Eq. (5), shrinks coefficient differences. The roughness penalty instead integrates squared physical derivatives as in [Wahba1990](@cite), Foreword, and [Wood2017](@cite), Section 5.3.4, with exact Gauss quadrature following [Dahlquist2008](@cite), Section 5.3.2. Rescale the penalty if you rescale the statistical weights. See [smooth](@manual) for units and [selection](@manual) for the selected-inverse leverages of [Duff2017](@cite), Section 15.7, and the leave-one-out deletion identity of [Wahba1990](@cite), Chapter 4, Theorem 4.2.1, and [Wood2017](@cite), Section 6.2.2. The GCV score follows [Golub1979](@cite), Eq. (1.4), BIC follows [Schwarz1978](@cite), p. 461, small-sample corrected AICc follows [Seber2003a](@cite), Section 12.3.3, pp. 408–409 (with effective degrees of freedom alongside the conditional AIC discussion of [Wood2017](@cite), Section 6.11, pp. 301–304), and discrepancy selection for a known noise scale follows [Engl1996](@cite), Section 4.3, Eq. (4.57).

```@docs
select_spline
```

## Refine a shelf break

[adaptive](@example)

Refinement targets residuals. Pruning bounds the subsequent change in height using the knot insertion map of [DeBoor2001](@cite), Chapter XI, pp. 136–137, independently of how small the initial error was. See [adapt](@manual) for the coefficient distance used to rank knots following [LYCHE1988](@cite), Sections 3 and 4.

```@docs
adaptive_spline
```
