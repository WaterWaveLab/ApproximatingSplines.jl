<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Read levels, turns and uncertainty

An inverse can have two answers, one at a tangency, or a continuum on a flat part of a curve. First inspect the level set. Use scalar inversion only if the level has a unique preimage.

## Crossings of a crest

[levels](@example)

Each polynomial span is converted to Bernstein form and evaluated with the de Casteljau algorithm following [Farouki2008](@cite), Sections 11.2, 11.6 and 11.8, while the square-root sensitivity of a double contact follows [Farouki2008](@cite), Section 12.4.2, Eq. (12.34). See [levels](@manual) for the local polynomials and [tolerance](@manual) for the limits near a multiple root. An endpoint maximum requires a separate comparison of the two end values with the interior candidates.

```@docs
spline_roots
invert
turning_points
inflections
```

## Distinguish an estimate from another reading

[bands](@example)

The new reading carries independent instrument error as well as the uncertainty of the fitted line. Under smoothing, the default `:conditional` band uses the Bayesian posterior covariance of [Wahba1990](@cite), Section 5.1, and [Wood2017](@cite), Section 6.10, Eq. (6.26), whereas `:sampling` computes the frequentist sampling covariance at fixed penalty. See [uncertainty](@manual) for the covariance convention and the assumptions behind the bands.

These bands apply to one-dimensional linear fits. In `confidence_band(s, (a,b))` the pair gives the limits of a profile integral. For nonlinear point fits use [resampling](losses.md) following [Efron2016](@cite), Section 11.2, and [Davison1997](@cite), pp. 264 and 271–272. For shape-constrained cell means, repeat the survey fit on the same edges with perturbations drawn from the measurement error model.

For independent errors of unknown unequal variances, `covariance=:hc2` estimates the noise at each site from its residual. Use this option with unpenalised least squares and fixed constraints, for example when weights measure the age of a reading. A leverage close to one leaves too little information for the correction. See [resampling](@manual) for the weighted formula, which computes the leverage-adjusted heteroskedasticity-consistent sandwich variance of MacKinnon and White as presented in [Ghysels2018](@cite), Section 2.3, p. 64, Eq. (2.3.1); for a straight-line slope see [Davison1997](@cite), pp. 259–260, Eq. (6.9) and the correction following Eq. (6.14).

## Is the area known or measured?

Suppose three independent depth measurements have standard deviation 0.1 m. Conditioning on their measured area makes its standard error zero. Repeating the survey with the same noise gives an area standard error of about 0.245 m². Use `covariance=:sampling` to propagate this variation. For a smoothed curve this option measures the fluctuation of the fitted quantity around its expectation with all tuning choices held fixed.

[area_noise](@example)

For an independently known area, use `preserve=false` and supply `constraints=Area(0,4,8)`. This replaces the measured total from the cell-mean rows of [Hiemstra2014](@cite), Eq. (47), and keeps the prescribed area fixed under both calculations. See [measured](@manual) for the contribution from the cell widths and [geometry](geometry.md) for the fitting example.

```@docs
confidence_band
```
