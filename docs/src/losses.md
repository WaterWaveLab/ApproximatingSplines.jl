<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Resist outliers and estimate envelopes

A large observation can mean a sensor fault or a rare event. Choose the loss according to the quantity you want to measure.

## Reduce the pull of a spike

A line through the clean observations has intercept 20 cm. One faulty central reading lifts that estimate. Here clipping limits the score to two centimetres.

[outliers](@example)

The Huber M-estimator, median absolute deviation scale and iteratively reweighted least squares follow [Huber2009](@cite), Sections 4.5, 5.2 and 7.8.3, while the Huber and Tukey biweight scores, normal-efficiency tuning tables (compare Tables 2.3 and 2.4, with library defaults 1.345 and 4.685) and pilot scale follow [Maronna2019](@cite), pp. 26–31, 100 and 104. Use the `loss` keyword of [`fit_spline`](@ref). The default case weights multiply each loss. Use `weighting=:precision` for Huber or Tukey when the weights represent inverse error variances. Give `scale` in units of the residual multiplied by the square root of its weight. For known standard deviations and weights equal to their inverse squares, use `scale=1`. Check convergence, especially for Tukey weights, which can remove all support on a span. See [resistance](@manual) for the scale estimate, loss functions and stopping tests.

## Estimate a lower curve

[envelope](@example)

See [Wuthrich2023](@cite), p. 202, Eq. (5.81), for quantiles and [Yang2018](@cite), p. 27, Eq. (3), for expectiles. Quantiles count the probability on either side of the curve and are solved by a primal-dual interior-point linearisation following [Nocedal2006](@cite), Section 14.1. Expectiles also respond to the distance of the observation from the curve. Peeling discards points successively, as used for lower entrainment envelopes in [Fenton1977](@cite), Figure 5. The reported residuals include every observation and `rss` counts only survivors. None of these procedures guarantees a bound on every observation. See [envelopes](@manual) for the objectives and the role of the endpoints.

For independent cases, use `resampling=:pairs` to resample whole observations on fixed knots. A symmetric sign flip changes the target of an asymmetric envelope. Percentile intervals and the choice among pairs, residual and wild resampling follow [Efron2016](@cite), Section 11.2, and [Davison1997](@cite), pp. 264 and 271–272. See [resampling](@manual) for the choice between pairs and fixed-site procedures, and the conditions for leverage adjustment.

```@docs
fit_envelope
bootstrap_band
```
