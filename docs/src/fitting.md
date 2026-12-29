<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Fit point measurements

A regression spline can accommodate several readings at the same position. Sort the knots, keep repeated readings, and give an observation with twice the precision twice the weight. Here precision means inverse variance.

## Choose a space

The degree is `degree` and the number of spans is `intervals`. Supply `knots` including both limits instead to specify the breaks. Each open fit has the sum of the degree and the span count as its number of coefficients. Periodic fits identify the matching ends through the derivative one below the degree. The input coordinates and values determine the working floating type. Convert both to `BigFloat` before fitting when extra precision is needed.

Automatic limits include every supplied coordinate. A zero weight drops the observation from the objective while retaining its position in the domain. Remove these rows first if they should also have no effect on the limits.

[Four neighbouring cubic basis functions have support on four spans each. The fitted curve is their weighted sum together with the other translates and the end functions.](@drawing:basis)

The [basis values](@data:basis) use the same times as the fitted heights.

The B-spline construction follows [DeBoor2001](@cite), Chapters IX to XI, and the approximating-spline formulation of [Fenton2018](@cite), pp. 752–753. The weighted least-squares system is reduced sequentially in banded form by Givens rotations following [Lawson1995](@cite), Chapter 27, [Bjorck2004](@cite), Section 9.1, and [Higham2002](@cite), Section 19.6, with a one-norm condition estimate from [Higham2002](@cite), Section 15.3, Algorithm 15.3. See [space](@manual) for the basis and [solution](@manual) for the weighted solve. The degree and the knots describe the fitted space. Only choose as many coefficients as observations for interpolation when the collocation matrix has full rank under the Schoenberg–Whitney condition of [DeBoor2001](@cite), Chapter XIII, Theorem (2).

```@docs
fit_spline
Spline
```

## Differentiate and integrate

The following maximum errors were measured on a separate mesh of 8,193 times. The unperturbed cosine over four seconds was fitted by unpenalised cubics with 12 equal sampling steps per span. Differentiating twice costs two observed powers of the span width.

[convergence](@table)

Download the [unrounded errors](@data:convergence) to compare successive meshes.

The table gives sampled maxima. Exact spline differentiation and antiderivatives follow [DeBoor2001](@cite), Chapter X, Eq. (12) and p. 127, Eqs. (31) and (32); see [calculus](@manual) for the differentiated basis, the antiderivative and the refinement experiment. Short intervals use Gaussian quadrature as in [Dahlquist2008](@cite), Section 5.3.

```@docs
derivative
integral
diagnostics
SplineDiagnostics
```
