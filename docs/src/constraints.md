<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Preserve physical information

Pin the discharge at the origin and require it to grow with stage, following the monotone rating-curve setting of [Fenton2018](@cite), Section 3. The following synthetic measurements include a negative discharge at low water. The fitted rating curve remains nonnegative over the entire interval.

## Impose a shape

[rating](@example)

[The low-stage portion shows the free cubic turning between readings. Its constrained counterpart starts at zero and never decreases.](@drawing:rating)

Compare the [observations](@data:rating) with [both fitted discharges](@data:discharge).

Coefficient inequalities give sufficient conditions on the curve through the nonnegativity, derivative and variation-diminishing properties of the B-spline basis in [DeBoor2001](@cite), Chapter X, Eq. (12), and Chapter XI, pp. 141–142. A true nonnegative spline may have a negative coefficient. In triangular coordinates the constrained problem reduces to least-distance projection following [Lawson1995](@cite), Chapters 20 and 23, with KKT optimality conditions as in [Nocedal2006](@cite), Section 16.4, pp. 464–465, solved by dual active-set updates following [Andrei2022](@cite), Section 13.2, Algorithm 13.8. See [shape](@manual) for the derivative test on unequal spans and [projection](@manual) for the active-set calculation.

## Pin a value or an integral

Pass a single condition or a tuple as `constraints`. Use the same datum and units as the observations. A periodic function cannot be strictly increasing. Only a nonnegative shape restriction is offered on a cycle.

```@docs
ValueAt
SlopeAt
Area
LinearConstraint
```
