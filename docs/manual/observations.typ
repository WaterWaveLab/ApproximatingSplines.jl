// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#pagebreak()
= When does the curve reach a level? <levels>

A horizontal line can cut a wave twice, touch its crest or coincide with an entire plateau. Sampling the fitted spline on a finer grid can still miss a tangency. One can instead isolate every solution in exact arithmetic by working on the individual polynomial pieces.

On a span $[a,b]$ set $u=(x-a)/(b-a)$. For the value or a continuous derivative subtract the desired level and write the residual in Bernstein form of degree $d$,
$ P(u)=sum_(j=0)^d b_j binom(d,j) u^j (1-u)^(d-j), $ <bernstein>
following @Farouki2008, Section 11.2, pp. 252–254, Eqs. (11.4) to (11.6). The coefficients follow from the same affine combinations as the basis recursion. In detail, write each affine factor as $(1-u)α+u β$ with its two endpoint values. Multiplying Bernstein term $j$ of degree $m-1$ distributes its coefficient to indices $j$ and $j+1$ of degree $m$ with factors $α(m-j)/m$ and $β(j+1)/m$. The binomial coefficients give these ratios directly.

The basis in @bernstein is nonnegative and sums to one. Thus coefficients strictly on one side of zero exclude a root. If they all vanish the whole span belongs to the level set. Otherwise the derivative has coefficients $d(b_(j+1)-b_j)$. Find its roots recursively and add the two endpoints. Between consecutive entries the derivative has fixed sign, so a sign change of the residual brackets exactly one root. Test the entries themselves for tangencies. A constant residual ends the recursion. Evaluating the Bernstein polynomial by the de Casteljau algorithm and bisecting on the monotone arcs completes the search, as in @Farouki2008, Section 11.6, pp. 256–258, and Section 11.8, pp. 259–260.

Adjacent flat spans are joined, and shared knots appear only once. A descending pair of endpoints marks a periodic interval crossing the seam. The call `invert` requires one isolated solution. For a crest look for a change from positive slope to negative slope. Include corners, and report a flat maximum if the signs are separated by a plateau. Apply the same sign test to second derivatives for inflections, including jumps between quadratic pieces. Open endpoints require a separate comparison for a global extremum.

== How close is close enough? <tolerance>

The residual test adds an absolute tolerance in the queried units to a relative tolerance times a local scale. Start with absolute coefficients, propagate sums in place of differences through @slopes and take the largest active result or the absolute level, whichever is larger. Shared knots take the smaller neighbouring tolerance. The defaults are zero and $32 ε$. A double contact modelled by $P(u)=(u-u_0)^2-δ$ can split into two crossings a distance $2 sqrt(δ)$ apart or disappear as $δ$ changes sign, illustrating the general $ε^(1/m)$ conditioning of an $m$-fold root in @Farouki2008, Section 12.4.2, p. 277, Eq. (12.34). A numerical contact within tolerance is therefore sensitive to both rounding and measurement error.

#pagebreak()
== Uncertainty in a mean and in a new reading <uncertainty>

Six independent height readings have known standard deviation 0.1 m. At their mean abscissa, the fitted straight line is just their average. A new reading at that location carries the uncertainty of the line and its own instrument error.

#example("bands")

For a fixed linear fit let the errors be independent with variance $σ^2/w_i$ at positive weights. Express a value, derivative or integral as $l^T c$. Recall $S=(R^T R)^(-1)$, the orthonormal constraint directions $V$ and $U=R^(-1)V$ from @trace. The variance used by the library is
$ σ^2 l^T (S-U U^T) l = σ^2 norm((I-V V^T) R^(-T)l)^2. $ <covariance>
With zero penalty this follows by projecting noise of covariance $σ^2 I$ onto the free directions. Pinned quantities have zero variance. With smoothing, a Gaussian density proportional to the exponential of minus @objective divided by $2 σ^2$ has this covariance on the equality plane, matching the Bayesian posterior covariance of @Wahba1990, Section 5.1, p. 67, and @Wood2017, Section 6.10, pp. 293–295, Eq. (6.26). Indeed its exponent there reduces to a constant minus squared triangular distance divided by $2 σ^2$.

How much would the penalised estimate change in a repeat experiment? Put $K=S-U U^T$. A perturbation of the readings by $δ y$ changes the coefficients by $K B^T W δ y$ for fixed constraints. Its frequentist sampling covariance is therefore $σ^2 K B^T W B K$, as in @Wood2017, Section 6.10.1, p. 294. Select `covariance=:sampling` for this calculation. The two answers agree without smoothing. Neither corrects smoothing bias.

The default uses @covariance with a normal multiplier of 1.96. Independent prediction noise adds its variance. The fallback $σ^2≈E/(n-d)$ is a residual estimate, approximate under smoothing. Supply the scale for a saturated fit. A measured total requires the adjustment in @measured.

=== Weights can have different meanings

One might give a recent river measurement greater weight because the channel has changed. Its instrument need be no more precise. The inverse-variance assumption above would treat a small weight on an old observation as evidence of greater measurement error. A residual estimate can help separate the two roles, provided observations are independent and the fitted mean is adequate.

#pagebreak()
== How much variation remains in a residual? <resampling>

An observation with leverage close to one can carry a large error yet have a tiny residual. To see why, consider unpenalised least squares with fixed equalities. On the weighted data the fit has a symmetric projection matrix $H$ with diagonal $h_i$. Under independent errors of variance $σ^2/w_i$ the covariance of the weighted residuals is
$ σ^2 (I-H)(I-H)^T = σ^2 (I-H). $
Thus the standard deviation of weighted residual $i$ is $σ sqrt(1-h_i)$. Dividing by this last square root corrects the loss of variance. A leverage of one leaves no information about the error at that site.

For independent errors with unknown, possibly different variances, use `covariance=:hc2`. The idea is to use the modified residual at each site to estimate its own error variance. With the same fixed equalities and no penalty, set $a_i^T$ to row $i$ of $sqrt(W) B$ and $K=S-U U^T$ as in @uncertainty. The fitted quantity $l^T c$ responds to reading $i$ with coefficient $sqrt(w_i) a_i^T K l$. Substituting $r_i^2/(1-h_i)$ for the individual variance gives the estimate
$ sum_(w_i>0) w_i (a_i^T K l)^2 r_i^2/(1-h_i). $
This is the leverage-adjusted heteroskedasticity-consistent sandwich variance of MacKinnon and White as presented in the second estimator of @Ghysels2018, Section 2.3, p. 64, Eq. (2.3.1); for the leverage-adjusted residual variance of a straight-line slope, see @Davison1997, pp. 259–260, Eq. (6.9) and the correction following Eq. (6.14). The variance correction is exact under the proportional noise model above. For arbitrary variances it is an estimate sensitive to high leverage and model error. It cannot remove a temporal trend or account for serial dependence.

=== Resampling a curve or an envelope

For a bootstrap interval (#name("bootstrap_band")), refit synthetic samples and take interpolated percentiles point by point, following the percentile method in @Efron2016, Section 11.2, pp. 185–187. The residual option samples $sqrt(w_i) r_i$ with replacement, divides by the receiving square root weight and adds the result to the fitted value. It centres the pool for least squares and assumes exchangeable scaled errors. The wild option independently flips residual signs at each site. Use it for symmetric errors. Either option accepts `adjust_leverage=true` in the linear problem above. The code rejects this adjustment if $1-h_i lt.eq.slant sqrt(ε)$.

Sign flips can move a lower quantile below almost every observation. For independent cases, `resampling=:pairs` draws complete observations with replacement, carrying each weight along. The knots stay fixed and the sampled sites can change. Peeling uses pairs by default because moving interior residuals to protected endpoints can shift the fitted curve there. See @Davison1997, p. 264 and pp. 271–272, Algorithms 6.2 and 6.3. The asymmetric law in their Eq. (6.21) differs from a sign flip.

A resample can lose rank. The calculation stops on a failed or unconverged refit. The intervals give no simultaneous coverage or interval for the time of a maximum.

#pagebreak()
= Reconstruct a profile from cell averages <cells>

A survey may give average depth over successive cells. A point fit at the cell centres changes the interpretation of those measurements. Preserve their meaning by integrating each basis function over the cell.

#example("cells")

#drawing("cells",placement:none,caption:[Synthetic depth observations on seven unequal cells. The depth of each step times its width gives exactly the same area as the integral of the fitted polynomial pieces over that cell, up to rounding.]) <fig-cells>

For edges $a_i$ and widths $h_i=a_(i+1)-a_i>0$ replace every point row by
$ B_(i j)=1/h_i integral_(a_i)^(a_(i+1)) B_(j,p)(x) dif x. $
The fitted means are $B c$ by linearity of integration. Matching given integrals is called histopolation; see @DeBoor2001, Chapter VIII, pp. 79–81, for area-matching spline reconstruction of histograms, and @Hiemstra2014, p. 1460, Eq. (47). Dividing by the widths leaves the square interpolation problem unchanged. In least squares it specifies that errors are measured in mean depth.

With $n>p$ cells the default open spline uses $n-p$ spans. Its interior breaks are the averages of $p$ consecutive cell centres beginning at indices two through $n-p$. When the square system has full rank and all weights are positive, unpenalised fitting can match each mean exactly.

With fewer coefficients or a penalty the means can shift. Weighting the rows by the widths and summing gives the total integral row. By default its target is the sum of measured means times widths, including any cells with zero fitting weight. Set `preserve=false` if this total is unknown. The reported leverage holds the total fixed.

#pagebreak()
== Is the cross-sectional area known or measured? <measured>

Three cells have widths one, one and two metres. Their mean depths are one, three and two metres. The cross-sectional area is eight square metres. A fit that preserves the total gives this area exactly. A repeated survey may give another answer.

#example("area_noise")

Each mean has an independent standard error of 0.1 m. The variance of their weighted sum is $0.1^2 (1^2+1^2+2^2)$ in metres to the fourth power. Its square root is about 0.245 m². The default conditional interval collapses to the measured area. The sampling interval includes the noise of the measurements. For an independently known total, turn off the automatic constraint with `preserve=false` and supply `Area`. This fixes the area in every survey.

=== How does a moving total affect a local depth?

Write $h$ for the column of cell widths and $g=B^T h$ for the area row written as a column. The automatic constraint is $g^T c=h^T y$. With $K=S-U U^T$ from @uncertainty, a change in the observations has two effects for fixed knots and penalty,
$ δ c = K B^T W δ y + u h^T δ y. $ <moving>
The first term is the response with the total held fixed, as in @uncertainty. The second changes only that target. To find $u$, project $R^(-T)g$ away from the normals to all other pins and normalise the result to a unit vector $q$. These are the triangular coordinates of @selection. The shortest change in those coordinates that increases the area by one is parallel to $q$. Hence $u=R^(-1)q/(g^T R^(-1)q)$.

For a queried row $l^T$ the standard error from @moving is
$ σ norm(sqrt(W) B K l + W^(-1/2) h (u^T l)). $
Both terms respond to the same errors and must be added before taking the norm. At $l=g$ the first vanishes and the second recovers the calculation above. Independent sampling of the total needs positive weights and an area that the other pins leave free.

The weighted smoother gains the term $v a^T$, where $v=sqrt(W) B u$ and $a=W^(-1/2) h$. Its trace increases by $a^T v=1$. With smoothing the residual scale uses $n-d-1$ as an approximation. Without smoothing the old projection $H$ satisfies $H v=0$ by the choice of direction. Expanding $norm(I-H-v a^T)_F^2$ gives the exact noise divisor $n-d-2+norm(v)^2 norm(a)^2$. A saturated fit needs a supplied noise scale.

#pagebreak()
== Can a cell mean tell us the slope? <survey>

Consider a smooth bed of known depth $d(x)=2+sin(π x/2)$ in metres on a four-metre interval. To vary the cell widths set $u_i=i/n$ and use edges $x_i=4u_i+0.8u_i (1-u_i)$. A primitive is $2x-(2/π)cos(π x/2)$. Its successive differences divided by the cell widths give exact means in real arithmetic. Only these means and the edges enter the fit.

#example("unequal")

#numbers-table("survey")

The first two error columns give maximum absolute errors in depth and dimensionless slope on 8,193 equally spaced sites including the endpoints. The last gives the largest absolute difference between a reconstructed cell area and its measured value. Each reconstruction uses the default unpenalised cubic.

Even the eight-cell fit matches the individual areas to rounding accuracy. Its slope error is large. As the mesh is refined, more local information becomes available and the slopes improve. Conservation alone cannot tell us whether a coarse grid resolves a shoal. For measured data the corresponding test would require an independent profile or a finer survey.

#pagebreak()
== How much should a noisy survey be smoothed? <shore>

Take a beach with true depth $0.4 x$ in metres. Eight perturbed cell means have a nominal error scale of five centimetres. Pin the depth to zero at the known shoreline and preserve the measured cross section of 3.225 m². The true area is 3.2 m². The difference belongs to the survey.

#example("shore")

#drawing("shore",placement:none,width:100%,caption:[A synthetic beach survey. The changes to the means at the selected penalty cancel because all cells have equal width. The filled dot marks the selected slope. The dashed line gives the true slope of 0.4. Each bar on the right gives one sampling standard error at a fixed penalty.]) <fig-shore>

Choose the penalty whose squared residual sum is closest to the expected squared noise $8 × 0.05^2$ m², following the discrepancy principle of @Engl1996, Section 4.3, Eq. (4.57). The penalty multiplies the integral of the squared second derivative. The selected value is 0.01 m³. At two metres from shore the slope estimate is about 0.38. The uncertainty shown treats the chosen penalty as fixed. A larger penalty favours straight beds, which happen to be appropriate here. On a curved bed it can introduce bias.

#pagebreak()
== Follow a wave as it turns back <curves>

A breaking profile can have two distinct heights above the same horizontal point. Fit both coordinates as functions of a common parameter. The example follows an arc in the order of three measured points.

#example("curve")

#drawing("geometry",width:100%,placement:none,caption:[The vertical segment on the left meets the fitted arc at two heights. The map on the right gives a unique depth at every horizontal position. Both examples use synthetic data in metres.]) <fig-geometry>

For consecutive points $P_i$ measured in common units, accumulate $norm(P_(i+1)-P_i)^α$ and divide by the total. Choose $α=1$ for chord length, following @Farouki2008, Section 14.5.1, pp. 337–338, Eq. (14.20), or $α=1/2$ for the centripetal parameter of Eugene Lee as presented in @DeBoor2001, Chapter XVI, p. 278, Eq. (21). Both give a dimensionless coordinate $t$ from zero to one. The latter reduces the ratio between long and short parameter steps. Consecutive points must differ. Even a point of zero fitting weight influences the distances.

For a closed curve include the return chord and identify one with zero. A final copy of the first point with matching weight is a closure marker and contributes only once. Both coordinates use the same periodic basis. Since the squared Euclidean error is the sum of two coordinate errors, the two scalar least-squares solves minimise the vector criterion for these fixed parameters. Distances perpendicular to the curve would give another problem.

The tangent components are derivatives with respect to $t$. Where $x'(t)≠0$, the physical slope is $y'(t)/x'(t)$. Near a vertical tangent use the vector itself.

#pagebreak()
== Reconstruct a bed from soundings <surfaces>

The synthetic depth map in @fig-geometry is a quadratic with a mixed term. At the chosen site the two slopes are 1.25 and 1.5. The mixed derivative is one and the two pure second derivatives sum to six per metre. This checks both the ordering of the axes and differentiation.

#example("surface")

Let $b(x)$ and $a(y)$ denote the two column vectors of basis values of degrees $p_x$ and $p_y$ along $x$ and $y$. A tensor-product fit, constructed as in @DeBoor2001, Chapter XVII, pp. 293–301, has the form
$ d(x,y)=b(x)^T C a(y). $ <tensor>
The rows of $C$ correspond to the first coordinate. A grid supplies the point observation at $(x_i,y_j)$ in entry `z[i,j]`. For scattered soundings pass three equal-length vectors `fit_surface(x, y, z)` (one triple per site). Each observation touches at most $(p_x+1)(p_y+1)$ coefficients. The solver packs these patches into a band using the narrower of the two axis orderings. A complete grid with equal weights and no smoothing allows the two separate reductions in @transfer.

With coefficient differences $D_x,D_y$ of specified orders $r_x$ and $r_y$, add
$ λ_x norm(D_x C)_F^2 + λ_y norm(C D_y^T)_F^2 $
to the weighted residual sum of squares. Each squared Frobenius norm is the sum of the squares of the matrix entries. Separate directional penalties allow different resolutions in the two directions, as in @Wood2017, Section 5.6.2, pp. 229–232. The observations and the two penalties together must determine every coefficient. An unsampled region inside the rectangle can still be poorly determined.

Uneven breaks can give a plane nonzero second coefficient differences. To preserve planes choose `penalty=:roughness` and order two, following the derivative-based penalties of @Wood2017, Section 5.3.4, pp. 206–207. This replaces the coefficient terms by
$ integral integral (λ_x (partial_x^(r_x) d)^2 + λ_y (partial_y^(r_y) d)^2) dif x dif y $
on the knot rectangle. On each patch of the first term take $p_x-r_x+1$ Gauss nodes along $x$ and $p_y+1$ along $y$. These integrate the squared polynomial exactly by @calculus. Interchange axes for the second term. With dimensionless weights and both axes in metres, $λ_x$ has units $"m"^(2r_x-2)$. For second derivatives both penalties have units of square metres.

Replace either basis vector by its derivative in @tensor to obtain a partial derivative. Applying both replacements gives the mixed entry of the symmetric Hessian. Its trace gives the Laplacian. The squared slope is $d_x^2+d_y^2$. With lengths in metres, slopes are dimensionless and second derivatives have units of inverse metres. Convert angular positions to local Cartesian coordinates before computing slopes.

#include "grids.typ"
#include "hydraulics.typ"
