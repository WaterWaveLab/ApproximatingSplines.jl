// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#pagebreak()
= How much detail do the data support? <smooth>

A gauge record contains a fast oscillation riding on a smooth wave. Adding spans gives the fitted curve room to follow both. A penalty can damp the oscillation if the shorter time scale is known to be noise. Remove the isolated spike to study smoothing on its own. The search uses second differences and generalised cross-validation (GCV), an estimate of the mean squared prediction error. Effective degrees of freedom measure how many parameters the data determine after smoothing.

#example("smooth")

#drawing("smoothing",placement:none,caption:[Prediction score and effective degrees of freedom for three span counts. A smaller score is preferable. The minimum over the search uses #number("spans") spans. The strong penalties on the right remove much of the variation.]) <fig-smoothing>

The first penalty sums squares of successive differences of the coefficients. Apply $Δ c_j=c_j-c_(j-1)$ a total of $r$ times and wrap on a cycle. For example, a second difference has weights $(1,-2,1)$. See @Eilers1996, p. 91, Eq. (5). For equally spaced interior knots of spacing $h$, @slopes gives $d_j=Δ c_j/h$. Each differentiation costs one power of $h^(-1)$, hence the square of a second derivative contains a factor $h^(-4)$ (note that Eqs. (6) and (7) of @Eilers1996 print $h^2$ where the exact second-derivative scaling requires $h^4$). Near repeated end knots the denominators change.

The second penalty uses $integral (s^((r))(x))^2 dif x$ for $1 lt.eq.slant r lt.eq.slant p$, following the smoothing-spline formulation of @Wahba1990, Foreword, pp. xii–xiii, and the derivative-based B-spline penalties of @Wood2017, Sections 5.3.3 and 5.3.4, pp. 204–207. The integrand has degree at most $2(p-r)$ on each span. A Gauss rule of order $p-r+1$ therefore suffices, by @Dahlquist2008, Section 5.3.2, p. 568. Each derivative row receives the square root of its mapped quadrature weight. With dimensionless observation weights, $λ$ is dimensionless for differences and has units of abscissa to the power $2r-1$ for the integral. Scaling all observation weights by a common factor calls for scaling $λ$ by the same factor.

#pagebreak()
== Predict a reading left out of the fit <selection>

Write $a_i^T$ for a row of $sqrt(W) B$. Use the ordering of the triangular solve. Let $S=(R^T R)^(-1)$. For a fixed equality $g^T c=f$ (see @shape), such as a known depth at the shore, changing coordinates to $R c$ gives normal $R^(-T)g$. Collect an orthonormal basis for these normals in $V$. With $U=R^(-1)V$, the diagonal influence of reading $i$ and the effective degrees of freedom are
$ h_i=a_i^T (S-U U^T) a_i, quad d=sum_i h_i. $ <trace>
Indeed, adding one unit to the weighted response changes the unconstrained coefficients by $S a_i$. In triangular coordinates the change is $R^(-T)a_i$. Orthogonal projection away from the columns of $V$ gives the correction in @trace. With no constraints the correction vanishes.

Only a band of $S$ is required because $a_i$ has short support. The identity $R S=R^(-T)$ gives, for $j gt.eq.slant i$ within that band,
$ S_(i j)=(δ_(i j)/R_(i i)-sum_(k>i) R_(i k) S_(k j))/R_(i i). $
Compute rows from the last to the first and entries from the right to the diagonal (compare @Duff2017, Section 15.7, pp. 337–339, Eqs. (15.7.4) and (15.7.5)). Symmetry supplies the lower triangle. Whenever a term contributes, both $j$ and $k$ are within the same row band. For large estimated condition numbers the code uses individual triangular solves to avoid cancellation. Without a penalty the trace equals the number of free coefficients. At saturation every positive-weight leverage is one.

Write $r_i=y_i-s(x_i)$, $E=sum_i w_i r_i^2$ and let $n$ count positive weights. Removing one point is equivalent to replacing its response by its own prediction from the reduced fit, as in Lemma 4.2.1 and Theorem 4.2.1 of @Wahba1990, Chapter 4, pp. 50–51, and Section 6.2.2 of @Wood2017, pp. 256–257. Linearity of the change gives $s_(-i) (x_i)=s(x_i)+h_i (s_(-i) (x_i)-y_i)$. Solving yields the two scores
$ "CV"=1/n sum_(w_i>0) w_i (r_i/(1-h_i))^2, quad
"GCV"=frac(E/n,(1-d/n)^2). $ <scores>
The first holds at fixed knots, weights, penalty and equalities with an estimable deletion. If $1-h_i lt.eq.slant sqrt(ε)$ for machine precision $ε$, refit without the point to avoid cancellation. The second replaces each leverage by its mean, as in @Golub1979, Eq. (1.4). Both concern prediction at the observed design. Correlated gauge errors can require holding out whole time blocks instead.

The information scores use the Gaussian variance estimate $hat(σ)^2=E/n$ and count $k=d+1$ parameters including scale, with effective degrees of freedom $d$ as in @Wood2017, Section 6.1.2, pp. 251–252. Up to common constants the deviance is $n log(E/n)$. Add $2 k n/(n-k-1)$ for AICc, matching the small-sample bias-corrected linear-regression criterion $n log(2π hat(σ)^2)+n(n+d)/(n-d-2)$ of @Seber2003a, Section 12.3.3, pp. 408–409, up to the model-independent constant $n(1+log 2π)$ after setting $k=d+1$ (compare the conditional effective-degrees-of-freedom AIC discussion in @Wood2017, Section 6.11, pp. 301–304), or $k log n$ for BIC as in @Schwarz1978, p. 461. With fractional $d$ these are selection conventions. For known noise scale $σ$, the expected squared weighted noise is $n σ^2$. Morozov selection minimises $abs(E-n σ^2)$, implementing the discrepancy principle of @Engl1996, Section 4.3, pp. 83–87, Eq. (4.57). Singular fits and scores with vanishing or negative denominators are skipped. The finite grid returns the first minimum. The helper #name("select_spline") selects point fits; for cell averages compare penalties directly as in @shore.

#pagebreak()
== Spend knots where the slope changes <adapt>

Automatic limits enclose all supplied positions. Uniform spans resolve equal distances. The quantile rule counts readings of positive weight and places breaks in gaps near equal cumulative counts. Ties at one site stay together.

The curvature rule averages repeated ordinates with their weights. It adds normalised absolute changes of secant slope to relative gap lengths, splitting each change between the adjacent gaps. The multiplier is the smallest of the three site weights divided by the largest site weight overall. A relative gap below $sqrt(ε)$ further reduces its adjacent contributions in proportion to its size. Divide the resulting cumulative mass equally. This heuristic can still follow noise.

With $m$ distinct positive-weight positions the default span count starts at the larger of $p+1$ and the nearest integer to $root(3,m)$. The upper limit is $max(1,m-p)$ for an open interval or $m-1$ for a period. These are starting choices. Check rank and the spatial distribution of the residuals.

#example("adaptive")

The shelf rises steeply near position 0.42. The budget of 0.08 limits the change in height due to pruning alone. Sum the squared weighted residuals in each span and try bisecting the largest contributor first. Accept a full-rank refit, recompute the residuals and repeat until the specified root mean square target, the count limit or exhaustion of usable spans. The target uses $sqrt(E/(sum_i w_i))$.

=== How much can a removal change the curve?

Consider removing an interior break $x$. The insertion formula in Chapter XI, pp. 136–137 of @DeBoor2001 maps coarse coefficients $v$ back to the fine space by
$ (A v)_i=(1-α_i)v_(i-1)+α_i v_i, $
where $t$ is the coarse knot vector, $α_i=1$ for $t_(i+p) lt.eq.slant x$, $α_i=0$ for $t_i gt.eq.slant x$, and $α_i=(x-t_i)/(t_(i+p)-t_i)$ otherwise. The outer rows copy coefficients directly without dividing by a zero knot span. Removing one simple knot costs one dimension. Let $w$ span the left null space of $A$. Its nonzero entries follow from $w_i α_i+w_(i+1)(1-α_(i+1))=0$.

The distance of the fine coefficients $c$ to this hyperplane in maximum norm is $abs(w^T c)/norm(w)_1$. Indeed, every correction $e$ must satisfy $w^T e=w^T c$, giving this lower bound by the triangle inequality. Taking $e_i="sign"(w_i) (w^T c)/norm(w)_1$ attains it. This is the local distance used to rank removals following @LYCHE1988, Sections 3 and 4.

The actual refit may cost more. Reinsert the knot and charge $norm(c-A v)_∞$ against the budget. The partition of unity bounds the change in the function by this amount. The sum over accepted removals bounds the total change from the refined fit in exact arithmetic. It says nothing about derivatives or the original measurement error.

#pagebreak()
= Which physical conditions must hold? <shape>

A rating curve with a negative slope near low water could give several stages for the same discharge, as in the hydrometric setting of @Fenton2018, Section 3. Where the physics justifies a single increasing relation, one can impose that information over entire spans.

#example("rating")

#drawing("rating",placement:none,caption:[Synthetic stage and discharge at low water. The unconstrained fit turns between observations. The constrained fit has zero discharge at the origin and nonnegative slope everywhere.]) <fig-rating>

Nonnegative coefficients give a nonnegative function by the basis recursion. Nonnegative first differences give a nonnegative derivative by @slopes. Increasing derivative coefficients give convexity by a second application, or by ordering segment slopes when $p=1$; these shape-preserving properties of B-spline coefficients follow Schoenberg’s variation-diminishing theory in @DeBoor2001, Chapter XI, pp. 141–142. For unequal spans compare the divided differences themselves. Reversing signs gives decreasing or concave shapes. These tests are sufficient. A positive function can have a negative coefficient.

Values, derivatives and integrals are linear in $c$. For example, $s(x_0)=y_0$ fixes the dot product of the basis row at $x_0$ with $c$. Any nonzero finite row can be prescribed. In a periodic fit increasing or convex shapes would force constancy, so only positivity in the weak sense is offered.

#pagebreak()
== Project onto the feasible set <projection>

Let $c_0$ minimise the unconstrained criterion. The orthogonal reduction in @solution leaves the squared distance $norm(z)^2$ with $z=R(c-c_0)$ plus a constant, reducing the constrained least-squares problem to least-distance programming in triangular coordinates following @Lawson1995, Chapter 20, pp. 134–143, and Chapter 23, pp. 158–167. An equality $g^T c=f$ has normal $R^(-T) g$ in these coordinates. A missing direction of rank can sometimes be supplied by appending the equality itself as a row before reduction. Its squared residual vanishes on every feasible vector.

First project onto the equalities. For each new normal subtract its components along the previous orthonormal normals. Move along the remainder just far enough to reach the new plane. This preserves the earlier equations. A zero remainder requires the new equation to be already satisfied. The code rejects incompatible targets.

For the shape rows use the convention $g^T c gt.eq.slant 0$. At a minimum the displacement $z$ is a linear combination of the equality normals and the normals of the tight inequalities. The latter multipliers must be nonnegative. These Karush–Kuhn–Tucker conditions suffice, as proved in Theorem (23.4) of @Lawson1995, pp. 159–160, and Section 16.4 of @Nocedal2006, pp. 464–465. For any other feasible $z+e$ the active normals have nonnegative inner product with $e$ and the equality normals are orthogonal to it. Hence
$ norm(z+e)^2 - norm(z)^2 = 2 z^T e + norm(e)^2 gt.eq.slant 0. $

The dual active-set iteration, following the Goldfarb–Idnani dual quadratic-programming algorithm in @Andrei2022, Section 13.2, pp. 456–458, Algorithm 13.8 (compare the primal active-set counterpart in @Nocedal2006, Section 16.5, pp. 467–469), chooses a violated row, with normal $h$ scaled to unit length. Collect the current equality and active normals in $L$. A small dense QR solve splits $h=L α+v$ with $L^T v=0$. Increasing the new multiplier by $δ$ and decreasing the old multipliers by $δ α$ moves $z$ by $δ v$. The previous faces remain tight and the increase in the new normal coordinate is $δ norm(v)^2$.

Stop the step on reaching the new face or when an old inequality multiplier reaches zero. In the latter case remove the old face and continue. If neither step is possible, the requested inequalities and equalities are incompatible at working precision. Only the active normals require dense projection. Many simultaneous restrictions can make this part expensive.

The final solve refines the equalities on the selected faces. Finite precision matters at a dry point or on a plateau. For a row $g$ the slack tolerance is $32 ε sum_j abs(g_j) max(abs(c_j),abs(c_(0,j)))$, where $ε$ is machine precision. Only coefficients touched by the row contribute to this test. A final check uses the refined coefficients with a second-order rounding allowance. Verify the physical tolerance in the units of the measurements.

#pagebreak()
= How much can one reading change the fit? <resistance>

In a line fitted to eleven equally spaced instrument readings, a central error of 22 cm raises the intercept by 2 cm. Limit the contribution of one residual to the score to 2 cm. The ten good readings must now balance just 2 cm, giving a shift of 0.2 cm. Symmetry keeps the slope unchanged.

#example("outliers")

Let $r=y-s(x)$ and let $a$ be the clipping threshold. Write the objective as a sum of weighted losses $ρ(r)$ plus the same quadratic penalty. A stationary point uses the score $ρ'(r)/2$. In iteratively reweighted least squares the new weight is the old observation weight multiplied by $ρ'(r)/(2r)$ with the limiting value at zero, following @Huber2009, Section 7.8.3, pp. 179–180, Eqs. (7.143) to (7.146). For Huber loss $ρ(r)=r^2$ up to $abs(r)=a$ and $ρ(r)=2a abs(r)-a^2$ beyond, giving the clipped score of @Huber2009, Section 4.5, pp. 83–84. The multiplier is $min(1,a/abs(r))$. For Tukey’s biweight the multiplier is $max(0,1-(r/a)^2)^2$. Thus a sufficiently extreme reading contributes no score at all. See @Maronna2019, pp. 26–31, 100 and 104.

Multiply the instrument scale by `tuning` to obtain $a$. The defaults are the standard 95 per cent normal-efficiency constants, 1.345 for Huber and 4.685 for Tukey (compare Tables 2.3 and 2.4 of @Maronna2019, pp. 26–31, which tabulate rounded normal-efficiency constants around 1.37 and 4.68). The default case weights multiply the losses. With `weighting=:precision` apply the loss to $sqrt(w_i) r_i$ instead. Give `scale` in these scaled units. For known standard deviations $σ_i$ and $w_i=1/σ_i^2$ use the dimensionless `scale=1`.

Without a supplied scale, fit absolute deviations (@envelopes) and divide the median nonzero absolute residual by 0.675, following the median absolute deviation scale of @Huber2009, Section 5.2, pp. 107–108, Example 5.3, and @Maronna2019, p. 100, Eq. (4.47). Case weights enter both the pilot fit and this median. For precision weights the pilot minimises absolute deviations weighted by $sqrt(w_i)$, then takes the ordinary median of the scaled residual magnitudes. A pilot can interpolate one reading per free coefficient. More exact ties than this retain their mass. The scale has a numerical floor proportional to $sqrt(ε)$. Tukey also uses the pilot with a supplied scale. Its loss can have several stationary points.

The stopping test compares the maximum coefficient change with `tol` times the larger of the coefficient magnitude and a data scale based on median magnitude. Unconstrained fits first subtract the weighted median. The default tolerance is $ε^(3/4)$. Check `diagnostics(s).converged`. The residual sum of squares uses the original weights.

#pagebreak()
== How should we estimate a lower trend? <envelopes>

Let $q$ lie between zero and one and write $r_+=max(r,0)$, $r_-=max(-r,0)$. Quantiles minimise a sum of weighted losses $2(q r_+ +(1-q)r_-)$. At one half this is absolute deviation. Expectiles replace the two positive parts by their squares, giving ordinary least squares at one half. Up to the factor of two that normalises the symmetric case, see @Wuthrich2023, p. 202, Eq. (5.81), for quantiles and @Yang2018, p. 27, Eq. (3), for expectiles. A large positive residual has bounded score in the quantile fit. In an expectile fit its magnitude still matters.

#example("envelope")

At each endpoint there are five observations. The second smallest is the empirical lower quartile. A straight line through the two quartiles solves this example. In a general spline space the observations in different spans share coefficients.

=== Computing the asymmetric fits

For expectiles multiply the statistical weights by $2q$ for positive residuals and $2(1-q)$ otherwise and iterate. For quantiles split each residual into $r=u-v$ with nonnegative parts. A dual score $q-a$ lies between $q-1$ and $q$ when $a+b=1$ and both slacks are nonnegative. Complementarity requires $u a=v b=0$, since a positive residual has score $q$ and a negative one has score $q-1$.

Approach these equations from strictly positive values by setting both products to a small $μ$, following the primal-dual central-path linearisation of @Nocedal2006, Section 14.1, pp. 394–396, Eqs. (14.3) to (14.9). Because $a+b=1$, their increments satisfy $δ b=-δ a$, so linearisation gives $a δ u+u δ a=μ-u a$ and $b δ v-v δ a=μ-v b$. Writing $r_"new" = (u + δ u) - (v + δ v)$ for the trial residual after the step, subtracting the two equations after division by the slacks gives the trial score
$ q-a-δ a=q-a+frac(r_"new"-μ(1/a-1/b),u/a+v/b). $
This is affine in the trial residual $r_"new"$. Each step needs a shifted response and a weighted fit. Limit the step to keep the slacks and parts positive. A quadratic centred on the current fit limits large shifts. Termination checks its remaining score, dual feasibility and complementarity both per observation and in weighted mean.

Repeated peeling (#name("fit_envelope") with `method=:peel`) fits all readings on the first pass. Each further lower pass removes surviving observations strictly above the fit, up to rounding, and refits on the original knots. The upper pass reverses the test. Protect both end sites, by default keeping every replicate. Use `endpoints=:extreme` to protect only the lowest or highest replicate there, including ties. The residuals cover all readings, but `rss` sums weighted squares over survivors only. Peeling can exhaust the available data. A lower trend can still exceed some measurements.
