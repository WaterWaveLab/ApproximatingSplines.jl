// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#set cite(form:"prose")
#show: manual.with(subtitle:"A crest between readings", opening:[
  A gauge samples a wave sixteen times a second. One reading before the crest is 70 cm too high. How much does that change the time we give the crest?

  The synthetic wave below peaks at exactly two seconds. A least-squares fit places the peak at #number("ordinary")~s. Limiting the influence of a large residual moves it to #number("clipped")~s. Both curves have the same knots, polynomial degree and smoothing penalty.

  #drawing("gauge",placement:none,width:100%,caption:[A synthetic gauge record and a close view of the two fits. The dot above the wave is the faulty reading. The dotted line marks the known crest at two seconds. The fitted peaks move from #number("ordinary")~s to #number("clipped")~s with Huber weighting.]) <fig-gauge>

  Three choices determine what we infer. What did the instrument measure? How much freedom should the curve have? Which physical facts must it respect? A point gauge gives one value, a survey cell gives a mean and an image of a breaking wave can give several heights at one horizontal position.

  This guide shows how to make those choices and recover levels, slopes and areas from one fit. A depth survey shows how to transfer means to a finer grid and distinguish a measured total from a known one. Hydraulic measurements illustrate the importance of choosing coordinates.
],guide:[
  #v(4mm)
  For a gauge start with @gauge and @levels, or work through the three step-by-step tutorials in @tutorials. For a noisy survey go straight to @measured and @shore. For a map of the bed use @surfaces for point soundings and @raster to transfer cell means to a new grid. The constructions in @space and @solution explain why these problems share a least-squares solver.
])

= Which crest did the gauge see? <gauge>

Let time be in seconds and height in metres. The exact signal is $-cos(π t/2)$ on the interval from zero to four. Add $0.02 sin(31 t)$ at every sample and a single positive error at $t=1.625$. Interpolating the faulty point would force the curve to exceed the known crest height by more than half a metre. We fix eight spans and penalty 0.01 to isolate the effect of changing the loss. We treat the choice of smoothing in @smooth.

#example("gauge")

The first row of rate and area results uses ordinary least squares and the second uses Huber weighting, following @Huber2009, Section 4.5, and @Maronna2019, p. 26. For the unperturbed cosine the rate of rise at 1.5 seconds is $π/(2 sqrt(2))$ metres per second and the signed area over one period is zero. Huber weighting limits how strongly each residual pulls the curve. Here the pull stops growing at three centimetres. The measurement stays in the fit. The calculation in @resistance explains how the limit acts. A different sensor or a genuine short breaking event would call for a fresh choice of error model.

== Try a wave with a known answer <quickstart>

Use Julia 1.10 or later. Start Julia in any folder and paste these lines once.

```julia
using Pkg
Pkg.Registry.add("General")
Pkg.Registry.add(Pkg.RegistrySpec(
    url="https://github.com/WaterWaveLab/WaterWaveRegistry.git"))
Pkg.activate("WaterWaveLab"; shared = true)
Pkg.add("ApproximatingSplines")
```

Start Julia with `julia --project=@WaterWaveLab`. Each example runs on its own. The measurements set the units. All examples are synthetic except the hydraulic comparisons.

The arch $s(t)=1-(t-2)^2/4$ has two crossings of the level $0.75$, a single contact (tangency) at its maximum $y=1$ when $t=2$, and area $8/3$ metre seconds. A single quadratic piece contains this signal exactly. The following check separates the two crossings from the unique contact at the peak.

#example("levels")

The call `integral(crest, 0, 4)` gives the area. The zeros of the slope locate the crest. The sampling interval places no lower limit on the number of digits the code can print. The data and model determine how many digits deserve to be kept.

Choose the degree and the breaks, the positions where polynomial pieces meet. They can lie between measurement sites. A coefficient multiplies each local basis function. A point measurement gives a row of basis values. For a cell mean use their integrals divided by cell width. Multiply each row and its observation by the square root of its weight. Solve by triangular reduction. The same coefficients give derivatives, integrals and level crossings.

== What did we assume about the spike?

The Julia call `only(...)` checks the assumption of one isolated maximum. For several waves use `turning_points(clipped).maxima` and choose a specified time window. Check for plateaus and compare the end values if the window cuts a wave.

The smooth signal and the error are known here. The crests of the two fits differ by more than the time between readings. Two measurements could settle whether clipping is justified in a tank. Compare the trace with a second probe or a synchronised image of the surface. A spike seen by both deserves a physical explanation.

A moving probe, a different choice of smoothing or a sequence of correlated errors can all move the peak. The next sections separate what follows algebraically from the measured accuracy in this example.

#pagebreak()
= What does a spline fit? <space>

Let the distinct breaks be $X_0 < dots < X_J$. There are $J$ polynomial pieces of degree at most $p gt.eq.slant 1$. At each internal break impose agreement of the values and of derivatives through order $p-1$. The first piece has $p+1$ free coefficients. Each further piece adds just one, the coefficient of its highest power about the shared break. The dimension is therefore $J+p$.

The approximation in @Fenton2018, pp. 752–753, Eqs. (10) to (12), uses this space with $p=2$ or $3$. A change of coordinates in this finite-dimensional space lets us build continuity into the basis. We can then use linear least squares even for unordered positions and repeated readings.

== A short row for each reading

Pass the distinct breaks as `knots` in Julia. The library repeats each end break $p+1$ times in the full knot vector $t$. Start with $B_(j,0)$ equal to one on $[t_j,t_(j+1))$ and zero elsewhere. Use the left limit at the final endpoint. For each subsequent degree $d$ take

$ B_(j,d)(x) = frac(x-t_j,t_(j+d)-t_j) B_(j,d-1)(x)
 + frac(t_(j+d+1)-x,t_(j+d+1)-t_(j+1)) B_(j+1,d-1)(x). $ <recursion>

Set any term with a zero denominator to zero. The basis theorem in @DeBoor2001, Chapter IX, and the evaluation triangle in Chapter X, p. 110 give the construction. Each basis function vanishes outside $[t_j,t_(j+d+1)]$. On a span the weights are nonnegative. Summing the recursion groups each lower-degree basis function with two weights that add to one. Induction therefore gives a partition of unity and at most $p+1$ active functions.

#drawing("basis",placement:none,caption:[Four of the cubic functions used for the gauge. A perturbation of one coefficient has support on at most four spans. Refitting after moving one reading can still change more distant coefficients.]) <fig-basis>

For a periodic fit, extend the breaks by translation through the period on both sides and identify coefficients separated by $J$ indices. The recurrence commutes with translation. The two limits at the seam therefore agree through derivative $p-1$, leaving $J$ coefficients. Supply both period limits explicitly if the observations omit the closing endpoint.

#pagebreak()
== Solve without squaring the condition number <solution>

Let $B_(i j) = B_(j,p)(x_i)$, $W = "diag"(w_i)$ and $y$ be the vector of observations. Use finite nonnegative weights. For a matrix $D$ whose rows measure roughness, minimise

$ sum_i w_i (s(x_i)-y_i)^2 + λ norm(D c)^2, quad s(x)= sum_j c_j B_(j,p)(x). $ <objective>

Form rows of $A$ and $b$ by adjoining $sqrt(λ) D$ and zeros below $sqrt(W) B$ and $sqrt(W)y$. If $A$ has full column rank, a triangular reduction gives $A=Q R$ with orthonormal columns in $Q$. Projecting $b$ onto their span leaves a constant squared length in the orthogonal complement. The unique minimiser solves $R c=Q^T b$. A rank failure calls for fewer knots, more information or a suitable penalty.

#block(fill:rgb("f3f6f9"),inset:10pt)[
  *Eliminating a row.* Sort the compact rows by the index of their first coefficient. For each incoming entry $v$ below a diagonal $u$, let $h=sqrt(u^2+v^2)$. Skip a zero incoming entry. Rotate both remaining rows and their right sides by the two rows $(u,v)/h$ and $(-v,u)/h$. This replaces the first pair by $(h,0)$ and preserves squared lengths. Finish with back substitution.
]

Earlier rows cannot extend farther right than the current left index plus the maximum width minus one. Thus the triangular factor needs at most $m ℓ$ entries for $m$ columns and maximum row width $ℓ$. After sorting, the Givens rotations cost $O(N_A ℓ^2)$ for $N_A$ augmented rows; see @Lawson1995, Chapter 27, Sections 1 and 2, pp. 207–218, @Bjorck2004, Section 9.1, pp. 38–39, and @Higham2002, Section 19.6, p. 365. Ordering periodic columns alternately from the left and right keeps neighbours across the seam close. General equality constraints can require extra storage.

A weight multiplies a squared residual directly. Repeated sites with positive total weight can be combined for this objective by using their weighted mean. Expanding the squares leaves a term independent of the curve. Retain separate observations for uncertainty, deletion and nonlinear losses. A zero weight removes a reading from the objective. All supplied positions must still be in the domain of an open fit.

For $N$ readings the square, unpenalised interpolation case requires $J=N-p$ and independent rows, governed by the Schoenberg–Whitney theorem in @DeBoor2001, Chapter XIII, Theorem (2), pp. 171–172. The same count with repeated positions cannot ensure that property. More modest counts let the fit average nearby readings. The reported condition estimate probes the one-norm of the inverse triangular factor with sign vectors following Hager’s algorithm as presented in @Higham2002, Section 15.3, p. 292, Algorithm 15.3. It is a lower estimate and cannot certify every digit.

#pagebreak()
== How much accuracy survives differentiation? <calculus>

The derivative of one polynomial piece is exact in arithmetic without rounding. It need not approximate the physical derivative as accurately as the fitted value approximates the signal. Fit unpenalised cubics to the same cosine. Omit both perturbations, use 12 sampling steps per span and compare on a uniform mesh of 8,193 points including the endpoints.

#numbers-table("convergence")

The columns give maximum absolute errors at the comparison sites. The last two refinements reduce the three errors by factors near sixteen, eight and four. These are measured ratios for smooth data. They provide no error bound between the sites or for noisy observations.

To differentiate, expand the derivative of the recursion and collect neighbours. The coefficients for the basis of degree $p-1$ are

$ d_j = p frac(c_j-c_(j-1), t_(j+p)-t_j). $ <slopes>

This is the differentiation identity in Chapter X, Eq. (12) of @DeBoor2001. Iterate it for higher derivatives. At a break the highest piecewise derivative can jump. The convention is the right polynomial except at the final endpoint. An order exceeding the degree gives zero on each piece.

To integrate, reverse the identity with degree raised by one. Prepending one left end knot and appending one right end knot shifts the basis index by one, and the primitive coefficients satisfy
$ a_(j+1)-a_j = c_j (t_(j+p+1)-t_j)/(p+1), $
with $a_1$ free (see @DeBoor2001, Chapter X, p. 127, Eqs. (31) and (32)). Any common constant cancels between two endpoint evaluations. Only basis functions meeting the open interval contribute. Restricting the calculation to them prevents a large distant coefficient from multiplying a rounding residue. Split a periodic interval into complete cycles and forward arcs.

On short intervals subtraction of close primitives can lose digits. The library instead integrates each intersected polynomial using $ceil((p+1)/2)$ Gauss–Legendre nodes on its clipped span. A rule with $n$ such nodes integrates through degree $2n-1$. Indeed, divide the polynomial by the Legendre polynomial of degree $n$. Orthogonality annihilates the quotient times that polynomial, which also vanishes at every node. The remainder has degree below $n$ and its interpolant is exact. See @Dahlquist2008, Section 5.3.

#include "choices.typ"
#include "observations.typ"
#include "tutorials.typ"
#pagebreak()
= Julia names and sources
#reference()

== Draw the fitted curve or surface <drawing-tools>

With Makie loaded, use `lines(crest)` for the arch in @quickstart, `lines(arc)` for the folded profile in @curves or `surface(bed)`, `heatmap(bed)`, `contour(bed)`, `contourf(bed)` and `wireframe(bed)` for the soundings in @surfaces. A plotting package that uses RecipesBase can instead draw each object with `plot`. Neither extension is required for fitting.

The plotting grid divides every span into sixteen equal parts. For a parametric curve these steps are equal in the parameter, so long segments of the curve can look coarser. A surface uses both span grids and may need many evaluations. To resolve a narrow feature, evaluate the fit on a finer local grid. Use @levels to locate a turning point independently of the plotted samples.
#pagebreak()
#heading(level:2,numbering:none,outlined:false)[Sources]
#bibliography("/refs.bib",style:"/WaterWaveDocs/references.csl",title:none)
