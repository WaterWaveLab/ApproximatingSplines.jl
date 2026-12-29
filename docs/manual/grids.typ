// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#pagebreak()
== Move a depth survey to a new grid <raster>

A shoal lies on the western side of a four by three metre tank. We have mean depths on 48 rectangles of unequal size. A calculation needs 300 square cells of side 20 cm. How do we change grids without changing the volume of water?

#drawing("raster",placement:none,width:100%,caption:[A synthetic survey and its transfer to square cells on a common depth scale from two to four metres. The lighter cells are shallower. Each grid gives 36 m³ of water. Only the left panel supplies observations.]) <fig-raster>

Take the depth in metres to be $d(x,y)=3-sin(π x/2) sin(π y/3)$. The sine in $x$ integrates to zero. The rectangle has area 12 m², so the volume is 36 m³. Integrating each sine separately gives the observed means. The first array index runs east, the second north.

#example("raster")

#pagebreak()
== Which properties survive the transfer? <transfer>

Each row of $X$ contains the means of the $x$ basis functions on one column of cells, constructed as in @Hiemstra2014, p. 1460, Eq. (47). Define $Y$ in the same way for the other axis. Since each product in @tensor separates as in @DeBoor2001, Chapter XVII, pp. 297–301, integrating first in one direction and then in the other gives the matrix of fitted means
$ M = X C Y^T. $ <rectangle>
For cell widths $h$ and $k$ the volume is $h^T M k=(X^T h)^T C (Y^T k)$. New edges give new rows in @rectangle with the same $C$. If the grids cover the same rectangle, summing the integrals on either partition gives the same volume. A subgrid gives only the volume over its own extent.

For equally weighted data $Z$ without a penalty, take thin triangular reductions $X=Q_x R_x$ and $Y=Q_y R_y$ of full column rank by sequential banded Givens rotations following @Lawson1995, Chapter 27, Sections 1 and 2, pp. 207–218, and @Bjorck2004, Section 9.1, pp. 38–39. The components of $Z$ outside the two column spaces contribute a constant to the squared error. Solve
$ R_x C R_y^T = Q_x^T Z Q_y. $
The code applies each rotation to all columns along one axis before turning to the other. For a prescribed volume the normal in these triangular coordinates is the outer product of $R_x^(-T) X^T h$ and $R_y^(-T) Y^T k$. Correct $R_x C R_y^T$ along this normal by the volume deficit divided by its squared norm. This is the shortest correction, by orthogonal projection.

For square invertible factors the fitted means can match all data exactly regardless of positive weights. A prescribed volume even determines a single omitted cell. In general, varying weights or smoothing require a joint solve using @solution and the volume equality. Its wider band can require a coarser set of knots. The equality includes every reported mean even if its fitting weight is zero. Use `preserve=false` if the total is unknown.

=== A refinement test

Divide the unit interval evenly along each axis. Map its division points to $x=4u+0.8u(1-u)$ and $y=3v-0.6v(1-v)$. Reconstruct with default cubics and keep the target grid in @fig-raster fixed.

#numbers-table("raster")

The errors are the largest absolute difference from the true means on the target grid, the largest Euclidean gradient error on a $129 × 97$ uniform mesh including the boundary, and the absolute volume discrepancy. The slope column resembles @survey because the maximum occurs at $(0,1.5)$, where the eastward profile contains the same sine with opposite sign. The coarse grid already gives the right volume. Only refining the survey adds information about the slope.
