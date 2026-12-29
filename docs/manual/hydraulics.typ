// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#pagebreak()
= Four hydraulic checks <hydraulics>

A curve can look convincing on the page even when it has been fitted in the wrong coordinates. The examples in John Fenton’s #link("https://johndfenton.com/Approximating-splines/Approximating-splines.pdf")[Alternative Hydraulics Paper 7] of 18 September 2017 illustrate the problem. These reconstructions use independently collected tables and digitised points. The inferred break positions and the original digitisation need not agree exactly.

== From stage to river discharge

For the Noxubee River near Geiger, Alabama, the US Geological Survey station 02448500 gives 101 distinct pairs on 100 dates in 1970 to 1979. The April 1976 visit contributes two readings. Follow Figure 8 of the report and Figure 4f of @Fenton2018. Use stage $h$ in metres as input, fit $sqrt(Q)$ and square the estimate to get discharge in cubic metres per second. The report plots stage vertically. Here it is horizontal in both panels.

#drawing("river",width:100%,placement:none,caption:[Noxubee River measurements and the quadratic fit on five spans. The first panel shows the quantity used in the residuals. The second shows the resulting discharges and the chosen breaks. The logarithmic scale makes low flows visible.]) <fig-river>

#numbers-table("river", compact:true)

The discharges in the table are fitted values. The four interior stages are estimates from the plotted knots. A check in truncated powers solves the same problem by singular value decomposition. On a mesh of 121 sites the relative Euclidean difference in predicted square roots is below $2 times 10^(-8)$. Squaring the predicted square root can introduce bias in an estimate of the mean discharge. Here the purpose is to compare curves. The derivative of each fitted quadratic piece is linear and positive at both ends, so the fitted square root increases over the whole observed range.

#pagebreak()
== Rough pipes, cylinder drag and the onset of motion

*Rough pipes.* Let $R_*$ be the grain Reynolds number, $k$ the roughness height, $r$ the pipe radius and $f$ the Darcy friction factor. From Tables 3 to 7 of Nikuradse’s #link("https://ntrs.nasa.gov/citations/19930093938")[NACA Technical Memorandum 1292], pp. 32–36, form $F=2 log_10(7.4)-(1/sqrt(f)-2 log_10(r/k))$. Use the five relative roughness groups of Figure 11 and omit the second block of Table 7, whose pressure gradients have a different scale. This gives 280 observations. Fenton’s Paper 7 used 232 digitised points.

Fit quadratics against $log_10 R_*$ and against $u=1/R_*$. Fenton’s Paper 7 gives seven spans on p. 9 and six on p. 11 for Figure 5. We follow its eight plotted knot markers. For the inverse coordinate compare the first piece with $0.0135-0.0453u-222u^2$ from Eq. (7) of the report. The values differ by less than 0.005 at 0.01 and in the limit from below at 0.02. Zero lies outside the data. Near the opposite end only seven readings have $u>0.5$. At $u=0.6$ Figure 6 suggests about 0.66 and the table fit gives 0.703. Omitting just row six of Table 4 gives 0.688.

*Drag crisis.* The circular-cylinder curves of @Batchelor2000, p. 341, Figure 5.11.6, show two dashed wind-tunnel branches falling between $"Re" = 10^5$ and $4 times 10^5$ ($log_10 "Re" approx 5.0$ to $5.6$), with the right branch dropping steeply near $5.55$ followed by recovery near $5.9$, studied in Figure 9 of Fenton’s report. To avoid redistributing coordinates digitised from a copyrighted figure, the verification checks sample an explicit analytical drag-crisis curve on $log_10 "Re" in [1.7, 7.0]$ at 80 unequally spaced sites clustered across the transition. With 20 cubic spans, quantile placement reaches root mean square error below 0.006 against above 0.01 for uniform spans, and adaptive refinement with the knot-pruning criterion of @LYCHE1988, Sections 3 and 4, reaches below 0.001 under a uniform change bound of 0.01.

*Grain motion.* Use the 59 measurements of relative protrusion and threshold in Table 2 of @Fenton1977, p. 531, plotted in their Figure 5. Page 15 of the later report refers to Table 3, which has only five runs at one protrusion. Three lower peeling passes (@envelopes) with two uniform cubic spans give a dimensionless threshold close to 0.10 at zero protrusion. Some observations still fall below the estimate.

== A check with no digitisation

For Figure 10 of the report take 21 sine samples. Delete the second and penultimate breaks while retaining all the observations. By the Schoenberg–Whitney theorem in @DeBoor2001, Chapter XIII, Theorem (2), pp. 171–172, the independent rows give interpolation at the measured sites. The midpoint error shows what happens between them.

#example("sine")
