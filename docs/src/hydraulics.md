<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Check a hydraulic fit

The horizontal axis of a published curve need not be the independent variable. For the Noxubee River near Geiger, take stage in metres as the input and the square root of discharge in cubic metres per second as the response. Square the fitted value to read the discharge. See [Fenton2018](@cite), Figure 4f.

[At left the spline fits the square root of discharge. At right the squared values cover three decades in discharge. The hollow squares locate the six breaks.](@drawing:river)

Download the [measurements](@data:noxubee), [fitted square roots](@data:river) and [discharges at the breaks](@data:breaks).

The following values are reconstructions at the breaks. Interior positions were estimated from the figure.

[river](@table)

## Check the number of unknowns

Use equally spaced sine samples to test the nearly interpolating regime described in [Fenton’s report](https://johndfenton.com/Approximating-splines/Approximating-splines.pdf), Figure 10, where invertibility of the collocation matrix is governed by the Schoenberg–Whitney theorem of [DeBoor2001](@cite), Chapter XIII, Theorem (2). Dropping two interior breaks leaves 18 cubic spans and 21 coefficients. The two removed breaks still have observations.

[sine](@example)

## Compare measurements

The verification checks cover the public-domain Noxubee River measurements of [Fenton2018](@cite), Figure 4f, Nikuradse’s rough pipes (NACA Technical Memorandum 1292), the threshold of grain motion in [Fenton1977](@cite), Table 2, and an analytical drag-crisis transition modelled on the cylinder behaviour of [Batchelor2000](@cite), Figure 5.11.6, tested under adaptive refinement and the knot-removal criterion of [LYCHE1988](@cite), Sections 3 and 4. See [hydraulics](@manual) for the sampling, coordinate changes and limits of each comparison. Run `julia --project=. test/runtests.jl hydraulics` in the library folder.
