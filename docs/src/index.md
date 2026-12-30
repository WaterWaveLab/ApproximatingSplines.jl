<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# ApproximatingSplines.jl

Find a wave crest between gauge readings, reconstruct a bed from cell averages or infer discharge from water level. A fit gives a callable function, its analytical derivatives and integrals, and diagnostics in the order of the measurements.

## Install

Use Julia 1.10 or later. Start Julia in any folder and paste these lines once.

```text
using Pkg
Pkg.Registry.add("General")
Pkg.Registry.add(Pkg.RegistrySpec(
    url="https://github.com/WaterWaveLab/WaterWaveRegistry.git"))
Pkg.activate("WaterWaveLab"; shared = true)
Pkg.add("ApproximatingSplines")
```

Start Julia with `julia --project=@WaterWaveLab` for the examples. Only the standard library `LinearAlgebra` is needed. The examples use metres and seconds.

## One bad reading

The test signal is a cosine with a crest at two seconds. A fast oscillation of two centimetres perturbs 65 synthetic readings. Add a single error of 70 centimetres just before the crest. Fit two cubic splines on the same eight spans and change how much a large residual can pull on the curve.

[gauge](@example)

[The faulty reading is visible on the left. The vertical line on the right marks the known crest time. The Huber estimate stays closer to it.](@drawing:gauge)

Download the [gauge readings](@data:gauge) and the [known and fitted heights](@data:fits) as CSV files.

The least-squares crest time is [ordinary](@number) s. The Huber time is [clipped](@number) s. The printed rates of rise at 1.5 seconds and signed areas over four seconds appear in the same order. These numbers describe one synthetic experiment on the B-spline space of [DeBoor2001](@cite), Chapters IX to XI, and [Fenton2018](@cite), Section 3, with the clipped M-estimator of [Huber2009](@cite), Section 4.5, and [Maronna2019](@cite), p. 26. See [gauge](@manual) for the signal and [resistance](@manual) for the clipping rule.

## Choose the observation

Choose one of four worked tutorials. Recover a crest from a [noisy wave gauge](tutorial-gauge.md), keep a [river rating curve](tutorial-rating.md) monotone, [transfer bathymetry](tutorial-bathymetry.md) between grids or [trace an overturning crest and a closed contour](tutorial-overturning-curve.md).

For reference by topic, use [point readings](fitting.md) for B-spline least-squares samples and [smoothing](smoothing.md) for penalised splines following [Eilers1996](@cite) and [Wahba1990](@cite). A [physical constraint](constraints.md) can fix a value, slope or integral or impose shape restrictions. The [loss](losses.md) controls outliers and envelopes. The [level queries](levels.md) distinguish crossings from isolated contacts and intervals. See [geometry](geometry.md) for folded profiles, point soundings and volume-preserving histospline transfers following [Hiemstra2014](@cite). The [hydraulic comparisons](hydraulics.md) test published measurements and a steep transition.

## Julia help

```@docs
ApproximatingSplines.ApproximatingSplines
```
