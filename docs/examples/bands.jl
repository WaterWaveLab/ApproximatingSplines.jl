# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ApproximatingSplines
linefit = fit_spline(0:5, 0:5; degree=1, intervals=1)
meanband = confidence_band(linefit, 2.5; sigma=0.1)
reading = confidence_band(linefit, 2.5; sigma=0.1, prediction=0.1)
@assert meanband.stderr ≈ 0.1/sqrt(6)
println("Standard errors (m) ",
        round.([meanband.stderr, reading.stderr]; digits=4))
