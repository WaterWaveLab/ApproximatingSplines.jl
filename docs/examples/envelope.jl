# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ApproximatingSplines
x = repeat([0, 1], 5)
y = 3x .+ repeat(1:5; inner=2)
low = fit_envelope(x, y; method=:quantile, side=:lower,
                   level=0.25, degree=1, intervals=1)
@assert diagnostics(low).converged
@assert low(0.5) ≈ 3.5
println(round.(low.([0, 0.5, 1]); digits=1))
