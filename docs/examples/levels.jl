# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ApproximatingSplines
times = collect(0.0:0.25:4.0)
heights = @. 1 - (times - 2)^2 / 4
crest = fit_spline(times, heights; degree=2, intervals=1)
crossings = spline_roots(crest, 0.75)
peak = only(turning_points(crest).maxima)
@assert crossings.points ≈ [1, 3]
@assert peak ≈ invert(crest, 1) ≈ 2
println("Times at 0.75 m (s) ", round.(crossings.points; digits=3))
println("Crest time (s) ", round(peak; digits=3))
