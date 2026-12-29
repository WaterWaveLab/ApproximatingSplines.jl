# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ApproximatingSplines
stage = collect(0:0.25:3)
flow = @. 3stage^2 + 1.5*sin(9stage)
rating = fit_spline(stage, flow; intervals=7,
    constraints=ValueAt(0, 0), shape=(:increasing, :nonnegative))
@assert abs(rating(0)) < 1e-12
@assert minimum(diff(rating.(0:0.01:3))) > -1e-12
println("Stage at 12 cubic metres per second (m) ",
        round(invert(rating, 12); digits=3))
