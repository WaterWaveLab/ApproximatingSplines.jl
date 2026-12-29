# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ApproximatingSplines
ts = collect(0:1/16:4)
ys = @. -cospi(ts/2) + 0.02*sin(31ts)
choice = select_spline(ts, ys; intervals=4:12,
    lambdas=10.0 .^ (-6:2), criterion=:gcv)
@assert choice.score == minimum(t.score for t in choice.trials)
println("Spans and penalty ", (choice.intervals, choice.lambda))
