# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ApproximatingSplines
arc = fit_curve([0, 1, 0], [0, 1, 2]; degree=2)
low, high = arc(0.25), arc(0.75)
@assert low.x ≈ high.x ≈ 0.75
@assert derivative(arc, 0.75).x < 0
println("At x = 0.75 m the heights in metres are ",
        round.([low.y, high.y]; digits=3))
