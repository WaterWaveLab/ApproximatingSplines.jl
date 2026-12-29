# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ApproximatingSplines
t = collect(-5:5)
height = 20 .+ 2t            # centimetres
height[6] += 22             # one faulty reading
line = (; degree=1, intervals=1)
ordinary = fit_spline(t, height; line...)
robust = fit_spline(t, height; line..., loss=:huber,
                    scale=1, tuning=2)
@assert diagnostics(robust).converged
@assert robust(0) ≈ 20.2
println(round.([ordinary(0), robust(0)]; digits=1))
