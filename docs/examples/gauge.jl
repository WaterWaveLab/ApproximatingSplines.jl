# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ApproximatingSplines
time = collect(0:1/16:4)
level = @. -cospi(time/2) + 0.02*sin(31time)
level[27] += 0.7
fixed = (; intervals=8, lambda=0.01)
ordinary = fit_spline(time, level; fixed...)
clipped = fit_spline(time, level; fixed..., loss=:huber,
                     scale=0.02, tuning=1.5)
@assert diagnostics(clipped).converged
peaks = [only(turning_points(s).maxima) for s in (ordinary, clipped)]
@assert abs(peaks[2]-2) < abs(peaks[1]-2)
println("Crest times (s) ", round.(peaks; digits=4))
for s in (ordinary, clipped)
    rate = derivative(s, 1.5)
    area = integral(s, 0, 4)
    println("Rise (m/s) and signed area (m s) ",
            round.([rate, area]; digits=4))
end
