# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ApproximatingSplines
angle = collect(range(0, 2π; length=21))
wave = fit_spline(angle, sin.(angle);
                  knots=deleteat!(copy(angle), [2, 20]))
@assert maximum(abs, diagnostics(wave).residuals) < 1e-12
midpoints = angle[1:end-1] .+ π/20
err = maximum(abs.(wave.(midpoints) .- sin.(midpoints)))
println("Largest midpoint error ", round(err; sigdigits=3))
