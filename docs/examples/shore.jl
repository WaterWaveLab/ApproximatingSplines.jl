# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ApproximatingSplines
shore_edges = 0:0.5:4
observed = [0.04, 0.36, 0.46, 0.77, 0.88, 1.17, 1.24, 1.53]
penalties = [0., 0.001, 0.01, 0.1, 1.]
fits = [fit_histospline(shore_edges, observed; lambda=λ,
    penalty=:roughness, constraints=ValueAt(0,0))
    for λ in penalties]
target = length(observed) * 0.05^2
best = argmin(s -> abs(diagnostics(s).rss - target), fits)
slope_band(s) = confidence_band(s, 2; sigma=0.05, deriv=1,
                                covariance=:sampling)
mid = slope_band(best)
@assert integral(best, 0, 4) ≈ 0.5sum(observed)
@assert best === fits[3]
println("Slope and standard error ",
        round.([mid.estimate, mid.stderr]; digits=4))
