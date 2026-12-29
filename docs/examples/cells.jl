# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ApproximatingSplines
edges = [0., 1., 1.8, 3., 4., 6., 7., 8.]
means = [2., 2.2, 2.4, 3.5, 3.9, 3.7, 3.]
profile = fit_histospline(edges, means)
area = sum(means .* diff(edges))
measured = [integral(profile, a, b)
            for (a,b) in zip(edges, edges[2:end])]
@assert measured ≈ means .* diff(edges)
@assert integral(profile, 0, 8) ≈ area
println("Cross-sectional area (m²) ", round(area; digits=2))
