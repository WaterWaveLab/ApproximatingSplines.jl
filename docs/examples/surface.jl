# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ApproximatingSplines
axis = range(-1, 1; length=7)
depth = [2 + u^2 + u*v + 2v^2 for u in axis, v in axis]
bed = fit_surface(axis, axis, depth; degree=2, intervals=1)
slope = gradient(bed, 0.5, 0.25)
@assert slope.x ≈ 1.25 && slope.y ≈ 1.5
@assert laplacian(bed, 0.5, 0.25) ≈ 6
println("Squared slope = ", round(slope_squared(bed, 0.5, 0.25);
                                  digits=4))
