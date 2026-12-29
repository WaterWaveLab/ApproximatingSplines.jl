# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ApproximatingSplines
distance = collect(0:0.01:1)
shelf = @. 2 + tanh(25*(distance - 0.42))
result = adaptive_spline(distance, shelf;
                         maxintervals=12, prune=0.08)
@assert result.bound <= 0.08
println("Inserted and removed ",
        (length(result.inserted), length(result.removed)))
