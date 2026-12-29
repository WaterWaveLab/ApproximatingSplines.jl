# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ApproximatingSplines
section = fit_histospline([0,1,2,4], [1,3,2]; degree=2)
fixed = confidence_band(section, (0,4); sigma=0.1)
sampled = confidence_band(section, (0,4); sigma=0.1,
                         covariance=:sampling)
@assert fixed.stderr < 1e-14
@assert sampled.stderr ≈ 0.1sqrt(6)
known = fit_histospline([0,1,2,4], [1,3,2]; degree=2,
    preserve=false, constraints=Area(0,4,8))
repeat_area = confidence_band(known, (0,4); sigma=0.1,
                              covariance=:sampling)
@assert repeat_area.stderr < 1e-14
println("Area uncertainty (m²) ", round(sampled.stderr; digits=4))
