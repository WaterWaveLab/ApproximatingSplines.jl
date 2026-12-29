# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ApproximatingSplines
function shoal(n)
    u = range(0., 1.; length=n+1)
    v = range(0., 1.; length=3n÷4+1)
    x = @. 4u + 0.8u*(1-u)
    y = @. 3v - 0.6v*(1-v)
    depth = survey_means(x, y)
    (x=x, y=y, depth=depth, fit=fit_histospline(x, y, depth))
end
function survey_means(x, y)
    avg(e, a) = (-a/π) .* diff(cospi.(e ./ a)) ./ diff(e)
    3 .- avg(x, 2) * avg(y, 3)'
end
source = shoal(8)
east, north = 0:0.2:4, 0:0.2:3
mapped = cell_means(source.fit, east, north)
total = sum(mapped .* diff(east) .* diff(north)')
@assert cell_means(source.fit, source.x, source.y) ≈ source.depth
@assert total ≈ integral(source.fit, 0, 4, 0, 3) ≈ 36
println("Volume (m³) ", round(total; digits=8))
