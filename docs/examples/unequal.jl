# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ApproximatingSplines
function survey(n)
    u = collect(range(0., 1.; length=n+1))
    e = @. 4u + 0.8u*(1-u)
    primitive(x) = 2x - (2/π)*cospi(x/2)
    y = diff(primitive.(e)) ./ diff(e)
    f = fit_histospline(e, y)
    area = diff(integral.(Ref(f), 0, e))
    @assert area ≈ y .* diff(e)
    grid = range(0., 4.; length=8193)
    depth = maximum(abs(f(x) - (2 + sinpi(x/2))) for x in grid)
    slope = maximum(abs(derivative(f,x) - (π/2)*cospi(x/2))
                    for x in grid)
    (cells=n, depth=depth, slope=slope,
     area=maximum(abs.(area .- y .* diff(e))))
end
println("Maximum slope error ", round(survey(32).slope; sigdigits=3))
