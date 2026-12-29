# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Sample each B-spline knot span (de Boor, 2001, Chapter IX) individually so
# even a very short span appears in plotting backends.
function _grid(b)
    x = b.breaks
    grid = [t for i in 1:length(x)-1 for t in range(x[i],x[i+1];length=17)[1:16]]
    push!(grid,x[end])
end

function _plotdata(s::Spline)
    x = _grid(s.basis)
    x,s.(x)
end

function _plotdata(c::SplineCurve)
    t = _grid(c.x.basis)
    c.x.(t),c.y.(t)
end

function _plotdata(s::SplineSurface)
    x,y = _grid(s.x),_grid(s.y)
    x,y,[s(a,b) for a in x,b in y]
end
