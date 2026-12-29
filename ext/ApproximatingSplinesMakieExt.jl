# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
module ApproximatingSplinesMakieExt

import Makie
using ApproximatingSplines: Spline, SplineCurve, SplineSurface, _plotdata

const _SurfacePlot = Union{
    Type{<:Makie.Surface},
    Type{<:Makie.Heatmap},
    Type{<:Makie.Contour},
    Type{<:Makie.Contourf},
    Type{<:Makie.Wireframe},
}

Makie.convert_arguments(P::Type{<:Makie.Lines}, s::Union{Spline,SplineCurve}) =
    Makie.convert_arguments(P,_plotdata(s)...)
Makie.convert_arguments(P::_SurfacePlot, s::SplineSurface) =
    Makie.convert_arguments(P,_plotdata(s)...)

end
