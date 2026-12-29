# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
module ApproximatingSplinesRecipesBaseExt

using RecipesBase: @recipe
using ApproximatingSplines: Spline, SplineCurve, SplineSurface, _plotdata

@recipe function spline_path(s::Union{Spline,SplineCurve})
    seriestype --> :path
    _plotdata(s)
end

@recipe function spline_surface(s::SplineSurface)
    seriestype --> :surface
    x,y,z = _plotdata(s)
    x,y,permutedims(z)
end

end
