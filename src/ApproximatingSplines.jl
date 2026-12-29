# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""
    ApproximatingSplines

Fit measurements of a function, curve or surface with local polynomials.
Start with `fit_spline`. All lengths, values and error scales use the caller's units.
The B-spline representation follows [de Boor (2001)](@cite:DeBoor2001), Chapters IX to XI,
with approximating-spline workflows following [Fenton (2018)](@cite:Fenton2018),
penalised smoothing following [Eilers and Marx (1996)](@cite:Eilers1996) and
[Wahba (1990)](@cite:Wahba1990), robust M-estimation following
[Huber and Ronchetti (2009)](@cite:Huber2009) and
[Maronna et al. (2019)](@cite:Maronna2019), and conservative cell-average
histopolation following [Hiemstra et al. (2014)](@cite:Hiemstra2014).

```jldoctest
using ApproximatingSplines
s = fit_spline(0:0.1:1, (0:0.1:1).^2; degree=2)
s(0.5) ≈ 0.25

# output
true
```
"""
module ApproximatingSplines

using LinearAlgebra: dot, norm, qr

export Spline, SplineDiagnostics, fit_spline, diagnostics, derivative, integral,
       ValueAt, SlopeAt, Area, LinearConstraint, fit_histospline, cell_means, select_spline,
       adaptive_spline, confidence_band, fit_envelope, bootstrap_band,
       spline_roots, invert, turning_points, inflections,
       SplineCurve, fit_curve, SplineSurface, fit_surface, gradient,
       hessian, laplacian, slope_squared

include("basis.jl")
include("factor.jl")
include("constraints.jl")
include("fit.jl")
include("selection.jl")
include("losses.jl")
include("queries.jl")
include("geometry.jl")
include("grids.jl")
include("plotdata.jl")

end
