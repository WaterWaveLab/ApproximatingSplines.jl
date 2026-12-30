# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ApproximatingSplines
function frame_at(c, t)
    d, a = derivative(c, t), derivative(c, t, 2)
    v = hypot(d.x, d.y)
    @assert v > 0
    (tx=d.x/v, ty=d.y/v, k=(d.x*a.y - d.y*a.x)/v^3)
end
function contour_measures(c::SplineCurve{T}, parts=4) where T
    b = c.x.basis.breaks
    area = arc = zero(T)
    node = sqrt(T(3)/5)
    for i in 1:length(b)-1, j in 1:parts
        h = (b[i+1] - b[i]) / (2parts)
        m = b[i] + (2j - 1)*h
        for (s, w) in ((-node, 5), (0, 8), (node, 5))
            t = m + h*s
            d = derivative(c, t)
            c.closed && (area += h*w/9 * c(t).x * d.y)
            arc += h*w/9 * hypot(d.x, d.y)
        end
    end
    (area=c.closed ? area : nothing, length=arc)
end
function shoal_circle(n, T=Float64)
    a = T.(0:n-1) .* 2 ./ n
    fit_curve(cospi.(a), sinpi.(a); closed=true, intervals=n)
end
clean_ring = shoal_circle(64)
clean_size = contour_measures(clean_ring)
@assert abs(clean_size.area - π) < 1e-6
@assert abs(clean_size.length - 2π) < 1e-6
@assert abs(frame_at(clean_ring, 0).k - 1) < 0.001
println("Circle (m², m) ", round.(Tuple(clean_size); digits=6))
##
fold_x(u) = 1 - u^2
fold_z(u) = 1 - (u + 0.4)^2
fold_u = -1.4:0.005:0.6
fold_X, fold_Z = fold_x.(fold_u), fold_z.(fold_u)
fold_graph = fit_spline(fold_X, fold_Z; intervals=8)
fold_curve = fit_curve(fold_X, fold_Z; intervals=64)
fold_size = contour_measures(fold_curve)
fold_F(w) = sqrt(2)*(w*hypot(w, 0.2) + 0.04asinh(5w))
fold_exact = fold_F(0.8) - fold_F(-1.2)
@assert isnothing(fold_size.area)
@assert abs(fold_size.length - fold_exact) < 2e-7
fold_tip = only(turning_points(fold_curve.x).maxima)
fold_point = fold_curve(fold_tip)
fold_frame = frame_at(fold_curve, fold_tip)
overhang = fold_point.x - fold_curve(1).x
fold_hits = spline_roots(fold_curve.x, 0.84).points
fold_heights = [fold_curve(t).y for t in fold_hits]
@assert 0.6 < fold_graph(0.84) < 0.7
@assert fold_curve isa SplineCurve && !fold_curve.closed
@assert length(fold_hits) == 2
@assert maximum(abs, fold_heights - [1.0, 0.36]) < 1e-5
@assert hypot(fold_point.x - 1, fold_point.y - 0.84) < 3e-5
@assert abs(overhang - 0.36) < 1e-5
@assert abs(fold_frame.tx) < 1e-12 && fold_frame.ty < 0
@assert abs(fold_frame.k + 3.125) < 0.005
println("Arc length (m) ", round(fold_size.length; digits=7))
println("Graph and both traced heights (m) ",
        round.([fold_graph(0.84); fold_heights]; digits=4))
println("Overhang (m) and tip curvature (1/m) ",
        round.([overhang, fold_frame.k]; digits=4))
##
jet_u = [-1.4:0.1:-0.6; -0.55:0.05:0.2; 0.3:0.1:0.6]
jet_x, jet_z = fold_x.(jet_u), fold_z.(jet_u)
jet_fit(method) = fit_curve(jet_x, jet_z; intervals=8,
                            parameterization=method)
jet_chord = jet_fit(:chord)
jet_centre = jet_fit(:centripetal)
function jet_errors(c)
    gap = bend = 0.0
    for t in 0:0.0005:1
        p = c(t)
        u = (p.x - p.y - 0.16) / 0.8
        -0.55 < u < 0.35 || continue
        k = -1.6 / hypot(2u, 2u + 0.8)^3
        gap = max(gap, sqrt(2)*abs(p.x - fold_x(u)))
        bend = max(bend, abs(frame_at(c, t).k - k))
    end
    (; gap, bend)
end
chord_err, centre_err = jet_errors.((jet_chord, jet_centre))
@assert 0.03 < chord_err.gap < 0.04 && chord_err.bend > 4
@assert centre_err.gap < chord_err.gap/4
@assert centre_err.bend < chord_err.bend/7
for (label, e) in (("Chord", chord_err), ("Centripetal", centre_err))
    println(label, " gap (m) and curvature error (1/m) ",
            round.([e.gap, e.bend]; sigdigits=3))
end
##
coast_angle = (0:63) ./ 32
coast_r = @. 1 + 0.06sinpi(13coast_angle) + 0.03cospi(7coast_angle)
coast_x = coast_r .* cospi.(coast_angle)
coast_y = coast_r .* sinpi.(coast_angle)
coast_fit(λ) = fit_curve(coast_x, coast_y; closed=true, intervals=32,
                         penalty=:roughness, order=2, lambda=λ)
function radius_rms(c)
    ts = (0:1023) ./ 1024
    sqrt(sum((hypot(c(t).x, c(t).y) - 1)^2 for t in ts) / length(ts))
end
function seam_gap(c, k)
    a, b = derivative(c, 0, k), derivative(c, 1, k)
    hypot(a.x - b.x, a.y - b.y)
end
coast_free, coast_smooth = coast_fit(0), coast_fit(2e-5)
coast_size = contour_measures(coast_smooth)
coast_rms = radius_rms.([coast_free, coast_smooth])
@assert maximum(k -> seam_gap(coast_smooth, k), 0:2) < 1e-10
@assert coast_rms[2] < coast_rms[1]/3
@assert abs(coast_size.area/π - 1) < 0.002
@assert abs(coast_size.length/(2π) - 1) < 0.004
@assert abs(contour_measures(coast_smooth, 8).length -
            coast_size.length) < 1e-8
@assert contour_measures(coast_fit(0.001)).area < 0.96π
println("Radial RMS before and after smoothing (m) ",
        round.(coast_rms; digits=4))
println("Smoothed area (m²) and perimeter (m) ",
        round.([coast_size.area, coast_size.length]; digits=5))
##
function circle_errors(n)
    c = shoal_circle(n)
    sites = range(0, 1; length=2049)
    position = maximum(sites) do t
        p = c(t)
        hypot(p.x - cospi(2t), p.y - sinpi(2t))
    end
    tangent = maximum(sites) do t
        f = frame_at(c, t)
        hypot(f.tx + sinpi(2t), f.ty - cospi(2t))
    end
    (n=n, position=position, tangent=tangent,
     area=abs(contour_measures(c).area - π))
end
ring_errors = circle_errors.([16, 32, 64, 128])
for (a, b) in zip(ring_errors, ring_errors[2:end])
    @assert b.position < a.position/15 && b.area < a.area/15
    @assert b.tangent < a.tangent/7
end
ring_big = shoal_circle(64, BigFloat)
@assert ring_big isa SplineCurve{BigFloat}
@assert maximum(k -> seam_gap(ring_big, k), 0:2) < big"1e-60"
ring_k = frame_at(ring_big, 0).k
@assert abs(ring_k - frame_at(clean_ring, 0).k) < 1e-11
@assert 0.0008 < ring_k - 1 < 0.0009
println("Spans, position (m), unit tangent and area (m²)")
for e in ring_errors
    println(e.n, "  ", round.([e.position, e.tangent, e.area];
                              sigdigits=3))
end
