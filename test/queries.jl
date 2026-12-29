# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using Test
using ApproximatingSplines

@testset "Crossings, contacts and inverse branches" begin
    for T in (Float32, Float64, BigFloat)
        x = T.(collect(-32:32)) ./ 16
        s = fit_spline(x, x.^3 .- 3x; degree=3, knots=T[-2, -1, 0, 2])
        tol = 256eps(T)
        r = spline_roots(s)
        @test eltype(r.points) == T
        @test r.points ≈ T[-sqrt(T(3)), 0, sqrt(T(3))] atol=tol
        @test isempty(r.intervals)
        @test spline_roots(s, 2).points ≈ T[-1, 2] atol=tol
        @test spline_roots(s, -2).points ≈ T[-2, 1] atol=tol
        @test spline_roots(s; order=1).points ≈ T[-1, 1] atol=tol
        @test spline_roots(s, 3; order=2).points ≈ T[1//2] atol=tol
        @test turning_points(s).maxima ≈ T[-1] atol=tol
        @test turning_points(s).minima ≈ T[1] atol=tol
        @test inflections(s).points ≈ T[0] atol=tol
        @test_throws ArgumentError invert(s, 2)
        @test_throws DomainError invert(s, 3)

        # A horizontal inflection has a triple root but no turn.
        cubic = fit_spline(x, (x .- T(1//3)).^3; degree=3, intervals=1)
        @test invert(cubic, 0) ≈ T(1//3) atol=tol
        @test only(inflections(cubic).points) ≈ T(1//3) atol=tol
        @test all(isempty, turning_points(cubic))

        # The positive branch of the quadratic is a monotone rating curve.
        u = x[33:end]
        rating = fit_spline(u, 2u.^2; degree=2, intervals=2)
        @test invert(rating, 1) ≈ sqrt(T(1//2)) atol=tol
        @test invert(rating, 0) == zero(T)
        @test invert(rating, 8) == T(2)
        @test all(isempty, turning_points(rating))
    end
end

@testset "High degree and scale" begin
    x = collect(range(-1, 1; length=61))
    roots = [-0.9, -0.55, -0.1, 0.2, 0.65, 0.8]
    y = [prod(t .- roots) for t in x]
    for factor in (1e-90, 1.0, 1e90)
        s = fit_spline(x, factor .* y; degree=6, intervals=1)
        @test spline_roots(s).points ≈ roots atol=2e-12
        turns = turning_points(s)
        @test length(turns.maxima) == 2
        @test length(turns.minima) == 3
        @test length(inflections(s).points) == 4
    end
    # Two nearby crossings with a stationary point between them.
    near = fit_spline(x, (x .- 0.375).^2 .- 1e-10; degree=2, intervals=1)
    @test spline_roots(near).points ≈ [0.375-1e-5, 0.375+1e-5] atol=5e-10
    @test invert(near, 0; atol=1e-9) ≈ 0.375
    # A double zero of curvature does not mark an inflection.
    bowl = fit_spline(x, x.^4; degree=4, intervals=1)
    @test only(spline_roots(bowl; order=2).points) ≈ 0 atol=1e-12
    @test all(isempty, inflections(bowl))
    @test only(turning_points(bowl).minima) ≈ 0 atol=1e-12

    # A distant large ordinate cannot set the scale on all other spans.
    isolated = fit_spline(0:5, [1e20, 1, -1, 1, -1, 1]; degree=1, knots=0:5)
    @test spline_roots(isolated).points == [1.5, 2.5, 3.5, 4.5]
    @test isempty(spline_roots(isolated).intervals)
    @test turning_points(isolated).minima == [2.0, 4.0]

    # Close knots alone need not make a first derivative ill-conditioned.
    u, h = 0.3, 1e-14
    sites = collect(range(0.0, 1.0; length=61))
    line = fit_spline(sites, sites .+ 1; knots=[0, u, u+h, u+2h, 1])
    @test derivative(line, u+h) ≈ 1
    @test all(isempty, spline_roots(line; order=1))
end

@testset "Corners, flats and changing curvature at a knot" begin
    x = collect(0.0:8.0)
    s = fit_spline(x, [0, 1, 1, 1, 0, 0, 2, 1, 2]; degree=1, knots=x)
    @test spline_roots(s, 1).intervals == [(1.0, 3.0)]
    @test spline_roots(s, 1).points ≈ [5.5, 7.0]
    @test spline_roots(s).points == [0.0]
    @test spline_roots(s).intervals == [(4.0, 5.0)]
    @test_throws ArgumentError invert(s, 1)
    @test turning_points(s) == (maxima=[6.0], minima=[7.0],
        flat_maxima=[(1.0, 3.0)], flat_minima=[(4.0, 5.0)])
    @test all(isempty, inflections(s))
    level = fit_spline(x, fill(4.0, length(x)); degree=2, intervals=4)
    @test spline_roots(level, 4) == (points=Float64[], intervals=[(0.0, 8.0)])
    @test_throws ArgumentError invert(level, 4)
    @test all(isempty, turning_points(level))
    @test all(isempty, inflections(level))
    # A quadratic can jump directly from positive to negative curvature
    # or follow a straight line between the two curved pieces.
    u = collect(-2.0:0.125:2.0)
    q = fit_spline(u, u .* abs.(u); degree=2, knots=[-2, 0, 2])
    @test inflections(q).points == [0.0]
    @test all(isempty, turning_points(q))
    y = @. min(u + 1, 0)^2 - max(u - 1, 0)^2
    # When the entire straight segment is zero, the fitted coefficients
    # there may contain only roundoff. Give its scale in absolute units.
    for (shift, atol) in ((2.0, 0.0), (0.0, 1e-14))
        q = fit_spline(u, y .+ shift; degree=2, knots=[-2, -1, 1, 2])
        @test inflections(q; atol).intervals == [(-1.0, 1.0)]
        @test spline_roots(q; order=1, atol).intervals == [(-1.0, 1.0)]
        @test all(isempty, turning_points(q; atol))
    end
end

@testset "One period and its seam" begin
    x = collect(0.0:6.0)
    s = fit_spline(x, [1, 1, 0, 0, 0, 1, 1]; degree=1, knots=x, periodic=true)
    @test spline_roots(s, 1) == (points=Float64[], intervals=[(5.0, 1.0)])
    @test turning_points(s).flat_maxima == [(5.0, 1.0)]
    @test turning_points(s).flat_minima == [(2.0, 4.0)]
    s = fit_spline(x, [2, 1, 0, -1, 0, 1, 2]; degree=1, knots=x, periodic=true)
    @test invert(s, 2) == 0.0
    @test spline_roots(s).points == [2.0, 4.0]
    @test turning_points(s).maxima == [0.0]
    @test turning_points(s).minima == [3.0]
    # Cubic periodic interpolation has continuous curvature at both zeros.
    t = collect(0.0:0.125:1.0)
    wave = fit_spline(t, sinpi.(2t); degree=3, knots=t, periodic=true)
    @test spline_roots(wave).points == [0.0, 0.5]
    @test inflections(wave).points == [0.0, 0.5]
    @test turning_points(wave).maxima == [0.25]
    @test turning_points(wave).minima == [0.75]

    # On the first quarter the unique closed cubic through four cardinal
    # points has x = 1 - 3u²/2 + u³/2 and y = 3u/2 - u³/2 with u = 4t.
    c = fit_curve([1,0,-1,0], [0,1,0,-1]; closed=true, degree=3)
    @test invert(c.x, 1) == 0.0
    @test spline_roots(c.x).points == [0.25, 0.75]
    @test inflections(c.y).points == [0.0, 0.5]
    @test derivative(c, 1/8).x ≈ -4.5
    @test derivative(c, 1/8, 2).y ≈ -24
    @test integral(c.x, 1, 1.25) ≈ 5/32
end

@testset "Level query guards" begin
    s = fit_spline([0, 1], [0, 1]; degree=1, intervals=1)
    @test_throws ArgumentError spline_roots(s; order=-1)
    @test_throws ArgumentError spline_roots(s; order=1)
    @test_throws ArgumentError spline_roots(s, Inf)
    @test_throws ArgumentError invert(s, NaN)
    @test_throws ArgumentError turning_points(s; atol=-1)
    @test_throws ArgumentError inflections(s; rtol=NaN)

    # Sub-tolerance derivative excursion must not emit a spurious turning point.
    t = collect(range(0.0, 1.0; length=11))
    sc = fit_spline(t, t.^3 ./ 3 .- 0.1 .* t.^2; degree=3, intervals=1)
    tp_tol = turning_points(sc; atol=0.02)
    @test isempty(tp_tol.maxima) && isempty(tp_tol.minima) && isempty(tp_tol.flat_minima)
    tp_exact = turning_points(sc)
    @test tp_exact.minima ≈ [0.2] atol=1e-12
end
