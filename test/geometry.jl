# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using Test
using LinearAlgebra: Diagonal, I, kron, qr
using ApproximatingSplines

@testset "Overturning profiles and periodic contours" begin
    for T in (Float32, Float64, BigFloat)
        # Equal chords give t = 0, 1/2, 1. The two coordinates are polynomials.
        arc = fit_curve(T[0, 1, 0], T[0, 1, 2]; degree=2)
        @test arc isa SplineCurve{T}
        @test isapprox(arc.parameters, T[0, 0.5, 1]; atol=4eps(T))
        @test !arc.closed
        @test occursin("Open", sprint(show, arc))
        @test diagnostics(arc).x.rss < 100eps(T)^2
        for t in T[0, 0.25, 0.5, 0.75, 1]
            @test arc(t).x isa T
            @test isapprox(arc(t).x, 4t*(1-t); atol=40eps(T))
            @test isapprox(arc(t).y, 2t; atol=40eps(T))
            @test isapprox(derivative(arc, t).x, 4-8t; atol=60eps(T))
            @test isapprox(derivative(arc, t, 2).x, -8; atol=80eps(T))
        end
        @test_throws DomainError arc(T(2))
        @test_throws ArgumentError derivative(arc, 0, -1)

        # A repeated endpoint is a marker. An explicit period contains one
        # observation at the seam, even under nonuniform weighting.
        x = T[1, 0, -1, 0]
        y = T[0, 1, 0, -1]
        w = T[2, 1, 3, 4]
        loop = fit_curve(x, y; closed=true, weights=w, lambda=T(0.1))
        other = fit_curve([x; 1], [y; eps(T)]; closed=true,
                          weights=[w; 2], lambda=T(0.1))
        @test loop.closed
        @test occursin("Closed", sprint(show, loop))
        @test loop.parameters == other.parameters
        @test isapprox(loop.parameters, T[0, 0.25, 0.5, 0.75]; atol=4eps(T))
        @test loop.x.coefficients == other.x.coefficients
        @test loop.y.coefficients == other.y.coefficients
        @test length(diagnostics(loop).y.residuals) == 4
        @test loop(T(1.25)) == loop(T(0.25))
        for k in 0:2
            a, b = derivative(loop, zero(T), k), derivative(loop, one(T), k)
            @test isapprox(a.x, b.x; atol=500eps(T))
            @test isapprox(a.y, b.y; atol=500eps(T))
        end
    end

    # Consecutive chord lengths 1 and 4 locate the bend at 1/5 or 1/3.
    for (method, t) in ((:chord, 1/5), (:centripetal, 1/3))
        line = fit_curve([0, 1, 1], [0, 0, 4]; parameterization=method,
                         degree=1, knots=[0, t, 1])
        @test line.parameters[2] ≈ t
        @test line(t).x ≈ 1
        @test line(0.5 + 0.5t).y ≈ 2
    end
    # Roughness penalty preserves straight lines on uneven curve knots.
    s = collect(range(0.0, 1.0; length=15))
    straight = fit_curve(1 .+ 3s, 2 .- 4s; degree=2, knots=[0.0, 0.15, 0.65, 1.0],
                         lambda=5.0, penalty=:roughness, order=2)
    @test maximum(abs(straight(u).x - (1 + 3u)) for u in s) < 1e-12
    @test maximum(abs(straight(u).y - (2 - 4u)) for u in s) < 1e-12
end

@testset "A curved bed on nonuniform knots" begin
    for T in (Float32, Float64, BigFloat)
        x = T[0, -1, 1, -0.75, -0.25, 0.25, 0.75]
        y = T[0, 1, 0.5, 0.75, 0.25]
        bed(u,v) = 3 + u^3 + 2u*v + 3v^2 - u*v^2
        z = [bed(a,b) for a in x, b in y]
        k = (T[-1, -0.5, 0.5, 1], T[0, 0.25, 1])
        s = fit_surface(x, y, z; degree=(3,2), knots=k)
        @test s isa SplineSurface{T}
        @test size(s.coefficients) == (6,4)
        @test occursin("6 × 4", sprint(show, s))
        @test diagnostics(s).intervals == (3,2)
        @test diagnostics(s).spans == diff.(k)
        @test diagnostics(s).edf ≈ 24
        @test diagnostics(s).residuals isa Matrix{T}
        @test size(diagnostics(s).residuals) == size(z)
        @test isfinite(diagnostics(s).condition)
        @test diagnostics(s).rss < 10_000eps(T)^2
        for (u,v) in ((-1, 0), (-0.5, 0.25), (0.125, 0.75), (1,1))
            dx, dy = 3u^2 + 2v - v^2, 2u + 6v - 2u*v
            @test s(u,v) isa T
            @test isapprox(s(u,v), bed(u,v); atol=100eps(T))
            @test isapprox(gradient(s,u,v).x, dx; atol=500eps(T))
            @test isapprox(gradient(s,u,v).y, dy; atol=500eps(T))
            @test isapprox(hessian(s,u,v), [6u 2-2v; 2-2v 6-2u]; atol=6000eps(T))
            @test isapprox(laplacian(s,u,v), 4u + 6; atol=6000eps(T))
            @test isapprox(slope_squared(s,u,v), dx^2 + dy^2; atol=5000eps(T))
        end
    end
end

@testset "Scattered samples and directional penalties" begin
    # At the knots, a linear hat basis is the identity. Solve for heights
    # directly with dense differences and no spline evaluation.
    x, y = [0, 0.125, 0.375, 1, 2], [-1, 4]
    z = [2.0 4; 4 2; 6 8; 7 9; 1 3]
    w = [0.5 2; 1 3; 2 0; 1 1; 2 4]
    Ix = Matrix{Float64}(I,5,5)
    Iy = Matrix{Float64}(I,2,2)
    Dx = diff(diff(Ix; dims=1); dims=1)
    Dy = diff(Iy; dims=1)
    W = Diagonal(sqrt.(vec(w)))
    for (lx, ly) in ((0.125, 0.0), (0.0, 0.75), (0.125, 0.75))
        A = [W; sqrt(lx)*kron(Iy,Dx); sqrt(ly)*kron(Dy,Ix)]
        F = qr(A)
        ref = reshape(F \ [W*vec(z); zeros(11)], size(z))
        diagonal = sum(abs2, Matrix(F.Q)[1:length(z),:]; dims=2)
        s = fit_surface(x, y, z; degree=1, knots=(x,y), weights=w,
                        lambda=(lx,ly), order=(2,1))
        @test isapprox(s.coefficients, ref; rtol=2e-14)
        @test diagnostics(s).residuals ≈ z - ref
        @test diagnostics(s).rss ≈ sum(w .* (z - ref).^2)
        @test diagnostics(s).leverage ≈ reshape(diagonal, size(z))
        @test diagnostics(s).edf ≈ sum(diagonal)
        # Swapping the axes visits the opposite memory order.
        r = fit_surface(y, x, transpose(z); degree=1, knots=(y,x),
                        weights=transpose(w), lambda=(ly,lx), order=(1,2))
        @test r.coefficients ≈ transpose(ref)
        @test diagnostics(r).leverage ≈ transpose(diagnostics(s).leverage)
        @test r(1, 0.4) ≈ s(0.4, 1)
        # Keep only the positive-weight observations. Split one into two
        # independent replicates with opposite perturbations.
        kept = reverse(findall(>(0),w))
        u, v = [x[k[1]] for k in kept], [y[k[2]] for k in kept]
        f, a = z[kept], w[kept]
        h = fit_surface([u; u[1]], [v; v[1]], [f[1]+1; f[2:end]; f[1]-1];
                        degree=1, knots=(x,y), weights=[a[1]/2; a[2:end]; a[1]/2],
                        lambda=(lx,ly), order=(2,1))
        @test h.coefficients ≈ ref
        @test diagnostics(h).residuals isa Vector{Float64}
        @test diagnostics(h).rss ≈ diagnostics(s).rss + a[1]
        @test diagnostics(h).edf ≈ diagnostics(s).edf
    end
    s = fit_surface(0:2, 0:1, [0 0; 1 1; 3 3]; degree=1, intervals=(2,1))
    @test gradient(s, 0.75, 0.5).x ≈ 1
    @test gradient(s, 1, 0.5).x ≈ 2
    @test gradient(s, 2, 0.5).x ≈ 2
    @test iszero(laplacian(s, 1, 0.5))
    # A discarded reading may be too large to square in working precision.
    quiet = fit_surface([0,0,1,1,0.5], [0,1,0,1,0.5], [0,1,2,3,1e200];
                        degree=1, intervals=1, weights=[1,1,1,1,0])
    @test iszero(diagnostics(quiet).rss)
    @test iszero(diagnostics(quiet).leverage[end])
end

@testset "Off-grid soundings against independent dense QR" begin
    # Piecewise linear in x, a single quadratic on the y axis. Each site
    # has a different x and y. Assemble hats and Bernstein polynomials by hand.
    x = collect(0:36) ./ 36
    y = mod.(13 .* (0:36), 37) ./ 36
    z = @. cos(2x + y) + y^3
    w = 1 .+ x
    breaks = 0:0.25:1
    A = zeros(37,15)
    for i in eachindex(x)
        hats = max.(0, 1 .- 4 .* abs.(x[i] .- breaks))
        v = y[i]
        A[i,:] .= sqrt(w[i]) .* kron([(1-v)^2, 2v*(1-v), v^2], hats)
    end
    rhs = sqrt.(w) .* z
    reference = qr(A) \ rhs
    s = fit_surface(x,y,z; degree=(1,2), weights=w, knots=(breaks,[0,1]))
    @test isapprox(vec(s.coefficients), reference; rtol=1e-13)
    @test isapprox(diagnostics(s).rss, sum(abs2, A*reference - rhs); rtol=1e-13)
    @test diagnostics(s).leverage ≈ vec(sum(abs2, Matrix(qr(A).Q); dims=2))
    # The public fit chooses its band orientation. Exercise the opposite
    # ordering independently with reversed rows and no padding at either end.
    rows = [ApproximatingSplines._band(A[i,:], rhs[i]) for i in reverse(eachindex(x))]
    coeff, R = ApproximatingSplines._lsq(rows, size(A,2))
    @test size(R,1) < size(A,2)
    @test isapprox(coeff, reference; rtol=1e-13)
end

@testset "Geometry guards" begin
    x = [0, 1, 0, -1]
    y = [0, 1, 2, 1]
    @test_throws DimensionMismatch fit_curve(x, y[1:2])
    @test_throws ArgumentError fit_curve([0, 0, 1], [2, 2, 3]; degree=1)
    @test_throws ArgumentError fit_curve([0, 1, 0], [0, 1, 0]; closed=true)
    @test_throws ArgumentError fit_curve(x, y; parameterization=:unknown)
    @test_throws ArgumentError fit_curve(x, y; knots=[0,2])
    @test_throws ArgumentError fit_curve(x, y; knots=[0,1], intervals=1)
    @test_throws ArgumentError fit_curve([x;0], [y;0]; closed=true, weights=1:5)
    @test_throws ArgumentError fit_curve(x, y; intervals=0)
    @test_throws ArgumentError fit_curve(x, y; degree=0)
    @test_throws ArgumentError fit_curve([0, 1, NaN], [0, 1, 2])
    @test_throws ArgumentError fit_curve([-1e308, 2, 3, 1e308], y; closed=true)
    z = [u*v for u in x, v in y]
    @test_throws DimensionMismatch fit_surface(x,y,z[1:3,:])
    @test_throws DimensionMismatch fit_surface(x,y,vec(z))
    @test_throws DimensionMismatch fit_surface(x,y,z; weights=ones(16))
    @test_throws ArgumentError fit_surface(x,y,z; weights=zeros(4,4))
    @test_throws ArgumentError fit_surface(x,y,z; weights=-ones(4,4))
    @test_throws ArgumentError fit_surface(x,y,z; degree=1, intervals=(1,2,3))
    @test_throws ArgumentError fit_surface(x,y,z; degree=1, intervals=(1,-2))
    @test_throws ArgumentError fit_surface(x,y,z; degree=1, lambda=(-1,0))
    @test_throws ArgumentError fit_surface(x,y,z; degree=1, lambda=Inf)
    @test_throws ArgumentError fit_surface(x,y,z; degree=1, lambda=1, order=(3,1))
    @test_throws ArgumentError fit_surface(x,y,z; degree=1, knots=([0,1], [0,2]))
    @test_throws ArgumentError fit_surface(x,y,z; degree=1, knots=([-1,1], [0,1,1,2]))
    @test_throws ArgumentError fit_surface(x,y,z; degree=1, knots=([-1,1], [0,2]), intervals=1)
    @test_throws ArgumentError fit_surface(x,y,fill(Inf,4,4); degree=1)
    @test_throws ArgumentError fit_surface(x,x,x; degree=1)  # collinear
    s = fit_surface(x,y,z; degree=1)
    @test_throws DomainError s(1.01,1)
    @test_throws DomainError gradient(s,0,2.01)
    @test_throws DomainError hessian(s,NaN,1)
end
