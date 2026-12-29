# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using Random: Xoshiro
@testset "Weighted fits against truncated powers" begin
    x = [collect(range(-2,2,length=41));1.1;0;0]
    y = sin.(x) .+ (1:length(x))./100
    w = collect(1:length(x))/5
    w[1] = 0
    for p in 1:5
        t = [-2.,-.65,.1,.4,1.2,2.]
        s = fit_spline(x,y;weights=w,knots=t,degree=p)
        X = hcat([x.^k for k in 0:p]...,[max.(x .- a,0).^p for a in t[2:end-1]]...)
        A = sqrt.(w).*X
        c = A \ (sqrt.(w).*y)
        @test s.(x) ≈ X*c rtol=2e-9
        @test diagnostics(s).residuals ≈ y-X*c rtol=1e-8
        @test diagnostics(s).rss ≈ sum(w.*(y-X*c).^2)
        @test diagnostics(s).leverage ≈ vec(sum(abs2,Matrix(qr(A).Q);dims=2))
        @test diagnostics(s).edf ≈ p+length(t)-1
        @test 1 <= diagnostics(s).condition <= cond(Matrix(qr(A).R),1)*5
    end
    for placement in (:uniform,:quantile,:curvature)
        s = fit_spline(x,y;weights=w.+1,intervals=3,placement)
        @test all(>(0),diagnostics(s).spans)
        @test length(s.coefficients)==6
    end
    # Quantile placement respects left-right reflection symmetry, including the final gap.
    xl = vcat(fill(0.0,10),[1.0,2.0,3.0])
    xr = 3.0 .- xl
    sl = fit_spline(xl,xl.^2;degree=1,intervals=2,placement=:quantile)
    sr = fit_spline(xr,xr.^2;degree=1,intervals=2,placement=:quantile)
    @test sl.basis.breaks ≈ [0.0,0.5,3.0]
    @test sr.basis.breaks ≈ [0.0,2.5,3.0]
    @test reverse(3.0 .- sl.basis.breaks) ≈ sr.basis.breaks
    @test fit_spline([0.0,1.0,3.0],[0.0,1.0,9.0];degree=1,intervals=3,placement=:quantile,lambda=1e-2).basis.breaks ≈ [0.0,0.5,2.0,3.0]
    @test_throws ArgumentError fit_spline([0.0,1.0,3.0],[0.0,1.0,9.0];degree=1,intervals=4,placement=:quantile,lambda=1e-2)
    s = fit_spline([0,1,0.5],[0,1,1e200];degree=1,intervals=1,weights=[1,1,0])
    @test diagnostics(s).rss==0
end

@testset "Physical constraints and active inequalities" begin
    x = collect(range(0,1,length=41))
    y = 0.4 .- x .+ 0.6*sin.(12x)
    for shape in (:convex,:concave,:increasing,:decreasing,:nonnegative)
        s = fit_spline(x,y;knots=[0.,0.2,0.25,.7,1.],shape=shape)
        @test diagnostics(s).active>0
        k = shape == :nonnegative ? 0 : shape in (:convex,:concave) ? 2 : 1
        sign = shape in (:concave,:decreasing) ? -1 : 1
        @test minimum(sign .* derivative.(Ref(s),0:.001:1,k)) > -1e-9
    end
    s = fit_spline(x,y;intervals=4,constraints=(Area(0,1,2),ValueAt(0,0),SlopeAt(1,1)))
    @test integral(s,0,1) ≈ 2
    @test abs(s(0)) < 1e-13
    @test derivative(s,1) ≈ 1
    @test diagnostics(s).edf ≈ 4
    @test confidence_band(s,(0,1);sigma=1).stderr < 1e-12
    @test confidence_band(s,1;deriv=1,sigma=1).stderr < 1e-12
    s = fit_spline([0,1],[0,1];degree=2,intervals=1,constraints=SlopeAt(0,0))
    @test s(.5) ≈ .25
    s = fit_spline(x,y;intervals=3,shape=(:increasing,:nonnegative,:convex),
                   constraints=(ValueAt(0,0),ValueAt(1,1)))
    @test minimum(diff(s.(x))) >= -1e-12
    @test minimum(diff(diff(s.(x)))) >= -1e-12
    @test s(1) ≈ 1
    @test_throws ArgumentError confidence_band(s,1)
    @test_throws ArgumentError fit_spline(x,y;constraints=(ValueAt(0,0),ValueAt(0,2)))
    @test_throws ArgumentError fit_spline(x,y;shape=:nonnegative,constraints=ValueAt(0,-1))
    # All contiguous partitions of a five-point isotonic regression.
    t = 1:5
    for y in ([3.,0,5,6,2],[4.,-1,6,5,7],[9.,8,7,6,5])
        s = fit_spline(t,y;degree=1,intervals=4,shape=:increasing)
        best = Inf
        for mask in 0:15
            breaks = [1; [i+1 for i in 1:4 if !iszero(mask & (1<<(i-1)))]; 6]
            z = similar(y)
            for (a,b) in zip(breaks,breaks[2:end])
                z[a:b-1] .= sum(y[a:b-1])/(b-a)
            end
            issorted(z) && (best=min(best,sum(abs2,y-z)))
        end
        @test diagnostics(s).rss ≈ best
    end
end

@testset "Exact cell averages and conservation on a coarser grid" begin
    edges = [0.,0.13,0.8,1.,1.75,2.01,3.,4.]
    h = diff(edges)
    means = [3,2,5,4,4,1,2]
    s = fit_histospline(edges,means)
    @test diff(integral.(Ref(s),0,edges))./h ≈ means
    @test diagnostics(s).residuals ≈ zeros(7) atol=1e-12
    f = fit_histospline(edges,means;intervals=2,lambda=1,weights=1:7)
    @test integral(f,0,4) ≈ dot(h,means)
    @test diagnostics(f).rss > 0
    quadratic = fit_histospline(edges,diff(edges.^3)./(3h);degree=2,intervals=1)
    @test quadratic.(0:.1:4) ≈ (0:.1:4).^2
end

@testset "Input guards" begin
    x,y = 0:8,zeros(9)
    for opts in ((;degree=0),(;intervals=0),(;intervals=15),(;knots=[0,3,3,8]),
                 (;weights=-ones(9)),(;weights=zeros(9)),(;placement=:bad),
                 (;knots=[0,8],intervals=3),(;lambda=-2),(;penalty=:bad),
                 (;lambda=1,order=4,penalty=:roughness),(;shape=:up),
                 (;shape=:convex,periodic=true),(;constraints=SlopeAt(1,0,7)))
        @test_throws ArgumentError fit_spline(x,y;opts...)
    end
    @test_throws ArgumentError fit_spline([0,NaN],1:2)
    @test_throws DimensionMismatch fit_spline(x,[3])
    @test_throws DimensionMismatch fit_spline(x,y;weights=[1])
    @test_throws DomainError fit_spline(x,y;knots=[1,4,8])
    s = fit_spline(x,y)
    @test_throws DomainError s(9)
    @test_throws DomainError derivative(s,Inf)
    @test_throws DomainError integral(s,-1,2)
    @test_throws ArgumentError derivative(s,1,-1)
    @test_throws ArgumentError fit_histospline([1,2,2],[2,1])
    @test_throws ArgumentError fit_histospline(AbstractFloat[0.0,1.0,2.0,3.0,4.0],
                                               AbstractFloat[1.0,2.0,3.0,4.0])
end

@testset "Local feasibility in single precision and missing support" begin
    x = Float32.(1:400)
    y = ones(Float32,length(x))
    y[1] = -0.02f0
    opts = (;degree=1,intervals=399,shape=:nonnegative)
    s = fit_spline(x,y;opts...)
    @test s(1) == 0 && diagnostics(s).active==1
    @test_throws ArgumentError fit_spline(x,y;opts...,constraints=ValueAt(1,y[1]))
    @test_throws ArgumentError fit_spline(x,y;opts...,constraints=(ValueAt(1,y[1]),ValueAt(1,0)))
    x = [.8;.8;collect(.8:1:12)]
    @test_throws ArgumentError fit_spline(x,sin.(x);degree=1,knots=0:12)
    x = [collect(.75:1:60);60]
    @test_throws ArgumentError fit_spline(x,sin.(x);degree=1,knots=0:60)
end

@testset "Large datum cannot conceal contradictory exact targets" begin
    for t in (1f6,1e16)
        T = typeof(t)
        x,y = T[0,1],T[t,1]
        opts = (;degree=1,intervals=1)
        @test_throws ArgumentError fit_spline(x,y;opts...,shape=:nonnegative,constraints=ValueAt(0,-1))
        @test_throws ArgumentError fit_spline(x,y;opts...,constraints=(ValueAt(0,0),ValueAt(0,1)))
        @test fit_spline(x,y;opts...,constraints=ValueAt(0,1))(0)==one(t)
    end
end

@testset "A hard equality supplies the missing direction in any weight units" begin
    for T in (Float32,Float64), scale in (T(1e-34),T(1),T(1e34))
        s = fit_spline(T[1,2,3],T[1,4,9];degree=3,knots=[0,3],
                       weights=fill(scale,3),constraints=ValueAt(0,0))
        @test s(T(1.5)) ≈ T(2.25) atol=50eps(T)
        @test diagnostics(s).condition < 20
        @test iszero(s(0))
    end
end

@testset "Curvature scores on unresolved gaps and imprecise readings" begin
    x = [0.,0.2,0.4,0.6,0.8,1.,1+1e-12,1.2,1.4,1.6,1.8,2.]
    y = copy(x)
    y[7] = 1.1
    s = fit_spline(x,y;degree=2,intervals=9,placement=:curvature)
    @test minimum(diagnostics(s).spans) > 0.2
    x = Float32[0,0.5,1,1+1f-6,1.5,2,2.5,3]
    y = Float32[0,1,2,2.5,3,4,5,6] .* 1f33
    s = fit_spline(x,y;degree=2,intervals=4,placement=:curvature,weights=fill(1f-34,8))
    @test all(isfinite,s.coefficients) && isfinite(diagnostics(s).rss)
    x = collect(0.:10.)
    y = copy(x)
    w = ones(11)
    y[6],w[6] = 1e6,1e-12
    s = fit_spline(x,y;degree=2,intervals=6,placement=:curvature,weights=w)
    @test s.basis.breaks ≈ range(0,10;length=7)
end

@testset "Extreme scales, active-set refinement and edge-case guards" begin
    # Large datum with feasible equality + shape constraint must activate and converge.
    s64 = fit_spline([0.0, 1.0], [1e15, 1e15 + 3.0]; degree=1, intervals=1,
                     constraints=ValueAt(0.5, 0.5), shape=:nonnegative)
    @test s64(0.0) == 0.0 && s64(0.5) ≈ 0.5 && s64(1.0) ≈ 1.0

    s32 = fit_spline(Float32[0, 1], Float32[1f6, 1f6 + 3f0]; degree=1, intervals=1,
                     constraints=ValueAt(0.5f0, 0.5f0), shape=:nonnegative)
    @test s32(0.0f0) == 0.0f0 && s32(0.5f0) ≈ 0.5f0 && s32(1.0f0) ≈ 1.0f0

    # Zero-pinned feasible shape problem with zero unconstrained left coefficient.
    sz = fit_spline([0.0, 1.0], [0.0, 1.0]; degree=1, intervals=1,
                    constraints=(ValueAt(0.5, 0.0), ValueAt(1.0, 0.0)), shape=:nonnegative)
    @test sz(0.0) ≈ 0.0 atol=1e-14
    @test sz(1.0) == 0.0

    # Back-substitution overflow must throw rather than silently returning Inf/NaN.
    @test_throws ArgumentError fit_spline([0.0, 1e-4], [0.0, 1e306]; degree=1, knots=[0.0, 1.0])
    @test_throws ArgumentError fit_spline(Float32[0, 1f-3], Float32[0, 1f37]; degree=1, knots=Float32[0, 1])

    # Empty observation vectors must raise ArgumentError even when weights=nothing.
    @test_throws ArgumentError fit_spline(Float64[], Float64[]; degree=1, knots=[0.0, 1.0],
                                          constraints=(ValueAt(0, 0), ValueAt(1, 1)), loss=:l1)

    # Roughness quadrature at extreme tiny and huge Float32 spans stays active and finite.
    xt = Float32[0, 1f-12, 2f-12, 3f-12, 4f-12, 5f-12]
    yt = Float32[0, 1, 0, 1, 0, 1]
    s_free = fit_spline(xt, yt; degree=2, intervals=3, lambda=0f0, penalty=:roughness, order=2)
    s_smooth = fit_spline(xt, yt; degree=2, intervals=3, lambda=1f-33, penalty=:roughness, order=2)
    @test diagnostics(s_smooth).edf < diagnostics(s_free).edf - 0.5f0

    xh = Float32[0, 1f10, 2f10, 3f10, 4f10, 5f10]
    s_huge = fit_spline(xh, yt; degree=2, intervals=3, lambda=1f30, penalty=:roughness, order=2)
    @test all(isfinite, s_huge.coefficients) && diagnostics(s_huge).edf < 5f0

    # Extreme weight scales must keep selected-inverse leverage and HC2 bands finite.
    s_lo = fit_spline(Float32.(0:8), Float32.(0:8).^2; degree=3, intervals=2, weights=fill(1f-37, 9))
    @test all(isfinite, diagnostics(s_lo).leverage) && diagnostics(s_lo).edf ≈ 5f0
    b_lo = confidence_band(s_lo, 4.0f0; covariance=:hc2)
    @test isfinite(b_lo.stderr)

    s_hi = fit_spline(Float32.(0:8), Float32.(0:8).^2; degree=3, intervals=2, weights=fill(1f37, 9))
    @test all(isfinite, diagnostics(s_hi).leverage) && diagnostics(s_hi).edf ≈ 5f0

    # 1D histospline with preserve=true stays finite when edge * mean would overflow Float32.
    sh = fit_histospline(Float32[0, 1f20, 2f20, 3f20, 4f20], Float32[1f20, 2f20, 3f20, 4f20]; degree=2)
    @test all(isfinite, sh.coefficients) && cell_means(sh, Float32[0, 1f20, 2f20, 3f20, 4f20]) ≈ Float32[1f20, 2f20, 3f20, 4f20]

    # Periodic wrap boundary clamping and large-offset wrapping.
    br = [-2.0^-53, 0.5, 1.0 + 2.0^-52]
    sp = fit_spline([0.0, 0.25, 0.5, 0.75], [0.0, 1.0, 0.0, -1.0]; degree=1, knots=br, periodic=true)
    @test isfinite(sp(-2.0^-53 - 2.0^-60))
    sp_big = fit_spline([1e308, 1.25e308], [1.0, 2.0]; degree=1, knots=[1e308, 1.25e308, 1.5e308], periodic=true)
    @test isfinite(sp_big(-1e308)) && sp_big(-1e308) ≈ sp_big(1e308)
    @test isfinite(integral(sp_big, -1e308, -0.9e308))

    # Normalized LinearConstraint overflow rejection and large-span convexity.
    @test_throws ArgumentError fit_spline(Float32[0, 1], Float32[0, 1]; degree=1, intervals=1,
                                          constraints=LinearConstraint(Float32[1f-30, 0f0], 1f20))
    s_conv = fit_spline(Float32[0, 0.8f38, 1.6f38, 2.4f38, 3.3f38], Float32[0, 1, 4, 9, 16];
                        degree=2, knots=Float32[0, 1.1f38, 2.2f38, 3.3f38], shape=:convex)
    @test all(isfinite, s_conv.coefficients)

    # Large-weight repeated sites in curvature placement and pinball L1 loss.
    s_rep = fit_spline(Float32[0, 0, 1, 2, 3, 4], Float32[0, 1, 2, 3, 4, 5];
                       degree=2, intervals=2, placement=:curvature, weights=fill(1f38, 6))
    @test all(isfinite, s_rep.coefficients)
    s_l1 = fit_spline(Float32.(0:5), Float32.(0:5) .* 1f18; degree=1, intervals=1,
                      weights=fill(1f20, 6), loss=:l1)
    @test all(isfinite, s_l1.coefficients) && diagnostics(s_l1).converged

    # Large-offset cell edges in default _cell_axis avoid sum overflow.
    se_big = fit_histospline(Float32[1f38, 1.1f38, 1.2f38, 1.3f38, 1.4f38, 1.5f38],
                             Float32[1, 2, 3, 4, 5]; degree=3, preserve=false)
    @test all(isfinite, se_big.coefficients)

    # Bootstrap residual resampling freezes curvature knots on synthetic draws.
    xb = collect(range(0.0, 2.0; length=25))
    yb = sin.(2xb) .+ 0.05 .* cos.(17xb)
    bb = bootstrap_band(xb, yb, 1.0; degree=3, intervals=5, placement=:curvature,
                        samples=15, rng=Xoshiro(11))
    @test isfinite(bb.lower) && isfinite(bb.upper) && bb.lower <= bb.estimate <= bb.upper

    # Noiseless polynomial AICc and BIC select the parsimonious model with finite score.
    for rule in (:aicc, :bic)
        sel = select_spline(0:10, (0:10).^2; intervals=1:3, lambdas=[0.0, 0.1], criterion=rule)
        @test isfinite(sel.score) && sel.intervals == 1 && sel.lambda == 0.0
    end

    # Codex independent review regressions:
    # 1. Unrelated large coefficient must not mask an infeasible negative singleton pin.
    @test_throws ArgumentError fit_spline(Float32[0, 1], Float32[0, 1f12];
                                          degree=1, intervals=1,
                                          constraints=ValueAt(0, -0.1f0), shape=:nonnegative)

    # 2. Pinned monotone splines whose unique feasible solution is identically zero.
    sz1 = fit_spline(1:4, [0.0, 0.0, 0.0, -1.0]; degree=1, intervals=3,
                     shape=:increasing, constraints=ValueAt(1, 0))
    @test maximum(abs, sz1.coefficients) <= 1e-14
    sz2 = fit_spline(Float32.(1:4), Float32[1, 1, 0, 0]; degree=1, intervals=3,
                     shape=:increasing, constraints=ValueAt(4, 0))
    @test maximum(abs, sz2.coefficients) <= 1f-6
    for shapes in ((:increasing, :nonnegative), (:nonnegative, :increasing))
        sz6a = fit_spline(Float64.(1:6), Float64[0, 0, 2, 1, 0, 0]; degree=1, knots=Float64.(1:6),
                          constraints=ValueAt(6, 0), shape=shapes)
        @test maximum(abs, sz6a.coefficients) <= 1e-14
        sz6b = fit_spline(Float32.(1:6), Float32[2, 0, -1, -1, 1, 0]; degree=1, knots=Float32.(1:6),
                          constraints=ValueAt(6, 0), shape=shapes)
        @test maximum(abs, sz6b.coefficients) <= 1f-6
    end

    # 3. Seeded stress check across 200 feasible pinned monotone trials.
    rng = Xoshiro(2026)
    for _ in 1:200
        y_rand = randn(rng, 6)
        s_pin = fit_spline(1:6, y_rand; degree=1, intervals=5,
                           shape=:increasing, constraints=ValueAt(1, 0))
        @test abs(s_pin(1)) <= 1e-13
        @test minimum(diff(s_pin.coefficients)) >= -1e-12
    end

    # 4. Periodic wrapping at large origin preserves sub-ulp phase in evaluation and cell_means.
    Y = 1f6
    sp_off = fit_spline(Float32[Y, Y + 0.5f0], ones(Float32, 2); degree=1,
                        knots=Float32[Y, Y + 0.5f0, Y + 1], periodic=true)
    @test cell_means(sp_off, Float32[0.01, 0.02]) ≈ Float32[1.0]
    @test sp_off(0.01f0) ≈ 1.0f0

    # 5. Conditional confidence_band stays finite at extreme derivative / weight scales.
    s_ext = fit_spline(Float32[0, 1f-37], Float32[0, 1]; degree=1, intervals=1,
                       weights=Float32[1f6, 1f16])
    @test confidence_band(s_ext, 0; deriv=1, sigma=1).stderr ≈ 1f34 rtol=1f-5

    # 6. Scale-invariance of AICc and BIC down to subnormal Float32 RSS.
    xs = Float32.(0:10)
    ys = abs.(xs .- 5) .+ 0.2f0 .* mod.(xs, 2)
    for rule in (:aicc, :bic)
        r1 = select_spline(xs, ys; degree=1, intervals=1:2, lambdas=[0f0], criterion=rule)
        r2 = select_spline(xs, ys .* 1f-20; degree=1, intervals=1:2, lambdas=[0f0], criterion=rule)
        @test r1.intervals == 2 && r2.intervals == 2
    end

    # 7. _cell_axis with large opposite-signed edges avoids offset sum overflow.
    se_opp = fit_histospline(1f38 .* Float32[-1.6, -1.5, -1.4, 1, 1.1, 1.2, 1.3],
                             Float32.(1:6); degree=4, preserve=false)
    @test all(isfinite, se_opp.coefficients)

    # 8. Curvature placement with tiny duplicate weights beside huge weights avoids 0/0.
    s_dup = fit_spline(Float32[0, 1, 1, 2, 3, 4, 5, 6], Float32[0, 1, 2, 2, 5, 8, 4, 0];
                       weights=Float32[1f30, 1f-20, 1f-20, 1f30, 1f30, 1f30, 1f30, 1f30],
                       degree=2, intervals=3, placement=:curvature)
    @test s_dup.basis.breaks[2:3] ≈ Float32[3.111111, 4.222222] rtol=1f-5
end
