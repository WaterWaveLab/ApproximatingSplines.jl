# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
@testset "Smoother diagonal, deletion and information scores" begin
    x = collect(range(-1,1,length=27))
    w = 1 .+ x.^2
    y = sin.(3x) .+ 0.04*cos.(39x)
    n = length(x)
    for cyclic in (false,true), λ in (0.,0.012)
        knots = collect(range(-1,1,length=7))
        opts = (;periodic=cyclic,lambda=λ)
        s = fit_spline(x,y;knots,weights=w,opts...)
        B = reduce(vcat,[ApproximatingSplines._row(s.basis,u)' for u in x])
        m = size(B,2)
        E = Matrix{Float64}(I,m,m)
        D = diff(diff(cyclic ? vcat(E,E[1:2,:]) : E;dims=1);dims=1)
        A = sqrt.(w).*B
        M = A'*A+λ*D'*D
        H = A*(M \ A')
        @test diagnostics(s).leverage ≈ diag(H)
        @test diagnostics(s).edf ≈ tr(H)
        @test s.coefficients ≈ vcat(A,sqrt(λ)*D) \ vcat(sqrt.(w).*y,zeros(size(D,1)))
        @test confidence_band(s,x;sigma=1).stderr ≈ sqrt.(diag(H)./w)
        band = confidence_band(s,x;sigma=1,covariance=:sampling)
        @test band.stderr ≈ sqrt.(diag(H*H')./w)
        @test band.estimate ≈ s.(x)
        for k in 1:2
            v = ApproximatingSplines._row(s.basis,0.13,k)
            @test confidence_band(s,.13;sigma=2,deriv=k).stderr ≈ 2sqrt(dot(v,M \ v))
            @test confidence_band(s,.13;sigma=2,deriv=k,covariance=:sampling).stderr ≈
                2norm(A*(M \ v))
        end
        row = ApproximatingSplines._area_row(s.basis,-0.4,0.9)
        @test confidence_band(s,(-0.4,0.9);sigma=1,prediction=3).stderr ≈ sqrt(dot(row,M \ row)+9)
        @test confidence_band(s,(-0.4,0.9);sigma=1,prediction=3,covariance=:sampling).stderr ≈
            hypot(norm(A*(M \ row)),3)
        rss = diagnostics(s).rss
        df = tr(H)+1
        deleted = map(1:n) do i
            indices = setdiff(1:n,i)
            loo = fit_spline(x[indices],y[indices];knots,weights=w[indices],opts...)
            w[i]*(loo(x[i])-y[i])^2
        end
        for (rule,target) in ((:gcv,n*rss/(n-tr(H))^2),(:loocv,sum(deleted)/n),
                              (:aicc,n*log(rss/n)+2df*n/(n-df-1)),
                              (:bic,n*log(rss/n)+df*log(n)),(:morozov,abs(rss-n/4)))
            choice = select_spline(x,y;weights=w,periodic=cyclic,intervals=6,
                                   lambdas=[λ],criterion=rule,sigma=.5)
            @test choice.score ≈ target
        end
    end
    grid = select_spline(x,y;intervals=[2,4,7],lambdas=[0,.01,1])
    @test length(grid.trials)==9
    @test grid.score==minimum(r.score for r in grid.trials)
    @test grid.score==only(r.score for r in grid.trials if
                            r.intervals==grid.intervals && r.lambda==grid.lambda)
    @test_throws ArgumentError select_spline(x,y;criterion=:morozov)
    @test_throws ArgumentError select_spline(x,y;criterion=:absent)
    @test_throws ArgumentError select_spline(x,y;intervals=[40],lambdas=[0])
    @test_throws ArgumentError confidence_band(fit_spline(0:3,0:3),1)
    @test_throws ArgumentError confidence_band(grid.fit,0;covariance=:unknown)
end

@testset "Sampling variation of a measured area" begin
    x = [0.,0.18,0.39,0.47,0.66,0.9,1.]
    m = [0.7,1.1,2.1,2.8,2.3,1.7]
    w = [1.,0.5,1.2,2,0.3,0.4]
    σ = 0.05
    for preserve in (true,false), λ in (0.,0.27)
        fit(v) = fit_histospline(x,v;weights=w,intervals=2,lambda=λ,preserve,
                                 constraints=SlopeAt(0,0))
        s = fit(m)
        # The map is affine. Compute each column of its Jacobian by
        # perturbing one independent reading by its standard deviation.
        perturbed = [fit(m + (eachindex(m) .== i)*(σ/sqrt(w[i]))) for i in eachindex(m)]
        for (site,k) in ((0.4,0),(0.2,1),(0.6,2),((0.07,0.88),0),((1.,0.),0))
            query(q) = site isa Tuple ? integral(q,site...) : derivative(q,site,k)
            ref = norm(query.(perturbed) .- query(s))
            band = confidence_band(s,site;deriv=k,sigma=σ,covariance=:sampling)
            @test band.estimate ≈ query(s)
            @test band.stderr ≈ ref atol=5e-13
        end
        @test confidence_band(s,0;deriv=1,sigma=σ,covariance=:sampling).stderr < 1e-13
        if preserve
            @test confidence_band(s,(0,1);sigma=σ).stderr < 1e-14
            @test confidence_band(s,(0,1);sigma=σ,covariance=:sampling).stderr ≈
                σ*norm(diff(x)./sqrt.(w))
        end
    end
    full = fit_histospline(x,m;weights=w)
    @test_throws ArgumentError confidence_band(full,0.5)
    pin = Area(0,1,dot(m,diff(x)))
    fixed = fit_histospline(x,m;preserve=false,constraints=pin,lambda=0.06)
    @test confidence_band(fixed,(0,1);sigma=σ,covariance=:sampling).stderr < 1e-14
    for opts in ((;constraints=pin),(;weights=[0;w[2:end]]))
        s = fit_histospline(x,m;intervals=1,opts...)
        @test_throws ArgumentError confidence_band(s,0.5;sigma=1,covariance=:sampling)
    end
    # For unequal cells the unpenalised projection can be oblique. Its
    # expected residual sum is the squared Frobenius norm of I-H.
    project(v) = fit_histospline(x,v;weights=w,intervals=1)
    s = project(m)
    H = hcat([cell_means(project(Float64.(eachindex(m) .== i)),x) for i in eachindex(m)]...)
    ν = sum(abs2,Diagonal(sqrt.(w))*(I-H)*Diagonal(1 ./ sqrt.(w)))
    @test ApproximatingSplines._residual_dof(s) ≈ ν
    @test confidence_band(s,0.2).stderr ≈ confidence_band(s,0.2;sigma=sqrt(diagnostics(s).rss/ν)).stderr
end

@testset "Independent unequal errors and deletion guards" begin
    x = collect(0.:0.2:3.)
    w = @. 1/(1+x^2)
    y = sin.(x) .+ 0.1cos.(11x)
    for pinned in (false,true)
        A = pinned ? hcat(x,x.^2) : hcat(ones(length(x)),x,x.^2)
        pins = pinned ? ValueAt(0,0) : ()
        s = fit_spline(x,y;degree=2,intervals=1,weights=w,constraints=pins)
        M = (A'*Diagonal(w)*A) \ (A'*Diagonal(w))
        H = A*M
        r = (y-H*y)./sqrt.(1 .- diag(H))
        noise = M*Diagonal(r)
        v = pinned ? [1.,3.] : [0.,1.,3.]
        band = confidence_band(s,1.5;deriv=1,covariance=:hc2)
        @test band.stderr ≈ norm(noise'*v)
        @test confidence_band(s,x;covariance=:hc2).stderr ≈ vec(sqrt.(sum(abs2,A*noise;dims=2)))
        @test_throws ArgumentError confidence_band(s,2;covariance=:hc2,sigma=1)
    end
    for opts in ((;lambda=1.),(;intervals=13))
        s = fit_spline(x,y;opts...)
        @test_throws ArgumentError confidence_band(s,0;covariance=:hc2)
    end
    choice = select_spline(0:6,[0,10,0,10,0,10,0];criterion=:morozov,sigma=1,
                           intervals=[4,1],lambdas=[0])
    @test isinf(first(choice.trials).score) && choice.intervals==1
end

@testset "Integrated derivative and adaptive knots" begin
    x = collect(0.:0.01:1.)
    y = sin.(8x)
    # In a quadratic space the exact roughness term is four times c₂².
    X = hcat(ones(length(x)),x,x.^2)
    c = vcat(X,[0 0 2]) \ [y;0.]
    s = fit_spline(x,y;degree=2,intervals=1,penalty=:roughness,lambda=1)
    @test s.(x) ≈ X*c
    for degree in 2:6
        s = fit_spline(x,1 .+ 2x;degree,intervals=4,penalty=:roughness,lambda=0.3)
        @test s.(x) ≈ 1 .+ 2x
    end
    shelf = tanh.(25 .* (x .- 0.42))
    fine = adaptive_spline(x,shelf;maxintervals=12)
    coarse = adaptive_spline(x,shelf;maxintervals=12,prune=0.08)
    @test fine.rmse < 0.01
    @test count(v->0.3<v<0.55, fine.inserted)>4
    @test !isempty(coarse.removed)
    @test maximum(abs.(coarse.fit.(x).-fine.fit.(x))) <= coarse.bound+1e-12
    @test coarse.bound <= 0.08
    flat = adaptive_spline(x,x.^2;intervals=7,maxintervals=7,prune=1e-10)
    @test length(flat.removed)==6
    @test_throws ArgumentError adaptive_spline(x,y;prune=-1)
end

@testset "Rank, saturation and individual deletion failures" begin
    for (x,p,j) in ((collect(range(0.,1.;length=14)),5,9),([0.;collect(1.75:1:18);18],1,18))
        y = sin.(4x)
        s = fit_spline(x,y;degree=p,intervals=j)
        @test diagnostics(s).edf == length(x)
        @test all(isone,diagnostics(s).leverage)
        @test_throws ArgumentError confidence_band(s,0.5)
        r = select_spline(x,y;degree=p,intervals=j,lambdas=[0.,0.1])
        @test isinf(r.trials[1].score) && r.lambda == 0.1
    end
    z = collect(range(0.,1.;length=19))
    x = vcat(z,z[setdiff(1:19,18)])
    r = select_spline(x,sin.(x);intervals=16,lambdas=[0.,0.1],criterion=:loocv)
    @test isinf(r.trials[1].score) && isfinite(r.score)
    x = collect(0.:.1:1.)
    r = select_spline(x,sinpi.(x);degree=1,intervals=1:2,lambdas=[0.],
                      constraints=(ValueAt(0,0),ValueAt(0.5,1),ValueAt(1,0)))
    @test isinf(r.trials[1].score) && r.intervals==2
end

@testset "A mandatory break survives pruning" begin
    x,y = 0.:0.1:1.,zeros(11)
    opts = (;degree=1,intervals=2,maxintervals=2,prune=10)
    pins = (ValueAt(0,0),ValueAt(0.5,1),ValueAt(1,0))
    pinned = adaptive_spline(x,y;opts...,constraints=pins)
    @test isempty(pinned.removed)
    @test pinned.fit(0.5) ≈ 1
    penalised = adaptive_spline(x,y;opts...,lambda=1)
    @test isempty(penalised.removed)
    @test penalised.bound == 0
end

@testset "Ignored extremes cannot attract adaptive knots" begin
    x = collect(0.:0.05:1.)
    y = sin.(4x)
    weights = ones(length(x))
    for i in (3,10,18)
        v,w = copy(y),copy(weights)
        v[i],w[i] = 1e200,0
        opts = (;degree=2,intervals=2,maxintervals=6)
        a = adaptive_spline(x,v;weights=w,opts...)
        b = adaptive_spline(x[w .> 0],v[w .> 0];opts...)
        @test a.inserted == b.inserted
        @test a.rmse ≈ b.rmse
    end
end

@testset "Discarded readings at both ends of the domain" begin
    x = collect(0.:10.)
    y = x.^2
    y[1],y[end] = 1e200,-1e200
    opts = (;degree=2,weights=[0;ones(9);0])
    for placement in (:uniform,:curvature,:quantile)
        s = fit_spline(x,y;opts...,intervals=2,placement)
        @test extrema(s.basis.breaks) == (0,10)
        @test s.(x) ≈ x.^2
        @test iszero(diagnostics(s).leverage[1])
        @test iszero(diagnostics(s).leverage[end])
        @test diagnostics(s).residuals[[1,end]] == [1e200,-1e200]
    end
    @test select_spline(x,y;opts...,intervals=1:2,lambdas=[0]).fit.(x) ≈ x.^2
    @test adaptive_spline(x,y;opts...,maxintervals=3).fit.(x) ≈ x.^2
    @test fit_envelope(x,y;opts...,intervals=2).(x) ≈ x.^2
end

@testset "Selection with custom knots, placements and type stability" begin
    x = collect(range(0.0, 4.0; length=41))
    y = sin.(2x) .+ 0.05 .* cos.(19x)
    knots = [0.0, 0.4, 1.1, 2.3, 3.2, 4.0]
    by_knots = select_spline(x, y; knots, lambdas=[0.0, 1e-3, 1e-1], penalty=:roughness)
    @test by_knots.intervals == 5
    @test by_knots.fit.basis.breaks == knots
    @test length(by_knots.trials) == 3
    @test_throws ArgumentError select_spline(x, y; knots, intervals=5)
    @test_throws ArgumentError select_spline(x, y; knots, placement=:quantile)
    @test_throws ArgumentError select_spline(x, y; placement=:unknown)
    for placement in (:quantile, :curvature)
        sel = select_spline(x, y; intervals=3:6, lambdas=[0.0, 1e-2], placement)
        @test isfinite(sel.score)
        @test length(sel.trials) == 8
    end
    # Verify type inference across evaluation, calculus, queries and bands.
    s = fit_spline(0:0.2:4, sin.(0:0.2:4); degree=3, intervals=4)
    sm = fit_spline(0:0.2:4, (0:0.2:4).^2; degree=2, intervals=2)
    c = fit_curve([0,1,0], [0,1,2]; degree=2)
    surf = fit_surface(0:4, 0:4, [a+b for a in 0:4, b in 0:4]; degree=2, intervals=1)
    @test (@inferred s(1.2)) isa Float64
    @test (@inferred derivative(s, 1.2, 1)) isa Float64
    @test (@inferred integral(s, 0.5, 2.5)) isa Float64
    @test (@inferred diagnostics(s)) isa SplineDiagnostics{Float64}
    @test (@inferred spline_roots(s, 0.0)).points isa Vector{Float64}
    @test (@inferred invert(sm, 4.0)) isa Float64
    @test (@inferred turning_points(s)).maxima isa Vector{Float64}
    @test (@inferred inflections(s)).points isa Vector{Float64}
    @test (@inferred confidence_band(s, 1.2)).stderr isa Float64
    @test (@inferred confidence_band(s, [1.0, 2.0])).stderr isa Vector{Float64}
    @test (@inferred confidence_band(s, (0.5, 2.5))).stderr isa Float64
    @test (@inferred cell_means(s, 0:1:4)) isa Vector{Float64}
    @test (@inferred c(0.5)).x isa Float64
    @test (@inferred derivative(c, 0.5, 1)).y isa Float64
    @test (@inferred surf(1.0, 2.0)) isa Float64
    @test (@inferred gradient(surf, 1.0, 2.0)).x isa Float64
    @test (@inferred hessian(surf, 1.0, 2.0)) isa Matrix{Float64}
    @test (@inferred laplacian(surf, 1.0, 2.0)) isa Float64
    @test (@inferred slope_squared(surf, 1.0, 2.0)) isa Float64
    @test (@inferred integral(surf, 0, 2, 0, 3)) isa Float64
    @test (@inferred cell_means(surf, 0:2:4, 0:2:4)) isa Matrix{Float64}
end
