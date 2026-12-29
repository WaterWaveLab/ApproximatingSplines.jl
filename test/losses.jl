# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using Random: Xoshiro

@testset "Resistance to one symmetric-site spike" begin
    for T in (Float32,Float64,BigFloat)
        x = T.(collect(-5:5))
        y = 2 .+ 3x
        y[6] += 12
        options = (;degree=1,intervals=1)
        # Ten unclipped residuals balance one clipped residual of size two.
        h = fit_spline(x,y; options..., loss=:huber, scale=1, tuning=2)
        b = fit_spline(x,y; options..., loss=:tukey, scale=1, tuning=4)
        m = fit_spline(x,y; options..., loss=:l1)
        tol = 10sqrt(eps(T))
        for s in (h,b,m)
            d = diagnostics(s)
            @test s(0) isa T
            @test d.converged
            @test 1 <= d.iterations <= 200
            @test derivative(s,0) ≈ T(3) atol=tol
            @test d.residuals ≈ y - s.(x)
            @test d.rss ≈ sum(abs2,d.residuals)
        end
        @test h(0) ≈ T(11//5) atol=tol
        @test b(0) ≈ T(2) atol=tol
        @test m(0) ≈ T(2) atol=tol
        for loss in (:huber,:tukey)
            auto = fit_spline(x,y; options..., loss)
            @test diagnostics(auto).converged
            @test auto(0) ≈ T(2) atol=tol
        end
        weights = ones(T,length(y))
        weights[6] = 2
        hw = fit_spline(x,y; options..., weights, loss=:huber, scale=1, tuning=2)
        @test hw(0) ≈ T(12//5) atol=tol
        @test diagnostics(hw).rss ≈ sum(weights.*abs2.(y - hw.(x)))
        weights[6] = 0
        for loss in (:l1,:huber,:tukey,:expectile,:quantile)
            s = fit_spline(x,y; options..., weights, loss)
            @test s.(x) ≈ 2 .+ 3x atol=tol
        end
    end
end

@testset "Spikes on flat and offset records" begin
    for (T,datum) in ((Float32,1000),(Float64,10^10))
        x = T.(collect(-5:5))
        for y in (zeros(T,length(x)), T(datum) .+ T(0.01).*x)
            height = y[6]
            y[6] += T(0.5)
            for loss in (:huber,:tukey,:l1)
                s = fit_spline(x,y; degree=1,intervals=1,loss)
                @test diagnostics(s).converged
                @test abs(s(0)-height) <= 32eps(T)*max(one(T),height)
            end
        end
    end
end

@testset "Complementarity on both sides of a dominant reading" begin
    x = collect(0.:10.)
    y = copy(x)
    y[6] = 50
    for weight in (1e10,1e12,1e14), reverse_order in (false,true)
        v = reverse_order ? reverse(x) : x
        s = fit_spline(v,y;degree=1,intervals=1,loss=:l1,weights=[weight;ones(10)])
        @test diagnostics(s).converged
        @test s.(v) ≈ x atol=1e-8
        @test derivative(s,5) ≈ (reverse_order ? -1 : 1) atol=1e-9
    end
end

@testset "Low-weight background cannot set the robust scale" begin
    x = [collect(-5.:5.); range(-4.5,4.5;length=15)]
    y = [zeros(11); 50 .* (-1.).^(0:14)]
    y[6] = 2
    w = [ones(11);fill(1e-6,15)]
    for loss in (:tukey,:huber)
        s = fit_spline(x,y;degree=1,intervals=1,weights=w,loss)
        @test diagnostics(s).converged
        @test abs(s(0)) < 1e-6
    end
    @test ApproximatingSplines._weighted_median([5.,3.,1.],[2.,1.,1.]) == 4
    @test ApproximatingSplines._weighted_median([0.,2.,8.],[1e308,1e308,1e308]) == 2
end

@testset "Active faces in quantile fits" begin
    for T in (Float32,Float64,BigFloat)
        x = T.(collect(0:16))
        y = T(18) .- x
        # Nondecreasing fits to these decreasing data pool all observations.
        for q in (0.1,0.5,0.9)
            s = fit_spline(x,y; degree=2,intervals=4,shape=:increasing,
                           loss=:quantile,level=q)
            expected = sort(y)[ceil(Int,q*length(y))]
            @test diagnostics(s).converged
            @test minimum(diff(s.coefficients)) >= -100eps(T)
            @test maximum(abs,s.(x) .- expected) < sqrt(eps(T))
        end
        z = fit_spline(x,-y; degree=2,intervals=4,shape=:nonnegative,loss=:l1)
        @test diagnostics(z).converged
        @test maximum(abs,z.coefficients) < 100eps(T)
    end
end

@testset "Asymmetric losses and penalised median" begin
    x = repeat([0.,1.],5)
    y = 3x .+ repeat(1:5;inner=2)
    line = (;degree=1,intervals=1)
    for (side,q,m,e) in ((:upper,0.75,4,11/3),(:lower,0.25,2,7/3))
        for (method,answer) in ((:quantile,m),(:expectile,e))
            s = fit_envelope(x,y; line..., method, side, level=q)
            @test diagnostics(s).loss == method
            @test diagnostics(s).converged
            @test s(0) ≈ answer
            @test s(1) ≈ answer+3
            @test diagnostics(s).residuals ≈ y - s.(x)
        end
    end
    smooth = (;line...,lambda=2,order=1)
    e = fit_spline(x,y; smooth..., loss=:expectile, level=0.5)
    @test e.(x) ≈ fit_spline(x,y; smooth...).(x)
    # The slope minimises 4 - slope + 2*slope² near its minimum.
    z = fit_spline([0,1],[-2,2]; smooth..., loss=:l1)
    @test diagnostics(z).converged
    @test z(1)-z(0) ≈ 0.25 atol=1e-7
    # With a pinned origin, the fitted slope is the weighted median
    # of the individual slopes, with weights w_i times abs(x_i).
    p = fit_spline([1,3,2,3],[1,12,6,15]; degree=1,knots=[0,3],loss=:l1,
                   weights=[1,2,1,1],constraints=(ValueAt(0,0),))
    @test diagnostics(p).converged
    @test p(0) ≈ 0 atol=1e-10
    @test derivative(p,0) ≈ 4
    # A vertex of the unpenalised piecewise linear loss lies on two data.
    u = [5.,2.,1.,0.,7.,3.,6.,4.]
    v = [1.,2.,1.,7.,4.,0.,6.,6.]
    w = [1.,2.,3.,1.,3.,2.,5.,4.]
    for q in (0.01,0.28,0.5,0.959)
        loss(r) = sum(w.*max.(q*r,(q-1)*r))
        optimum = minimum(loss(v .- v[i] .- (u .- u[i]) .* ((v[j]-v[i])/(u[j]-u[i])))
                          for i in eachindex(u) for j in 1:i-1)
        s = fit_spline(u,v; line..., loss=:quantile, weights=w, level=q)
        @test diagnostics(s).converged
        @test loss(v - s.(u)) ≈ optimum atol=1e-8
    end
end

@testset "Peeling keeps both end sites and only removes points" begin
    x = [-1,0,1,0,0,0]
    y = [0,-4,0,-1,1,4]
    weights = ones(length(x))
    line = (;degree=1,intervals=1)
    for (side,sign) in ((:upper,1),(:lower,-1))
        for (passes,at_mid) in enumerate((0,5/4,4/3))
            s = fit_envelope(x,y; line..., weights, side, passes)
            @test diagnostics(s).loss == :peel
            @test diagnostics(s).iterations == passes
            @test s(0) ≈ sign*at_mid atol=1e-14
            @test s(-1) ≈ s(1) atol=1e-14
            @test diagnostics(s).residuals ≈ y - s.(x)
        end
    end
    @test all(isone,weights)
    t = collect(1:9)
    exact = fit_envelope(t,1 .+ t; degree=2,intervals=2,passes=3)
    @test exact.(t) ≈ 1 .+ t
    x = repeat([0.,1.];inner=4)
    y = repeat(0.:3.,2)
    for (side,level) in ((:lower,0.),(:upper,3.))
        s = fit_envelope(x,y;side,passes=3,endpoints=:extreme,line...)
        @test s(0.5) ≈ level atol=1e-13
        @test fit_envelope(x,y;side,passes=3,line...)(0.5) ≈ 1.5
    end
    @test_throws ArgumentError fit_envelope(x,y;endpoints=:bad,line...)
end

@testset "Calibrated noise and a high-dimensional pilot" begin
    x = collect(-10.:10.)
    y = Float64.(iszero.(x))
    w = [iseven(i) ? 100. : 0.01 for i in x]
    opts = (;degree=1,intervals=1,weights=w,scale=1,weighting=:precision)
    h = fit_spline(x,y;loss=:huber,tuning=2,opts...)
    @test h(0) ≈ 20/(1000+0.1)
    @test abs(fit_spline(x,y;loss=:tukey,opts...)(0)) < 1e-10
    @test_throws ArgumentError fit_spline(x,y;weighting=:precision)
    @test_throws ArgumentError fit_spline(x,y;loss=:huber,weighting=:unknown)
    # Two groups fit two independent medians. After removing those zeros
    # the six standardised magnitudes are 1, 1, 2, 10, 10, 99. Only the
    # last reading in group two is clipped, with threshold 1.345 * 6/0.675.
    for a in (1e7,1e10)
        u = [0,0,0,1,1,1,1,1]
        v = [0,10/a,-10/a,-1,0,1,2,100]
        weights = [a^2,a^2,a^2,1,1,1,1,1]
        fit = fit_spline(u,v;weights,degree=1,intervals=1,loss=:huber,weighting=:precision)
        @test diagnostics(fit).converged
        @test fit(1) ≈ 0.5 + 1.345*6/0.675/4
    end
    for (n,J) in ((12,4),(15,5))
        t = collect(range(0.,1.;length=n))
        z = sinpi.(t) .+ 0.05randn(Xoshiro(123),n)
        pilot = fit_spline(t,z;intervals=J,loss=:l1)
        for loss in (:huber,:tukey)
            s = fit_spline(t,z;intervals=J,loss)
            @test diagnostics(s).converged
            @test maximum(abs,s.(t)-pilot.(t)) > 1e-4
        end
    end
end

@testset "Bootstrap refits with fixed sites" begin
    x = collect(-3.:3.)
    y = 3 .+ 2x
    line = (;degree=1,intervals=1)
    opts = (;line...,samples=21,confidence=0.8)
    for resampling in (:wild,:residual)
        band = bootstrap_band(x,y,[-1,1]; opts..., rng=Xoshiro(7), resampling,deriv=1)
        @test band.estimate ≈ [2,2]
        @test band.lower ≈ band.estimate
        @test band.upper ≈ band.estimate
        area = bootstrap_band(x,y,(-3,3); opts..., rng=Xoshiro(7), resampling)
        @test area.estimate ≈ 18
        @test area.lower ≈ area.estimate
        @test area.upper ≈ area.estimate
    end
    y[4] += 7
    # Explicitly resample the errors. For centred x the intercept is the mean.
    for resampling in (:residual,:wild)
        rng = Xoshiro(42)
        r = y .- (4 .+ 2x)
        values = sort([4 + sum(resampling == :wild ? (rand(rng,Bool) ? e : -e) :
                              rand(rng,r) for e in r)/7 for _ in 1:21])
        b = bootstrap_band(x,y,0; opts..., rng=Xoshiro(42), resampling)
        @test b.estimate ≈ 4
        @test b.lower ≈ values[3]
        @test b.upper ≈ values[19]
    end
    robust = bootstrap_band(x,y,0; opts..., loss=:huber, scale=1, rng=Xoshiro(83))
    @test robust.estimate ≈ 3 + 1.345/6
    @test robust.lower <= robust.upper
    asym = bootstrap_band(x,y,0; opts..., fit=fit_envelope, method=:quantile,
                          level=0.6,rng=Xoshiro(14))
    @test asym.estimate ≈ 3
    @test asym.lower <= asym.upper
end

@testset "Explicit failures and iteration limits" begin
    x,y = collect(0:5), [0,1,2,9,4,5]
    line = (;degree=1,intervals=1)
    opts = (;line...,loss=:huber,scale=1)
    @test !diagnostics(fit_spline(x,y; opts..., maxiter=1)).converged
    for kw in ((;maxiter=0),(;scale=-1),(;tuning=NaN),(;tol=0),(;level=0.8))
        @test_throws ArgumentError fit_spline(x,y; opts..., kw...)
    end
    @test_throws ArgumentError fit_spline(x,y; line..., loss=:invalid)
    @test_throws ArgumentError fit_spline(x,y; line..., loss=:l1,scale=2)
    @test_throws ArgumentError fit_spline(x,y; line..., loss=:quantile,level=1)
    @test_throws ArgumentError fit_spline(x,y; line..., loss=:expectile,level=0)
    for kw in ((;passes=0),(;side=:other),(;level=0.2),(;method=:none),
               (;method=:quantile,level=0.2),(;method=:expectile,passes=3))
        @test_throws ArgumentError fit_envelope(x,y; line..., kw...)
    end
    for kw in ((;resampling=:other),(;confidence=1),(;samples=1),(;deriv=-1))
        @test_throws ArgumentError bootstrap_band(x,y,1; line..., kw...)
    end
    @test_throws ArgumentError bootstrap_band(x,y,1; opts...,maxiter=1)
    @test_throws ArgumentError bootstrap_band(x,y,(0,1); line...,deriv=1)
end

@testset "Resampling cases and leverage-adjusted errors" begin
    x = collect(-8.:8.)
    y = @. 2 + 0.7x + cos(3x)
    w = @. 1+x^2
    opts = (;degree=1,intervals=1,weights=w,samples=21,confidence=0.8)
    s = fit_spline(x,y;degree=1,intervals=1,weights=w)
    A = hcat(ones(length(x)),x)
    H = A*((A'*Diagonal(w)*A) \ (A'*Diagonal(w)))
    err = (y-H*y)./sqrt.(1 .- diag(H))
    pool = sqrt.(w).*err
    pool .-= sum(pool)/length(pool)
    for resampling in (:wild,:residual,:pairs)
        rng = Xoshiro(71)
        ref = map(1:21) do _
            if resampling == :pairs
                idx = [rand(rng,collect(eachindex(x))) for _ in x]
                return first((sqrt.(w[idx]).*A[idx,:]) \ (sqrt.(w[idx]).*y[idx]))
            end
            r = resampling == :wild ? [rand(rng,Bool) ? v : -v for v in err] :
                [rand(rng,pool)/sqrt(a) for a in w]
            first((sqrt.(w).*A) \ (sqrt.(w).*(s.(x)+r)))
        end
        sort!(ref)
        b = bootstrap_band(x,y,0;resampling,rng=Xoshiro(71),opts...,adjust_leverage=resampling!=:pairs)
        @test b.lower ≈ ref[3]
        @test b.upper ≈ ref[19]
    end
    for method in (:peel,:expectile,:quantile)
        @test_throws ArgumentError bootstrap_band(x,y,0;opts...,resampling=:wild,
                                                   fit=fit_envelope,method)
    end
    for loss in (:quantile,:expectile)
        centre = bootstrap_band(x,y,0;opts...,loss,resampling=:wild,rng=Xoshiro(42))
        @test centre == bootstrap_band(x,y,0;opts...,loss,level=0.5,resampling=:wild,rng=Xoshiro(42))
        @test_throws ArgumentError bootstrap_band(x,y,0;opts...,loss,level=0.1,resampling=:wild)
    end
    @test_throws ArgumentError bootstrap_band(x,y,0;opts...,adjust_leverage=true,resampling=:pairs)
    @test_throws ArgumentError bootstrap_band(x,y,0;opts...,adjust_leverage=true,lambda=1,order=1)
    @test_throws ArgumentError bootstrap_band(0:3,0:3,1;adjust_leverage=true)
end
