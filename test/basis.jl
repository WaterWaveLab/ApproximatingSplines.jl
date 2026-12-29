# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
const AS = ApproximatingSplines
@testset "Local basis, continuity and polynomial reproduction" begin
    for T in (Float32,Float64,BigFloat), p in 1:7
        u = collect(T,0:60)/60
        b = AS._basis(T[0,1//5,2//5,4//5,1],p)
        @test length(b)==4+p
        for x in u
            row = AS._row(b,x)
            @test sum(row) ≈ one(T)
            @test minimum(row)>=0
            @test count(!iszero,row)<=p+1
            @test abs(sum(AS._row(b,x,1))) <= 200eps(T)
        end
        s = fit_spline(reverse(u),reverse(u).^p;degree=p,knots=b.breaks)
        @test s.(u) ≈ u.^p
        @test derivative(s,T(0.5),p+1)==zero(T)
        @test integral(s,0,1) ≈ one(T)/(p+1)
        @test integral(s,1,0) ≈ -integral(s,0,1)
        for k in 0:min(3,p)
            @test derivative(s,T(0.5),k) ≈ T(factorial(p)÷factorial(p-k))/2^(p-k) rtol=2^12*p^3*eps(T)
        end
    end
end

@testset "Area locality and very narrow spans" begin
    x = collect(0.:0.125:10.)
    y = @. 1+1e17*max(0,1-x)^3
    s = fit_spline(x,y;intervals=10)
    a,b = 8.1,8.2
    @test iszero(AS._area_row(s.basis,a,b)[1:8])
    @test integral(s,a,b) ≈ (b-a)/6*(s(a)+4s((a+b)/2)+s(b))
    @test integral(s,a,nextfloat(a)) ≈ eps(a)*s(a)
    t = 0.3
    z = t+2eps(t)
    @test sum(AS._area_row(AS._basis([0.,t,z,1.],3),t,z)) ≈ z-t
    @test integral(s,a,a)==0
end

@testset "One cycle including seam and signed areas" begin
    x = collect(range(0,1,length=121))
    for p in 1:6
        t = [0.,0.05,0.27,0.38,0.68,0.85,1.]
        s = fit_spline(x,1 .+cospi.(2x);knots=t,periodic=true,degree=p,lambda=0.01)
        for k in 0:p-1
            @test isapprox(derivative(s,0,k),derivative(s,1,k);rtol=1e-9,atol=2e-8)
        end
        @test s(-0.8) ≈ s(1.2)
        @test integral(s,1,2) ≈ integral(s,0,1)
        @test integral(s,-1.2,2.3) ≈ 3integral(s,0,1)+integral(s,0.8,1)+integral(s,0,0.3)
        @test size(s.factor,1)<=2max(p,2)+1
        @test diagnostics(s).edf <= length(t)-1
    end
    s = fit_spline(x,fill(5.,length(x));degree=5,periodic=true,intervals=2)
    @test integral(s,-2,2) ≈ 20
    @test s(1.5) ≈ 5
    t = [0.,0.1,0.17,0.38,0.55,0.79,0.89,0.91,1.]
    localfit = fit_spline(t,[1,1,1,1,1e17,1,1,1,1];degree=1,knots=t,periodic=true)
    @test integral(localfit,0.92,1.1) ≈ 0.18
    @test integral(localfit,1.1,0.92) ≈ -0.18
end

@testset "Integration over one floating-point step" begin
    shift = 2.0^52
    x = collect(0.:64.)
    s = fit_spline(shift .+ x,x;degree=1,intervals=1)
    @test integral(s,shift,shift+1) ≈ 0.5
    for degree in (2,3)
        opts = (;degree,intervals=64,penalty=:roughness,lambda=.2,order=1)
        a = fit_spline(x,sin.(x);opts...)
        b = fit_spline(x .+ shift,sin.(x);opts...)
        @test a.(x) ≈ b.(x .+ shift)
    end
end

@testset "Signed zeros locate the same span" begin
    s = fit_spline([-0.,0.,1.,2.],[1.,1.,2.,3.];degree=1,knots=[0.,2.],
                   constraints=ValueAt(-0.,1))
    @test s(-0.) == s(0.) == 1
    @test integral(s,-0.,1.) ≈ 1.5
    v = fit_spline([-1.,0.,1.],[1.,0.,2.];degree=1,knots=[-1.,0.,1.])
    @test derivative(v,-0.) == derivative(v,0.) ≈ 2
    @test integral(v,-1.,-0.) ≈ 0.5
end
