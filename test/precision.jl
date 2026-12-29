# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using DoubleFloats: Double64

@testset "Four working precisions" begin
    for T in (Float32,Float64,Double64,BigFloat)
        x = T.(0:20)/20
        y = x.^5
        s = fit_spline(x,y;degree=5,intervals=2)
        @test s isa Spline{T}
        @test eltype(s.factor)==T
        @test abs(s(T(0.5))-T(1)/32) <= 50eps(T)
        @test abs(derivative(s,T(0.5),3)-15) <= 10^5*eps(T)
        @test abs(integral(s,0,1)-T(1)/6) <= 50eps(T)
        @test invert(s,T(1)/32) ≈ T(0.5)
        @test confidence_band(s,T(0.5);sigma=1).stderr isa T
        noisy = fit_histospline(x,diff(x.^2)./diff(x);intervals=2,lambda=T(1))
        se = confidence_band(noisy,(0,1);sigma=T(1),covariance=:sampling).stderr
        @test se isa T && abs(se-inv(sqrt(T(20)))) < 20eps(T)
        c = fit_spline(x,y;degree=2,intervals=3,shape=:increasing,
                       constraints=ValueAt(0,0),penalty=:roughness,lambda=1//8)
        @test isapprox(c(0),zero(T);atol=100eps(T))
        @test fit_histospline(x,diff(x.^2)./diff(x)) isa Spline{T}
        @test fit_spline(x,y;loss=:huber,scale=1) isa Spline{T}
        @test fit_curve(x,y)(T(0)).x isa T
        @test fit_surface(x,x,x*y';degree=2,intervals=1)(T(0),T(0)) isa T
        grid = fit_histospline(x,x,x[2:end]*y[2:end]';degree=2)
        @test grid isa SplineSurface{T}
        @test integral(grid,0,1,0,1) isa T
        @test cell_means(grid,0:1,0:1) isa Matrix{T}
        @test abs(integral(grid,0,1,0,1) - sum(x)*sum(y)/400) < 20eps(T)
        regular = fit_histospline(x,x,x[2:end]*y[2:end]';intervals=1,lambda=T(1))
        @test abs(integral(regular,0,1,0,1) - integral(grid,0,1,0,1)) < 50eps(T)
    end
end
