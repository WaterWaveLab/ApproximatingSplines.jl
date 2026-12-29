# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
@testset "Integrating and transferring profiles" begin
    edges = [0.0,0.04,0.31,0.37,0.57,0.68,0.83,0.92,1.]
    y = sin.(edges[2:end])
    s = fit_histospline(edges,y)
    @test cell_means(s,edges) ≈ y
    fine = range(0,1;length=358)
    @test dot(cell_means(s,fine),diff(fine)) ≈ dot(y,diff(edges))
    p = fit_spline(edges,cospi.(2edges);intervals=4,periodic=true)
    extended = [-1.25,0.2,0.9,2.1,2.3]
    @test dot(cell_means(p,extended),diff(extended)) ≈ integral(p,-1.25,2.3)
    @test_throws ArgumentError cell_means(s,[1])
    @test_throws ArgumentError cell_means(s,[0,1,1])
    @test_throws DomainError cell_means(s,[0,1.1])
end

@testset "Analytical bed on unequal cells" begin
    # Independent moments of each cell. The polynomial contains mixed terms
    # of the highest degree on both axes.
    for T in (Float32,Float64,BigFloat)
        x = T[-1,-0.8,-0.56,-0.19,0.15,0.38,0.63,1]
        y = T[0,0.1,0.35,0.7,1]
        moment(e,k) = diff(e.^(k+1)) ./ ((k+1)*diff(e))
        means(a,b) = 2 .+ moment(a,3)*moment(b,2)' .- 2moment(a,1)*moment(b,1)'
        m = means(x,y)
        s = fit_histospline(x,y,m;degree=(3,2))
        @test size(s.coefficients)==size(m)
        @test cell_means(s,x,y) ≈ m atol=50eps(T)
        @test maximum(abs,diagnostics(s).residuals) <= 40eps(T)
        @test diagnostics(s).edf == length(m)-1
        areas = diff(x)*diff(y)'
        @test diagnostics(s).leverage ≈ 1 .- areas.^2/sum(abs2,areas)
        @test integral(s,-1,1,0,1) ≈ T(4)
        @test integral(s,1,-1,1,0) ≈ T(4)
        @test integral(s,1,-1,0,1) ≈ T(-4)
        @test integral(s,-1,1,1,0) ≈ T(-4)
        @test iszero(integral(s,0,0,0,1))
        @test iszero(integral(s,-1,1,0,0))
        @test gradient(s,0.5,0.25).x ≈ T(3)/64 - T(1)/2 atol=150eps(T)
        @test gradient(s,0.5,0.25).y ≈ -T(15)/16 atol=150eps(T)
        @test hessian(s,0.5,0.25)[1,2] ≈ -T(13)/8 atol=500eps(T)
        for (a,b) in ((T[-1,-0.5,1],T[0,0.15,0.61,0.9,1]),
                      (T[-1,-0.33,0,0.6,0.9,1],T[0,1]))
            v = cell_means(s,a,b)
            @test maximum(abs,v-means(a,b)) <= 75eps(T)
            @test dot(diff(a),v,diff(b)) ≈ dot(diff(x),m,diff(y)) atol=80eps(T)
        end
        for (a,b,c,d) in ((T(-0.24),T(0.74),T(0.11),T(0.73)),
                          (T(0.1),T(0.65),T(0.3),T(0.35)))
            exact = 2*(b-a)*(d-c) + (b^4-a^4)*(d^3-c^3)/12 - (b^2-a^2)*(d^2-c^2)/2
            @test integral(s,a,b,c,d) ≈ exact rtol=80eps(T)
        end
        # A rectangular subcell only one floating-point spacing across.
        @test only(cell_means(s,T[0.5,nextfloat(T(0.5))],T[0.25,nextfloat(T(0.25))])) ≈
            T(2)+T(1)/128-T(1)/4 atol=50eps(T)
    end
end

@testset "Volume and leverage against a dense null-space solve" begin
    # One quadratic and one linear Bernstein patch on the unit square.
    # Assemble the average matrix from elementary moments alone.
    x = [0.,0.04,0.25,0.44,0.73,0.93,1.]
    y = [0.,0.2,0.3,0.8,1.]
    u,v = diff(x.^2)./(2diff(x)),diff(y.^2)./(2diff(y))
    u2 = diff(x.^3)./(3diff(x))
    X = hcat(1 .- 2u + u2, 2u - 2u2, u2)
    Y = hcat(1 .- v,v)
    A = kron(Y,X)
    m = [sin(5a+2b) + 4a*b^2 for a in u, b in v]
    volume = dot(diff(x),m,diff(y))
    g = fill(1/6,6)
    I2,I3 = Matrix{Float64}(I,2,2),Matrix{Float64}(I,3,3)
    P = kron(I2,[1. -2 1])
    Q = kron([-1. 1],I3)
    w = 1 .+ m.^2
    w[2,3] = 0
    for weights in (ones(size(m)),w), (lx,ly) in ((0.,0.),(0.01,0.3)), preserve in (true,false)
        opts = (;degree=(2,1),intervals=1,weights,lambda=(lx,ly),order=(2,1),preserve)
        s = fit_histospline(x,y,m;opts...)
        W = Diagonal(sqrt.(vec(weights)))
        M = [W*A; sqrt(lx)*P; sqrt(ly)*Q]
        b = [W*vec(m);zeros(5)]
        Z = preserve ? nullspace(g') : Matrix{Float64}(I,6,6)
        c0 = preserve ? fill(volume,6) : zeros(6)
        F = qr(M*Z)
        ref = c0 + Z*(F \ (b - M*c0))
        lev = vec(sum(abs2,Matrix(F.Q)[1:length(m),:];dims=2))
        @test vec(s.coefficients) ≈ ref rtol=1e-13
        @test vec(cell_means(s,x,y)) ≈ A*ref
        @test diagnostics(s).rss ≈ sum(abs2,W*(A*ref - vec(m)))
        @test diagnostics(s).edf ≈ sum(lev)
        @test vec(diagnostics(s).leverage) ≈ lev atol=1e-13
        @test integral(s,0,1,0,1) ≈ dot(g,ref) atol=2e-15
        if preserve
            @test integral(s,0,1,0,1) ≈ volume atol=2e-15
        else
            @test abs(integral(s,0,1,0,1)-volume) > 0.001
        end
        t = fit_histospline(y,x,m';degree=(1,2),weights=weights',intervals=1,
                            lambda=(ly,lx),order=(1,2),preserve)
        @test t.coefficients ≈ s.coefficients'
        @test diagnostics(t).leverage ≈ diagnostics(s).leverage'
    end
    # A single zero precision leaves one degree of freedom determined by volume.
    fit = fit_histospline(x,y,m;weights=w)
    @test cell_means(fit,x,y) ≈ m
    @test iszero(diagnostics(fit).leverage[2,3])
    @test_throws ArgumentError fit_histospline(x,y,m;weights=w,preserve=false)
    w[2,3] = 0.125
    full = fit_histospline(x,y,m;weights=w)
    normal = (diff(x)*diff(y)') ./ sqrt.(w)
    @test diagnostics(full).leverage ≈ 1 .- normal.^2/sum(abs2,normal)
    @test cell_means(full,x,y) ≈ m
    w[1,1] = w[2,3] = 0
    @test_throws ArgumentError fit_histospline(x,y,m;weights=w)
end

@testset "Rectangular point grid and independent scattered fit" begin
    x = [0.3,0.,0.08,0.9,0.3,1.,0.6,0.78]
    y = [1.,0.4,0.1,0.7,0.,0.25]
    m = [sin(a+2b) for a in x,b in y]
    opts = (;degree=(3,2),intervals=(3,1))
    a = fit_surface(x,y,m;opts...)
    b = fit_surface(repeat(x;outer=length(y)),repeat(y;inner=length(x)),vec(m);opts...)
    @test a.coefficients ≈ b.coefficients
    @test vec(diagnostics(a).leverage) ≈ diagnostics(b).leverage
    @test diagnostics(a).rss ≈ diagnostics(b).rss
    @test integral(a,0,1,0,1) ≈ integral(b,0,1,0,1)
    @test only(cell_means(a,0:1,0:1)) ≈ integral(a,0,1,0,1)
end

@testset "Physical roughness along both axes" begin
    # A quadratic Bernstein patch on [0,2] × [0,3]. The exact mass
    # matrices follow by integrating polynomials of degree four.
    t = collect(0.:0.2:1.)
    x,y = 2t,3t
    z = [sin(2u+v) for u in x,v in y]
    B = hcat((1 .- t).^2,2t.*(1 .- t),t.^2)
    G = [6. 3 1; 3 4 3; 1 3 6]/30
    D = [2. -4 2]
    A = kron(B,B)
    for (lx,ly) in ((0.1,0.),(0.,0.05),(0.01,0.2))
        M = A'*A + lx*3/2^3*kron(G,D'*D) + ly*2/3^3*kron(D'*D,G)
        s = fit_surface(x,y,z;degree=2,intervals=1,lambda=(lx,ly),penalty=:roughness)
        @test vec(s.coefficients) ≈ M \ (A'*vec(z))
        @test vec(diagnostics(s).leverage) ≈ diag(A*(M \ A'))
        @test diagnostics(s).penalty == (:roughness,:roughness)
    end
    knots = ([0.,0.5,2.,10.],[0.,0.8,4.,10.])
    r = collect(0.:0.25:10.)
    plane(u,v) = 1+2u+3v
    opts = (;knots,degree=2,lambda=(10.,5.),penalty=:roughness)
    s = fit_surface(r,r,plane.(r,r');opts...)
    m = r[1:end-1] .+ 0.125
    b = fit_histospline(r,r,plane.(m,m');opts...)
    for f in (s,b)
        @test maximum(abs(f(u,v)-plane(u,v)) for u in r,v in r) < 1e-10
        @test integral(f,0,10,0,10) ≈ 2600
    end
    mixed = fit_surface(x,y,z;degree=2,intervals=1,lambda=0.1,penalty=(:difference,:roughness))
    ref = A'*A + 0.025*kron(Matrix{Float64}(I,3,3),D'*D) + 0.1*2/3^3*kron(D'*D,G)
    @test vec(mixed.coefficients) ≈ ref \ (A'*vec(z))
    @test_throws ArgumentError fit_surface(x,y,z;degree=1,lambda=1,penalty=:roughness)
    @test_throws ArgumentError fit_surface(x,y,z;penalty=(:difference,:unknown))
end

@testset "Unequal survey cells with automatic knots" begin
    x = [0.,0.3,0.6,1.2,2.5,2.8,4.,6.]
    y = [0.,0.3,1.2,1.6,3.]
    mid(e) = e[1:end-1] .+ diff(e)./2
    line(u) = 1.5 + 0.4u
    plane(u,v) = 2 + 10u + v
    f = fit_histospline(x,line.(mid(x));lambda=10,penalty=:roughness)
    @test maximum(abs(f(t)-line(t)) for t in 0:0.1:6) < 1e-12
    means = plane.(mid(x),mid(y)')
    for (degree,lambda) in (((2,2),5.), ((2,1),(5.,0.)))
        s = fit_histospline(x,y,means;degree,lambda,penalty=:roughness)
        @test maximum(abs(s(u,v)-plane(u,v)) for u in 0:0.1:6,v in 0:0.1:3) < 1e-11
    end
    @test_throws ArgumentError fit_histospline(x,y,means;degree=(2,1),lambda=5,penalty=:roughness)
    @test_throws ArgumentError fit_histospline(x,line.(mid(x));knots=[0.,1.,3.])
    @test_throws ArgumentError bootstrap_band(x,line.(mid(x)),1;fit=fit_histospline)
    shaped = fit_histospline(x,line.(mid(x));shape=:nonnegative)
    @test_throws ArgumentError confidence_band(shaped,(0,6);sigma=0.1,covariance=:sampling)
end

@testset "Grid input guards" begin
    x,y = 0:6,0:4
    z = ones(6,4)
    @test_throws DimensionMismatch fit_histospline(x,y,z')
    @test_throws DimensionMismatch fit_histospline(x,y,z;weights=vec(z))
    @test_throws ArgumentError fit_histospline(reverse(x),y,z)
    @test_throws ArgumentError fit_histospline(x,[0,1,1,2,3],z)
    @test_throws ArgumentError fit_histospline(x,y,z;degree=(1,4))
    @test_throws ArgumentError fit_histospline(x,y,z;lambda=(0,-1))
    @test_throws ArgumentError fit_histospline(x,y,z;intervals=(6,2))
    @test_throws ArgumentError fit_histospline(x,y,z;knots=(0:3,0:4))
    @test_throws ArgumentError fit_histospline(x,y,z;weights=zeros(6,4))
    @test_throws ArgumentError fit_histospline(x,y,z;degree=(2,2,2))
    @test_throws ArgumentError fit_histospline(x,y,fill(Inf,size(z)))
    @test_throws ArgumentError fit_histospline([0.],y,zeros(0,4))
    s = fit_histospline(x,y,z)
    @test_throws DomainError integral(s,-1,2,0,3)
    @test_throws DomainError integral(s,1,1,0,5)
    @test_throws DomainError cell_means(s,x,0:5)
    @test_throws ArgumentError cell_means(s,[0,2,1],y)
end
