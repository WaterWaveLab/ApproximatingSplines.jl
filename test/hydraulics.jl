# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
include("fixtures/observations.jl")
using .HydraulicData

# Independent coordinates for Fenton's space. At a simple interior knot only
# the highest polynomial coefficient can change. No B-spline code is used.
function power_reference(x,y,s)
    t,p = s.basis.breaks,s.basis.degree
    u(v) = (v-first(t))/(last(t)-first(t))
    row(v) = vcat([u(v)^j for j in 0:p],
                  [max(u(v)-u(b),0)^p for b in t[2:end-1]])
    B = stack(row,x;dims=1)
    c = svd(B) \ y
    z = range(first(t),last(t);length=121)
    @test s.(z) ≈ [dot(row(v),c) for v in z] rtol=2e-8
    @test diagnostics(s).rss ≈ sum(abs2,B*c-y) rtol=5e-8
end

@testset "Noxubee River near Geiger, USGS 02448500" begin
    h,Q = NOXUBEE_1970S.stage_m, NOXUBEE_1970S.discharge_m3s
    @test length(h) == 101
    @test length(unique(NOXUBEE_1970S.dates)) == 100
    t = NOXUBEE_1970S_KNOTS
    s = fit_spline(h,sqrt.(Q);degree=2,knots=t)
    power_reference(h,sqrt.(Q),s)
    @test diagnostics(s).rss ≈ 13.2350 atol=0.0001
    # The derivative is linear between successive knots.
    @test minimum(derivative.(Ref(s),t)) > 1
    # Approximate landmarks read from the logarithmic axis in Figure 8c.
    for (k,q) in zip(t,[1.94,5.71,34.,149.,377.,3505.])
        @test s(k)^2 ≈ q rtol=0.02
        @test invert(s,s(k)) ≈ k
    end
    cubic = fit_spline(h,sqrt.(Q);degree=3,knots=t)
    @test diagnostics(cubic).rss ≈ 15.6292 atol=0.0001

    # Exponential weighting with two-year half-life, using past observations only.
    a = NOXUBEE_1984_2015
    @test length(a.stage_m) == 232
    epochs = map(1990:5:2015) do year
        keep = a.year_decimal .<= year
        weights = exp2.((a.year_decimal[keep] .- year) ./ 2)
        f = fit_spline(a.stage_m[keep],sqrt.(a.discharge_m3s[keep]);intervals=1,weights)
        (f(4)^2,f(6)^2)
    end
    @test issorted(first.(epochs)) && issorted(last.(epochs))
    @test collect(first(epochs)) ≈ [37.67,116.65] atol=0.02
    @test collect(last(epochs)) ≈ [49.59,140.24] atol=0.02
end

@testset "Nikuradse, NACA TM 1292, Tables 3 to 7" begin
    t = NIKURADSE_NACA1292
    keep = .!t.is_table7_block2
    x = t.log10_Rstar[keep]
    u = exp10.(-x)
    F = t.F_colebrook_white[keep]
    @test count(keep) == 280 && count(.!keep) == 34
    a = fit_spline(u,F;degree=2,knots=NIKURADSE_INV_KNOTS)
    b = fit_spline(x,F;degree=2,knots=NIKURADSE_LOG_KNOTS)
    power_reference(u,F,a)
    power_reference(x,F,b)
    @test sqrt(diagnostics(a).rss/length(u)) ≈ 0.0336 atol=0.0001
    @test sqrt(diagnostics(b).rss/length(x)) ≈ 0.0332 atol=0.0001
    @test (b(0.5)-b(0.1))/0.4 ≈ -2 atol=0.05
    # Compare values on the measured domain. Equation (7) is only for u < 0.02.
    eq7(v) = 0.0135-0.0453v-222v^2
    @test abs(a(0.01)-eq7(0.01)) < 0.005
    @test abs(a(prevfloat(0.02))-eq7(0.02)) < 0.005
    @test a.([0.05,0.1,0.15,0.4,0.6]) ≈ [-0.2979,-0.4198,-0.3537,0.2991,0.7029] atol=0.0003
    @test_throws DomainError a(0)

    # Page 11 also describes six spans. Check both common placements.
    for (placement,target) in ((:quantile,0.0379),(:uniform,0.0341))
        alt = fit_spline(x,F;degree=2,intervals=6,placement)
        @test sqrt(diagnostics(alt).rss/length(x)) ≈ target atol=0.0001
    end
    # Sensitivity to the sixth row of Table 4 in the sparse tail.
    @test count(>(0.5),u)==7
    other = x .!= 0.26951
    @test only(F[.!other]) ≈ 0.718463
    alt = fit_spline(u[other],F[other];degree=2,knots=NIKURADSE_INV_KNOTS)
    @test alt(0.6) ≈ 0.6884 atol=0.0001
end

# Smooth analytical drag-crisis model on u = log10(Re) in [1.7, 7.0] with
# laminar decline, subcritical plateau, sharp crisis drop near u = 5.55,
# supercritical minimum near u = 5.9 and recovery toward 0.71.
function _drag_crisis_sample()
    f(u) = 0.71 + 0.88 * exp(-1.15 * (u - 1.7)) +
           0.48 / (1 + exp(-3.5 * (u - 3.65))) / (1 + exp(26.0 * (u - 5.55))) -
           0.45 * exp(-((u - 5.90) / 0.25)^2)
    x = sort(vcat(
        collect(range(1.7, 5.2; length=42)),
        collect(range(5.25, 6.20; length=26)),
        collect(range(6.28, 7.0; length=12)),
    ))
    x, f.(x), f
end

@testset "Analytical drag-crisis transition (quantile vs uniform knots)" begin
    x, y, f = _drag_crisis_sample()
    @test length(x) == 80
    s = fit_spline(x, y; degree=3, intervals=20, placement=:quantile)
    free = fit_spline(x, y; degree=3, intervals=20)
    power_reference(x, y, s)
    @test sqrt(diagnostics(s).rss / length(x)) < 0.006
    @test maximum(abs, diagnostics(s).residuals) < 0.025
    @test sqrt(diagnostics(free).rss / length(x)) > 0.01
    @test s(2.0) ≈ f(2.0) atol=0.005
    @test s(5.0) ≈ f(5.0) atol=0.005
    @test s(last(x)) ≈ f(last(x)) atol=0.005
    turns = turning_points(s)
    early = only(filter(v -> 2.8 < v < 3.6, turns.minima))
    crisis = only(filter(v -> 5.6 < v < 6.2, turns.minima))
    @test 3.0 < early < 3.3 && 0.90 < s(early) < 0.98
    @test 5.8 < crisis < 6.0 && 0.24 < s(crisis) < 0.31
    @test minimum(derivative.(Ref(s), inflections(s).points)) < -3.0
    for k in s.basis.breaks[2:end-1], j in 0:2
        @test derivative(s, prevfloat(k), j) ≈ derivative(s, k, j) atol=1e-9
    end
end

@testset "Fenton and Abbott, Table 2, series B" begin
    x,y = FENTON_ABBOTT_1977_TABLE2.p_over_D,FENTON_ABBOTT_1977_TABLE2.theta_0
    @test length(x) == 59 && count(==(0.53),x) == 2
    firstpass = fit_spline(x,y;intervals=2)
    s = fit_envelope(x,y;side=:lower,passes=3,degree=3,intervals=2)
    @test s.([-.3,-.2,0,.2,.4,.53]) ≈ [.3714,.2385,.1003,.0467,.0221,.0224] atol=0.0003
    @test all(s(t)<firstpass(t) for t in range(-.25,.45;length=30))
    @test 5 <= count(y .< s.(x)) <= 10
    @test diagnostics(s).iterations == 3
end

@testset "Sine, Figure 10" begin
    x = collect(range(0.,2π;length=21))
    s = fit_spline(x,sin.(x);knots=deleteat!(copy(x),[2,20]))
    grid = range(0.,2π;length=400)
    @test diagnostics(s).rss < 1e-24
    @test maximum(abs.(s.(grid).-sin.(grid))) < 2e-4
    @test maximum(abs.(derivative.(Ref(s),grid).-cos.(grid))) < 3e-3
    @test maximum(abs.(derivative.(Ref(s),grid,2).+sin.(grid))) < 3e-2
    @test integral(s,0,π) ≈ 2 atol=2e-4
    @test abs(integral(s,0,2π)) < 1e-11
end

include("hydraulic_regression.jl")
