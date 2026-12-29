# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ApproximatingSplines, Test
import Makie, RecipesBase

@testset "Optional plotting interfaces" begin
    s = fit_spline(0:5,0:5)
    c = fit_curve([1,2,1], [0,1,2];degree=2)
    for f in (s,c)
        points = only(Makie.convert_arguments(Makie.Lines,f))
        x,y = only(RecipesBase.apply_recipe(Dict{Symbol,Any}(),f)).args
        @test first(points) ≈ [first(x),first(y)]
        @test last(points) ≈ [last(x),last(y)]
        @test length(x)==length(points)
    end
    b = fit_surface(0:4,0:6,[x+y for x in 0:4,y in 0:6];degree=1,intervals=(2,3))
    x,y,z = Makie.convert_arguments(Makie.Surface,b)
    a,d,t = only(RecipesBase.apply_recipe(Dict{Symbol,Any}(),b)).args
    @test z ≈ t'
    @test size(z)==(length(a),length(d))
    @test z[end,end] ≈ 10
    hx,hy,hz = Makie.convert_arguments(Makie.Heatmap,b)
    @test (length(hx), length(hy)) == (length(x)+1, length(y)+1) && hz ≈ z
    for P in (Makie.Contour, Makie.Contourf)
        cx,cy,cz = Makie.convert_arguments(P,b)
        @test cx == x && cy == y && cz ≈ z
    end
    wx,wy,wz = Makie.convert_arguments(Makie.Wireframe,b)
    @test size(wz) == size(z) && wz[end,end] ≈ 10
    cells = fit_histospline(0:5,0:6,[i+2j-1.5 for i in 1:5,j in 1:6])
    east,north,depth = Makie.convert_arguments(Makie.Surface,cells)
    u,v,means = only(RecipesBase.apply_recipe(Dict{Symbol,Any}(),cells)).args
    @test depth ≈ means'
    @test first(east) == first(u) == 0
    @test last(north) == last(v) == 6
    @test depth[end,end] ≈ 17
end
