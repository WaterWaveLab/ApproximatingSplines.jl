# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ApproximatingSplines, Printf

include(joinpath(@__DIR__,"..","test","fixtures","observations.jl"))
using .HydraulicData
# Reuse the exact observations and fits of the reader's examples.
for demo in ("gauge","smooth","rating","curve","surface","cells","unequal","shore","raster",
             "tut_gauge","tut_rating","tut_bathymetry","tut_overturning_curve")
    include(joinpath(@__DIR__,"examples",demo*".jl"))
end

function record(key,header,rows)
    open(joinpath(@__DIR__,"data",key*".csv"),"w") do io
        println(io,"# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
        println(io,header)
        for row in rows
            println(io,join(row,','))
        end
    end
end

record("gauge","time_s,height_m",zip(time,level))
record("fits","time_s,exact_m,ordinary_m,clipped_m",
       ((u,-cospi(u/2),ordinary(u),clipped(u)) for u in 0:0.01:4))
record("basis","site,B4,B5,B6,B7",
       ((u,ApproximatingSplines._row(ordinary.basis,u)[4:7]...) for u in 0:0.01:4))
record("smooth","count,lambda,gcv_m2,edf",((q.intervals,q.lambda,q.score,q.edf)
       for q in choice.trials))
free = fit_spline(stage,flow;intervals=7)
record("rating","stage_m,flow_m3_per_s",zip(stage,flow))
record("discharge","stage_m,free_m3_per_s,monotone_m3_per_s",
       ((h,free(h),rating(h)) for h in 0:.01:3))
record("cells","left_m,right_m,depth_m",zip(edges,edges[2:end],means))
record("profile","position_m,depth_m",((u,profile(u)) for u in 0:.02:8))
record("shore","cell,observed_m,fitted_mean_m",
       zip(eachindex(observed),observed,cell_means(best,shore_edges)))
record("slopes","lambda_m3,rss_m2,slope,standard_error",
       ((λ,diagnostics(s).rss,slope_band(s).estimate,slope_band(s).stderr)
        for (λ,s) in zip(penalties,fits)))
@assert all(s -> integral(s,0,4) ≈ 3.225 && iszero(s(0)),fits)
@assert minimum(best.(0:0.01:4)) >= 0
@assert abs(mid.estimate-0.3806147) < 1e-7 && abs(mid.stderr-0.0789494) < 1e-7
record("curve","t,x_m,y_m",((u,arc(u).x,arc(u).y) for u in 0:.005:1))
record("bed","x_m,y_m,depth_m",((a,b,bed(a,b)) for a in -1:.025:1 for b in -1:.025:1))

function rectangles(key,x,y,z)
    record(key,"west_m,east_m,south_m,north_m,mean_depth_m",
           ((x[i],x[i+1],y[j],y[j+1],z[i,j]) for j in axes(z,2) for i in axes(z,1)))
end
rectangles("source",source.x,source.y,source.depth)
rectangles("mapped",east,north,mapped)

function raster_errors(n)
    s = shoal(n).fit
    means = cell_means(s,east,north)
    depth = maximum(abs,means-survey_means(east,north))
    volume = sum(means .* diff(east) .* diff(north)')
    function error(x,y)
        g = gradient(s,x,y)
        hypot(g.x+(π/2)*cospi(x/2)*sinpi(y/3),
              g.y+(π/3)*sinpi(x/2)*cospi(y/3))
    end
    slope = maximum(error(x,y) for x in 0:1/32:4 for y in 0:1/32:3)
    @assert isapprox(slope,error(0,1.5);atol=1e-12)
    n,depth,slope,abs(volume-36)
end
raster = raster_errors.([8,16,32,64])
record("raster","east_cells,mean_depth_m,gradient,volume_m3",raster)
@assert all(r[4] < 5e-13 for r in raster)
@assert all(diff(getindex.(raster,2)) .< 0) && all(diff(getindex.(raster,3)) .< 0)

h,Q = NOXUBEE_1970S.stage_m,NOXUBEE_1970S.discharge_m3s
river = fit_spline(h,sqrt.(Q);degree=2,knots=NOXUBEE_1970S_KNOTS)
record("noxubee","stage_m,flow_m3_per_s",zip(h,Q))
record("river","stage_m,sqrt_flow",((a,river(a)) for a in range(extrema(h)...;length=601)))
record("breaks","stage_m,flow_m3_per_s",((a,river(a)^2) for a in NOXUBEE_1970S_KNOTS))

function refinement(j)
    t = range(0.,4.;length=12j+1)
    s = fit_spline(t,-cospi.(t/2);intervals=j)
    z = range(0.,4.;length=8193)
    e0 = maximum(abs.(s.(z) .+ cospi.(z/2)))
    e1 = maximum(abs.(derivative.(Ref(s),z) .- (π/2)*sinpi.(z/2)))
    e2 = maximum(abs.(derivative.(Ref(s),z,2) .- (π/2)^2*cospi.(z/2)))
    j,e0,e1,e2
end
survey_errors = survey.([8,16,32,64])
record("survey","cells,depth_m,slope,cell_area_m2",survey_errors)
@assert all(r.area < 1e-12 for r in survey_errors)
@assert all(diff(getproperty.(survey_errors,:slope)) .< 0)
errors = refinement.([8,16,32,64,128])
record("convergence","spans,value_m,first_derivative_m_per_s,second_derivative_m_per_s2",errors)
@assert all([12,6,3] .< collect(errors[end-1][2:end])./collect(errors[end][2:end]))

# Tutorial data files for the four worked five-act tutorials.
record("tut_overturning_curve","u,x_m,z_m",zip(jet_u,jet_x,jet_z))
record("tut_contour","spans,position_m,unit_tangent,area_m2",
       ((e.n,e.position,e.tangent,e.area) for e in ring_errors))
record("tut_gauge_samples","time_s,clean_m,het_m,spiked_m,sd_m",
       zip(gauge_t,gauge_clean,het_record,spiked_record,gauge_sd))
tg_grid = collect(0.0:0.02:6.0)
record("tut_gauge_fits","time_s,exact_m,ols_m,huber_m",
       ((t,cospi((t-3)/3),spiked_ols(t),spiked_huber(t)) for t in tg_grid))
function _tut_exact_het_se(s,x,sd)
    row = ApproximatingSplines._row(s.basis,x,0)
    v = ApproximatingSplines._forward(s.factor,row)
    u = ApproximatingSplines._back(s.factor,v)
    w = [ApproximatingSplines._product(r,u) for r in s.data_rows]
    sqrt(sum(abs2,w .* sd))
end
se_grid = collect(0.1:0.05:5.9)
se_cond = confidence_band(het_linear,se_grid).stderr
se_hc2 = confidence_band(het_linear,se_grid;covariance=:hc2).stderr
se_true = [_tut_exact_het_se(het_linear,x,gauge_sd) for x in se_grid]
record("tut_gauge_se","time_s,cond_m,hc2_m,true_m",zip(se_grid,se_cond,se_hc2,se_true))
record("tut_rating_obs","stage_m,flow_m3_per_s,flood_m3_per_s,is_anomaly",
       ((river_h[i],river_q[i],flood_q[i],i == length(river_h)-1 ? 1 : 0) for i in eachindex(river_h)))
tr_grid = collect(0.5:0.02:4.5)
record("tut_rating_curves","stage_m,true_q,free_q,mono_q,free_root,mono_root,env_lo_root,env_hi_root",
       ((h,true_flow(h),max(0.0,free_rating(h))^2,mono_rating(h)^2,
         free_rating(h),mono_rating(h),env_lower(h),env_upper(h)) for h in tr_grid))
record("tut_bathy_fine","west_m,east_m,south_m,north_m,mean_depth_m",
       ((fine_x[i],fine_x[i+1],fine_y[j],fine_y[j+1],smooth_fine[i,j])
        for j in axes(smooth_fine,2) for i in axes(smooth_fine,1)))
record("tut_bathy_coarse_edges","axis,edge_m",
       vcat([("x",v) for v in shoal_x],[("y",v) for v in shoal_y]))
tb_grid = collect(0.0:0.05:10.0)
record("tut_bathy_plane","x_m,exact_m,diff_m,rough_m",
       ((x,plane_bed(x,3.0),bent_plane(x,3.0),rough_plane(x,3.0)) for x in tb_grid))
record("tut_bathy_cells","left_m,right_m,mean_m",
       zip(plane_x[1:end-1],plane_x[2:end],plane_means[:,3]))
open(joinpath(@__DIR__,"numbers.json"),"w") do io
    println(io,"""{
  "ordinary": {"value": $(peaks[1]), "digits": 4},
  "clipped": {"value": $(peaks[2]), "digits": 4},
  "spans": {"value": $(choice.intervals), "digits": 0},
  "river": {
    "header": ["Stage (m)", "Fitted discharge (m³/s)"],
    "digits": [4, 2],
    "rows": [$(join(("[$u,$(river(u)^2)]" for u in NOXUBEE_1970S_KNOTS),","))]
  },
  "survey": {
    "header": ["Cells", "Depth (m)", "Slope", "Cell area (m²)"],
    "digits": [0, 3, 3, 3],
    "rows": [""")
    for (i,(n,a,b,c)) in enumerate(survey_errors)
        @printf(io,"      [%d, \"%.2e\", \"%.2e\", \"%.2e\"]%s\n",n,a,b,c,i==length(survey_errors) ? "" : ",")
    end
    println(io,"""    ]
  },
  "raster": {
    "header": ["Input cells", "Mean depth (m)", "Slope", "Volume (m³)"],
    "digits": [0, 3, 3, 3],
    "rows": [""")
    for (i,(n,a,b,c)) in enumerate(raster)
        @printf(io,"      [\"%d × %d\", \"%.2e\", \"%.2e\", \"%.2e\"]%s\n",
                n,3n÷4,a,b,c,i==length(raster) ? "" : ",")
    end
    println(io,"""    ]
  },
  "convergence": {
    "header": ["Spans", "Height (m)", "First derivative (m/s)", "Second derivative (m/s²)"],
    "digits": [0, 3, 3, 3],
    "rows": [""")
    for (i,(j,a,b,c)) in enumerate(errors)
        @printf(io,"      [%d, \"%.2e\", \"%.2e\", \"%.2e\"]%s\n",j,a,b,c,i==length(errors) ? "" : ",")
    end
    println(io,"    ]\n  }\n}")
end
