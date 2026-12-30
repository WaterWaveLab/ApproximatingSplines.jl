# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Only the drawings persist. Each animation and its printed panels read the same rows.
function record(f, dir, key, columns)
    open(joinpath(dir, key * ".csv"), "w") do io
        println(io, "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
        println(io, columns)
        f((args...) -> println(io, join(args, ",")))
    end
end

include("../examples/tut_gauge.jl")
include("../examples/tut_rating.jl")
include("../examples/tut_bathymetry.jl")
include("../examples/tut_overturning_curve.jl")

mktempdir() do dir
    record(dir, "clean", "time_s,elevation_m") do row
        for t in range(0, 6; length=241)
            row(t, pulse_fit(t))
        end
    end
    record(dir, "crossings", "time_s,elevation_m") do row
        for t in (pulse_cross..., pulse_crest)
            row(t, pulse_fit(t))
        end
    end

    # Keep the same seeded noise in all frames. Only sample 43 changes.
    record(dir, "spikes", "spike_m,time_s,ordinary_m,robust_m,ordinary_peak_s,robust_peak_s") do row
        for spike in range(0, 0.90; length=37)
            y = copy(het_record)
            y[43] += spike
            ordinary = fit_spline(gauge_t, y; intervals=10, lambda=0.02, penalty=:roughness)
            robust = fit_spline(gauge_t, y; huber_opts...)
            @assert diagnostics(robust).converged
            to = only(turning_points(ordinary).maxima)
            th = only(turning_points(robust).maxima)
            if spike == 0.9
                @assert to ≈ ols_crest && th ≈ hub_crest
            end
            for t in sort!([collect(2.4:0.005:3.6); to; th])
                row(spike, t, ordinary(t), robust(t), to, th)
            end
        end
    end

    record(dir, "low", "stage_m,law,raw,squared_fit") do row
        for h in 0.5:0.005:0.95
            row(h, true_flow(h), raw_q_fit(h), root_q_fit(h)^2)
        end
    end
    record(dir, "ratings", "stage_m,free,monotone") do row
        for h in 3.2:0.005:4.5
            row(h, free_rating(h)^2, mono_rating(h)^2)
        end
    end
    record(dir, "inverses", "flow_m3_s,monotone_stage_m,free_stage_m") do row
        for q in 42:0.5:64
            h = invert(mono_rating, sqrt(q))
            stages = spline_roots(free_rating, sqrt(q)).points
            @assert all(x -> isapprox(free_rating(x)^2, q), stages)
            @assert length(stages) in (1, 3) && mono_rating(h)^2 ≈ q
            if q == flood_target
                @assert h ≈ mono_stage53 && stages ≈ free_roots
            end
            for stage in stages
                row(q, h, stage)
            end
        end
    end

    for (name, x, y, means) in (("survey", shoal_x, shoal_y, shoal_means),
                                 ("transfer", fine_x, fine_y, fine_means))
        record(dir, name, "west_m,east_m,south_m,north_m,depth_m") do row
            for j in axes(means, 2), i in axes(means, 1)
                row(x[i], x[i+1], y[j], y[j+1], means[i, j])
            end
        end
    end
    record(dir, "shoal", "north_m,east_m,exact_z_m,unpenalised_z_m,smoothed_z_m") do row
        for y in 0:0.2:8, x in 0:0.05:12
            d = 4 - 1.2sinpi(x/12)*sinpi(y/8) + 0.05x
            row(y, x, -d, -unpen_shoal(x, y), -smooth_shoal(x, y))
        end
    end

    # A geometric family of crests, ending at the tutorial's open curve.
    record(dir, "fold", "a,x_m,z_m,graph_x_m,graph_z_m,tip_x_m,tip_z_m,k_per_m,width_m") do row
        for a in range(0, 1; length=46)
            x = @. (1 - a)*(fold_u + 0.4) + a*fold_X
            z = (0.45 + 0.55a) .* fold_Z
            c = fit_curve(x, z; intervals=64)
            graph = fit_spline(x, z; intervals=8)
            maxima = turning_points(c.x).maxima
            @assert length(maxima) == (2.2a > 1 ? 1 : 0)
            t = isempty(maxima) ? 1.0 : only(maxima)
            p, f = c(t), frame_at(c, t)
            width = p.x - c(1).x
            exact = 2.2a > 1 ? (2.2a - 1)^2/(4a) : 0.0
            @assert abs(width - exact) < 1e-5
            @assert isempty(maxima) || (abs(f.tx) < 1e-10 && f.ty < 0)
            if a == 1
                @assert width ≈ overhang && f.k ≈ fold_frame.k
                @assert graph(0.84) ≈ fold_graph(0.84)
            end
            for (s, u) in zip(range(0, 1; length=501), range(extrema(x)...; length=501))
                row(a, c(s).x, c(s).y, u, graph(u), p.x, p.y, f.k, width)
            end
        end
    end
    record(dir, "heights", "x_m,top_m,bottom_m,graph_m") do row
        row(0.84, fold_heights..., fold_graph(0.84))
    end
    record(dir, "jet", "x_m,z_m,chord_x_m,chord_z_m,centre_x_m,centre_z_m") do row
        for t in range(0, 1; length=1001)
            u = 2t - 1.4
            p, q = jet_chord(t), jet_centre(t)
            row(fold_x(u), fold_z(u), p.x, p.y, q.x, q.y)
        end
    end
    record(dir, "boundary", "x_m,y_m,exact_x_m,exact_y_m") do row
        for t in range(0, 1; length=513)
            p = coast_smooth(t)
            row(p.x, p.y, cospi(2t), sinpi(2t))
        end
    end
    record(dir, "normals", "x_m,y_m,nx,ny") do row
        for t in (0:7) ./ 8
            p, f = coast_smooth(t), frame_at(coast_smooth, t)
            @assert p.x*f.ty - p.y*f.tx > 0
            row(p.x, p.y, f.ty, -f.tx)
        end
    end
    record(dir, "noisy", "x_m,y_m") do row
        for (x, y) in zip(coast_x, coast_y)
            row(x, y)
        end
    end
    run(`$(only(ARGS)) -B $(joinpath(@__DIR__, "tutorials.py")) $dir`)
end
