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
    run(`$(only(ARGS)) -B $(joinpath(@__DIR__, "tutorials.py")) $dir`)
end
