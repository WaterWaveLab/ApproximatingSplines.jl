# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using Random: Xoshiro

let
    # Independent truncated-power coordinates on open knot breaks.
    function tp_row(breaks::AbstractVector{<:Real}, p::Integer, x::Real, deriv::Integer=0)
        a, b = Float64(first(breaks)), Float64(last(breaks))
        L = b - a
        u = (Float64(x) - a) / L
        nb = length(breaks)
        row = zeros(Float64, p + nb - 1)
        deriv > p && return row
        for j in deriv:p
            coef = 1.0
            for m in 0:(deriv - 1)
                coef *= (j - m)
            end
            row[j + 1] = coef * u^(j - deriv) / L^deriv
        end
        cp = 1.0
        for m in 0:(deriv - 1)
            cp *= (p - m)
        end
        for idx in 2:(nb - 1)
            ub = (Float64(breaks[idx]) - a) / L
            # Use the right-hand piece at interior knots, matching derivative(s, x, k).
            if u > ub || (u == ub && deriv < p)
                row[p + idx] = cp * max(u - ub, 0.0)^(p - deriv) / L^deriv
            elseif u == ub && deriv == p
                row[p + idx] = cp / L^p
            end
        end
        row
    end

    function tp_design(breaks, p, x)
        stack(xi -> tp_row(breaks, p, xi, 0), x; dims=1)
    end

    function tp_area(breaks::AbstractVector{<:Real}, p::Integer, xa::Real, xb::Real)
        a, b = Float64(first(breaks)), Float64(last(breaks))
        L = b - a
        nb = length(breaks)
        function antideriv(x)
            u = (Float64(x) - a) / L
            row = zeros(Float64, p + nb - 1)
            for j in 0:p
                row[j + 1] = L * u^(j + 1) / (j + 1)
            end
            for idx in 2:(nb - 1)
                ub = (Float64(breaks[idx]) - a) / L
                row[p + idx] = L * max(u - ub, 0.0)^(p + 1) / (p + 1)
            end
            row
        end
        antideriv(xb) .- antideriv(xa)
    end

    # Six-point Gauss-Legendre nodes and weights on [-1, 1], exact up to degree 11.
    gl6_x = (
        -0.9324695142031521, -0.6612093864662645, -0.2386191860831969,
         0.2386191860831969,  0.6612093864662645,  0.9324695142031521,
    )
    gl6_w = (
         0.1713244923791704,  0.3607615730481386,  0.4679139345726910,
         0.4679139345726910,  0.3607615730481386,  0.1713244923791704,
    )

    function tp_roughness_gram(breaks::AbstractVector{<:Real}, p::Integer, order::Integer)
        k = p + length(breaks) - 1
        P = zeros(Float64, k, k)
        for j in 1:(length(breaks) - 1)
            xa, xb = Float64(breaks[j]), Float64(breaks[j + 1])
            mid = 0.5 * (xa + xb)
            half = 0.5 * (xb - xa)
            for (xi, wi) in zip(gl6_x, gl6_w)
                r = tp_row(breaks, p, mid + half * xi, order)
                P .+= (half * wi) .* (r * r')
            end
        end
        Symmetric(P)
    end

    # Null-space QR weighted least squares with optional roughness penalty and hard
    # equality constraints G * c = d_eq. Works whenever [A_aug; G] has full column
    # rank, including boundary datum pins across spans with no observations.
    function dense_linear_fit(x, y, w, breaks, p;
                              G=zeros(Float64, 0, p + length(breaks) - 1),
                              d_eq=Float64[], lambda::Real=0.0, order::Integer=2)
        n = length(x)
        X = tp_design(breaks, p, x)
        k = size(X, 2)
        sw = sqrt.(Float64.(w))
        A = sw .* X
        b = sw .* Float64.(y)
        A_aug, b_aug = A, b
        if lambda > 0
            P = tp_roughness_gram(breaks, p, order)
            ev = eigen(P)
            tol = 1e-13 * max(1.0, maximum(ev.values))
            keep = ev.values .> tol
            LP = Diagonal(sqrt.(Float64(lambda) .* ev.values[keep])) * ev.vectors[:, keep]'
            A_aug = vcat(A, LP)
            b_aug = vcat(b, zeros(Float64, size(LP, 1)))
        end
        m = size(G, 1)
        if m == 0
            c_p = zeros(Float64, k)
            Q2 = Matrix{Float64}(I, k, k)
        else
            QF = qr(Matrix(G'))
            Qfull = QF.Q * Matrix{Float64}(I, k, k)
            Q1 = Qfull[:, 1:m]
            Q2 = Qfull[:, (m + 1):k]
            Rg = UpperTriangular(QF.R[1:m, 1:m])
            c_p = Q1 * (Rg' \ Float64.(d_eq))
        end
        F = svd(A_aug * Q2)
        Rinv_z = F.V * Diagonal(1.0 ./ F.S)
        z = Rinv_z * (F.U' * (b_aug .- A_aug * c_p))
        c = c_p .+ Q2 * z
        Tmat = Q2 * Rinv_z
        r = Float64.(y) .- X * c
        rss = sum(i -> w[i] == 0 ? 0.0 : w[i] * r[i]^2, eachindex(w))
        h = [w[i] == 0 ? 0.0 : sum(abs2, Tmat' * (sw[i] * X[i, :])) for i in 1:n]
        edf = sum(h)
        hc2_se(row) = begin
            q = Tmat' * row
            total = 0.0
            for i in 1:n
                w[i] == 0 && continue
                proj = dot(Tmat' * X[i, :], q)
                total += (w[i]^2 * r[i]^2 / (1.0 - h[i])) * proj^2
            end
            sqrt(total)
        end
        (; X, c, r, rss, h, edf, hc2_se)
    end

    # Independent Cox-de Boor B-spline evaluation for checking sufficient shape KKT conditions.
    function bspline_knots(breaks::AbstractVector{<:Real}, p::Integer)
        vcat(fill(Float64(first(breaks)), p + 1),
             Float64.(breaks[2:end-1]),
             fill(Float64(last(breaks)), p + 1))
    end

    function bspline_design(breaks::AbstractVector{<:Real}, p::Integer, x)
        t = bspline_knots(breaks, p)
        k = p + length(breaks) - 1
        B = zeros(Float64, length(x), k)
        for (row_idx, xi) in enumerate(x)
            u = Float64(xi)
            vals = zeros(Float64, k)
            if u == last(t)
                vals[k] = 1.0
            else
                for j in 1:k
                    if t[j] <= u < t[j + 1]
                        vals[j] = 1.0
                        break
                    end
                end
            end
            for deg in 1:p
                next_vals = zeros(Float64, k)
                for j in 1:k
                    d1 = t[j + deg] - t[j]
                    if d1 > 0 && vals[j] != 0
                        next_vals[j] += ((u - t[j]) / d1) * vals[j]
                    end
                    if j < k
                        d2 = t[j + deg + 1] - t[j + 1]
                        if d2 > 0 && vals[j + 1] != 0
                            next_vals[j] += ((t[j + deg + 1] - u) / d2) * vals[j + 1]
                        end
                    end
                end
                vals = next_vals
            end
            B[row_idx, :] .= vals
        end
        B, t
    end

    function bspline_shape_matrix(breaks::AbstractVector{<:Real}, p::Integer, shapes)
        t = bspline_knots(breaks, p)
        k = p + length(breaks) - 1
        rows = Vector{Float64}[]
        for kind in shapes
            if kind == :nonnegative
                for i in 1:k
                    v = zeros(Float64, k); v[i] = 1.0; push!(rows, v)
                end
            elseif kind in (:increasing, :decreasing)
                sgn = kind == :increasing ? 1.0 : -1.0
                for i in 1:(k - 1)
                    v = zeros(Float64, k); v[i] = -sgn; v[i + 1] = sgn; push!(rows, v)
                end
            elseif kind in (:convex, :concave)
                sgn = kind == :convex ? 1.0 : -1.0
                for i in 1:(k - 2)
                    l = t[i + p + 1] - t[i + 1]
                    r = t[i + p + 2] - t[i + 2]
                    v = zeros(Float64, k)
                    v[i] = sgn * r
                    v[i + 1] = -sgn * (l + r)
                    v[i + 2] = sgn * l
                    push!(rows, v)
                end
            end
        end
        stack(rows; dims=1)
    end

    # Check primal feasibility, dual nonnegativity and stationarity of a shape-constrained QP.
    function check_shape_qp_kkt(x, y, s, shapes; w=ones(Float64, length(x)))
        breaks, p = s.basis.breaks, s.basis.degree
        B, _ = bspline_design(breaks, p, x)
        S = bspline_shape_matrix(breaks, p, shapes)
        c = Float64.(s.coefficients)
        slacks = S * c
        scale_c = max(1.0, maximum(abs, c))
        @test minimum(slacks) >= -1e-10 * scale_c
        act = findall(v -> abs(v) <= 1e-8 * scale_c, slacks)
        grad = B' * (Float64.(w) .* (B * c .- Float64.(y)))
        if isempty(act)
            @test norm(grad, Inf) <= 1e-8 * max(1.0, norm(B' * (Float64.(w) .* Float64.(y)), Inf))
        else
            Aact = S[act, :]
            mu = Aact' \ grad
            @test norm(Aact' * mu - grad, Inf) <= 1e-7 * max(1.0, norm(grad, Inf))
            @test minimum(mu) >= -1e-7 * max(1.0, maximum(abs, mu))
        end
    end

    # Check global optimality of a pinball (L1 or quantile) fit via independent subgradient
    # KKT conditions and directional perturbations in truncated-power coordinates.
    function check_pinball_optimality(x, y, s, q; w=ones(Float64, length(x)))
        breaks, p = s.basis.breaks, s.basis.degree
        X = tp_design(breaks, p, x)
        c = svd(X) \ Float64.(s.(x))
        r = Float64.(y) .- X * c
        wf = Float64.(w)
        loss(res) = sum(wf[i] * (res[i] >= 0 ? q * res[i] : (q - 1.0) * res[i]) for i in eachindex(res))
        base = loss(r)
        step = 1e-5 * max(1.0, norm(c, Inf))
        for k in 1:size(X, 2), sgn in (-1.0, 1.0)
            r_pert = r .- (sgn * step) .* view(X, :, k)
            @test loss(r_pert) >= base - 1e-9 * max(1.0, base)
        end
        tol_z = 1e-6 * max(1.0, maximum(abs, y))
        iz = findall(i -> abs(r[i]) <= tol_z, eachindex(r))
        inz = setdiff(eachindex(r), iz)
        if !isempty(iz)
            gnz = [wf[i] * (r[i] > 0 ? q : q - 1.0) for i in inz]
            rhs = -(X[inz, :]' * gnz)
            gz = X[iz, :]' \ rhs
            @test norm(X[iz, :]' * gz - rhs, Inf) <= 1e-5 * sum(wf)
            if length(iz) <= size(X, 2)
                for (j, i) in enumerate(iz)
                    @test -wf[i] * (1.0 - q) - 1e-4 * wf[i] <= gz[j] <= wf[i] * q + 1e-4 * wf[i]
                end
            end
        end
    end

    @testset "Adaptive knots and pruning on analytical drag-crisis transition" begin
        x, y, f = _drag_crisis_sample()
        q20 = fit_spline(x, y; degree=3, intervals=20, placement=:quantile)
        u20 = fit_spline(x, y; degree=3, intervals=20, placement=:uniform)
        ad = adaptive_spline(x, y; degree=3, intervals=2, maxintervals=20)
        @test length(ad.fit.basis.breaks) - 1 == 20
        @test ad.rmse < 0.001
        @test ad.rmse < sqrt(diagnostics(q20).rss / length(x))
        @test ad.rmse < sqrt(diagnostics(u20).rss / length(x))
        @test count(v -> 5.0 <= v <= 6.2, ad.fit.basis.breaks) >= 8

        # Dense truncated-power verification on the adaptively chosen breaks.
        ref_ad = dense_linear_fit(x, y, ones(length(x)), ad.fit.basis.breaks, 3)
        grid = collect(range(first(x), last(x); length=201))
        @test ad.fit.(grid) ≈ tp_design(ad.fit.basis.breaks, 3, grid) * ref_ad.c rtol=1e-9
        @test diagnostics(ad.fit).rss ≈ ref_ad.rss rtol=1e-9

        # Analytical drag-crisis landmarks remain intact.
        @test ad.fit(2.0) ≈ f(2.0) atol=0.002
        @test ad.fit(5.0) ≈ f(5.0) atol=0.002
        @test ad.fit(last(x)) ≈ f(last(x)) atol=0.002
        crisis = only(filter(v -> 5.6 < v < 6.2, turning_points(ad.fit).minima))
        @test 5.8 < crisis < 6.0 && 0.24 < ad.fit(crisis) < 0.31
        @test minimum(derivative.(Ref(ad.fit), inflections(ad.fit).points)) < -3.5

        # Lyche-Morken pruning removes redundant breaks within the certified budget.
        pr = adaptive_spline(x, y; degree=3, intervals=2, maxintervals=20, prune=0.01)
        @test length(pr.removed) >= 2
        @test length(pr.fit.basis.breaks) == length(ad.fit.basis.breaks) - length(pr.removed)
        @test pr.bound <= 0.01
        @test maximum(abs, pr.fit.(grid) .- ad.fit.(grid)) <= pr.bound + 1e-12
        @test pr.rmse < 0.001
        ref_pr = dense_linear_fit(x, y, ones(length(x)), pr.fit.basis.breaks, 3)
        @test pr.fit.(grid) ≈ tp_design(pr.fit.basis.breaks, 3, grid) * ref_pr.c rtol=1e-9

        # Zero-weight gross outliers cannot affect adaptive refinement.
        x_ext = vcat(x, 4.0)
        y_ext = vcat(y, 1e200)
        w_ext = vcat(ones(length(x)), 0.0)
        ad_zero = adaptive_spline(x_ext, y_ext; degree=3, intervals=2, maxintervals=20, weights=w_ext)
        @test ad_zero.inserted == ad.inserted
        @test ad_zero.rmse ≈ ad.rmse rtol=1e-12
    end

    @testset "Shape-constrained and pinned hydraulic curves" begin
        # Noxubee River 1970s: natural rating curve, zero-flow pin, and active monotonicity.
        h, Q = NOXUBEE_1970S.stage_m, NOXUBEE_1970S.discharge_m3s
        y = sqrt.(Q)
        t = NOXUBEE_1970S_KNOTS
        s_mon = fit_spline(h, y; degree=2, knots=t, shape=(:nonnegative, :increasing))
        @test diagnostics(s_mon).active == 0
        @test diagnostics(s_mon).rss ≈ 13.2350 atol=0.0001
        check_shape_qp_kkt(h, y, s_mon, (:nonnegative, :increasing))

        t_zero = vcat(0.75, t)
        s_pin = fit_spline(h, y; degree=2, knots=t_zero, constraints=ValueAt(0.75, 0.0))
        @test abs(s_pin(0.75)) < 1e-14
        G_zero = reshape(tp_row(t_zero, 2, 0.75, 0), 1, :)
        ref_zero = dense_linear_fit(h, y, ones(length(h)), t_zero, 2; G=G_zero, d_eq=[0.0])
        g_zero = collect(range(0.75, last(t); length=151))
        @test s_pin.(g_zero) ≈ tp_design(t_zero, 2, g_zero) * ref_zero.c rtol=1e-9
        @test diagnostics(s_pin).rss ≈ ref_zero.rss rtol=1e-9
        @test confidence_band(s_pin, 0.75; covariance=:hc2).stderr < 1e-12
        @test confidence_band(s_pin, [0.9906, 5.0, 14.490192]; covariance=:hc2).stderr ≈
            [ref_zero.hc2_se(tp_row(t_zero, 2, z, 0)) for z in (0.9906, 5.0, 14.490192)] rtol=1e-9

        # On eight uniform spans unconstrained quadratic least squares dips below zero slope;
        # shape constraints engage and match dense KKT optimality.
        su8 = fit_spline(h, y; degree=2, intervals=8)
        ss8 = fit_spline(h, y; degree=2, intervals=8, shape=(:nonnegative, :increasing))
        g_nox = collect(range(first(t), last(t); length=251))
        @test minimum(derivative.(Ref(su8), g_nox)) < -0.1
        @test diagnostics(ss8).active >= 1
        @test minimum(ss8.(g_nox)) >= -1e-12
        @test minimum(derivative.(Ref(ss8), g_nox)) >= -1e-11
        @test diagnostics(ss8).rss > diagnostics(su8).rss
        check_shape_qp_kkt(h, y, ss8, (:nonnegative, :increasing))

        # Fenton and Abbott (1977) Table 2: nonnegative, decreasing, convex fits.
        xf, yf = FENTON_ABBOTT_1977_TABLE2.p_over_D, FENTON_ABBOTT_1977_TABLE2.theta_0
        shapes_fa = (:nonnegative, :decreasing, :convex)
        g_fa = collect(range(-0.30, 0.53; length=201))
        s_fa_ls = fit_spline(xf, yf; degree=3, intervals=2, shape=shapes_fa)
        @test diagnostics(s_fa_ls).active == 2
        @test minimum(s_fa_ls.(g_fa)) >= -1e-12
        @test maximum(derivative.(Ref(s_fa_ls), g_fa, 1)) <= 1e-11
        @test minimum(derivative.(Ref(s_fa_ls), g_fa, 2)) >= -1e-10
        check_shape_qp_kkt(xf, yf, s_fa_ls, shapes_fa)

        s_fa_q = fit_envelope(xf, yf; side=:lower, method=:quantile, level=0.1,
                              degree=3, intervals=2, shape=shapes_fa)
        @test diagnostics(s_fa_q).converged
        @test minimum(s_fa_q.(g_fa)) >= -1e-12
        @test maximum(derivative.(Ref(s_fa_q), g_fa, 1)) <= 1e-11
        @test minimum(derivative.(Ref(s_fa_q), g_fa, 2)) >= -1e-10
        @test s_fa_q(0.0) ≈ 0.1035 atol=0.002
        @test all(s_fa_q(v) < s_fa_ls(v) for v in range(-0.25, 0.45; length=30))
    end

    @testset "Robust hydraulic fits and envelope families" begin
        # Nikuradse NACA TM 1292 (Tables 3 to 7 excluding Table 7 Block 2).
        t = NIKURADSE_NACA1292
        keep = .!t.is_table7_block2
        u = exp10.(-t.log10_Rstar[keep])
        F = t.F_colebrook_white[keep]
        knots_u = NIKURADSE_INV_KNOTS
        eq7(v) = 0.0135 - 0.0453 * v - 222.0 * v^2

        s_ls = fit_spline(u, F; degree=2, knots=knots_u)
        s_h = fit_spline(u, F; degree=2, knots=knots_u, loss=:huber)
        s_t = fit_spline(u, F; degree=2, knots=knots_u, loss=:tukey)
        s_l1 = fit_spline(u, F; degree=2, knots=knots_u, loss=:l1)
        for s in (s_h, s_t, s_l1)
            @test diagnostics(s).converged
            @test abs(s(0.01) - eq7(0.01)) < 0.008
            @test abs(s(prevfloat(0.02)) - eq7(0.02)) < 0.008
            @test s(0.10) ≈ -0.417 atol=0.005
            # Robust fits pull the sparse tail below the least-squares value affected by Table 4 Row 6.
            @test 0.675 < s(0.60) < s_ls(0.60) - 0.01
        end

        # Independent dense first-order stationarity for explicit-scale Huber and Tukey,
        # and subgradient KKT check for L1.
        X_u = tp_design(knots_u, 2, u)
        sh_fix = fit_spline(u, F; degree=2, knots=knots_u, loss=:huber, scale=0.035, tuning=1.345)
        st_fix = fit_spline(u, F; degree=2, knots=knots_u, loss=:tukey, scale=0.035, tuning=4.685)
        @test diagnostics(sh_fix).converged && diagnostics(st_fix).converged
        c_h = 0.035 * 1.345
        psi_h = [abs(r) <= c_h ? r : c_h * sign(r) for r in diagnostics(sh_fix).residuals]
        @test norm(X_u' * psi_h, Inf) < 1e-7
        c_t = 0.035 * 4.685
        psi_t = [abs(r) < c_t ? r * (1.0 - (r / c_t)^2)^2 : 0.0 for r in diagnostics(st_fix).residuals]
        @test norm(X_u' * psi_t, Inf) < 1e-7
        check_pinball_optimality(u, F, s_l1, 0.5)

        # Gross interior outlier resistance.
        idx_mid = argmin(abs.(u .- 0.15))
        F_bad = copy(F)
        F_bad[idx_mid] += 5.0
        s_ls_bad = fit_spline(u, F_bad; degree=2, knots=knots_u)
        s_t_bad = fit_spline(u, F_bad; degree=2, knots=knots_u, loss=:tukey)
        s_l1_bad = fit_spline(u, F_bad; degree=2, knots=knots_u, loss=:l1)
        @test abs(s_ls_bad(0.15) - s_ls(0.15)) > 0.08
        @test abs(s_t_bad(0.15) - s_t(0.15)) < 0.005
        @test abs(s_l1_bad(0.15) - s_l1(0.15)) < 0.005

        # Fenton and Abbott (1977) Table 2: comparison across lower-envelope families.
        xf, yf = FENTON_ABBOTT_1977_TABLE2.p_over_D, FENTON_ABBOTT_1977_TABLE2.theta_0
        knots_fa = [-0.30, 0.115, 0.53]
        s_fa0 = fit_spline(xf, yf; degree=3, knots=knots_fa)
        s_peel = fit_envelope(xf, yf; side=:lower, method=:peel, passes=3, degree=3, knots=knots_fa)
        s_peel_ex = fit_envelope(xf, yf; side=:lower, method=:peel, passes=3, endpoints=:extreme,
                                 degree=3, knots=knots_fa)
        s_q10 = fit_envelope(xf, yf; side=:lower, method=:quantile, level=0.1, degree=3, knots=knots_fa)
        s_e10 = fit_envelope(xf, yf; side=:lower, method=:expectile, level=0.1, degree=3, knots=knots_fa)
        for s in (s_peel, s_peel_ex, s_q10, s_e10)
            @test diagnostics(s).converged
            @test 0.09 < s(0.0) < 0.125
            @test all(s(v) > 0 for v in range(-0.30, 0.53; length=40))
            @test all(s(v) < s_fa0(v) for v in range(-0.25, 0.45; length=30))
        end

        # Dense stationarity for expectile, KKT optimality for quantile, and three-pass dense peeling.
        X_fa = tp_design(knots_fa, 3, xf)
        r_e10 = diagnostics(s_e10).residuals
        w_e10 = [r > 0 ? 0.1 : 0.9 for r in r_e10]
        @test norm(X_fa' * (w_e10 .* r_e10), Inf) < 1e-9
        check_pinball_optimality(xf, yf, s_q10, 0.1)

        w_peel = ones(Float64, length(xf))
        lo_fa, hi_fa = extrema(xf)
        prot = (xf .== lo_fa) .| (xf .== hi_fa)
        ref_peel = dense_linear_fit(xf, yf, w_peel, knots_fa, 3)
        for _ in 2:3
            for i in eachindex(w_peel)
                if !prot[i] && w_peel[i] > 0 && ref_peel.r[i] > 1e-12
                    w_peel[i] = 0.0
                end
            end
            ref_peel = dense_linear_fit(xf, yf, w_peel, knots_fa, 3)
        end
        g_fa = collect(range(-0.30, 0.53; length=101))
        @test s_peel.(g_fa) ≈ tp_design(knots_fa, 3, g_fa) * ref_peel.c rtol=1e-8
    end

    @testset "Uncertainty calibration, HC2 sandwich and pairs resampling" begin
        # Noxubee 1970s: high flood leverage and exact dense HC2 checks with and without pins.
        h, Q = NOXUBEE_1970S.stage_m, NOXUBEE_1970S.discharge_m3s
        y = sqrt.(Q)
        t = NOXUBEE_1970S_KNOTS
        s = fit_spline(h, y; degree=2, knots=t)
        ref = dense_linear_fit(h, y, ones(length(h)), t, 2)
        @test diagnostics(s).leverage ≈ ref.h atol=1e-10
        imax = argmax(h)
        @test h[imax] ≈ 14.490192 atol=1e-6
        @test diagnostics(s).leverage[imax] ≈ 0.9099 atol=0.0005

        pts = [0.9906, 2.0, 5.0, 10.0, 14.490192]
        cb = confidence_band(s, pts; covariance=:hc2)
        se_ref = [ref.hc2_se(tp_row(t, 2, z, 0)) for z in pts]
        @test cb.estimate ≈ s.(pts) rtol=1e-12
        @test cb.stderr ≈ se_ref rtol=1e-10
        @test cb.lower ≈ cb.estimate .- 1.96 .* cb.stderr rtol=1e-12
        @test cb.upper ≈ cb.estimate .+ 1.96 .* cb.stderr rtol=1e-12

        dpts = [2.0, 7.0, 12.0]
        cb_d1 = confidence_band(s, dpts; deriv=1, covariance=:hc2)
        @test cb_d1.stderr ≈ [ref.hc2_se(tp_row(t, 2, z, 1)) for z in dpts] rtol=1e-10
        cb_int = confidence_band(s, (1.3, 11.0); covariance=:hc2)
        @test cb_int.stderr ≈ ref.hc2_se(tp_area(t, 2, 1.3, 11.0)) rtol=1e-10

        # HC2 with fixed ValueAt and SlopeAt pins.
        pins = (ValueAt(0.9906, 1.4), SlopeAt(11.0, 4.0))
        s_pin = fit_spline(h, y; degree=2, knots=t, constraints=pins)
        G_pin = vcat(tp_row(t, 2, 0.9906, 0)', tp_row(t, 2, 11.0, 1)')
        ref_pin = dense_linear_fit(h, y, ones(length(h)), t, 2; G=G_pin, d_eq=[1.4, 4.0])
        cb_pin = confidence_band(s_pin, pts; covariance=:hc2)
        @test cb_pin.stderr[1] < 1e-12
        @test cb_pin.stderr[2:end] ≈ [ref_pin.hc2_se(tp_row(t, 2, z, 0)) for z in pts[2:end]] rtol=1e-9
        @test confidence_band(s_pin, 11.0; deriv=1, covariance=:hc2).stderr < 1e-12
        @test confidence_band(s_pin, (1.3, 11.0); covariance=:hc2).stderr ≈
            ref_pin.hc2_se(tp_area(t, 2, 1.3, 11.0)) rtol=1e-9

        # Invalid HC2 requests must fail cleanly.
        @test_throws ArgumentError confidence_band(s, pts; covariance=:hc2, sigma=1.0)
        s_pen = fit_spline(h, y; degree=2, knots=t, lambda=0.1, penalty=:roughness)
        @test_throws ArgumentError confidence_band(s_pen, pts; covariance=:hc2)
        s_sh = fit_spline(h, y; degree=2, intervals=8, shape=(:nonnegative, :increasing))
        @test_throws ArgumentError confidence_band(s_sh, pts; covariance=:hc2)

        # Noxubee 1984 to 2015 epoch 2015: exponential two-year half-life weights.
        a = NOXUBEE_1984_2015
        keep = a.year_decimal .<= 2015
        h2, y2 = a.stage_m[keep], sqrt.(a.discharge_m3s[keep])
        w2 = exp2.((a.year_decimal[keep] .- 2015) ./ 2)
        s_age = fit_spline(h2, y2; degree=3, intervals=1, weights=w2)
        ref_age = dense_linear_fit(h2, y2, w2, s_age.basis.breaks, 3)
        eval2 = [4.0, 6.0, 10.0]
        cb_hc2 = confidence_band(s_age, eval2; covariance=:hc2)
        cb_cls = confidence_band(s_age, eval2; covariance=:conditional)
        @test cb_hc2.stderr ≈ [ref_age.hc2_se(tp_row(s_age.basis.breaks, 3, z, 0)) for z in eval2] rtol=1e-10
        @test all(cb_hc2.stderr .> 2.0 .* cb_cls.stderr)

        # Uniform rescaling of temporal weights leaves HC2 standard errors unchanged.
        s_age_scaled = fit_spline(h2, y2; degree=3, intervals=1, weights=100.0 .* w2)
        @test confidence_band(s_age_scaled, eval2; covariance=:hc2).stderr ≈ cb_hc2.stderr rtol=1e-11

        # Fenton and Abbott (1977) Table 2: pairs bootstrap on fixed envelope knots.
        xf, yf = FENTON_ABBOTT_1977_TABLE2.p_over_D, FENTON_ABBOTT_1977_TABLE2.theta_0
        knots_fa = [-0.30, 0.115, 0.53]
        pts_fa = [-0.25, -0.10, 0.0, 0.20, 0.40, 0.50]
        for kw in (
            (; side=:lower, method=:quantile, level=0.1, degree=3, knots=knots_fa),
            (; side=:lower, method=:expectile, level=0.1, degree=3, knots=knots_fa),
            (; side=:lower, method=:peel, passes=3, degree=3, knots=knots_fa),
        )
            b1 = bootstrap_band(xf, yf, pts_fa; fit=fit_envelope, resampling=:pairs,
                                samples=199, rng=Xoshiro(101), kw...)
            b2 = bootstrap_band(xf, yf, pts_fa; fit=fit_envelope, resampling=:pairs,
                                samples=199, rng=Xoshiro(101), kw...)
            s_env = fit_envelope(xf, yf; kw...)
            @test b1.estimate ≈ s_env.(pts_fa) rtol=1e-12
            @test b1.lower == b2.lower && b1.upper == b2.upper
            @test all(isfinite, b1.lower) && all(isfinite, b1.upper)
            @test all(b1.lower .< b1.upper)
            @test all(b1.lower .<= b1.estimate .<= b1.upper)
            @test 0.02 < b1.lower[3] < b1.estimate[3] < b1.upper[3] < 0.20
            @test_throws ArgumentError bootstrap_band(xf, yf, pts_fa; fit=fit_envelope,
                                                      resampling=:wild, samples=19,
                                                      rng=Xoshiro(101), kw...)
        end
        # Automatic resampling selects pairs for peeling.
        b_auto = bootstrap_band(xf, yf, pts_fa; fit=fit_envelope, resampling=:auto,
                                samples=49, rng=Xoshiro(101), side=:lower, method=:peel,
                                passes=3, degree=3, knots=knots_fa)
        b_pairs = bootstrap_band(xf, yf, pts_fa; fit=fit_envelope, resampling=:pairs,
                                 samples=49, rng=Xoshiro(101), side=:lower, method=:peel,
                                 passes=3, degree=3, knots=knots_fa)
        @test b_auto.lower == b_pairs.lower && b_auto.upper == b_pairs.upper
    end

    @testset "Smoothing selection and roughness penalty on hydraulic data" begin
        # Noxubee 1970s: 101 readings with 95 distinct stages.
        h, Q = NOXUBEE_1970S.stage_m, NOXUBEE_1970S.discharge_m3s
        y = sqrt.(Q)
        t = NOXUBEE_1970S_KNOTS
        n = length(h)
        @test length(unique(h)) == 95

        # Integrated squared second derivative preserves straight lines on nonuniform knots.
        s_line = fit_spline(h, 2.0 .+ 3.0 .* h; degree=2, knots=t, lambda=100.0,
                            penalty=:roughness, order=2)
        @test maximum(abs, s_line.(h) .- (2.0 .+ 3.0 .* h)) < 1e-11

        lambdas = [0.0, 1e-3, 1e-2, 1e-1, 1.0, 10.0]
        results = Dict{Symbol,Any}()
        for crit in (:gcv, :loocv, :aicc, :bic)
            sel = select_spline(h, y; degree=2, intervals=4:8, lambdas=lambdas,
                                penalty=:roughness, order=2, criterion=crit)
            results[crit] = sel
            s = sel.fit
            ref = dense_linear_fit(h, y, ones(n), s.basis.breaks, 2;
                                   lambda=sel.lambda, order=2)
            @test s.(h) ≈ ref.X * ref.c rtol=1e-9
            @test diagnostics(s).leverage ≈ ref.h atol=1e-9
            @test diagnostics(s).edf ≈ ref.edf rtol=1e-9
            @test diagnostics(s).rss ≈ ref.rss rtol=1e-9

            k_df = ref.edf + 1.0
            expected_score = if crit == :gcv
                (ref.rss / n) / ((n - ref.edf) / n)^2
            elseif crit == :loocv
                sum(abs2, ref.r ./ (1.0 .- ref.h)) / n
            elseif crit == :bic
                n * log(ref.rss / n) + k_df * log(Float64(n))
            else
                n * log(ref.rss / n) + 2.0 * k_df * n / (n - k_df - 1.0)
            end
            @test sel.score ≈ expected_score rtol=1e-9
            @test sel.score == minimum(tr.score for tr in sel.trials)
        end
        @test diagnostics(results[:bic].fit).edf <= diagnostics(results[:aicc].fit).edf + 1e-12

        # Direct leave-one-out deletion across all 101 observations including repeated stages.
        sel_loo = results[:loocv]
        br_loo = sel_loo.fit.basis.breaks
        deleted_sq = map(1:n) do i
            keep = setdiff(1:n, i)
            s_i = fit_spline(h[keep], y[keep]; degree=2, knots=br_loo,
                             lambda=sel_loo.lambda, penalty=:roughness, order=2)
            (y[i] - s_i(h[i]))^2
        end
        @test sel_loo.score ≈ sum(deleted_sq) / n rtol=1e-9

        # Nikuradse NACA TM 1292: GCV, LOOCV and Morozov discrepancy with roughness penalty.
        tn = NIKURADSE_NACA1292
        keep_n = .!tn.is_table7_block2
        xn, Fn = tn.log10_Rstar[keep_n], tn.F_colebrook_white[keep_n]
        nn = length(xn)
        lam_n = [0.0, 1e-4, 1e-3, 1e-2, 1e-1, 1.0]
        for (crit, sig) in ((:gcv, nothing), (:loocv, nothing), (:morozov, 0.035))
            sel = select_spline(xn, Fn; degree=2, intervals=4:10, lambdas=lam_n,
                                penalty=:roughness, order=2, criterion=crit, sigma=sig)
            s = sel.fit
            ref = dense_linear_fit(xn, Fn, ones(nn), s.basis.breaks, 2;
                                   lambda=sel.lambda, order=2)
            @test s.(xn) ≈ ref.X * ref.c rtol=1e-9
            @test sqrt(ref.rss / nn) < 0.036
            @test (s(0.5) - s(0.1)) / 0.4 ≈ -2.0 atol=0.08
            if crit == :morozov
                @test sel.score ≈ abs(ref.rss - nn * 0.035^2) atol=1e-9
            end
        end
    end
end
