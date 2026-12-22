# Driver & Seegmiller's backward-facing step with the k-ε model and wall functions, against their
# measurements (README.md): on three grids, each halving the cells of the one before, it prints the
# boundary layer ahead of the step (Re_θ, C_f and the first cell's y⁺ at x/H = −4), Re_H on U_ref, the
# reattachment, and the largest deviation of u/U_ref from each measured profile; then, on the finest
# grid, the peaks of the Reynolds shear stress across the shear layer and the skin friction behind
# the step against the measured, and it plots its profiles of u and -u'v' and its skin friction
# with the measurements. About 25 minutes; given a level, it stops there (0 takes 15 s). Given
# "grids", it runs the grids that change one thing at a time instead (grid_study below).
#   julia --project=examples examples/turbulent_backward_step/driver_seegmiller.jl [level | grids]
using Printf, Plots
include(joinpath(@__DIR__, "helpers.jl"))
const OUT = joinpath(@__DIR__, "..", "..", "results")

function run_level(pb, level)
    d = step_discretization(pb; level)
    t0 = time()
    s = simulate(pb, d, RK3(); dt = step_dt(level), tol = 1e-5, maxit = 400_000)
    return s, d, time() - t0
end

# y⁺ of the centres of the cells on the channel's floor at x/H = −4, from the wall's shear stress.
function first_yplus(st, pb)
    g = st.grid
    c = skin_friction(st, pb)
    k = argmin(abs.(c.x .+ 4))
    uτ = sqrt(abs(c.cf[k]) / 2) * reference_velocity(st, pb)
    j = findfirst(j -> ICFD.cell_at(g.yaxis, j) > 1, 2:g.Ny+1) + 1
    return (ICFD.cell_at(g.yaxis, j) - 1) * uτ / ICFD.viscosity(pb)
end

function study(finest = 2)
    pb = TurbulentBackwardStep()
    data, cf = measured_profiles(), measured_cf()
    @printf("%5s %9s %6s %7s %9s %6s %9s %7s   %s %6s\n", "level", "cells", "y⁺", "Re_θ", "C_f(-4)", "Re_H", "x_r", "Δx_r",
            join((@sprintf("%7s", "x/H=$(Int(s))") for s in STATIONS), " "), "time")
    last = nothing
    for level in 0:finest
        s, d, t = run_level(pb, level)
        st = s.state
        bl = momentum_thickness(st, pb)
        c = skin_friction(st, pb)
        xr = reattachment(st, pb)
        dev = profile_deviations(st, pb, data)
        @printf("%5d %4d×%-4d %6.1f %7.0f %9.2e %6.0f %9.3f %+6.1f%%   %s %5.0f s\n", level, d.Nx, d.Ny, first_yplus(st, pb),
                bl.Reθ, interp1(c.x, c.cf, -4.0), reference_velocity(st, pb) / ICFD.viscosity(pb), xr,
                100 * (xr / REATTACHMENT.x - 1), join((@sprintf("%7.3f", dev[s].dev) for s in STATIONS), " "), t)
        s.residual > 1e-5 && @printf("      (not steady: the residual is %.1e after %d steps)\n", s.residual, s.iters)
        flush(stdout)
        last = (st, c, dev)
    end
    @printf("measured: x_r = %.2f ± %.2f, C_f(-4) = %.2e\n", REATTACHMENT.x, REATTACHMENT.error, cf.cf[1])

    # The finest grid's shear layer and skin friction behind the step.
    st, c, dev = last
    println("\nLevel $finest: the peak of -u'v'/U_ref² across the shear layer (at y/H)")
    peaks = stress_peaks(st, pb)
    for s in STATIONS[2:end]
        p = peaks[s]
        @printf("x/H = %4.1f: %.5f (%.2f), measured %.5f (%.2f), %+.0f%%\n", s, p.τ, p.y, p.measured, p.ymeasured,
                100 * (p.τ / p.measured - 1))
    end
    behind = c.x .> 0
    k = argmin(ifelse.(behind, c.cf, Inf))
    m = argmin(cf.cf)
    @printf("C_f behind the step: least %.2e at x/H = %.2f, measured %.2e at %.2f\n", c.cf[k], c.x[k], cf.cf[m], cf.x[m])
    for x in (10.0, 20.0, 30.0)
        @printf("C_f at x/H = %4.1f: %.2e, measured %.2e (between the points either side)\n", x, interp1(c.x, c.cf, x),
                interp1(cf.x, cf.cf, x))
    end

    # The finest grid's profiles of u and -u'v' at the five stations, each offset by its x/H, and its
    # skin friction.
    U = reference_velocity(st, pb)
    x, y, _, uv = read_columns(joinpath(DATA, "driver_seegmiller_profiles.csv"))
    p1 = plot(xlabel = "x/H + u/U_ref", ylabel = "y/H", title = "Mean velocity", legend = :topleft, ylims = (0, 4))
    p2 = plot(xlabel = "x/H + 100 (-u'v')/U_ref²", ylabel = "y/H", title = "Reynolds shear stress", legend = false, ylims = (0, 4))
    for (n, s) in enumerate(STATIONS)
        l = u_line(st, pb, s)
        plot!(p1, s .+ l.u / U, l.y, color = 1, label = n == 1 ? "k-ε, wall functions" : "")
        scatter!(p1, s .+ data[s].u, data[s].y, color = 2, ms = 3, label = n == 1 ? "Driver & Seegmiller (1985)" : "")
        τ = shear_stress_line(st, pb, s)
        plot!(p2, s .+ 100τ.τ, τ.y, color = 1)
        scatter!(p2, s .- 100uv[x .== s], y[x .== s], color = 2, ms = 3)
    end
    p3 = plot(c.x, 1000c.cf, xlabel = "x/H", ylabel = "1000 C_f", title = "Skin friction, lower wall", label = "k-ε, wall functions",
              xlims = (-10, 40))
    scatter!(p3, cf.x, 1000cf.cf, yerror = 1000cf.err, ms = 3, label = "Driver & Seegmiller (1985)")
    hline!(p3, [0], color = :gray, label = "")
    mkpath(OUT)
    savefig(plot(p1, p2, p3; layout = (1, 3), size = (1800, 450), left_margin = 6Plots.mm, bottom_margin = 6Plots.mm),
            joinpath(OUT, "turbulent_backward_step.png"))
    println("plot: ", normpath(joinpath(OUT, "turbulent_backward_step.png")))
end

# What moves the reattachment: grids that change one thing at a time from the levels' (study runs the
# levels themselves), x as level lx's and y as y_faces(n, a, b), n cells below the step's top and 2n
# above it, those at y = 0 and 9 a high and those either side of y = 1 b high (a level's are
# n = 10·2^level, a = b = 0.1/2^level). The time step is step_dt of the finer of lx and n's level.
# About 35 minutes.
const VARIANTS = [(1, (10, 0.1, 0.1)), (0, (20, 0.05, 0.05)), (2, (20, 0.05, 0.05)), (1, (40, 0.05, 0.05)),
                  (1, (20, 0.025, 0.05)), (1, (20, 0.05, 0.025)), (1, (20, 0.025, 0.025)), (1, (40, 0.025, 0.025))]

function grid_study()
    pb = TurbulentBackwardStep()
    @printf("%7s %4s %7s %7s %9s %7s %6s\n", "x level", "n", "y=0,9", "y=1", "cells", "x_r", "time")
    for (lx, (n, a, b)) in VARIANTS
        d = step_discretization(pb; level = lx, ylevel = (n, a, b))
        t0 = time()
        s = simulate(pb, d, RK3(); dt = step_dt(max(lx, round(Int, log2(n / 10)))), tol = 1e-5, maxit = 400_000)
        @printf("%7d %4d %7.3f %7.3f %4d×%-4d %7.3f %4.0f s\n", lx, n, a, b, d.Nx, d.Ny, reattachment(s.state, pb), time() - t0)
        s.residual > 1e-5 && @printf("      (not steady: the residual is %.1e after %d steps)\n", s.residual, s.iters)
        flush(stdout)
    end
end

isempty(ARGS) ? study() : ARGS[1] == "grids" ? grid_study() : study(parse(Int, ARGS[1]))
