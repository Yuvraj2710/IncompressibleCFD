# Schäfer & Turek's (1996) cylinder in a channel: julia --project=examples
# examples/cylinder_channel/cylinder_channel.jl [nmax] runs the benchmark's three cases on D/h = 20,
# 40, ... up to nmax (80 by default) cells across the cylinder by RK3-CN at its default step: case 1
# to its steady state, case 2 to t = 12, measuring its last cycle, and case 3 over [0, 8]. It prints
# the benchmark's quantities against FEATFLOW's reference values and plots case 3's C_D, C_L and Δp
# in results/cylinder_channel.png.
using IncompressibleCFD, Plots, Printf
include(joinpath(@__DIR__, "helpers.jl"))

const OUT = joinpath(@__DIR__, "..", "..", "results")

pct(a, b) = 100 * (a / b - 1)

function study(nmax = 80)
    ns = [n for n in (20, 40, 80, 160) if n <= nmax]
    println("Case 1 (Re = 20), to the steady state: C_D, C_L and Δp, their differences from the reference")
    @printf("  %-12s %9s %8s   %9s %8s   %8s %8s\n", "D/h", "C_D", "", "C_L", "", "Δp", "")
    for n in ns
        r = run_cylinder(1, n)
        @printf("  %-12s %9.5f %+7.2f%%   %9.6f %+7.1f%%   %8.5f %+7.2f%%\n", "$n $(cells(n))", r.cd, pct(r.cd, CASE1.cd),
                r.cl, pct(r.cl, CASE1.cl), r.dp, pct(r.dp, CASE1.dp))
    end
    @printf("  %-12s %9.5f %8s   %9.6f %8s   %8.5f\n", "reference", CASE1.cd, "", CASE1.cl, "", CASE1.dp)

    println("\nCase 2 (Re = 100), to t = 12: the last cycle's extremes of C_D and C_L and the Strouhal number")
    @printf("  %-12s %8s %8s   %8s %8s   %8s\n", "D/h", "C_D min", "max", "C_L min", "max", "St")
    for n in ns
        r = run_cylinder(2, n; tfrom = 10.0)
        c = last_cycle(r.series.t, r.series.cd, r.series.cl)
        @printf("  %-12s %8.4f %8.4f   %8.4f %8.4f   %8.5f\n", "$n $(cells(n))", c.cd_min, c.cd_max, c.cl_min, c.cl_max, c.St)
    end
    @printf("  %-12s %8.4f %8.4f   %8.4f %8.4f   %8.5f\n", "level 6", CASE2.cd_min, CASE2.cd_max, CASE2.cl_min, CASE2.cl_max, CASE2.St)

    println("\nCase 3 (the inflow 1.5 sin(πt/8) over [0, 8]): the maxima of C_D and C_L, when they occur, and Δp at t = 8")
    @printf("  %-12s %8s %8s   %8s %8s   %8s\n", "D/h", "C_D max", "t", "C_L max", "t", "Δp(8)")
    runs = map(ns) do n
        r = run_cylinder(3, n)
        m = maxima(r.series.t, r.series.cd, r.series.cl)
        @printf("  %-12s %8.4f %8.4f   %8.4f %8.4f   %8.4f\n", "$n $(cells(n))", m.cd_max, m.t_cd, m.cl_max, m.t_cl, r.series.dp[end])
        (n, r.series)
    end
    @printf("  %-12s %8.4f %8.4f   %8.4f %8.4f   %8.4f\n", "level 6", CASE3.cd_max, CASE3.t_cd, CASE3.cl_max, CASE3.t_cl, CASE3.dp8)

    mkpath(OUT)
    p = plot(layout = (3, 1), size = (800, 900), xlabel = "t", legend = :topleft)
    for (n, s) in runs
        plot!(p[1], s.t, s.cd, label = "D/h = $n", ylabel = "C_D")
        plot!(p[2], s.t, s.cl, label = "D/h = $n", ylabel = "C_L")
        plot!(p[3], s.t, s.dp, label = "D/h = $n", ylabel = "Δp")
    end
    scatter!(p[1], [CASE3.t_cd], [CASE3.cd_max], label = "FEATFLOW's maximum", color = :black)
    scatter!(p[2], [CASE3.t_cl], [CASE3.cl_max], label = "FEATFLOW's maximum", color = :black)
    scatter!(p[3], [8.0], [CASE3.dp8], label = "FEATFLOW's Δp(8)", color = :black)
    savefig(p, joinpath(OUT, "cylinder_channel.png"))
    println("\nPlot: results/cylinder_channel.png")
end

study(isempty(ARGS) ? 80 : parse(Int, ARGS[1]))
