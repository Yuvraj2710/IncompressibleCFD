# Clercx & Bruneau's (2006) normal collision of a dipole with a no-slip wall: julia
# --project=examples examples/dipole_wall/dipole_wall.jl [nmax] runs Re = 625, 1250, 2500 and 5000
# on N × N cells, N = 256, 512 and 1024 at Re = 625 and 512, 1024 and 2048 above (those up to nmax,
# 2048 by default), by RK3-CN at its default step to t = 1, and prints the times and values of the
# enstrophy's first two maxima against Clercx & Bruneau's, with Richardson's extrapolation from the
# three grids at second order and the order they show, and at Re = 2500 the kinetic energy and the
# enstrophy at t = 0.25, 0.5 and 0.75 against their Table 5. It plots the enstrophy against time in
# results/dipole_wall.png.
using IncompressibleCFD, Plots, Printf
include(joinpath(@__DIR__, "..", "common.jl"))
include(joinpath(@__DIR__, "helpers.jl"))

const OUT = joinpath(@__DIR__, "..", "..", "results")
const GRIDS = Dict(625 => (256, 512, 1024), 1250 => (512, 1024, 2048), 2500 => (512, 1024, 2048), 5000 => (512, 1024, 2048))

function study(nmax = 2048)
    p = plot(layout = (2, 2), size = (1000, 700), xlabel = "t", ylabel = "Ω", legend = :topright)
    for (k, Re) in enumerate((625, 1250, 2500, 5000))
        ref = REFERENCE[Re]
        ns = [n for n in GRIDS[Re] if n <= nmax]
        println("\nRe = $Re: the enstrophy's maxima (Ω = ½∫ω²)")
        @printf("  %-10s %8s %9s   %8s %9s\n", "N", "t1", "Ω1", "t2", "Ω2")
        rs = map(ns) do n
            r = run_dipole(Re, n)
            @printf("  %-10d %8.4f %9.2f   %8.4f %9.2f\n", n, r.first.t, r.first.f, r.second.t, r.second.f)
            plot!(p[k], r.t, r.Ω, label = "$(n)²", title = "Re = $Re")
            r
        end
        if length(rs) >= 3                      # each quantity from the three grids, at second order, and the order observed
            q = [richardson((getproperty(getproperty(r, s), f) for r in rs[end-2:end])...) for f in (:t, :f), s in (:first, :second)]
            @printf("  %-10s %8.4f %9.2f   %8.4f %9.2f\n", "extrapol.", getproperty.(q, :extrapolated)...)
            @printf("  %-10s %8.2f %9.2f   %8.2f %9.2f\n", "order", getproperty.(q, :order)...)
        end
        @printf("  %-10s %8.4f %9.2f   %8.4f %9.2f\n", "C & B", ref.t1, ref.Ω1, ref.t2, ref.Ω2)
        scatter!(p[k], [ref.t1, ref.t2], [ref.Ω1, ref.Ω2], label = "Clercx & Bruneau", color = :black)
        Re == 2500 || continue                  # and their Table 5
        println("\nRe = 2500: the kinetic energy and the enstrophy at three times")
        @printf("  %-10s%s\n", "N", join((@sprintf("%10s %9s", "E($s)", "Ω($s)") for s in TABLE5.t)))
        for (n, r) in zip(ns, rs)
            @printf("  %-10d%s\n", n, join((@sprintf("%10.4f %9.1f", at_time(r.t, r.E, s), at_time(r.t, r.Ω, s)) for s in TABLE5.t)))
        end
        @printf("  %-10s%s\n", "C & B", join((@sprintf("%10.4f %9.1f", TABLE5.E[i], TABLE5.Ω[i]) for i in 1:3)))
    end
    mkpath(OUT)
    savefig(p, joinpath(OUT, "dipole_wall.png"))
    println("\nPlot: results/dipole_wall.png")
end

study(isempty(ARGS) ? 2048 : parse(Int, ARGS[1]))
