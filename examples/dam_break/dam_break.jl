# The collapse of a water column (Martin & Moyce 1952): julia --project=examples examples/dam_break/dam_break.jl [Nmax]
# runs DamBreak on 2N × N cells for N = 40, 80, ... up to Nmax (160 by default) from rest to t = 2.5,
# before the front reaches the far wall, and prints the surge front at Martin & Moyce's times with
# the times at which it reached their positions, and the residual column's height at their times;
# plots both against theirs in results/dam_break.png.
using IncompressibleCFD, Plots, Printf
include(joinpath(@__DIR__, "helpers.jl"))

const OUT = joinpath(@__DIR__, "..", "..", "results")

function study(Nmax = 160)
    plt = plot(layout = (1, 2), size = (1100, 420))
    scatter!(plt[1], FRONT.T, FRONT.Z; label = "Martin & Moyce", color = :black, xlabel = "T = √2 t", ylabel = "Z", legend = :topleft)
    scatter!(plt[2], COLUMN.τ, COLUMN.H; label = "Martin & Moyce", color = :black, xlabel = "τ = t", ylabel = "H")
    N = 40
    while N <= Nmax
        t0 = time()
        r = run_dam(N)
        c = compare(r)
        @printf("\n%d × %d cells, %d steps (%.0f s)\n", 2N, N, r.s.iters, time() - t0)
        println("    Z     T, M&M   T here   difference   Z here at their T")
        for k in eachindex(FRONT.Z)
            @printf("  %5.2f   %5.2f    %6.3f    %+.3f        %.3f\n", FRONT.Z[k], FRONT.T[k], c.T[k], c.T[k] - FRONT.T[k], c.Z[k])
        end
        println("    τ     H, M&M   H here   difference")
        for k in eachindex(COLUMN.τ)
            @printf("  %5.2f   %5.2f    %6.3f    %+.3f\n", COLUMN.τ[k], COLUMN.H[k], c.H[k], c.H[k] - COLUMN.H[k])
        end
        flush(stdout)
        plot!(plt[1], sqrt(2) .* r.t, r.Z; label = "$(2N) × $N")
        plot!(plt[2], r.t, r.H; label = "$(2N) × $N")
        N *= 2
    end
    mkpath(OUT)
    savefig(plt, joinpath(OUT, "dam_break.png"))
end

study(isempty(ARGS) ? 160 : parse(Int, ARGS[1]))
