# The volume fraction carried by prescribed flows: julia --project=examples examples/interface_advection/interface_advection.jl [Nmax]
# runs Rider & Kothe's single vortex on N × N cells for N = 32 to Nmax (256 by default) and
# Zalesak's slotted disk for N = 50, 100, ... up to 1.6 Nmax (400 by default), and prints the
# interface's largest distance from the exact one at the end, with its order, against that at the
# start, the change in fluid 1's volume and the extreme fractions; plots the interfaces in
# results/interface_advection.png.
using IncompressibleCFD, Plots, Printf
include(joinpath(@__DIR__, "helpers.jl"))

const OUT = joinpath(@__DIR__, "..", "..", "results")

function table(shape, Ns)
    println(shape === :vortex ? "\nsingle vortex, T = 8, 8N steps" : "\nZalesak's slotted disk, one turn in round(2πN) steps")
    println("    N   error at the start   at the end   order   volume change   c in")
    prev = nothing
    for N in Ns
        t0 = time()
        r = run_shape(shape, N)
        @printf("%5d   %.3e            %.3e    %s   %8.1e       [%g, %g]   (%.1f s)\n", N, r.error0, r.error,
                prev === nothing ? "    " : @sprintf("%.2f", log2(prev / r.error)), r.volume, r.cmin, r.cmax, time() - t0)
        prev = r.error
    end
end

# The segments of a volume fraction's interface as a line series with breaks between them.
function segment_lines(C, g, bcs)
    x, y = Float64[], Float64[]
    for (p, q) in interface_segments(C, g, bcs)
        push!(x, p[1], q[1], NaN)
        push!(y, p[2], q[2], NaN)
    end
    return x, y
end

function study(Nmax = 256)
    table(:vortex, [32 * 2^k for k in 0:4 if 32 * 2^k <= Nmax])
    table(:zalesak, [50 * 2^k for k in 0:4 if 50 * 2^k <= 1.6Nmax])
    θ = range(0, 2π, length = 400)
    circle = (0.5 .+ 0.15 .* cos.(θ), 0.75 .+ 0.15 .* sin.(θ))
    plt = plot(layout = (1, 3), size = (1350, 450), aspect_ratio = :equal, xlims = (0, 1), ylims = (0, 1), legend = :bottomleft)
    half = advect_fraction(vortex_disk, vortex; N = 128, tend = VORTEX_T / 2, steps = 4 * 128)
    plot!(plt[1], segment_lines(half.final, half.grid, half.bcs)...; label = "N = 128", title = "single vortex at T/2")
    plot!(plt[2], circle...; label = "exact", color = :black, title = "single vortex at T")
    for N in (32, 64, 128)
        r = run_shape(:vortex, N).r
        plot!(plt[2], segment_lines(r.final, r.grid, r.bcs)...; label = "N = $N")
    end
    plot!(plt[3]; title = "Zalesak's disk after one turn", xlims = (0.25, 0.75), ylims = (0.5, 1.0))
    for N in (50, 100, 200)
        r = run_shape(:zalesak, N).r
        N == 50 && plot!(plt[3], segment_lines(r.initial, r.grid, r.bcs)...; label = "start, N = 50", color = :black)
        plot!(plt[3], segment_lines(r.final, r.grid, r.bcs)...; label = "N = $N")
    end
    mkpath(OUT)
    savefig(plt, joinpath(OUT, "interface_advection.png"))
end

study(isempty(ARGS) ? 256 : parse(Int, ARGS[1]))
