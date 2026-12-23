# The capillary wave: a wave of wavelength 1 and amplitude 0.01 on the interface between two fluids
# of density 1 and viscosity 1/√3000 (La = 3000), σ = 1, in a box 1 wide and 3 high, periodic
# across x, from rest to τ = ω0 t = 25, on N × 3N cells for N = 32 to the first argument (128 by
# default), the interface 2ε wide for ε = 2h and the mobility M = 1e-4. Prints the
# largest error of the amplitude against Prosperetti's solution, relative to a0, with its order,
# and plots the amplitudes in results/capillary_wave.png.
using IncompressibleCFD, Printf, Plots, LinearAlgebra
BLAS.set_num_threads(1)
include(joinpath(@__DIR__, "helpers.jl"))
const OUT = joinpath(@__DIR__, "..", "..", "results")

function study(Nmax)
    println("capillary wave: λ = 1, a0 = 0.01, σ = 1, ν = 1/√3000, ε = 2h, M = 1e-4, RK3CN to τ = 25")
    println("    N        ε        M   steps   max|a - a_P|/a0  order")
    plt = plot(xlabel = "τ = ω0 t", ylabel = "a / a0", size = (800, 450))
    prev, N = nothing, 32
    while N <= Nmax
        t0 = time()
        pb, s, τs, as, e = run_wave(N)
        ch = pb.scalars.φ.cahn_hilliard
        @printf("%5d  %.5f  %.1e  %6d   %.3e         %s  (%.0f s)\n", N, ch.width, ch.mobility, s.iters, e,
                prev === nothing ? "    " : @sprintf("%.2f", log2(prev / e)), time() - t0)
        flush(stdout)
        plot!(plt, τs, as ./ pb.a0, label = "N = $N")
        prev, N = e, 2N
    end
    pb = wave(32)
    ω0 = IncompressibleCFD.capillary_frequency(pb)
    τ = range(0, 25, length = 1001)
    plot!(plt, τ, [prosperetti(t / ω0, pb) / pb.a0 for t in τ], label = "Prosperetti", color = :black, linestyle = :dash)
    mkpath(OUT)
    savefig(plt, joinpath(OUT, "capillary_wave.png"))
end

study(isempty(ARGS) ? 128 : parse(Int, ARGS[1]))
