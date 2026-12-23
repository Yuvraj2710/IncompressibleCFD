# The Rayleigh–Taylor instability: julia --project=examples examples/rayleigh_taylor/rayleigh_taylor.jl [Nmax]
# runs RayleighTaylor on N × 4N cells for N = 64, 128, ... up to Nmax (256 by default). First a small
# wave, a₀ = 1e-3, nearly inviscid and without surface tension, from rest to t = 2: its growth rate
# against the linear theory of the same diffuse profile and of a sharp interface, with the interface
# ε = 0.02 wide on every grid and then ε = 2h. Then the instability of Atwood number 0.5, Re = 3000
# and a₀ = 0.1 to t* = t√(Ag) = 3: the bubble's front and the spike's tip at t* = 1, 2 and 3. Plots
# the small wave's amplitudes in results/rayleigh_taylor_growth.png and the finest grid's φ at t* = 3
# in results/rayleigh_taylor.png.
using IncompressibleCFD, Plots, Printf
include(joinpath(@__DIR__, "helpers.jl"))

const OUT = joinpath(@__DIR__, "..", "..", "results")

function study(Nmax = 256)
    mkpath(OUT)
    ns = sharp_growth()
    println("Small wave: A = 0.5, a0 = 1e-3, σ = 1e-5, Re = 1e6, M = 1e-4, RK3-CN at its default step to t = 2")
    @printf("  sharp interface: n = %.5f\n", ns)
    p = plot(xlabel = "t", ylabel = "a / a0", yscale = :log10, legend = :topleft, size = (700, 450))
    for (label, width) in (("ε = 0.02", N -> 0.02), ("ε = 2h", N -> 2 / N))
        println("  $label:     N        ε    steps   n fitted  profile's n   difference   below sharp")
        N = 64
        while N <= Nmax
            t0 = time()
            ε = width(N)
            r = run_linear(N; width = ε)
            n, np = fit_growth(r.t, r.a), profile_growth(ε)
            @printf("  %14d  %.5f  %5d   %.5f   %.5f      %+.2f%%       %.2f%%  (%.0f s)\n", N, ε, r.s.iters, n, np,
                    100 * (n / np - 1), 100 * (1 - n / ns), time() - t0)
            flush(stdout)
            label == "ε = 2h" && plot!(p, r.t, r.a ./ 1e-3; label = "N = $N")
            N *= 2
        end
    end
    t = range(0, 2, length = 201)
    plot!(p, t, cosh.(ns .* t); label = "cosh(nt), sharp", color = :black, linestyle = :dash)
    savefig(p, joinpath(OUT, "rayleigh_taylor_growth.png"))

    println("\nInstability: A = 0.5, Re = 3000, a0 = 0.1, σ = 1e-3, ε = 2h, M = 1e-4, van Leer, RK3-CN to t* = 3")
    println("      N   steps   bubble at t* = 1, 2, 3        spike at t* = 1, 2, 3")
    N, last = 64, nothing
    while N <= Nmax
        t0 = time()
        r = run_nonlinear(N)
        k = [findfirst(==(τ), r.t) for τ in (1.0, 2.0, 3.0)]
        @printf("  %5d  %6d   %.4f %.4f %.4f   %.4f %.4f %.4f  (%.0f s)\n", N, r.s.iters, r.bubble[k]..., r.spike[k]...,
                time() - t0)
        flush(stdout)
        last = (N, r)
        N *= 2
    end
    N, r = last
    φ = r.s.state.C.φ[2:N+1, 2:4N+1]
    h = 1 / N
    heatmap((0.5:N) .* h, (0.5:4N) .* h, φ'; aspect_ratio = 1, xlims = (0, 1), ylims = (0, 4), color = :balance,
            clims = (-1, 1), size = (350, 900), title = "φ at t* = 3, N = $N")
    savefig(joinpath(OUT, "rayleigh_taylor.png"))
end

study(isempty(ARGS) ? 256 : parse(Int, ARGS[1]))
