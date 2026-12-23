# The static drop: a circular drop of radius 0.25 at rest in a unit box with no-slip walls, the
# interface 2ε wide for ε = 2h, on N × N cells for N = 32 to 128 (the first argument, the largest N),
# from its flat-interface profile to a steady state. Prints the Laplace pressure against σ/R at the
# drop's equilibrium radius with the error's order, the largest velocity at the end and over the
# run, μ's spread and the change in ∫ φ; plots φ, μ and p along y = 1/2 in results/static_drop.png.
# Then the drop as a volume fraction, its fluids of the same density and of densities 1 and 0.1,
# from the fractions of the circle to t = 2, and as a conservative level set from its profile: the
# Laplace pressure against σ/R and the largest velocity at the end and over the run.
using IncompressibleCFD, Printf, Plots, LinearAlgebra
BLAS.set_num_threads(1)
include(joinpath(@__DIR__, "helpers.jl"))
const OUT = joinpath(@__DIR__, "..", "..", "results")

function study(Nmax)
    println("static drop: R = 0.25, σ = 1, ν = 0.1, ε = 2h, M = 0.01, RK3CN to a residual of 1e-10")
    println("    N       ε   steps      t   Δp        σ/R       |Δp - σ/R|/(σ/R)  order   max|u| end  max|u| run  μ spread   Δ∫φ")
    prev = nothing
    runs = []
    N = 32
    while N <= Nmax
        t0 = time()
        pb, s, peak = run_drop(N)
        st = s.state
        R, Δp = drop_radius(st), laplace_pressure(st)
        e = abs(Δp - 1 / R) * R
        μ = chemical_potential(st, pb, :φ)
        φ0 = [pb.scalars.φ.initial(IncompressibleCFD.centre(st.grid, i, j)...) for i in 2:N+1, j in 2:N+1]
        @printf("%5d  %.4f  %6d  %5.1f   %.6f  %.6f  %.3e         %s   %.1e     %.1e     %.1e   %.1e   (%.0f s)\n",
                N, pb.scalars.φ.cahn_hilliard.width, s.iters, s.t, Δp, 1 / R, e,
                prev === nothing ? "    " : @sprintf("%.2f", log2(prev / e)), max_velocity(st), peak, maximum(μ) - minimum(μ),
                abs(sum(interior(st.C.φ)) - sum(φ0)) / N^2, time() - t0)
        flush(stdout)
        push!(runs, (N, st, pb))
        prev = e
        N *= 2
    end
    plt = plot(layout = (1, 3), size = (1200, 360), legend = :bottomleft)
    for (N, st, pb) in runs
        g = st.grid
        x = [IncompressibleCFD.centre(g, i, 2)[1] for i in 2:N+1]
        j = N ÷ 2
        plot!(plt[1], x, interior(st.C.φ)[:, j], label = "N = $N", title = "φ along y = 1/2", xlabel = "x")
        plot!(plt[2], x, chemical_potential(st, pb, :φ)[:, j], label = "N = $N", title = "μ along y = 1/2", xlabel = "x")
        P = size(st.P) == size(st.C.φ) ? interior(st.P) : st.P
        plot!(plt[3], x, P[:, j] .- P[1, 1], label = "N = $N", title = "p - p(corner) along y = 1/2", xlabel = "x")
    end
    mkpath(OUT)
    savefig(plt, joinpath(OUT, "static_drop.png"))
end

function vof_study(Nmax; level_set = false)
    for (label, fluids) in (("densities 1", nothing),
                            ("densities 1 and 0.1", TwoFluids(densities = (1.0, 0.1), viscosities = (0.1, 0.01))))
        println("\nstatic drop as a ", level_set ? "level set" : "volume fraction",
                ", $label: R = 0.25, σ = 1, ν = 0.1, RK3CN at its default step to t = 2")
        println("    N   steps   Δp        |Δp - σ/R|/(σ/R)  order   max|u| end  max|u| run")
        prev = nothing
        N = 32
        while N <= Nmax
            t0 = time()
            pb, s, peak = run_vof_drop(N; fluids, level_set)
            e = abs(laplace_pressure(s.state) * 0.25 - 1)
            @printf("%5d  %6d   %.6f  %.3e         %s   %.1e     %.1e   (%.0f s)\n", N, s.iters, laplace_pressure(s.state), e,
                    prev === nothing ? "    " : @sprintf("%.2f", log2(prev / e)), max_velocity(s.state), peak, time() - t0)
            flush(stdout)
            prev = e
            N *= 2
        end
    end
end

Nmax = isempty(ARGS) ? 128 : parse(Int, ARGS[1])
study(Nmax)
vof_study(Nmax)
vof_study(Nmax; level_set = true)
