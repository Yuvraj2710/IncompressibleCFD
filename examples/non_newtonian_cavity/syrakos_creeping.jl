using IncompressibleCFD, Plots, Printf
include(joinpath(@__DIR__, "helpers.jl"))

const OUT = joinpath(@__DIR__, "..", "..", "results")

# Creeping flow (Re = 0) at Bn = 2 against Syrakos, Georgiou & Alexandrou (2013), Table 1: u on the
# vertical centreline with M = 400 on their three grids, ours and theirs side by side with each
# one's second-order extrapolation from its two finest grids; then, on the finest grid, how much u
# changes when M falls to 200 and to 100, ours against theirs.
function syrakos2013(Ns = (64, 128, 256))
    y, u64, u128, u256, u256_200, u256_100 = reference("syrakos2013_bn2.csv")
    theirs = Dict(64 => u64, 128 => u128, 256 => u256)
    run(N; M = 400) = (s = solve(bingham_cavity(0, 2; M), N);
                       @printf("N = %d, M = %d: %d steps in %.0f s, max divergence %.1e\n", N, M, s.iters, s.seconds, s.divmax); s)
    sols = map(run, Ns)
    k = findall(yi -> 0 < yi < 1, y)
    us = [centreline_u(s, y[k]) for s in sols]
    ours_ex = us[end] .+ (us[end] .- us[end-1]) ./ 3
    their_ex = u256[k] .+ (u256[k] .- u128[k]) ./ 3

    println("\nu on x = 0.5, M = 400: ours, then theirs where they have the grid")
    println(rpad("y", 7), join(["$(lpad("N = $N", 10))$(haskey(theirs, N) ? lpad("Syrakos", 10) : "")" for N in Ns]),
            lpad("extrap.", 10), lpad("Syrakos", 10))
    for (m, i) in enumerate(k)
        @printf("%-7.3f%s%10.5f%10.5f\n", y[i],
                join([@sprintf("%10.5f", u[m]) * (haskey(theirs, N) ? @sprintf("%10.5f", theirs[N][i]) : "") for (N, u) in zip(Ns, us)]),
                ours_ex[m], their_ex[m])
    end
    println("\nlargest difference between ours and theirs")
    for (N, u) in zip(Ns, us)
        haskey(theirs, N) && @printf("  N = %d: %.2e\n", N, maximum(abs, u .- theirs[N][k]))
    end
    @printf("  extrapolated: %.2e\n", maximum(abs, ours_ex .- their_ex))

    # the regularization: u(M) − u(400) on the finest grid
    N = Ns[end]
    println("\nu(M) − u(M = 400) on N = $N (Syrakos et al.: 256 × 256)")
    println(rpad("y", 7), lpad("M = 200", 10), lpad("Syrakos", 10), lpad("M = 100", 10), lpad("Syrakos", 10))
    dM = [centreline_u(run(N; M), y[k]) .- us[end] for M in (200, 100)]
    for (m, i) in enumerate(k)
        @printf("%-7.3f%10.5f%10.5f%10.5f%10.5f\n", y[i], dM[1][m], u256_200[i] - u256[i], dM[2][m], u256_100[i] - u256[i])
    end
    figure(sols[end], y, u256)
    return sols
end

# The finest profile against theirs, and its streamlines over the unyielded zones (shaded), as
# Syrakos et al. draw them.
function figure(s, y, uref)
    g = s.state.grid
    p1 = plot([0.0; s.u_cl; 1.0], [0.0; s.yu; 1.0], label = "N = $(g.Nx)", xlabel = "u", ylabel = "y",
              title = "u at x = 0.5", legend = :bottomright)
    scatter!(p1, uref, y, label = "Syrakos et al. (2013), 256 × 256", markersize = 3)
    xc, yc = ((1:g.Nx) .- 0.5) .* g.dx, ((1:g.Ny) .- 0.5) .* g.dy
    p2 = heatmap(xc, yc, Float64.(stress_over_yield(s, 0, 2) .<= 1)', color = cgrad([:white, :lightgray]),
                 colorbar = false, aspect_ratio = :equal, xlims = (0, 1), ylims = (0, 1),
                 title = "streamlines, unyielded zones shaded")
    ψ = streamfunction(s.state.U, g.dy)
    contour!(p2, (0:g.Nx) .* g.dx, (0:g.Ny) .* g.dy, ψ', levels = range(minimum(ψ), 0, length = 12)[1:end-1],
             color = :black, colorbar = false)
    savefig(plot(p1, p2, layout = (1, 2), size = (1000, 450)), joinpath(OUT, "bingham_creeping_bn2.png"))
end

mkpath(OUT)
# julia syrakos_creeping.jl [N...]
syrakos2013(isempty(ARGS) ? (64, 128, 256) : Tuple(parse.(Int, ARGS)))
