using IncompressibleCFD, Plots, Printf
include(joinpath(@__DIR__, "helpers.jl"))

const OUT = joinpath(@__DIR__, "..", "..", "results")

# Re = 1000, Bn = 10, M = 400 against Syrakos, Georgiou & Alexandrou (2014): u on the vertical
# centreline on N × N cells, the second-order extrapolation from the two finest grids, and their
# 2048 × 2048 solution with the errors of their own 256 × 256 one; then the L¹ norms of u and v
# against theirs (Table 1), and a figure of the profiles and of the unyielded zones. Our profiles
# are interpolated with cubics, as they interpolate to compare grids: linear interpolation would
# add an error of its own of up to 6e-4 under the lid on 256 × 256 cells.
function syrakos2014(Ns = (64, 128, 256))
    y, uref, err256 = reference("syrakos2014_re1000_bn10.csv")
    sols = map(Ns) do N
        s = solve(bingham_cavity(1000, 10), N)
        @printf("N = %d: %d steps of %.5f to t = %.1f in %.0f s, max divergence %.1e\n", N, s.iters, s.dt, s.t,
                s.seconds, s.divmax)
        s
    end
    k = findall(yi -> 0 < yi < 1, y)                   # the walls' values are exact
    us = [centreline_u(s, y[k]; interp = interp3) for s in sols]
    ex = us[end] .+ (us[end] .- us[end-1]) ./ 3

    println("\nu on x = 0.5; the last two columns are the 256 × 256 solutions' errors in % of u")
    println(rpad("y", 6), join(lpad.(["N = $N" for N in Ns], 10)), lpad("extrap.", 10), lpad("Syrakos", 10),
            lpad("ours", 8), lpad("theirs", 8))
    i256 = findfirst(==(256), Ns)
    for (m, i) in enumerate(k)
        ours = i256 === nothing ? NaN : 100 * abs(us[i256][m] - uref[i]) / abs(uref[i])
        @printf("%-6.2f%s%10.5f%10.5f%8.2f%8.2f\n", y[i], join(map(u -> @sprintf("%10.5f", u[m]), us)), ex[m], uref[i],
                ours, err256[i])
    end
    println("\nlargest deviation from Syrakos et al.'s 2048 × 2048 solution")
    for (n, (N, u)) in enumerate(zip(Ns, us))
        e = maximum(abs, u .- uref[k])
        order = n == 1 ? "" : @sprintf(", order %.2f", log2(maximum(abs, us[n-1] .- uref[k]) / e))
        @printf("  N = %d: %.2e%s\n", N, e, order)
    end
    @printf("  extrapolated: %.2e\n", maximum(abs, ex .- uref[k]))

    println("\nL¹ norms (Syrakos et al.: |u|₁ = 5.555e-2, |v|₁ = 3.260e-2)")
    for (N, s) in zip(Ns, sols)
        l = l1_norms(s)
        @printf("  N = %d: |u|₁ = %.4e (%+.2f%%), |v|₁ = %.4e (%+.2f%%)\n", N, l.u, 100 * (l.u / 5.555e-2 - 1), l.v,
                100 * (l.v / 3.260e-2 - 1))
    end
    figure(sols, Ns, y, uref)
    return sols
end

# The centreline profiles against the reference, and the finest solution's streamlines over its
# unyielded zones (shaded), as Syrakos et al. draw them.
function figure(sols, Ns, y, uref)
    p1 = plot(xlabel = "u", ylabel = "y", title = "u at x = 0.5", legend = :bottomright)
    for (N, s) in zip(Ns, sols)
        plot!(p1, [0.0; s.u_cl; 1.0], [0.0; s.yu; 1.0], label = "N = $N")
    end
    scatter!(p1, uref, y, label = "Syrakos et al. (2014)", markersize = 3)
    s, g = sols[end], sols[end].state.grid
    xc, yc = ((1:g.Nx) .- 0.5) .* g.dx, ((1:g.Ny) .- 0.5) .* g.dy
    r = stress_over_yield(s, 1000, 10)
    p2 = heatmap(xc, yc, Float64.(r .<= 1)', color = cgrad([:white, :lightgray]), colorbar = false, aspect_ratio = :equal,
                 xlims = (0, 1), ylims = (0, 1), title = "streamlines, unyielded zones shaded")
    ψ = streamfunction(s.state.U, g.dy)
    contour!(p2, (0:g.Nx) .* g.dx, (0:g.Ny) .* g.dy, ψ', levels = range(minimum(ψ), 0, length = 12)[1:end-1],
             color = :black, colorbar = false)
    savefig(plot(p1, p2, layout = (1, 2), size = (1000, 450)), joinpath(OUT, "bingham_re1000_bn10.png"))
end

mkpath(OUT)
# julia syrakos_re1000.jl [N...]
syrakos2014(isempty(ARGS) ? (64, 128, 256) : Tuple(parse.(Int, ARGS)))
