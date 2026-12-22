using IncompressibleCFD, Plots, Printf
include(joinpath(@__DIR__, "helpers.jl"))

const OUT = joinpath(@__DIR__, "..", "..", "results")

# Gartling's (1990) backward-facing step at Re = 800: MAC2 with central convection, from rest to the
# steady state with RK3CN. The flow settles slowly, its residual falling as about e^{-0.016 t}:
# tol = 1e-6 takes some 600 time units. The reattachment point is then within about 1e-4 of the
# steady state's (its distance is about 80 times the residual), far closer than the discretization
# error. The steady state does not depend on the time step.
solve(N; L = 30.0) = simulate(BackwardFacingStep(L = L), MAC2(round(Int, L * N), N), RK3CN(); tol = 1e-6)

# A value with d decimals, or a dash where a reference gives none.
fmt(x, d, w = 9) = lpad(isnan(x) ? "–" : Printf.format(Printf.Format("%.$(d)f"), x), w)

# A row of the eddy centres' table: ψ, (x, y) and ω at each eddy's centre.
centre_header() = (println(rpad("", 30), "lower eddy", " "^28, "upper eddy");
                   println(rpad("", 30), lpad("ψ", 9), lpad("x", 7), lpad("y", 7), lpad("ω", 8), "   ", lpad("ψ", 9), lpad("x", 7), lpad("y", 7), lpad("ω", 8)))
centre_row(name, r) = println(rpad(name, 30), fmt(r.lower.ψ, 5), fmt(r.lower.x, 3, 7), fmt(r.lower.y, 3, 7), fmt(r.lower.ω, 4, 8), "   ",
                              fmt(r.upper.ψ, 5), fmt(r.upper.x, 3, 7), fmt(r.upper.y, 3, 7), fmt(r.upper.ω, 4, 8))

# Separation and reattachment, eddy centres, and profiles on N = 16 to Nmax cells across the
# channel; the finest has 3840 × 128 cells and takes about 3 hours.
function gartling(Nmax = 128)
    Ns = filter(<=(Nmax), [16, 32, 64, 128])
    sols = map(Ns) do N
        @info "Solving Re = 800" N
        s = solve(N)
        @printf("N = %d: %d steps to t = %.0f, residual %.1e, max divergence %.1e\n", N, s.iters, s.t, s.residual, s.divmax)
        s
    end
    res = analyse.(sols)

    println("\nMass: largest deviation of the flux through a column of faces from the inflow's, 1/2 + dy²")
    for (N, s) in zip(Ns, sols)
        dy = s.state.grid.dy
        @printf("N = %-4d %.1e\n", N, maximum(abs.(flux(s.state.U, dy) .- (0.5 + dy^2))))
    end

    println("\nSeparation and reattachment: x1 where the lower eddy reattaches, x2 and x3 where the upper")
    println("eddy separates and reattaches")
    println(rpad("", 30), lpad("x1", 9), lpad("x2", 9), lpad("x3", 9))
    for (N, r) in zip(Ns, res)
        println(rpad("N = $N ($(30N) × $N)", 30), fmt(r.x1, 4), fmt(r.x2, 4), fmt(r.x3, 4))
    end
    if length(Ns) >= 3
        rich = [richardson((getfield(r, k) for r in res[end-2:end])...) for k in (:x1, :x2, :x3)]
        println(rpad("observed order", 30), join(fmt(r.order, 2) for r in rich))
        println(rpad("extrapolated (second order)", 30), join(fmt(r.extrapolated, 4) for r in rich))
    end
    for (name, ref) in ((REFERENCES)..., ("Erturk (2008), inlet channel", ERTURK))
        println(rpad(name, 30), fmt(ref.x1, 3), fmt(ref.x2, 3), fmt(ref.x3, 3))
    end

    println("\nEddy centres: ψ, (x, y) and ω there")
    centre_header()
    foreach((N, r) -> centre_row("N = $N", r), Ns, res)
    foreach(((name, ref),) -> centre_row(name, ref), REFERENCES)
    centre_row("Erturk (2008), inlet channel", ERTURK)

    # The profiles against Erturk's tables, and against the next finer grid at his points.
    println("\nProfiles: largest deviation from Erturk (2008) at his 21 points, and from the next finer grid")
    println(rpad("", 16), "u vs Erturk", "   v vs Erturk", "    u vs 2N", "     v vs 2N")
    pl = map((3, 7, 15)) do x0
        yr, ur, vr = reference("erturk_re800_x$x0.csv")
        ps = [profile(s, x0) for s in sols]
        at(p, y) = (interp1(p.yu, p.u, y), interp1(p.yv, p.v, y))
        dev(p, q) = (maximum(abs(at(p, y)[1] - at(q, y)[1]) for y in yr), maximum(abs(at(p, y)[2] - at(q, y)[2]) for y in yr))
        for (k, N) in enumerate(Ns)
            eu = maximum(abs(at(ps[k], y)[1] - u) for (y, u) in zip(yr, ur))
            ev = maximum(abs(at(ps[k], y)[2] - v) for (y, v) in zip(yr, vr))
            du, dv = k < length(Ns) ? dev(ps[k], ps[k+1]) : (NaN, NaN)
            println(rpad("x = $x0, N = $N", 16), fmt(eu, 4, 11), fmt(ev, 5, 14), fmt(du, 4, 11), fmt(dv, 5, 12))
        end
        p = last(ps)
        pu = plot(p.u, p.yu, label = "N = $(last(Ns))", xlabel = "u", ylabel = "y", title = "x = $x0")
        scatter!(pu, ur, yr, label = "Erturk (2008)", ms = 3)
        pv = plot(p.v, p.yv, label = "N = $(last(Ns))", xlabel = "v", ylabel = "y", title = "x = $x0")
        scatter!(pv, vr, yr, label = "Erturk (2008)", ms = 3)
        (pu, pv)
    end
    savefig(plot(first.(pl)..., last.(pl)..., layout = (2, 3), size = (1100, 650)), joinpath(OUT, "bfs_re800_profiles.png"))

    # Streamlines of the finest solution over [0, 15], with the eddies' centres.
    s, r = last(sols), last(res)
    g = s.state.grid
    ψ = streamfunction(s.state.U, g.dy)
    n = round(Int, 15 / g.dx) + 1
    xs, ys = (0:n-1) .* g.dx, (0:g.Ny) .* g.dy .- YSHIFT
    levels = [range(r.lower.ψ, 0, length = 6)[2:end]; 0.05:0.05:0.45; range(ψ[1, end], r.upper.ψ, length = 5)[1:end-1]]
    p = contour(xs, ys, ψ[1:n, :]', levels = levels, color = :black, colorbar = false, aspect_ratio = :equal,
                size = (1400, 230), xlabel = "x", ylabel = "y", title = "Streamlines, Re = 800, N = $(last(Ns))")
    scatter!(p, [r.lower.x, r.upper.x], [r.lower.y, r.upper.y], label = "eddy centres", ms = 3)
    savefig(p, joinpath(OUT, "bfs_re800_streamlines.png"))

    # The points' distance from Gartling's against the spacing.
    hs = 1 ./ Ns
    p = plot(xscale = :log10, yscale = :log10, xlabel = "h", ylabel = "|x - Gartling's|", legend = :bottomright)
    for (k, m) in ((:x1, :o), (:x2, :square), (:x3, :diamond))
        plot!(p, hs, [abs(getfield(r, k) - getfield(GARTLING, k)) for r in res], marker = m, label = string(k))
    end
    e1 = abs(res[1].x1 - GARTLING.x1)
    plot!(p, hs, e1 .* (hs ./ hs[1]) .^ 2, ls = :dash, label = "order 2")
    savefig(p, joinpath(OUT, "bfs_re800_convergence.png"))
    return sols
end

# The outflow's position: the same flow in channels of length 15 to 40, on N cells across. The
# outflow sits where the flow is still developing (at x = 15 the profile peaks at 0.85, not at the
# fully developed 0.75), yet the velocity upstream is the longest channel's to the digits shown.
function outlet(N = 32, Ls = [15.0, 20.0, 30.0, 40.0])
    sols = map(Ls) do L
        @info "Solving Re = 800" N L
        solve(N; L)
    end
    res = analyse.(sols)
    ref = last(sols).state.U
    println("\nThe outflow's position, N = $N: the points, and the largest difference in u from the longest")
    println("channel's on the faces with x ≤ 10 and with x ≤ L")
    println(rpad("", 10), lpad("x1", 9), lpad("x2", 9), lpad("x3", 9), lpad("ψ lower", 11), lpad("ψ upper", 10), lpad("x ≤ 10", 10), lpad("x ≤ L", 10))
    for (L, s, r) in zip(Ls, sols, res)
        U = s.state.U
        d(xmax) = maximum(abs.(U[1:round(Int, xmax * N)+1, 2:end-1] .- ref[1:round(Int, xmax * N)+1, 2:end-1]))
        println(rpad("L = $(round(Int, L))", 10), fmt(r.x1, 4), fmt(r.x2, 4), fmt(r.x3, 4), fmt(r.lower.ψ, 6, 11), fmt(r.upper.ψ, 5, 10),
                lpad(@sprintf("%.1e", d(10)), 10), lpad(@sprintf("%.1e", d(L)), 10))
    end
    return sols
end

# The DGSEM on 60 × 4 elements of 0.5 × 0.25, of degree 4, 6 and 8, scored from its polynomials
# (helpers.jl): the same tables, and ψ and ω at Gartling's centres. ψ is so flat along x about the
# lower eddy's centre that its x moves by a tenth with little change in ψ, and ω changes steeply
# across both eddies, so ω at the centres found says less than ω at his.
function dgsem(meshes = [(60, 4, 4), (60, 4, 6), (60, 4, 8)])
    sols = map(meshes) do (Kx, Ky, p)
        @info "Solving Re = 800 with the DGSEM" Kx Ky p
        t0 = time()
        s = simulate(BackwardFacingStep(), DGSEM(Kx, Ky, p), RK3CN(); tol = 1e-6)
        @printf("DGSEM(%d, %d, %d): %d steps to t = %.0f in %.0f s, residual %.1e, max divergence %.1e\n",
                Kx, Ky, p, s.iters, s.t, time() - t0, s.residual, s.divmax)
        s
    end
    names = ["$Kx × $Ky, p = $p" for (Kx, Ky, p) in meshes]
    res = analyse.(sols)

    println("\nDGSEM, mass: largest deviation of the flux through a face between elements from the inflow's, 1/2")
    foreach((name, s) -> @printf("%-30s %.1e\n", name, maximum(abs, face_fluxes(s.state) .- 0.5)), names, sols)

    println("\nDGSEM, separation and reattachment")
    println(rpad("", 30), lpad("x1", 9), lpad("x2", 9), lpad("x3", 9))
    foreach((name, r) -> println(rpad(name, 30), fmt(r.x1, 4), fmt(r.x2, 4), fmt(r.x3, 4)), names, res)
    foreach(((name, ref),) -> println(rpad(name, 30), fmt(ref.x1, 3), fmt(ref.x2, 3), fmt(ref.x3, 3)), REFERENCES)

    println("\nDGSEM, eddy centres: ψ, (x, y) and ω there")
    centre_header()
    foreach(centre_row, names, res)
    foreach(((name, ref),) -> centre_row(name, ref), REFERENCES)

    a, b = GARTLING.lower, GARTLING.upper
    @printf("\nDGSEM, ψ and ω at Gartling's centres, (%.2f, %.2f) and (%.2f, %.2f)\n", a.x, a.y, b.x, b.y)
    println(rpad("", 30), lpad("ψ", 9), lpad("ω", 8), "   ", lpad("ψ", 9), lpad("ω", 8))
    for (name, s) in zip(names, sols)
        l, u = point(s.state, a.x, a.y), point(s.state, b.x, b.y)
        println(rpad(name, 30), fmt(l.ψ, 5), fmt(l.ω, 4, 8), "   ", fmt(u.ψ, 5), fmt(u.ω, 4, 8))
    end
    println(rpad("Gartling (1990)", 30), fmt(a.ψ, 4), fmt(a.ω, 3, 8), "   ", fmt(b.ψ, 4), fmt(b.ω, 3, 8))
    return sols
end

# Erturk's configuration, the parabola entering an inlet channel 10 long ahead of the step
# (BackwardFacingStep(inlet = 10.0), the step's corner below the channel a solid block): MAC2 with
# RK3, as solid blocks take explicit schemes, on N = 16, 32 and 64 cells across, the eddies measured
# from the step. N = 64 takes about half an hour.
function erturk(Ns = [16, 32, 64]; inlet = 10.0)
    res = map(Ns) do N
        @info "Solving Re = 800 with an inlet channel" N inlet
        t0 = time()
        s = simulate(BackwardFacingStep(inlet = inlet), MAC2(round(Int, (30 + inlet) * N), N), RK3(); tol = 1e-6)
        st = s.state
        @printf("N = %d: %d steps to t = %.0f in %.0f s, residual %.1e, max divergence %.1e\n", N, s.iters, s.t, time() - t0,
                s.residual, s.divmax)
        i = round(Int, inlet * N) + 1                          # the column of faces on the step
        analyse(st.U[i:end, :], st.V[i:end, :], st.grid.dx, st.grid.dy)
    end
    println("\nWith an inlet channel of length $(round(Int, inlet)): separation and reattachment from the step")
    println(rpad("", 30), lpad("x1", 9), lpad("x2", 9), lpad("x3", 9))
    for (N, r) in zip(Ns, res)
        println(rpad("N = $N ($(round(Int, (30 + inlet) * N)) × $N)", 30), fmt(r.x1, 4), fmt(r.x2, 4), fmt(r.x3, 4))
    end
    if length(Ns) >= 3
        vals = [[getfield(r, k) for r in res[end-2:end]] for k in (:x1, :x2, :x3)]
        rich = [richardson(v...) for v in vals]
        println(rpad("observed order", 30), join(fmt(r.order, 2) for r in rich))
        println(rpad("extrapolated (second order)", 30), join(fmt(r.extrapolated, 4) for r in rich))
        println(rpad("extrapolated (observed order)", 30),
                join(fmt(v[3] + (v[3] - v[2]) / (2^r.order - 1), 4) for (v, r) in zip(vals, rich)))
    end
    println(rpad("Erturk (2008)", 30), fmt(ERTURK.x1, 3), fmt(ERTURK.x2, 3), fmt(ERTURK.x3, 3))
    println("\nWith an inlet channel: eddy centres, ψ, (x, y) and ω there")
    centre_header()
    foreach((N, r) -> centre_row("N = $N", r), Ns, res)
    centre_row("Erturk (2008)", ERTURK)
    return res
end

# MAC2 on N = 16 to Nmax (128 unless given) cells across and the outflow's position, or the DGSEM
# (dgsem as the argument), or Erturk's configuration (erturk).
if !isempty(ARGS) && ARGS[1] == "dgsem"
    dgsem()
elseif !isempty(ARGS) && ARGS[1] == "erturk"
    erturk()
else
    gartling(isempty(ARGS) ? 128 : parse(Int, ARGS[1]))
    outlet()
end
