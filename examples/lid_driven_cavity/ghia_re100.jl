using IncompressibleCFD, Plots
include(joinpath(@__DIR__, "helpers.jl"))

const OUT = joinpath(@__DIR__, "..", "..", "results")

# Centreline profiles at Re = 100 against Ghia, Ghia & Shin (1982): MAC2 with central convection
# on N = 16-128 cells, MAC4 at N = 64, and the DGSEM on K x K elements of degree p, scored by its
# polynomials. MAC4's N = 64 and N = 128 solutions agree to 4e-5 at the table's points, so its
# deviation from the table is the error of the table itself.
function ghia(; Re = 100, Ns = [16, 32, 64, 128], dgs = [(4, 4), (8, 4), (4, 6), (8, 6)])
    ref = (reference("ghia_re$(Re)_u.csv"), reference("ghia_re$(Re)_v.csv"))
    sols = map(Ns) do N
        @info "Solving" Re N
        solve_cavity(N = N, Re = Float64(Re))
    end
    conv = simulate(LidDrivenCavity(Re = Float64(Re)), MAC4(64), RK3CN(); tol = 1e-9)
    dg = [simulate(LidDrivenCavity(Re = Float64(Re)), DGSEM(K, p), RK3CN(); tol = 1e-9) for (K, p) in dgs]

    row(name, e) = println(rpad(name, 16), rpad(round(e.u, sigdigits = 3), 11), round(e.v, sigdigits = 3))
    println("\nCentreline Linf deviation from Ghia et al. (1982), Re = $Re")
    println("case            Linf(u)    Linf(v)")
    for (N, s) in zip(Ns, sols)
        row("MAC2 N=$N", centreline_errors(s, ref...))
    end
    row("MAC4 N=64", centreline_errors(conv, ref...; interp = interp3))
    for ((K, p), s) in zip(dgs, dg)
        row("DGSEM K=$K p=$p", dg_centreline_errors(s, ref...))
    end

    (yg, ug), (xg, vg) = ref
    Nf = last(Ns); p = profiles(last(sols))
    pl1 = plot(p.us, p.ys, label = "N=$Nf", xlabel = "u", ylabel = "y", title = "u at x=0.5")
    scatter!(pl1, ug, yg, label = "Ghia et al. (1982)")
    pl2 = plot(p.xs, p.vs, label = "N=$Nf", xlabel = "x", ylabel = "v", title = "v at y=0.5")
    scatter!(pl2, xg, vg, label = "Ghia et al. (1982)")
    savefig(plot(pl1, pl2, layout = (1, 2), size = (900, 400)), joinpath(OUT, "ghia_re$(Re).png"))
    return sols
end

ghia()
