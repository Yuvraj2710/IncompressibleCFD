using IncompressibleCFD, Plots, Printf
include(joinpath(@__DIR__, "helpers.jl"))

const OUT = joinpath(@__DIR__, "..", "..", "results")

fmt(x, d, w = 10) = lpad(isnan(x) ? "–" : Printf.format(Printf.Format("%.$(d)f"), x), w)

# The box heated from below at Ra on N = 64, 128 and 256 cells across: the steady roll's Nusselt
# numbers and velocities against Ouertatani et al. (2008), with the observed order and second-order
# extrapolation from the three grids. (On 32 cells the flow at Ra = 10⁶ never settles: two cells
# across its boundary layers are too few.)
function study(Ra)
    Ns = (64, 128, 256)
    sols = map(Ns) do N
        t0 = time()
        s = solve_box(Ra, N)
        @printf("Ra = 1e%d, N = %d: %d steps to t = %.0f, residual %.1e, max divergence %.1e (%.0f s)\n",
                round(Int, log10(Ra)), N, s.iters, s.t, s.residual, s.divmax, time() - t0)
        s
    end
    res = analyse_box.(sols)
    ref = OUERTATANI[Ra]
    println("\nRa = 1e$(round(Int, log10(Ra))), in free-fall units")
    println(rpad("", 13), join(lpad("N = $N", 10) for N in Ns), lpad("extrap.", 10), lpad("order", 7), lpad("Ouertatani", 12))
    for (k, name, d) in QUANTITIES
        vals = [getfield(r, k) for r in res]
        rich = richardson(vals...)
        println(rpad(name, 13), join(fmt(v, d) for v in vals), fmt(rich.extrapolated, d), fmt(rich.order, 2, 7),
                fmt(getfield(ref, k), d, 12))
    end
    println()
    figure(Ra, last(sols))
    return res
end

# Isotherms and streamlines of the finest solution.
function figure(Ra, s)
    st, g = s.state, s.state.grid
    xc = ((1:g.Nx) .- 0.5) .* g.dx
    pθ = contour(xc, xc, st.C.T[2:end-1, 2:end-1]', levels = range(-0.45, 0.45, length = 10), aspect_ratio = :equal,
                 colorbar = false, xlims = (0, 1), ylims = (0, 1), title = "Isotherms, Ra = 1e$(round(Int, log10(Ra)))")
    pψ = contour((0:g.Nx) .* g.dx, (0:g.Ny) .* g.dy, streamfunction(st.U, g.dy)', levels = 12, aspect_ratio = :equal,
                 colorbar = false, xlims = (0, 1), ylims = (0, 1), title = "Streamlines")
    savefig(plot(pθ, pψ, layout = (1, 2), size = (800, 400)), joinpath(OUT, "rb_box_ra1e$(round(Int, log10(Ra))).png"))
end

# The box on the DGSEM, 8 × 8 elements of degree 4, 6 and 8, scored from its polynomials: the same
# quantities against Ouertatani et al.'s, and the heat through the floor less that through the
# ceiling.
function dgsem_study(Ra; K = 8, ps = (4, 6, 8))
    sols = map(ps) do p
        t0 = time()
        s = solve_box(Ra, DGSEM(K, p))
        @printf("Ra = 1e%d, DGSEM(%d, %d): %d steps to t = %.0f, residual %.1e, max divergence %.1e (%.0f s)\n",
                round(Int, log10(Ra)), K, p, s.iters, s.t, s.residual, s.divmax, time() - t0)
        s
    end
    res = analyse_box.(sols)
    ref = OUERTATANI[Ra]
    println("\nRa = 1e$(round(Int, log10(Ra))), DGSEM on $K × $K elements, in free-fall units")
    println(rpad("", 13), join(lpad("p = $p", 10) for p in ps), lpad("Ouertatani", 12))
    for (k, name, d) in QUANTITIES
        println(rpad(name, 13), join(fmt(getfield(r, k), d) for r in res), fmt(getfield(ref, k), d, 12))
    end
    println("The floor's heat less the ceiling's: ", join((@sprintf("%.1e", r.nu - r.nuc) for r in res), ", "), "\n")
    return res
end

mkpath(OUT)
# julia ouertatani.jl [Ra...] for MAC2, julia ouertatani.jl dgsem [Ra...] for the DGSEM
if !isempty(ARGS) && ARGS[1] == "dgsem"
    foreach(dgsem_study, length(ARGS) > 1 ? parse.(Float64, ARGS[2:end]) : [1e4, 1e5, 1e6])
else
    foreach(study, isempty(ARGS) ? [1e4, 1e5, 1e6] : parse.(Float64, ARGS))
end
