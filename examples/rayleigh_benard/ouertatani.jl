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

mkpath(OUT)
foreach(study, isempty(ARGS) ? [1e4, 1e5, 1e6] : parse.(Float64, ARGS))
