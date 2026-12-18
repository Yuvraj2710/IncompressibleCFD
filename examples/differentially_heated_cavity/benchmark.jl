using IncompressibleCFD, Plots, Printf
include(joinpath(@__DIR__, "helpers.jl"))

const OUT = joinpath(@__DIR__, "..", "..", "results")

# A value with d decimals, or a dash where there is none.
fmt(x, d, w = 10) = lpad(isnan(x) ? "–" : Printf.format(Printf.Format("%.$(d)f"), x), w)
label(Ra) = "1e$(round(Int, log10(Ra)))"

# Three grids for each Rayleigh number, each twice as fine as the last. The boundary layers on the
# heated walls thin as Ra^(-1/4), so the grids grow with Ra.
grids(Ra) = Ra <= 1e5 ? (32, 64, 128) : Ra <= 1e6 ? (64, 128, 256) : (128, 256, 512)

# The steady flow on the three grids, the tables' quantities on each, their observed order and
# second-order extrapolation from the three, and every reference at this Ra.
function study(Ra)
    Ns = grids(Ra)
    sols = map(Ns) do N
        t0 = time()
        s = solve(Ra, N)
        @printf("Ra = %s, N = %d: %d steps to t = %.0f, residual %.1e, max divergence %.1e (%.0f s)\n",
                label(Ra), N, s.iters, s.t, s.residual, s.divmax, time() - t0)
        s
    end
    res = [analyse(s, Ra) for s in sols]
    refs = [(name, ref[Ra]) for (name, ref) in REFERENCES if haskey(ref, Ra)]
    println("\nRa = $(label(Ra)), in κ/L units")
    println(rpad("", 10), join(lpad("N = $N", 10) for N in Ns), lpad("extrap.", 10), lpad("order", 7),
            join(lpad(first(split(name, " (")), 17) for (name, _) in refs))
    for (k, name, d) in QUANTITIES
        vals = [getfield(r, k) for r in res]
        rich = richardson(vals...)
        println(rpad(name, 10), join(fmt(v, d) for v in vals), fmt(rich.extrapolated, d), fmt(rich.order, 2, 7),
                join(fmt(getfield(ref, k), d, 17) for (_, ref) in refs))
    end
    println("Heat through each column of faces, largest difference from the hot wall's Nu: ",
            join((@sprintf("%.1e", r.spread) for r in res), ", "), "\n")
    figure(Ra, last(sols), sols)
    return res
end

# Isotherms and streamlines on the finest grid, and the hot wall's local Nusselt number on each.
function figure(Ra, s, sols)
    st, g = s.state, s.state.grid
    xc, yc = ((1:g.Nx) .- 0.5) .* g.dx, ((1:g.Ny) .- 0.5) .* g.dy
    θ = st.C.T[2:end-1, 2:end-1]
    ψ = streamfunction(st.U, g.dy) .* sqrt(Ra * PR)
    pθ = contour(xc, yc, θ', levels = range(-0.45, 0.45, length = 10), aspect_ratio = :equal, colorbar = false,
                 xlims = (0, 1), ylims = (0, 1), title = "Isotherms, Ra = $(label(Ra))")
    pψ = contour((0:g.Nx) .* g.dx, (0:g.Ny) .* g.dy, ψ', levels = 12, aspect_ratio = :equal, colorbar = false,
                 xlims = (0, 1), ylims = (0, 1), title = "Streamlines")
    pn = plot(xlabel = "local Nu, hot wall", ylabel = "y", legend = :topright)
    for s in sols
        h = s.state.grid
        plot!(pn, wall_gradient(s.state, :T, :west), ((1:h.Ny) .- 0.5) .* h.dy, label = "N = $(h.Nx)")
    end
    savefig(plot(pθ, pψ, pn, layout = (1, 3), size = (1200, 400)), joinpath(OUT, "dhc_ra$(label(Ra)).png"))
end

# The DGSEM on K × K elements of degree p = 4, 6 and 8, K growing with Ra as the grids do, scored
# from its polynomials: the same quantities against every reference at this Ra, and the heat the
# hot wall gives less the heat the cold wall takes.
dg_elements(Ra) = Ra <= 1e4 ? 4 : Ra <= 1e5 ? 8 : Ra <= 1e6 ? 16 : 32

function dgsem_study(Ra; ps = (4, 6, 8))
    K = dg_elements(Ra)
    sols = map(ps) do p
        t0 = time()
        s = solve(Ra, DGSEM(K, p))
        @printf("Ra = %s, DGSEM(%d, %d): %d steps to t = %.0f, residual %.1e, max divergence %.1e (%.0f s)\n",
                label(Ra), K, p, s.iters, s.t, s.residual, s.divmax, time() - t0)
        s
    end
    res = [analyse(s, Ra) for s in sols]
    refs = [(name, ref[Ra]) for (name, ref) in REFERENCES if haskey(ref, Ra)]
    println("\nRa = $(label(Ra)), DGSEM on $K × $K elements, in κ/L units")
    println(rpad("", 10), join(lpad("p = $p", 10) for p in ps), join(lpad(first(split(name, " (")), 17) for (name, _) in refs))
    for (k, name, d) in QUANTITIES
        println(rpad(name, 10), join(fmt(getfield(r, k), d) for r in res), join(fmt(getfield(ref, k), d, 17) for (_, ref) in refs))
    end
    println("The hot wall's heat less the cold wall's: ", join((@sprintf("%.1e", r.spread) for r in res), ", "), "\n")
    return res
end

mkpath(OUT)
# julia benchmark.jl [Ra...] for MAC2, julia benchmark.jl dgsem [Ra...] for the DGSEM
if !isempty(ARGS) && ARGS[1] == "dgsem"
    foreach(dgsem_study, length(ARGS) > 1 ? parse.(Float64, ARGS[2:end]) : [1e3, 1e4, 1e5, 1e6])
else
    foreach(study, isempty(ARGS) ? [1e3, 1e4, 1e5, 1e6] : parse.(Float64, ARGS))
end
