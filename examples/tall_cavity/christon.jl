using IncompressibleCFD, Plots, Printf
include(joinpath(@__DIR__, "helpers.jl"))

const OUT = joinpath(@__DIR__, "..", "..", "results")

# A value with d decimals, or a dash where there is none.
fmt(x, d, w = 11) = lpad(isnan(x) ? "–" : Printf.format(Printf.Format("%.$(d)f"), x), w)

# The 8:1 cavity with the discretization d (`name` in the output, figures to `file`), from rest to
# tend, probed after every step. Over the last `window` time units: each quantity's mean,
# peak-to-valley amplitude and period, against Xin & Le Quéré's solution and the workshop's
# averages, how fast the oscillation grows or decays, and how far the flow strays from
# centro-symmetry (ε₁₂) and whether that grows.
function christon(d, name, file; tend = 2000.0, window = 500.0)
    t0 = time()
    h = history(d; tend)
    s = h.final
    @printf("%s: %d steps of %.5f to t = %.0f, max divergence %.1e (%.0f s)\n\n", name, s.iters, s.dt, s.t, s.divmax,
            time() - t0)
    k = findall(>=(tend - window), h.t)
    println("Over t = $(round(Int, tend - window)) to $(round(Int, tend))")
    println(rpad("", 6), lpad("mean", 11), lpad("amplitude", 11), lpad("period", 9), lpad("reference", 12),
            lpad("amplitude", 11), "   source")
    for (q, d) in ((:u1, 6), (:θ1, 6), (:ψ1, 6), (:ω1, 4), (:ε12, 6), (:ΔP14, 6), (:nu, 5), (:û, 5), (:ω̂, 4))
        o = oscillation(h.t, getfield(h, q), k)
        ref, src = haskey(XIN_LE_QUERE, q) ? (XIN_LE_QUERE[q], "Xin & Le Quéré") :
                   haskey(WORKSHOP, q) ? (WORKSHOP[q], "workshop") : ((NaN, NaN), "")
        println(rpad(string(q), 6), fmt(o.mean, d), fmt(o.amplitude, d), fmt(o.period, 4, 9), fmt(ref[1], d, 12),
                fmt(ref[2], d), "   ", src)
    end
    g, e = growth(h.t, h.θ1, k), growth(h.t, h.ε12, k)
    @printf("\nθ₁'s period %.4f (Xin & Le Quéré %.4f); its amplitude changes at the rate %.2e per unit time\n",
            oscillation(h.t, h.θ1, k).period, XIN_LE_QUERE.period, g.rate)
    @printf("ε₁₂, zero while the flow keeps its centro-symmetry: at most %.1e over the run, %.1e over the window,\n",
            maximum(abs, h.ε12), maximum(abs, h.ε12[k]))
    @printf("where its amplitude changes at the rate %.2e per unit time\n", e.rate)
    figure(h, name, file)
    return h
end

# θ₁ over the whole run and over the last 20 time units, and on MAC2's grid the final isotherms and
# streamlines.
function figure(h, name, file)
    p1 = plot(h.t, h.θ1, xlabel = "t", ylabel = "θ₁", legend = false, title = name)
    last20 = findall(>=(h.t[end] - 20), h.t)
    p2 = plot(h.t[last20], h.θ1[last20], xlabel = "t", ylabel = "θ₁", legend = false, title = "the last 20 time units")
    if !(h.final.state isa Fields)
        savefig(plot(p1, p2, layout = (1, 2), size = (1100, 500)), joinpath(OUT, file))
        return
    end
    st, g = h.final.state, h.final.state.grid
    xc, yc = ((1:g.Nx) .- 0.5) .* g.dx, ((1:g.Ny) .- 0.5) .* g.dy
    pθ = contour(xc, yc, st.C.T[2:end-1, 2:end-1]', levels = range(-0.45, 0.45, length = 10), aspect_ratio = :equal,
                 colorbar = false, xlims = (0, 1), ylims = (0, 8), xticks = [0, 1], title = "isotherms")
    pψ = contour((0:g.Nx) .* g.dx, (0:g.Ny) .* g.dy, streamfunction(st.U, g.dy)', levels = 12, aspect_ratio = :equal,
                 colorbar = false, xlims = (0, 1), ylims = (0, 8), xticks = [0, 1], title = "streamlines")
    savefig(plot(pθ, p1, p2, pψ, layout = grid(1, 4, widths = [0.1, 0.4, 0.4, 0.1]), size = (1400, 700)),
            joinpath(OUT, file))
end

mkpath(OUT)
# julia christon.jl [Nx [tend [window]]] for MAC2 on Nx × 8Nx cells, or
# julia christon.jl dgsem [Kx [p [tend [window]]]] for the DGSEM on Kx × 8Kx elements of degree p
if !isempty(ARGS) && ARGS[1] == "dgsem"
    let a = parse.(Float64, ARGS[2:end])
        Kx, p = length(a) >= 1 ? Int(a[1]) : 4, length(a) >= 2 ? Int(a[2]) : 6
        christon(DGSEM(Kx, 8Kx, p), "DGSEM($Kx, $(8Kx), $p)", "tall_cavity_dgsem_k$(Kx)_p$p.png";
                 tend = length(a) >= 3 ? a[3] : 1200.0, window = length(a) >= 4 ? a[4] : 200.0)
    end
else
    let a = parse.(Float64, ARGS)
        Nx = length(a) >= 1 ? Int(a[1]) : 64
        christon(MAC2(Nx, 8Nx), "$Nx × $(8Nx) cells", "tall_cavity_n$Nx.png"; tend = length(a) >= 2 ? a[2] : 2000.0,
                 window = length(a) >= 3 ? a[3] : 500.0)
    end
end
