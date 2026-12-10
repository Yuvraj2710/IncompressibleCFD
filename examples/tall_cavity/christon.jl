using IncompressibleCFD, Plots, Printf
include(joinpath(@__DIR__, "helpers.jl"))

const OUT = joinpath(@__DIR__, "..", "..", "results")

# A value with d decimals, or a dash where there is none.
fmt(x, d, w = 11) = lpad(isnan(x) ? "–" : Printf.format(Printf.Format("%.$(d)f"), x), w)

# The 8:1 cavity on Nx × 8Nx cells, from rest to tend, probed after every step. Over the last
# `window` time units: each quantity's mean, peak-to-valley amplitude and period, against Xin & Le
# Quéré's solution and the workshop's averages, how fast the oscillation grows or decays, and how
# far the flow strays from centro-symmetry (ε₁₂) and whether that grows.
function christon(Nx = 64; tend = 2000.0, window = 500.0)
    t0 = time()
    h = history(Nx; tend)
    s = h.final
    @printf("%d × %d cells: %d steps of %.5f to t = %.0f, max divergence %.1e (%.0f s)\n\n", Nx, 8Nx, s.iters, s.dt,
            s.t, s.divmax, time() - t0)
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
    figure(h, Nx)
    return h
end

# θ₁ over the whole run and over the last 20 time units, and the final isotherms and streamlines.
function figure(h, Nx)
    st, g = h.final.state, h.final.state.grid
    p1 = plot(h.t, h.θ1, xlabel = "t", ylabel = "θ₁", legend = false, title = "$Nx × $(8Nx) cells")
    last20 = findall(>=(h.t[end] - 20), h.t)
    p2 = plot(h.t[last20], h.θ1[last20], xlabel = "t", ylabel = "θ₁", legend = false, title = "the last 20 time units")
    xc, yc = ((1:g.Nx) .- 0.5) .* g.dx, ((1:g.Ny) .- 0.5) .* g.dy
    pθ = contour(xc, yc, st.C.T[2:end-1, 2:end-1]', levels = range(-0.45, 0.45, length = 10), aspect_ratio = :equal,
                 colorbar = false, xlims = (0, 1), ylims = (0, 8), xticks = [0, 1], title = "isotherms")
    pψ = contour((0:g.Nx) .* g.dx, (0:g.Ny) .* g.dy, streamfunction(st.U, g.dy)', levels = 12, aspect_ratio = :equal,
                 colorbar = false, xlims = (0, 1), ylims = (0, 8), xticks = [0, 1], title = "streamlines")
    savefig(plot(pθ, p1, p2, pψ, layout = grid(1, 4, widths = [0.1, 0.4, 0.4, 0.1]), size = (1400, 700)),
            joinpath(OUT, "tall_cavity_n$Nx.png"))
end

mkpath(OUT)
# julia christon.jl [Nx [tend [window]]]
let a = parse.(Float64, ARGS)
    christon(length(a) >= 1 ? Int(a[1]) : 64; tend = length(a) >= 2 ? a[2] : 2000.0,
             window = length(a) >= 3 ? a[3] : 500.0)
end
