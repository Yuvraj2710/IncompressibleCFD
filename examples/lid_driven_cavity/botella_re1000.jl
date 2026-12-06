using IncompressibleCFD, Plots
include(joinpath(@__DIR__, "helpers.jl"))

const OUT = joinpath(@__DIR__, "..", "..", "results")

# Botella & Peyret (1998), Comput. Fluids 27, 421-433: Chebyshev collocation with the corner
# singularity subtracted, accurate to ~7 digits at Re = 1000. Ghia et al.'s Re = 1000 table is off
# by up to 6e-3, so it cannot measure a convergence order; this reference can.
#
# tol = 1e-6 keeps the iteration error well below the N = 256 discretisation error. The steady
# state does not depend on the time scheme; RK3CN's default step is CFL-limited and reaches it
# sooner than AB2's conservative default of 5e-4.
# `make(N)` builds the discretization; MAC4 is scored with cubic interpolation of its profiles
# (interp = interp3) and its files get the suffix tag = "_mac4".
function botella(Ns = [64, 128, 256]; make = N -> MAC2(N; scheme = VanLeer()), tscheme = RK3CN(),
                 tol = 1e-6, interp = interp1, tag = "", order_line = 2)
    ref = (reference("botella_re1000_u.csv"), reference("botella_re1000_v.csv"))
    sols = map(Ns) do N
        @info "Solving Re = 1000" N tag
        simulate(LidDrivenCavity(Re = 1000.0), make(N), tscheme; tol = tol)
    end
    errs = [centreline_errors(s, ref...; interp) for s in sols]
    eu, ev = getfield.(errs, :u), getfield.(errs, :v)

    order(e, k) = k == 1 ? "-" : string(round(log(e[k-1] / e[k]) / log(Ns[k] / Ns[k-1]), digits = 2))
    println("\nCentreline Linf error vs Botella & Peyret (1998), Re = 1000", isempty(tag) ? "" : " ($(tag[2:end]))")
    println("N     Linf(u)    order   Linf(v)    order")
    for k in eachindex(Ns)
        println(rpad(Ns[k], 6), rpad(round(eu[k], sigdigits = 3), 11), rpad(order(eu, k), 8),
                rpad(round(ev[k], sigdigits = 3), 11), order(ev, k))
    end

    fmt(t) = rpad(string(round(t[1], digits = 5), " @ ", round(t[2], digits = 4)), 20)
    println("\nCentreline extrema, value @ location")
    println("N     umin @ y            vmax @ x            vmin @ x")
    for (N, s) in zip(Ns, sols)
        println(rpad(N, 6), fmt(extremum(s.yu, s.u_cl, argmin)), fmt(extremum(s.xv, s.v_cl, argmax)),
                fmt(extremum(s.xv, s.v_cl, argmin)))
    end
    println(rpad("ref", 6), fmt(REF_UMIN), fmt(REF_VMAX), fmt(REF_VMIN))

    (yb, ub), (xb, vb) = ref
    Nf = last(Ns); p = profiles(last(sols))
    pl1 = plot(p.us, p.ys, label = "N=$Nf", xlabel = "u", ylabel = "y", title = "u at x=0.5, Re=1000")
    scatter!(pl1, ub, yb, label = "Botella & Peyret (1998)")
    pl2 = plot(p.xs, p.vs, label = "N=$Nf", xlabel = "x", ylabel = "v", title = "v at y=0.5, Re=1000")
    scatter!(pl2, xb, vb, label = "Botella & Peyret (1998)")
    savefig(plot(pl1, pl2, layout = (1, 2), size = (900, 400)), joinpath(OUT, "botella_re1000$tag.png"))

    hs = 1.0 ./ Ns
    pl = plot(hs, eu, xscale = :log10, yscale = :log10, marker = :o, label = "u at x=0.5",
              xlabel = "h", ylabel = "Linf error vs Botella & Peyret")
    plot!(pl, hs, ev, marker = :square, label = "v at y=0.5")
    plot!(pl, hs, eu[1] .* (hs ./ hs[1]) .^ order_line, ls = :dash, label = "order $order_line")
    savefig(pl, joinpath(OUT, "botella_convergence_re1000$tag.png"))
    return sols
end

botella()                                                        # MAC2, van Leer
botella([32, 64, 128]; make = N -> MAC4(N), interp = interp3, tag = "_mac4", order_line = 4)
