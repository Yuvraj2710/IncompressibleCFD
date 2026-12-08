using IncompressibleCFD, Plots, Printf
include(joinpath(@__DIR__, "helpers.jl"))

const OUT = joinpath(@__DIR__, "..", "..", "results")

fmt(x) = isnan(x) ? "–" : iszero(x) ? "0" : @sprintf("%.2e", x)
ord(o) = isnan(o) ? "–" : @sprintf("%.2f", o)

# One flow's errors as a Markdown table, with the orders between successive grids.
function table(f, r)
    println("\n", f.name, " (", f.label, " cells)")
    away = has_inflow(f.pb)
    println("| n | velocity | order | pressure | order |", away ? " pressure away from corners | order |" : "")
    println("|---|---|---|---|---|", away ? "---|---|" : "")
    for k in eachindex(r.ns)
        o(v) = k == 1 ? "–" : ord(v[k-1])
        println("| ", r.ns[k], " | ", fmt(r.eu[k]), " | ", o(r.order_u), " | ", fmt(r.ep[k]), " | ", o(r.order_p), " |",
                away ? string(" ", fmt(r.ea[k]), " | ", o(r.order_a), " |") : "")
    end
end

# MAC2's errors against each exact solution on four grids, with central convection and RK3CN; then
# the periodic Taylor–Green vortex with AB2, and with van Leer's limiter, which falls back to upwind
# next to walls and inflows, both Taylor–Green boxes and the flows through an inflow.
function study(; ns = (16, 32, 64, 128))
    results = map(FLOWS) do f
        @info "Solving" f.name
        r = convergence(f, ns)
        table(f, r)
        r
    end
    vl = (scheme = VanLeer(),)
    for (name, kw) in (("Taylor–Green, periodic", (ts = AB2(),)), ("Taylor–Green, free-slip walls", vl),
                       ("Taylor–Green, periodic", vl), ("Poiseuille, inflow and outflow", vl), ("Kovasznay, Re = 40", vl))
        f = flow(name)
        print("\nwith ", join(("$k = $(nameof(typeof(v)))()" for (k, v) in pairs(kw)), ", "), ":")
        table(f, convergence(f, ns; kw...))
    end

    h = 1 ./ collect(ns)
    guide(e) = e[end] .* (h ./ h[end]) .^ 2
    pu = plot(xscale = :log10, yscale = :log10, xlabel = "1/n", ylabel = "max |u - u_exact|", title = "velocity",
              legend = :bottomright, legendfontsize = 6)
    pp = plot(xscale = :log10, yscale = :log10, xlabel = "1/n", ylabel = "max |p - p_exact|", title = "pressure",
              legend = :bottomright, legendfontsize = 6)
    for (f, r) in zip(FLOWS, results)
        plot!(pu, h, r.eu, marker = :circle, label = f.name)
        all(>(0), r.ep) && plot!(pp, h, r.ep, marker = :circle, label = f.name)
        has_inflow(f.pb) && plot!(pp, h, r.ea, marker = :square, linestyle = :dash, label = f.name * ", away from corners")
    end
    plot!(pu, h, guide(results[1].eu) ./ 4, color = :black, linestyle = :dot, label = "second order")
    plot!(pp, h, guide(results[1].ep) ./ 4, color = :black, linestyle = :dot, label = "second order")
    savefig(plot(pu, pp, layout = (1, 2), size = (1000, 420)), joinpath(OUT, "exact_solutions.png"))
    return results
end

study()
