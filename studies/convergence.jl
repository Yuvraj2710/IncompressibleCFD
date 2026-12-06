using IncompressibleCFD, Plots
include(joinpath(@__DIR__, "..", "examples", "lid_driven_cavity", "helpers.jl"))   # interp1, profiles

const OUT = joinpath(@__DIR__, "..", "results")

# Self-convergence on the cavity: Ghia et al.'s table is only accurate to about 5e-3
# (examples/lid_driven_cavity), so it cannot show a convergence order. Compare each N against a
# finer reference at the same points.
function self_convergence(Re; Ns = [16, 32, 64], Nref = 128)
    ref = profiles(solve_cavity(N = Nref, Re = Float64(Re)))
    pts = range(0.05, 0.95, length = 19)
    errs = map(Ns) do N
        p = profiles(solve_cavity(N = N, Re = Float64(Re)))
        maximum(abs(interp1(p.ys, p.us, y) - interp1(ref.ys, ref.us, y)) for y in pts)
    end
    hs = 1.0 ./ Ns
    orders = [log(errs[k] / errs[k+1]) / log(2) for k in 1:length(Ns)-1]
    println("N, error: ", collect(zip(Ns, errs)), "\nobserved orders: ", orders)
    pl = plot(hs, errs, xscale = :log10, yscale = :log10, marker = :o, xlabel = "h", ylabel = "Linf error of u vs N=$Nref", label = "solver")
    plot!(pl, hs, errs[1] .* (hs ./ hs[1]) .^ 2, ls = :dash, label = "order 2")
    savefig(pl, joinpath(OUT, "convergence_re$(Re).png"))
end

self_convergence(100)
