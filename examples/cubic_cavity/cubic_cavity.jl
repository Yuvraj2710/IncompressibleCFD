# The cubic lid-driven cavity at Re = 12 000 by large-eddy simulation, against the direct simulation
# of Leriche & Gavrilakis (2000) and the large-eddy simulations of Bouffanais, Deville & Leriche
# (2007): julia --project=examples examples/cubic_cavity/cubic_cavity.jl [N] [model] runs the cavity
# on N³ cells (32 by default) clustered toward the walls with ClusteredSpacing(2.0), with the model
# (dynamic, the dynamic Smagorinsky model, by default; wale, vreman, or none), by RK3-CN with
# dt = 0.28/N L/U₀ from rest to t = 600 h/U₀, recording K every 10 steps. It prints the time
# averages of K and κ over the last 400, 300 and 200 h/U₀ against the references', writes K's time
# series to results/cubic_cavity_<model>_<N>.csv and plots it in results/cubic_cavity_<model>_<N>.png.
using IncompressibleCFD, Plots, Printf
include(joinpath(@__DIR__, "helpers.jl"))

const OUT = joinpath(@__DIR__, "..", "..", "results")
const MODELS = (dynamic = DynamicSmagorinsky(), wale = WALE(), vreman = Vreman(), none = nothing)
const T_END, EVERY, BLOCK, BETA = 600.0, 10, 50.0, 2.0

pct(a, b) = 100 * (a / b - 1)

function study(N = 32, name = :dynamic)
    pb, d = cavity(MODELS[name]), cells(N, BETA)
    e = Energies(BLOCK)
    t0 = time()
    r = simulate(pb, d, RK3CN(); tend = T_END * H, dt = 0.28 / N, callback = gatherer(e, EVERY))
    wall = time() - t0
    g = r.state.grid
    @printf("%s model on %d³ cells: %d steps in %.0f s, divmax %.1e\n", name, N, r.iters, wall, r.divmax)
    @printf("  %-22s %9s %8s %9s %8s %8s\n", "average over t/h in", "⟨K⟩", "vs DNS", "⟨κ⟩", "vs DNS", "κ/K")
    for from in (200.0, 300.0, 400.0)
        a = averages(e, g, from)
        @printf("  %-22s %9.6f %+7.2f%% %9.6f %+7.2f%% %8.4f\n", "[$(Int(from)), $(Int(T_END))] ($(a.samples))", a.K,
                pct(a.K, REFERENCE.DNS.K), a.κ, pct(a.κ, REFERENCE.DNS.κ), a.κ / a.K)
    end
    for (label, ref) in pairs(REFERENCE)
        @printf("  %-22s %9.6f %8s %9.6f %8s %8.4f\n", label, ref.K, "", ref.κ, "", ref.κ / ref.K)
    end
    mkpath(OUT)
    file = joinpath(OUT, "cubic_cavity_$(name)_$N")
    open(file * ".csv", "w") do io
        println(io, "t_over_h,K")
        foreach(((t, K),) -> @printf(io, "%.4f,%.6e\n", t, K), e.series)
    end
    p = plot(first.(e.series), last.(e.series); xlabel = "t U₀/h", ylabel = "K / (U₀² h³)", label = "$name, $(N)³")
    hline!(p, [REFERENCE.DNS.K]; label = "DNS ⟨K⟩", ls = :dash, color = :black)
    savefig(p, file * ".png")
    println("Time series: results/cubic_cavity_$(name)_$N.csv; plot: results/cubic_cavity_$(name)_$N.png")
    return (; e, r, wall)
end

isinteractive() || study((isempty(ARGS) ? 32 : parse(Int, ARGS[1])), (length(ARGS) < 2 ? :dynamic : Symbol(ARGS[2])))
