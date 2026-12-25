# Large-eddy simulations of the channel at Re_τ = 178.12 against the DNS of Moser, Kim & Mansour
# (1999): julia --project=examples examples/les_channel/les_channel.jl [fine] [model ...] runs each
# model named (none, smagorinsky, wale, vreman, dynamic; all by default) by RK3-CN on 32 x 48 x 32
# cells with dt = 0.005, or with `fine` on 64 x 48 x 64, the cells halved along x and z, with
# dt = 0.004, from t = 0 to 200 δ/u_τ, gathering the statistics every 10 steps from t = 50 on. It
# prints U_b⁺, U_c⁺, the wall's viscous shear stress and the profiles' deviations from the DNS,
# writes each run's profiles to results/les_channel_<model>.csv and its time series to
# results/les_channel_<model>_series.csv (les_channel_fine_<model>... with `fine`), and plots U⁺
# and k⁺ in results/les_channel.png (les_channel_fine.png).
using IncompressibleCFD, Plots, Printf
include(joinpath(@__DIR__, "helpers.jl"))

const OUT = joinpath(@__DIR__, "..", "..", "results")

# Smagorinsky's model with C_s = 0.1 and no damping at the walls, as Vreman (2004) ran it in his
# channel; the dynamic model averaged over the planes along the walls.
const MODELS = (none = nothing, smagorinsky = Smagorinsky(constant = 0.1), wale = WALE(), vreman = Vreman(),
                dynamic = DynamicSmagorinsky(average = (:x, :z)))
const GRIDS = (coarse = (cells = (32, 48, 32), dt = 0.005, tag = ""), fine = (cells = (64, 48, 64), dt = 0.004, tag = "_fine"))
const T_END, T_STATS, EVERY = 200.0, 50.0, 10

pct(a, b) = 100 * (a / b - 1)

function run_channel(name, level = :coarse)
    (; cells, dt) = GRIDS[level]
    pb, d = channel(MODELS[name]), grid(cells...)
    s = Statistics(cells[2])
    t0 = time()
    r = simulate(pb, d, RK3CN(); tend = T_END, dt, callback = gatherer(s, ICFD.viscosity(pb), T_STATS, EVERY))
    wall = time() - t0
    p = profiles(s, heights(r.state.grid))
    taus = [τ for (t, _, τ) in s.series if t >= T_STATS]
    ubs = [ub for (t, ub, _) in s.series if t >= T_STATS]
    return (; name, p, series = s.series, Ub = sum(ubs) / length(ubs), τw = sum(taus) / length(taus), samples = s.n, wall,
            divmax = r.divmax)
end

# The largest deviations of U⁺ and k⁺ from the DNS over its points between the wall and the
# centreline (U⁺ relative, k⁺ against the DNS's peak), and the peak of k⁺ and its y⁺.
function deviations(p, ref)
    yp = p.y .* DNS_RE_TAU
    dU = maximum(abs(run_at(p.y, p.U, ref.yd[i]) / ref.U[i] - 1) for i in eachindex(ref.yd))
    kmax_dns = maximum(ref.k)
    dk = maximum(abs(run_at(p.y, p.k, ref.yd[i]) - ref.k[i]) for i in eachindex(ref.yd)) / kmax_dns
    kmax, j = findmax(p.k)
    return (; dU, dk, kmax, yk = yp[j])
end

function study(level = :coarse, names = keys(MODELS))
    (; cells, tag) = GRIDS[level]
    ref = dns_profiles()
    mkpath(OUT)
    results = map(name -> run_channel(name, level), names)
    kmax_dns, jd = findmax(ref.k)
    println("Re_τ = $DNS_RE_TAU on $(join(cells, " x ")) cells, statistics over t = $T_STATS to $T_END δ/u_τ")
    @printf("  %-12s %9s %8s %9s %8s %8s %9s %9s %7s %7s %9s\n", "model", "U_b⁺", "", "U_c⁺", "", "τ_w", "max|ΔU⁺|",
            "max|Δk⁺|", "k⁺ max", "at y⁺", "wall time")
    Uc_dns = ref.U[end]
    for r in results
        Uc = centreline(r.p.y, r.p.U)
        dv = deviations(r.p, ref)
        @printf("  %-12s %9.4f %+7.2f%% %9.4f %+7.2f%% %8.4f %8.2f%% %8.2f%% %7.3f %7.1f %8.1f s\n", r.name, r.Ub,
                pct(r.Ub, DNS_BULK), Uc, pct(Uc, Uc_dns), r.τw, 100dv.dU, 100dv.dk, dv.kmax, dv.yk, r.wall)
        open(joinpath(OUT, "les_channel$(tag)_$(r.name).csv"), "w") do io
            println(io, "y,y_plus,U_plus,u_rms,v_rms,w_rms,k_plus,uv_plus")
            for j in eachindex(r.p.y)
                @printf(io, "%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e\n", r.p.y[j], r.p.y[j] * DNS_RE_TAU, r.p.U[j], r.p.up[j],
                        r.p.vp[j], r.p.wp[j], r.p.k[j], r.p.uv[j])
            end
        end
        open(joinpath(OUT, "les_channel$(tag)_$(r.name)_series.csv"), "w") do io
            println(io, "t,U_b,tau_w")
            foreach(((t, ub, τ),) -> @printf(io, "%.4f,%.6e,%.6e\n", t, ub, τ), r.series)
        end
    end
    @printf("  %-12s %9.4f %8s %9.4f %8s %8s %9s %9s %7.3f %7.1f\n", "DNS", DNS_BULK, "", Uc_dns, "", "1", "", "", kmax_dns, ref.yp[jd])
    pu = plot(ref.yp, ref.U; xscale = :log10, label = "DNS", xlabel = "y⁺", ylabel = "U⁺", legend = :topleft, lw = 2, color = :black)
    pk = plot(ref.yp, ref.k; xscale = :log10, label = "DNS", xlabel = "y⁺", ylabel = "k⁺", legend = :topright, lw = 2, color = :black)
    for r in results
        plot!(pu, r.p.y .* DNS_RE_TAU, r.p.U; label = string(r.name))
        plot!(pk, r.p.y .* DNS_RE_TAU, r.p.k; label = string(r.name))
    end
    savefig(plot(pu, pk; layout = (1, 2), size = (1000, 400)), joinpath(OUT, "les_channel$(tag).png"))
    println("\nProfiles and time series: results/les_channel$(tag)_<model>.csv and _series.csv; plot: results/les_channel$(tag).png")
    return results
end

if !isinteractive()
    fine = !isempty(ARGS) && ARGS[1] == "fine"
    names = Tuple(Symbol.(fine ? ARGS[2:end] : ARGS))
    study(fine ? :fine : :coarse, isempty(names) ? keys(MODELS) : names)
end
