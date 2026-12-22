# The self-similar plane mixing layer and plane jet (README.md) with the k-ε model, Wilcox's (2006)
# k-ω, Menter's (1994) SST and Spalart–Allmaras, against the measured spreading rates NASA TM 110446
# recommends and against its own similarity solutions. It prints each model's spreading rates on
# 801 to 6401 nodes with their last change, then their sensitivity to the free streams' eddy
# viscosity, and plots the profiles of the velocity and the eddy viscosity on 3201 nodes with the
# measured velocity. About 3 minutes.
#   julia --project=examples examples/free_shear_flows/spreading.jl
using Printf, Plots
include(joinpath(@__DIR__, "helpers.jl"))
const OUT = joinpath(@__DIR__, "..", "..", "results")
const MODELS = (("k-ε", KEpsilon(), :kε), ("k-ω", KOmega(), nothing), ("SST", KOmegaSST(), :sst),
                ("Spalart–Allmaras", SpalartAllmaras(), :sa))
const FLOWS = ((MIXING_LAYER, :mixing_layer), (PLANE_JET, :plane_jet))

measured_text(key) = key === :mixing_layer ? @sprintf("%.3f ± 10%%", MEASURED.mixing_layer) :
                     @sprintf("%.3f to %.3f", MEASURED.plane_jet...)

function grids()
    for (flow, key) in FLOWS
        @printf("\n%s: spreading rate on n nodes over η = %s (measured %s)\n", flow.name, flow.η, measured_text(key))
        @printf("%-17s %9s %9s %9s %9s  %12s  %9s\n", "model", "n = 801", "1601", "3201", "6401", "3201 → 6401", "TM 110446")
        for (name, model, tm) in MODELS
            r = [spreading_rate(similarity(model, flow; n), flow) for n in (801, 1601, 3201, 6401)]
            @printf("%-17s %9.6f %9.6f %9.6f %9.6f  %+12.1e  %9s\n", name, r..., r[4] - r[3],
                    tm === nothing ? "" : @sprintf("%.6g", TM_RATES[key][tm]))
            flush(stdout)
        end
    end
end

# The spreading rates with the free streams' eddy viscosity N∞ = ν_t/(U1 x) from 10⁻¹⁰ to 10⁻³, k
# staying at K∞ = 10⁻⁶ (so ω∞ = K∞/N∞ falls from 10⁴ to 10⁻³), on 3201 nodes.
const FREESTREAM = (1e-10, 1e-8, 1e-6, 1e-5, 1e-4, 1e-3)

function freestream()
    for (flow, _) in FLOWS
        @printf("\n%s: spreading rate against the free streams' N∞ (n = 3201)\n", flow.name)
        @printf("%-17s %s\n", "model", join((@sprintf("%9.0e", N) for N in FREESTREAM), " "))
        for (name, model, _) in MODELS
            r = map(FREESTREAM) do N∞
                s = similarity(model, flow; n = 3201, N∞)
                s.residual < 1e-10 ? @sprintf("%9.4f", spreading_rate(s, flow)) : @sprintf("%9s", "—")
            end
            @printf("%-17s %s\n", name, join(r, " "))
            flush(stdout)
        end
    end
end

# The TM's origin for Liepmann and Laufer's data: η = y/x + 0.007 puts their u/U1 = 1/2 near η = 0.
const LL_SHIFT = 0.007

function profiles()
    panels = []
    for (flow, _) in FLOWS
        data = measured_profile(flow)
        jet = flow === PLANE_JET
        ylims = jet ? (0.0, 0.45) : (-0.3, 0.2)
        pu = plot(xlabel = "u/U" * (jet ? "_c" : "₁"), ylabel = "η = y/x", title = flow.name, legend = jet ? :topright : :topleft, ylims)
        pn = plot(xlabel = "ν_t/(U" * (jet ? "_c" : "₁") * " x)", ylabel = "η = y/x", title = flow.name * ": eddy viscosity", legend = false,
                  ylims)
        for (name, model, _) in MODELS
            s = similarity(model, flow; n = 3201)
            # the mixing layer's profiles centred where u/U1 = 1/2, as the TM plots them with the
            # data
            shift = jet ? 0.0 : interp1(s.U, s.η, 0.5)
            plot!(pu, s.U, s.η .- shift; label = name, lw = 1.5)
            plot!(pn, s.Nt, s.η .- shift; label = name, lw = 1.5)
        end
        scatter!(pu, data.u, data.η .+ (jet ? 0.0 : LL_SHIFT); label = jet ? "Bradbury (1965)" : "Liepmann & Laufer (1947)", ms = 3, color = :black)
        push!(panels, pu, pn)
    end
    mkpath(OUT)
    savefig(plot(panels...; layout = (1, 4), size = (1800, 450), left_margin = 6Plots.mm, bottom_margin = 6Plots.mm),
            joinpath(OUT, "free_shear_flows.png"))
    println("\nplot: ", normpath(joinpath(OUT, "free_shear_flows.png")))
end

grids()
freestream()
profiles()
