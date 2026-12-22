# The turbulent channel with the models that resolve the viscous sublayer: the low-Reynolds-number
# k-ε models of Launder & Sharma (1974) and Chien (1982), Wilcox's (2006) k-ω, Menter's (1994) SST
# and Spalart & Allmaras's (1992) model, against the DNS of Moser, Kim & Mansour (1999) at
# Re_τ = 178, 392 and 587 and of Lee & Moser (2015) at Re_τ = 543 (README.md). For each Re_τ and
# model it runs 4 × Ny cells clustered at the walls, Ny = 64, 128 and 256, whose first centres lie at
# y⁺ = 0.05 to 0.67, and prints the bulk velocity against the DNS's; on the finest grid also the
# centreline velocity, the largest deviation of U⁺ from the DNS at its points, and the peak of k⁺
# with its height (Spalart–Allmaras has no k). At Re_τ = 392 it also runs each model on 512 cells
# and prints the orders at which the bulk velocity converges. It plots the profiles of U⁺ and k⁺ on
# the finest grids with the DNS's. About 10 minutes.
#   julia --project=examples examples/turbulent_channel/low_re.jl
using Printf, Plots
include(joinpath(@__DIR__, "helpers.jl"))
const OUT = joinpath(@__DIR__, "..", "..", "results")
const MODELS = (("Chien", ChienKEpsilon()), ("Launder–Sharma", LaunderSharmaKEpsilon()), ("k-ω", KOmega()),
                ("SST", KOmegaSST()), ("SA", SpalartAllmaras()))

function study()
    upanels, kpanels = [], []
    @printf("%8s %-15s %4s %6s %8s %8s %8s %8s %8s %10s %7s %7s %6s\n", "Re_τ", "model", "Ny", "y⁺_1", "U_b⁺", "DNS", "Δ",
            "U_c⁺", "DNS", "max|ΔU⁺|/U⁺", "k⁺ peak", "at y⁺", "time")
    for case in LOW_RE_DNS
        ref = reference(case.file)
        jk = argmax(ref.k)
        up = plot(ref.yp, ref.U; xscale = :log10, label = "DNS", lw = 2, color = :black, legend = :topleft,
                  xlabel = "y⁺", ylabel = "U⁺", title = @sprintf("Re_τ = %.0f, %s", case.Re_τ, case.source), titlefontsize = 9)
        kp = plot(ref.yp, ref.k; xscale = :log10, label = "DNS", lw = 2, color = :black, legend = :topleft,
                  xlabel = "y⁺", ylabel = "k⁺")
        for (name, model) in MODELS
            for Ny in (64, 128, 256)
                t0 = time()
                s = low_re_run(model, case.Re_τ, Ny)
                y, u, k = profile(s.state)
                Ub = bulk(s.state)
                @printf("%8.2f %-15s %4d %6.3f %8.3f %8.3f %+7.2f%%", case.Re_τ, name, Ny, case.Re_τ * y[1], Ub, case.Ub,
                        100(Ub / case.Ub - 1))
                if Ny == 256
                    lower = 1:Ny÷2
                    dev = maximum(abs(at_height(y[lower], u[lower], yd) / U - 1) for (yd, U) in zip(ref.yd, ref.U))
                    @printf(" %8.3f %8.3f %9.2f%%", centreline(y, u), ref.U[end], 100dev)
                    plot!(up, case.Re_τ .* y[lower], u[lower]; label = name, lw = 1.5)
                    if k === nothing
                        print(" "^16)
                    else
                        kmax, j = findmax(k[lower])
                        @printf(" %7.3f %7.1f", kmax, case.Re_τ * y[j])
                        plot!(kp, case.Re_τ .* y[lower], k[lower]; label = name, lw = 1.5)
                    end
                else
                    print(" "^47)
                end
                @printf(" %5.1f s\n", time() - t0)
            end
        end
        @printf("%8s DNS: U_c⁺ %.3f, k⁺ peak %.3f at y⁺ = %.1f\n", "", ref.U[end], ref.k[jk], ref.yp[jk])
        push!(upanels, up)
        push!(kpanels, kp)
    end
    mkpath(OUT)
    savefig(plot(upanels..., kpanels...; layout = (2, 4), size = (1600, 760), left_margin = 6Plots.mm,
                 bottom_margin = 6Plots.mm), joinpath(OUT, "turbulent_channel_low_re.png"))
    println("plot: ", normpath(joinpath(OUT, "turbulent_channel_low_re.png")))
end

# The bulk velocity at Re_τ = 392 on 64 to 512 cells, and the orders log₂(|ΔU_b⁺| / |ΔU_b⁺'|) of
# successive changes.
function convergence()
    case = LOW_RE_DNS[2]
    @printf("\nRe_τ = %.2f: U_b⁺ on Ny = 64, 128, 256 and 512 cells, and the orders of its changes\n", case.Re_τ)
    for (name, model) in MODELS
        U = [bulk(low_re_run(model, case.Re_τ, Ny).state) for Ny in (64, 128, 256, 512)]
        d = diff(U)
        @printf("%-15s %8.3f %8.3f %8.3f %8.3f   orders %5.2f %5.2f\n", name, U..., log2(abs(d[1] / d[2])), log2(abs(d[2] / d[3])))
    end
end

study()
convergence()
