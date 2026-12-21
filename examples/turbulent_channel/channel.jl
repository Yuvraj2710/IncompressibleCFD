# The turbulent channel with the k-ε model and wall functions, against Lee & Moser's (2015) DNS at
# Re_τ ≈ 1000, 2000 and 5200 and Dean's (1978) correlation (README.md). For each Re_τ it runs 4 × Ny
# cells, the centres of those next to the walls near y⁺ = 100, 50 and 30 (wall functions need
# y⁺ ≳ 30), prints the bulk velocity and the profile's largest deviation from the DNS, and plots the
# profiles of the runs at y⁺ = 50 with the DNS and the log law. About 2 minutes.
#   julia --project=examples examples/turbulent_channel/channel.jl
using Printf, Plots
include(joinpath(@__DIR__, "helpers.jl"))
const OUT = joinpath(@__DIR__, "..", "..", "results")

function study()
    panels = []
    @printf("%9s %5s %6s %8s %8s %8s %8s %8s %13s %6s\n", "Re_τ", "Ny", "y⁺_p", "U_b⁺", "DNS", "Δ", "Dean", "Δ",
            "max |ΔU⁺|/U⁺", "time")
    for case in DNS
        ref = reference(case.file)
        at50 = nothing
        for yp in (100, 50, 30)
            Ny = 2round(Int, case.Re_τ / 2yp)                       # even, so the centreline is a grid line
            t0 = time()
            s = channel_run(case.Re_τ, Ny)
            y, u = profile(s.state)
            lower = 1:Ny÷2
            dev = maximum(abs(u[j] / dns_velocity(ref, case.Re_τ * y[j]) - 1) for j in lower)
            Ub = bulk(s.state)
            @printf("%9.1f %5d %6.1f %8.3f %8.3f %+7.2f%% %8.3f %+7.2f%% %12.2f%% %5.0f s\n", case.Re_τ, Ny, case.Re_τ / Ny, Ub,
                    case.Ub, 100(Ub / case.Ub - 1), dean_bulk(case.Re_τ), 100(Ub / dean_bulk(case.Re_τ) - 1), 100dev,
                    time() - t0)
            yp == 50 && (at50 = (y, u))
        end
        y, u = at50
        lower = 1:length(y)÷2
        p = plot(ref.yp, ref.U; xscale = :log10, label = "DNS (Lee & Moser 2015)", lw = 2, legend = :topleft,
                 xlabel = "y⁺", ylabel = "U⁺", title = @sprintf("Re_τ = %.0f", case.Re_τ))
        yl = exp10.(range(1, log10(case.Re_τ), 50))
        plot!(p, yl, log_law.(yl); label = "log law (κ = 0.41, E = 9.8)", ls = :dash)
        scatter!(p, case.Re_τ .* y[lower], u[lower]; label = "k-ε, y⁺_p = 50", ms = 3)
        push!(panels, p)
    end
    mkpath(OUT)
    savefig(plot(panels...; layout = (1, 3), size = (1400, 420), left_margin = 6Plots.mm, bottom_margin = 6Plots.mm),
            joinpath(OUT, "turbulent_channel.png"))
    println("plot: ", normpath(joinpath(OUT, "turbulent_channel.png")))
end

study()
