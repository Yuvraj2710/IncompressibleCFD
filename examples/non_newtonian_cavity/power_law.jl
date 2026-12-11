using IncompressibleCFD, Plots, Printf
include(joinpath(@__DIR__, "helpers.jl"))

const OUT = joinpath(@__DIR__, "..", "..", "results")

# A value with d decimals, or a dash where there is none.
fmt(x, d, w = 10) = lpad(isnan(x) ? "–" : Printf.format(Printf.Format("%.$(d)f"), x), w)

# The primary vortex of power-law fluids at Re = 100 and 500 against Neofytou (2005) and Li et al.
# (2014): its strength ψ and centre on N × N cells, the observed order and the second-order
# extrapolation from the two finest grids; then a figure of the viscosity and the streamlines.
function power_law(Ns = (64, 128, 256); cases = ((100, 0.5), (100, 0.75), (100, 1.0), (100, 1.5),
                                                 (500, 0.5), (500, 1.0), (500, 1.5)))
    finest = Dict()
    for (Re, n) in cases
        sols = map(Ns) do N
            s = solve(power_law_cavity(Re, n), N)
            @printf("Re = %d, n = %.2f, N = %d: %d steps to t = %.1f in %.0f s, max divergence %.1e\n", Re, n, N, s.iters,
                    s.t, s.seconds, s.divmax)
            s
        end
        finest[(Re, n)] = sols[end]
        v = primary_vortex.(sols)
        println(rpad("", 4), join(lpad.(["N = $N" for N in Ns], 10)), lpad("extrap.", 10), lpad("order", 7),
                lpad("Neofytou", 10), lpad("Li et al.", 10))
        for q in (:ψ, :x, :y)
            f = getfield.(v, q)
            r = length(f) >= 3 ? richardson(f[end-2:end]...) : (order = NaN, extrapolated = NaN)
            println(rpad(string(q), 4), join(fmt.(f, 5)), fmt(r.extrapolated, 5), fmt(r.order, 2, 7),
                    fmt(NEOFYTOU[(Re, n)][q], 4), fmt(LI[(Re, n)][q], 4))
        end
        println()
    end
    haskey(finest, (100, 0.5)) && haskey(finest, (100, 1.5)) && figure(finest)
    return finest
end

# log₁₀(ν/K) with the streamlines, shear-thinning and shear-thickening at Re = 100.
function figure(finest)
    panels = map((0.5, 1.5)) do n
        s = finest[(100, n)]
        g = s.state.grid
        xc, yc = ((1:g.Nx) .- 0.5) .* g.dx, ((1:g.Ny) .- 0.5) .* g.dy
        model = IncompressibleCFD.viscosity_model(power_law_cavity(100, n))
        ν = [model(0.0, 0.0, 0.0, γ̇) for γ̇ in strain_rate(s)]
        p = heatmap(xc, yc, log10.(ν .* 100)', aspect_ratio = :equal, xlims = (0, 1), ylims = (0, 1),
                    title = "Re = 100, n = $n: log₁₀(ν/K), streamlines", color = :viridis)
        ψ = streamfunction(s.state.U, g.dy)
        contour!(p, (0:g.Nx) .* g.dx, (0:g.Ny) .* g.dy, ψ', levels = range(minimum(ψ), 0, length = 12)[1:end-1],
                 color = :white, colorbar_entry = false)
    end
    savefig(plot(panels..., layout = (1, 2), size = (1100, 480)), joinpath(OUT, "power_law_re100.png"))
end

mkpath(OUT)
# julia power_law.jl [N...]
power_law(isempty(ARGS) ? (64, 128, 256) : Tuple(parse.(Int, ARGS)))
