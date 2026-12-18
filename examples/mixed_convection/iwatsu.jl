using IncompressibleCFD, Plots, Printf
include(joinpath(@__DIR__, "helpers.jl"))

const OUT = joinpath(@__DIR__, "..", "..", "results")

fmt(x, d = 4, w = 9) = lpad(isnan(x) ? "–" : Printf.format(Printf.Format("%.$(d)f"), x), w)

# The lid's average Nusselt number at Re = 100, 400 and 1000 and Gr = 10², 10⁴ and 10⁶ on N = 32 to
# Nmax cells across, with the observed order and second-order extrapolation from the three finest,
# against the published values. Streamlines and isotherms at Re = 400 for each Gr.
function iwatsu(Nmax = 128)
    Ns = filter(<=(Nmax), [32, 64, 128])
    fields = Dict{Float64, Any}()
    for Gr in GRS
        println("Gr = 1e$(round(Int, log10(Gr))): the lid's average Nusselt number")
        println(rpad("", 11), join(lpad("N = $N", 9) for N in Ns), length(Ns) >= 3 ? lpad("extrap.", 9) * lpad("order", 7) : "",
                join(lpad(first(split(name)), 10) for (name, _) in REFERENCES))
        for Re in RES
            sols = map(Ns) do N
                s = solve(Re, Gr, N)
                s.residual <= 1e-7 || @warn "not steady" Re Gr N s.residual
                s
            end
            nus = [nusselt(s).lid for s in sols]
            rich = length(Ns) >= 3 ? richardson(nus[end-2:end]...) : nothing
            println(rpad("Re = $(round(Int, Re))", 11), join(fmt(nu) for nu in nus),
                    rich === nothing ? "" : fmt(rich.extrapolated) * fmt(rich.order, 2, 7),
                    join(fmt(get(ref, (Re, Gr), NaN), 2, 10) for (_, ref) in REFERENCES))
            Re == 400.0 && (fields[Gr] = last(sols))
        end
        println()
    end
    # The lid and the floor pass the same heat at a steady state.
    s = fields[1e4]
    nu = nusselt(s)
    @printf("Re = 400, Gr = 1e4, N = %d: lid %.6f, floor %.6f\n", s.state.grid.Nx, nu.lid, nu.floor)

    plots = map(GRS) do Gr
        st, g = fields[Gr].state, fields[Gr].state.grid
        xc = ((1:g.Nx) .- 0.5) .* g.dx
        pψ = contour((0:g.Nx) .* g.dx, (0:g.Ny) .* g.dy, streamfunction(st.U, g.dy)', levels = 14, aspect_ratio = :equal,
                     colorbar = false, xlims = (0, 1), ylims = (0, 1), title = "Re = 400, Gr = 1e$(round(Int, log10(Gr)))")
        pθ = contour(xc, xc, st.C.T[2:end-1, 2:end-1]', levels = range(-0.45, 0.45, length = 10), aspect_ratio = :equal,
                     colorbar = false, xlims = (0, 1), ylims = (0, 1), title = "isotherms")
        (pψ, pθ)
    end
    savefig(plot(first.(plots)..., last.(plots)..., layout = (2, 3), size = (1100, 720)), joinpath(OUT, "mixed_re400.png"))
end

# The lid's average Nusselt number on the DGSEM, 8 × 8 elements of degree 4, 6 and 8, against the
# published values, and the lid's heat less the floor's at the highest degree.
function dgsem_iwatsu(; K = 8, ps = (4, 6, 8))
    for Gr in GRS
        println("Gr = 1e$(round(Int, log10(Gr))): the lid's average Nusselt number, DGSEM on $K × $K elements")
        println(rpad("", 11), join(lpad("p = $p", 9) for p in ps), join(lpad(first(split(name)), 10) for (name, _) in REFERENCES),
                lpad("lid − floor", 13))
        for Re in RES
            ns = map(ps) do p
                s = solve(Re, Gr, DGSEM(K, p))
                s.residual <= 1e-7 || @warn "not steady" Re Gr p s.residual
                nusselt(s)
            end
            println(rpad("Re = $(round(Int, Re))", 11), join(fmt(n.lid) for n in ns),
                    join(fmt(get(ref, (Re, Gr), NaN), 2, 10) for (_, ref) in REFERENCES), lpad(@sprintf("%.1e", ns[end].lid - ns[end].floor), 13))
        end
        println()
    end
end

# julia iwatsu.jl [Nmax] for MAC2, julia iwatsu.jl dgsem for the DGSEM
if !isempty(ARGS) && ARGS[1] == "dgsem"
    dgsem_iwatsu()
else
    mkpath(OUT)
    iwatsu(isempty(ARGS) ? 128 : parse(Int, ARGS[1]))
end
