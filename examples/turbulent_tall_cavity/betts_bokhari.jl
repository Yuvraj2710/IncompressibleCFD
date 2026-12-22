# Betts & Bokhari's tall cavity (ERCOFTAC case 79) with the RANS models that resolve the viscous
# sublayer: julia --project=examples examples/turbulent_tall_cavity/betts_bokhari.jl [Nx] [lo|hi]
# runs each at both Rayleigh numbers, or at the one named, on Nx × 8Nx cells (32 by default), from
# rest to a steady state, prints how its profiles of v and θ compare with the measurements, which it
# downloads into data/ on its first run, and plots them in results/turbulent_tall_cavity_lo.png and
# _hi.png.
using IncompressibleCFD, Plots, Printf
import Downloads
include(joinpath(@__DIR__, "helpers.jl"))

const OUT = joinpath(@__DIR__, "..", "..", "results")
const MODELS = ("Launder–Sharma" => LaunderSharmaKEpsilon(), "Chien" => ChienKEpsilon(), "k-ω" => KOmega(),
                "SST" => KOmegaSST(), "Spalart–Allmaras" => SpalartAllmaras())

# The measurements, fetched from the ERCOFTAC database into data/ on the first run.
function download_data(dir = DATA)
    has_data(dir) && return
    mkpath(dir)
    println("Downloading the measurements from the ERCOFTAC database (licensed CC BY-NC-SA 4.0) into $dir")
    for f in data_files()
        path = joinpath(dir, f.file)
        isfile(path) && continue
        Downloads.download(f.url, path * ".part")
        mv(path * ".part", path)
    end
end

fmt(x) = @sprintf("%+.3f", x)

# Each model at the Rayleigh numbers of `cases` on Nx × 8Nx cells: per run the steps, the time, the hot
# plate's mean Nusselt number, the peaks of v at mid-height and the largest deviations of v and θ
# over the nine profiles; then, for each case, the peaks of v and θ at mid-width at every height
# against the measured.
function study(Nx, cases = (:lo, :hi))
    runs = Dict{Any, Any}()
    for case in cases
        m = measurements(case)
        @printf("\nRa = %.2e: T_m = %.2f °C from the profiles, free-fall velocity %.4f m/s; %d × %d cells\n",
                CASES[case].Ra, m.Tm, m.U0, Nx, 8Nx)
        println(rpad("", 18), lpad("steps", 7), lpad("residual", 10), lpad("time", 7), lpad("Nu", 7),
                lpad("v at y/H = 0.5", 17), lpad("max|Δv|", 9), lpad("max|Δθ|", 9))
        flush(stdout)
        for (name, model) in MODELS
            s, secs = steady(case, model, Nx)
            st = s.state
            prof = [computed_profile(st, h * ASPECT) for h in HEIGHTS]
            sc = [scores(c, m.profiles[h]) for (c, h) in zip(prof, HEIGHTS)]
            ys = [ICFD.cell_at(st.grid.yaxis, j) for j in 2:st.grid.Ny+1] ./ ASPECT
            runs[(case, name)] = (; prof, sc, nu = nusselt(st), ys)
            @printf("%-18s %7d %10.1e %6.0fs %6.2f   %s %s %8.3f %8.3f\n", name, s.iters, s.residual, secs, nusselt(st).mean,
                    fmt(sc[5].up), fmt(sc[5].down), maximum(r.dv for r in sc), maximum(r.dθ for r in sc))
            flush(stdout)
        end
        println("measured", " "^28, fmt(m.profiles[0.5].v |> maximum), " ", fmt(m.profiles[0.5].v |> minimum))
        for (title, key, keym) in (("the upward peak of v", :up, :up_m), ("the downward peak of v", :down, :down_m),
                                   ("θ at mid-width", :θmid, :θmid_m))
            println("\n", title, " at each height")
            println(rpad("y/H", 18), join(lpad.(string.(HEIGHTS), 8)))
            for (name, _) in MODELS
                println(rpad(name, 18), join(lpad.(fmt.(getfield.(runs[(case, name)].sc, key)), 8)))
            end
            println(rpad("measured", 18), join(lpad.(fmt.(getfield.(runs[(case, first(first(MODELS)))].sc, keym)), 8)))
        end
        flush(stdout)
        figure(runs, case, m)
    end
    return runs
end

# The profiles of v and θ at y/H = 0.1, 0.5 and 0.9 with the measured points, and θ at mid-width up
# the cavity, for each model.
function figure(runs, case, m)
    panels = []
    for (row, (var, label)) in enumerate(((:v, "v"), (:θ, "θ")))
        for h in (0.1, 0.5, 0.9)
            k = findfirst(==(h), HEIGHTS)
            p = plot(xlabel = "x/W", ylabel = label, title = "y/H = $h", legend = row == 1 && h == 0.1 ? :topright : false)
            for (name, _) in MODELS
                c = runs[(case, name)].prof[k]
                plot!(p, c.x, getfield(c, var), label = name)
            end
            mp = m.profiles[h]
            scatter!(p, var === :v ? mp.xv : mp.xθ, var === :v ? mp.v : mp.θ, label = "measured", color = :black, markersize = 3)
            push!(panels, p)
        end
        if row == 1
            p = plot(xlabel = "θ at x/W = 1/2", ylabel = "y/H", title = "mid-width", legend = false)
            for (name, _) in MODELS
                plot!(p, getfield.(runs[(case, name)].sc, :θmid), collect(HEIGHTS))
            end
            scatter!(p, getfield.(runs[(case, first(first(MODELS)))].sc, :θmid_m), collect(HEIGHTS), color = :black, markersize = 3)
            push!(panels, p)
        else
            p = plot(xlabel = "y/H", ylabel = "Nu", title = "the hot plate's local Nusselt number", legend = false)
            for (name, _) in MODELS
                r = runs[(case, name)]
                plot!(p, r.ys, r.nu.local_)
            end
            push!(panels, p)
        end
    end
    savefig(plot(panels..., layout = (2, 4), size = (1600, 800)), joinpath(OUT, "turbulent_tall_cavity_$case.png"))
end

mkpath(OUT)
download_data()
cases = length(ARGS) < 2 ? (:lo, :hi) : (Symbol(ARGS[2]),)
all(in((:lo, :hi)), cases) || error("the Rayleigh number is lo or hi; got $(ARGS[2])")
study(isempty(ARGS) ? 32 : parse(Int, ARGS[1]), cases)
