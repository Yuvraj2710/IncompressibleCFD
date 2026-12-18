using IncompressibleCFD, Plots, Printf
include(joinpath(@__DIR__, "helpers.jl"))

const OUT = joinpath(@__DIR__, "..", "..", "results")

# The onset of convection: on N = 16 to Nmax cells across the layer, the growth rates either side
# of onset and the Rayleigh number at which the critical mode neither grows nor decays, against
# the linear theory's 1707.762.
function onset(Nmax = 128)
    Ns = filter(<=(Nmax), [16, 32, 64, 128])
    println("Growth rates (free-fall units) of the critical mode, one wavelength 2π/$K_C long")
    println(rpad("", 10), join(lpad("Ra = $Ra", 13) for Ra in (1600, 1700, 1800)))
    for N in Ns
        println(rpad("N = $N", 10), join(@sprintf("%13.6f", growth_rate(Float64(Ra), N)) for Ra in (1600, 1700, 1800)))
    end
    println("\nThe critical Rayleigh number")
    println(rpad("", 30), lpad("Ra_c", 11), lpad("error", 11))
    rcs = map(Ns) do N
        t0 = time()
        rc = critical_rayleigh(N)
        println(rpad("N = $N ($(2N) × $N)", 30), @sprintf("%11.3f%11.3f", rc, rc - RA_C), "   ($(round(Int, time() - t0)) s)")
        rc
    end
    if length(Ns) >= 3
        r = richardson(rcs[end-2:end]...)
        @printf("%-30s%11.3f%11.3f   (observed order %.2f)\n", "extrapolated (second order)", r.extrapolated,
                r.extrapolated - RA_C, r.order)
    end
    @printf("%-30s%11.3f\n", "linear theory", RA_C)

    hs = 1 ./ Ns
    p = plot(hs, abs.(rcs .- RA_C), xscale = :log10, yscale = :log10, marker = :o, label = "|Ra_c(N) − 1707.762|",
             xlabel = "h", ylabel = "error", legend = :bottomright)
    plot!(p, hs, abs(rcs[1] - RA_C) .* (hs ./ hs[1]) .^ 2, ls = :dash, label = "order 2")
    savefig(p, joinpath(OUT, "rb_onset.png"))
    return rcs
end

# The same on the DGSEM: 2 × 1 elements, each about a unit square, of degree 4 to 8, and 4 × 2 of
# degree 4 and 6.
function dgsem_onset(meshes = [(2, 1, 4), (2, 1, 5), (2, 1, 6), (2, 1, 7), (2, 1, 8), (4, 2, 4), (4, 2, 6)])
    println("DGSEM: growth rates (free-fall units) of the critical mode, one wavelength 2π/$K_C long, and the critical Ra")
    println(rpad("", 26), join(lpad("Ra = $Ra", 13) for Ra in (1600, 1700, 1800)), lpad("Ra_c", 11), lpad("error", 11))
    rcs = map(meshes) do (Kx, Ky, p)
        d = DGSEM(Kx, Ky, p)
        rc = critical_rayleigh(d)
        println(rpad("$Kx × $Ky elements, p = $p", 26), join(@sprintf("%13.6f", growth_rate(Float64(Ra), d)) for Ra in (1600, 1700, 1800)),
                @sprintf("%11.3f%11.3f", rc, rc - RA_C))
        rc
    end
    @printf("%-65s%11.3f\n", "linear theory", RA_C)
    return rcs
end

# julia onset.jl [Nmax] for MAC2, julia onset.jl dgsem for the DGSEM
if !isempty(ARGS) && ARGS[1] == "dgsem"
    dgsem_onset()
else
    mkpath(OUT)
    onset(isempty(ARGS) ? 128 : parse(Int, ARGS[1]))
end
