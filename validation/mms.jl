using NSCavity

# Order of accuracy against the manufactured solution (problems.jl): spatial convergence of the
# steady solution, and temporal convergence of each time scheme with time-dependent forcing. Swap
# MAC2 for another discretization to verify it the same way.
function mms(; Ns = (16, 32, 64, 128), schemes = (Central(), VanLeer()))
    println("Spatial convergence (steady, Re = 100)")
    for scheme in schemes
        r = mms_convergence(n -> MAC2(n; scheme = scheme), Ns)
        println(rpad(nameof(typeof(scheme)), 8), " N = ", Ns)
        println("   u error ", round.(r.eu, sigdigits = 3), "  order ", round.(r.order_u, digits = 2))
        println("   p error ", round.(r.ep, sigdigits = 3), "  order ", round.(r.order_p, digits = 2))
    end
    println("\nTemporal convergence (transient, N = 16)")
    for ts in (Euler(), AB2(), RK3(), RK3CN())
        r = mms_temporal_order(MAC2(16), ts)
        println(rpad(nameof(typeof(ts)), 6), " error ", round.(r.e, sigdigits = 3), "  order ", round.(r.order, digits = 2))
    end
end

mms()
