using IncompressibleCFD

# Order of accuracy against the manufactured solution (problems.jl): spatial convergence of the
# steady solution, and temporal convergence of each time scheme with time-dependent forcing, of the
# velocity and of the pressure simulate leaves at the end. Swap in another discretization to verify
# it the same way.
show_orders(name, r) = (println(rpad(name, 10), " N = ", r.ns);
    println("   u error ", round.(r.eu, sigdigits = 3), "  order ", round.(r.order_u, digits = 2));
    println("   p error ", round.(r.ep, sigdigits = 3), "  order ", round.(r.order_p, digits = 2)))

function mms(; Ns = (16, 32, 64, 128), schemes = (Central(), VanLeer()))
    println("MAC2, spatial convergence (steady, Re = 100)")
    for scheme in schemes
        show_orders(string(nameof(typeof(scheme))), mms_convergence(n -> MAC2(n; scheme = scheme), Ns))
    end
    # MAC4 on the generic solution (no symmetry about the walls, nonzero wall pressure gradient),
    # at Re = 10 so that the steady states are reached quickly; MAC2 alongside for comparison.
    pb = ManufacturedSolution(Re = 10.0, generic = true)
    println("\nGeneric manufactured solution, spatial convergence (steady, Re = 10)")
    show_orders("MAC4", mms_convergence(n -> MAC4(n), (8, Ns...); pb))
    show_orders("MAC2", mms_convergence(n -> MAC2(n), Ns; pb))
    # MAC2 on 2:1 rectangles in both orientations, with n cells per unit length (square cells) and
    # with n x n cells (aspect ratio 2), at Re = 10: on a 2:1 rectangle the steady manufactured flows
    # lose linear stability at Re ≈ 40 (default) and Re ≈ 17 (generic; ≈ 19 on 1 x 2), see
    # mms_stability.jl.
    println("\nMAC2 on 2:1 rectangles, spatial convergence (steady, Re = 10)")
    for (Lx, Ly) in ((2, 1), (1, 2)), generic in (false, true)
        pb = ManufacturedSolution(Re = 10.0, Lx = Lx, Ly = Ly, generic = generic)
        tag = "$Lx x $Ly" * (generic ? ", generic" : "")
        show_orders("$tag, square cells", mms_convergence(n -> MAC2(Lx * n, Ly * n), Ns; pb))
        show_orders("$tag, $Lx:$Ly cells", mms_convergence(n -> MAC2(n, n), Ns; pb))
    end
    for (name, d) in (("MAC2", MAC2(16)), ("MAC4", MAC4(16)))
        println("\n$name, temporal convergence (transient, N = 16)")
        for ts in (Euler(), AB2(), RK3(), RK3CN())
            r = mms_temporal_order(d, ts)
            println(rpad(nameof(typeof(ts)), 6), " u error ", round.(r.e, sigdigits = 3), "  order ", round.(r.order, digits = 2))
            println(" "^6, " p error ", round.(r.ep, sigdigits = 3), "  order ", round.(r.order_p, digits = 2))
        end
    end
    # RK3CN's error has a third-order part, from RK3, which outweighs its second-order one at the
    # default steps on MAC2's 16 cells; on 32, whose steps are half as large, the second order shows.
    r = mms_temporal_order(MAC2(32), RK3CN())
    println("\nMAC2, RK3CN on N = 32: u error ", round.(r.e, sigdigits = 3), "  order ", round.(r.order, digits = 2))
    println(" "^22, " p error ", round.(r.ep, sigdigits = 3), "  order ", round.(r.order_p, digits = 2))
end

mms()
