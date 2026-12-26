using IncompressibleCFD

# MAC2's buoyancy (scalars.jl, scalar_transport.jl): the order of accuracy against coupled
# manufactured solutions, an exact flow carrying a manufactured scalar that pushes it back
# (manufactured_buoyancy, with an oblique gravity so that both velocity components feel it), through
# every kind of side; the pressure's order at a steady state; and the temporal order of each scheme.
sides(south, east, north, west) = (; south, east, north, west)
show_orders(name, e, o) = println(rpad(name, 44), " error ", round.(e, sigdigits = 3), "  order ", round.(o, digits = 2))

function buoyancy_mms(; ns = (16, 32, 64, 128), κ = 0.02, tend = 0.25)
    ms, po = ManufacturedSolution(generic = true), PoiseuilleFlow(periodic = false)
    cases = (("walls, Neumann on two", ms, sides(:dirichlet, :neumann, :dirichlet, :neumann), n -> (n, n)),
             ("inflow, outflow (Neumann), walls", po, sides(:neumann, :neumann, :dirichlet, :dirichlet), n -> (2n, n)),
             ("periodic", TaylorGreenVortex(periodic = true), sides(:periodic, :periodic, :periodic, :periodic), n -> (n, n)),
             ("periodic across, walls", CouetteFlow(), sides(:neumann, :periodic, :dirichlet, :periodic), n -> (n, n)))
    println("MAC2, coupled manufactured solutions (κ = $κ, RK3-CN, t = $tend), N = $ns")
    for (name, pb, s, cells) in cases
        r = mms_convergence(n -> MAC2(cells(n)...), ns; pb = manufactured_buoyancy(pb; diffusivity = κ, sides = s), tend)
        show_orders("$name, velocity", r.eu, r.order_u)
        show_orders("$name, scalar", r.ec.c, r.order_c.c)
    end

    # At a steady state, on the walls of the manufactured solution, the pressure too (to N = 64: the
    # steady state takes longer to reach on each finer grid).
    r = mms_convergence(n -> MAC2(n), ns[1:end-1]; pb = manufactured_buoyancy(ManufacturedSolution()))
    println("\nMAC2, steady coupled manufactured solution (walls, Dirichlet), N = $(ns[1:end-1])")
    show_orders("velocity", r.eu, r.order_u)
    show_orders("pressure", r.ep, r.order_p)
    show_orders("scalar", r.ec.c, r.order_c.c)

    tms = ManufacturedSolution(transient = true)
    pb = manufactured_buoyancy(tms; transient = true, sides = sides(:dirichlet, :neumann, :dirichlet, :neumann))
    println("\nMAC2, temporal convergence of the coupled solution (transient, N = 16)")
    for ts in (Euler(), AB2(), RK3(), RK3CN())
        r = mms_temporal_order(MAC2(16), ts; pb)
        show_orders("$(nameof(typeof(ts))), velocity", r.e, r.order)
        show_orders("$(nameof(typeof(ts))), pressure", r.ep, r.order_p)
        show_orders("$(nameof(typeof(ts))), scalar", r.ec.c, r.order_c.c)
    end
    # RK3CN's velocity shows its second order from 32 cells on (studies/mms.jl).
    r = mms_temporal_order(MAC2(32), RK3CN(); pb)
    show_orders("RK3CN, velocity, N = 32", r.e, r.order)
    show_orders("RK3CN, pressure, N = 32", r.ep, r.order_p)
end

buoyancy_mms()
