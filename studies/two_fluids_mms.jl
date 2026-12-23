using IncompressibleCFD

# MAC2's two fluids (two_fluids.jl, mac/two_fluids.jl): the order of accuracy in space against
# manufactured_phase_field with TwoFluids, densities 10 and 1 and viscosities 0.05 and 0.005, so
# that ρ and μ vary with the manufactured φ and the momentum carries the mass flux J·∇u, between
# walls (the generic transient flow) and across periodic sides (the Taylor–Green vortex). As in
# phase_field_mms.jl, the runs go from the exact state to t = 0.5, RK3-CN at its default step.
show_orders(name, e, o) = println(rpad(name, 12), " error ", round.(e, sigdigits = 4), "  order ", round.(o, digits = 2))

function two_fluids_mms(; ns = (16, 32, 64, 128))
    fluids = TwoFluids(densities = (10.0, 1.0), viscosities = (0.05, 0.005))
    for (name, base) in (("between walls", ManufacturedSolution(generic = true, transient = true)),
                         ("across periodic sides", TaylorGreenVortex(periodic = true)))
        pb = manufactured_phase_field(base; transient = true, fluids)
        println("\nMAC2, the manufactured phase field with two fluids $name (RK3-CN at its default step, t = 0.5), N = $ns")
        r = mms_convergence(n -> MAC2(n), ns; pb, tend = 0.5)
        show_orders("velocity", r.eu, r.order_u)
        show_orders("pressure", r.ep, r.order_p)
        show_orders("φ", r.ec.φ, r.order_c.φ)
    end
end

two_fluids_mms()
