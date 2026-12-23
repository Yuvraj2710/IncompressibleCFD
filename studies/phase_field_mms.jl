using IncompressibleCFD

# MAC2's phase fields (phase_field.jl, mac/phase_field.jl): the order of accuracy in space against
# manufactured_phase_field, a phase field between 0.61 and 0.96 that the manufactured flow carries
# and that pushes it back through the capillary force, between walls (the generic transient flow)
# and across periodic sides (the Taylor–Green vortex). No run settles: MAC2 keeps φ's mean, which
# the source, taken at the cells, changes at a rate O(h²). So the runs go from the exact state to
# t = 0.5, RK3-CN at its default step.
show_orders(name, e, o) = println(rpad(name, 12), " error ", round.(e, sigdigits = 4), "  order ", round.(o, digits = 2))

function phase_field_mms(; ns = (16, 32, 64, 128))
    for (name, base) in (("between walls", ManufacturedSolution(generic = true, transient = true)),
                         ("across periodic sides", TaylorGreenVortex(periodic = true)))
        pb = manufactured_phase_field(base; transient = true)
        println("\nMAC2, the manufactured phase field $name (RK3-CN at its default step, t = 0.5), N = $ns")
        r = mms_convergence(n -> MAC2(n), ns; pb, tend = 0.5)
        show_orders("velocity", r.eu, r.order_u)
        show_orders("pressure", r.ep, r.order_p)
        show_orders("φ", r.ec.φ, r.order_c.φ)
    end
end

phase_field_mms()
