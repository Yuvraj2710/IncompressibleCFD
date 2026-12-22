using IncompressibleCFD

# MAC2's turbulence models with a buoyant scalar (mac/scalar_transport.jl, mac/turbulence.jl,
# mac/komega.jl): the order of accuracy in space against manufactured_turbulence with `buoyancy`,
# which adds a scalar c diffused with κ + ν_t/σ_t and the buoyancy's production of k, ν_t B, with its
# share in ε's or ω's equation. The flow is the channel at Re = 100 (Poiseuille flow on the unit
# square), where the buoyancy's production is about half the shear's, more than twice it for the
# low-Reynolds-number models. As for the models without buoyancy (kepsilon_mms.jl,
# komega_sa_mms.jl), the runs go from the exact state to t = 0.5. About three minutes, most of it
# N = 128.
const ICFD = IncompressibleCFD
show_orders(name, e, o) = println(rpad(name, 12), " error ", round.(e, sigdigits = 4), "  order ", round.(o, digits = 2))

function buoyant_turbulence_mms(; ns = (16, 32, 64, 128))
    b = Buoyancy(expansion = 2.0, gravity = (0.6, -0.8), reference = 0.3)
    for (name, model) in (("the k-ε model", KEpsilon()), ("Launder–Sharma", LaunderSharmaKEpsilon()), ("Chien", ChienKEpsilon()),
                          ("Wilcox's k-ω", KOmega()), ("SST", KOmegaSST()), ("Spalart–Allmaras", SpalartAllmaras()))
        pb = manufactured_turbulence(; model, buoyancy = b)
        names = ICFD.field_names(ICFD.viscosity_model(pb))
        println("\nMAC2, the buoyant manufactured solution for $name (RK3-CN at its default step, t = 0.5), N = $ns")
        r = mms_convergence(n -> MAC2(n), ns; pb, tend = 0.5)
        show_orders("velocity", r.eu, r.order_u)
        show_orders("pressure", r.ep, r.order_p)
        foreach(f -> show_orders(string(f), r.et[f], r.order_t[f]), names)
        show_orders("c", r.ec.c, r.order_c.c)
    end
end

buoyant_turbulence_mms()
