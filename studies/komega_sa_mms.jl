using IncompressibleCFD

# MAC2's k-ω models and Spalart–Allmaras (komega.jl, spalart_allmaras.jl, mac/wall_resolved.jl): the
# order of accuracy in space against manufactured_turbulence (resolved_manufactured.jl), the generic
# manufactured flow at Re = 100 with smooth positive fields and a manufactured wall distance, which
# SST's blending functions and Spalart–Allmaras's terms read. As for the k-ε models
# (kepsilon_mms.jl), the runs go from the exact state to t = 0.5. About five minutes, most of it
# N = 128.
const ICFD = IncompressibleCFD
show_orders(name, e, o) = println(rpad(name, 12), " error ", round.(e, sigdigits = 4), "  order ", round.(o, digits = 2))

function komega_sa_mms(; ns = (16, 32, 64, 128))
    for (name, model) in (("Wilcox's k-ω", KOmega()), ("SST", KOmegaSST()), ("Spalart–Allmaras", SpalartAllmaras()))
        pb = manufactured_turbulence(; model)
        m = ICFD.viscosity_model(pb)
        names = ICFD.field_names(m)
        amplitudes = first(m.sources).mr.amplitudes
        scales = join(("$(f)₀ = $(round(a, sigdigits = 3))" for (f, a) in zip(names, amplitudes)), ", ")
        println("\nMAC2, the manufactured solution for $name (RK3-CN at its default step, t = 0.5, $scales), N = $ns")
        r = mms_convergence(n -> MAC2(n), ns; pb, tend = 0.5)
        show_orders("velocity", r.eu, r.order_u)
        show_orders("pressure", r.ep, r.order_p)
        foreach(f -> show_orders(string(f), r.et[f], r.order_t[f]), names)
    end
end

komega_sa_mms()
