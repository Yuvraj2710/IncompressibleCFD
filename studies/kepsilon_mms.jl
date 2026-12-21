using IncompressibleCFD

# MAC2's k-ε model (turbulence.jl, mac/turbulence.jl): the order of accuracy in space against
# manufactured_turbulence, from the exact state to t = 0.5 (with the sources fixed the k-ε
# equilibrium is unstable where the production nears ε, so the manufactured fields keep it near ε/8
# and the runs are not taken to a steady state), and the temporal order of k and ε on the decay of
# homogeneous turbulence, which they follow at first order. About a minute, most of it N = 128.
const ICFD = IncompressibleCFD
show_orders(name, e, o) = println(rpad(name, 12), " error ", round.(e, sigdigits = 4), "  order ", round.(o, digits = 2))

function kepsilon_mms(; ns = (16, 32, 64, 128))
    pb = manufactured_turbulence()
    mt = ICFD.viscosity_model(pb).sources.k.mt
    println("MAC2, the k-ε manufactured solution (RK3-CN at its default step, t = 0.5, k₀ = ",
            round(mt.k0, sigdigits = 3), ", ε₀ = ", round(mt.ε0, sigdigits = 3), "), N = $ns")
    r = mms_convergence(n -> MAC2(n), ns; pb, tend = 0.5)
    show_orders("velocity", r.eu, r.order_u)
    show_orders("pressure", r.ep, r.order_p)
    show_orders("k", r.et.k, r.order_t.k)
    show_orders("ε", r.et.ε, r.order_t.ε)

    # With the fluid at rest and the fields uniform: dk/dt = -ε and dε/dt = -C2 ε²/k, whose solution
    # is k = k₀ (1 + t/τ)^-n and ε = ε₀ (1 + t/τ)^-(n+1), n = 1/(C2 - 1) and τ = n k₀/ε₀.
    k0, ε0, T = 1.0, 0.5, 1.0
    m = KEpsilon(initial = (k = k0, ε = ε0))
    decay = WithViscosity(TaylorGreenVortex(periodic = true, U0 = 0.0), m)
    n = 1 / (m.C2 - 1)
    τ = n * k0 / ε0
    dts = (0.1, 0.05, 0.025, 0.0125, 0.00625)
    errs = map(dts) do dt
        st = simulate(decay, MAC2(4), RK3CN(); tend = T, dt).state
        (abs(st.T.k[2, 2] - k0 * (1 + T / τ)^-n), abs(st.T.ε[2, 2] - ε0 * (1 + T / τ)^-(n + 1)))
    end
    println("\nthe decay of homogeneous turbulence to t = $T, dt = $dts")
    order(e) = [log2(e[i-1] / e[i]) for i in 2:length(e)]
    show_orders("k", first.(errs), order(first.(errs)))
    show_orders("ε", last.(errs), order(last.(errs)))
end

kepsilon_mms()
