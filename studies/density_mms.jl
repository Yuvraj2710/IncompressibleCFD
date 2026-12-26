using IncompressibleCFD

# The variable density (density.jl) on MAC2 (mac/density.jl) and the DGSEM (dgsem/properties.jl):
# the order of accuracy against manufactured
# solutions in a fluid whose density varies threefold, ρ = 1 + 0.5 sin(2πx/Lx + 0.5 + ωt) cos(2πy/Ly
# + 0.9) (manufactured_density's default), at rest (ω = 0) or travelling along x (ω = 1), through
# every kind of side, and carried by the flow as a scalar without diffusion; the pressure's order at
# a steady state; and the temporal order of each scheme, the density travelling. With the argument
# `dgsem` only the DGSEM's, with `mac2` only MAC2's.
const ICFD = IncompressibleCFD
show_orders(name, e, o) = println(rpad(name, 56), " error ", round.(e, sigdigits = 3), "  order ", round.(o, digits = 2))

# From the exact solution at t = 0 to tend, with the steps of studies/viscosity_mms.jl: the default
# for the flows whose exact solutions are steady, tend/500 for those that change in time.
flows(tend) = (("walls", ManufacturedSolution(generic = true), n -> (n, n), nothing),
               ("walls, 2 × 1 domain", ManufacturedSolution(generic = true, Lx = 2.0), n -> (2n, n), nothing),
               ("inflow, outflow, walls (Poiseuille)", PoiseuilleFlow(periodic = false), n -> (2n, n), nothing),
               ("inflow on every side (Kovasznay)", KovasznayFlow(), n -> (3n ÷ 2, 2n), nothing),
               ("periodic across, walls (Couette)", CouetteFlow(), n -> (n, n), tend / 500),
               ("periodic (Taylor–Green)", TaylorGreenVortex(periodic = true), n -> (n, n), tend / 500),
               ("free-slip walls (Taylor–Green)", TaylorGreenVortex(), n -> (n, n), tend / 500),
               ("oscillating wall, free-slip (Stokes)", StokesSecondProblem(), n -> (n, n), tend / 500))

# The density carried by the flow: a manufactured scalar between 0.5 and 1.5, without diffusion,
# so that it obeys ∂ρ/∂t + u·∇ρ = s, s its manufactured source.
carried(pb; transient = false) =
    manufactured_density(WithScalars(pb, (; ρ = manufactured_scalar(pb; diffusivity = 0.0, a = 0.3, b = 0.2, transient)));
                         density = ScalarDensity(c -> c.ρ; bounds = (0.5, 1.5)))

function density_mms(; ns = (16, 32, 64, 128), tend = 0.25)
    println("MAC2, manufactured solutions with a variable density (RK3-CN, t = $tend), N = $ns")
    for (name, pb, cells, dt) in flows(tend), (lab, transient) in (("ρ(x, y)", false), ("ρ(x, y, t)", true))
        r = mms_convergence(n -> MAC2(cells(n)...), ns; pb = manufactured_density(pb; transient), tend, dt)
        show_orders("$name, $lab, velocity", r.eu, r.order_u)
        show_orders("$name, $lab, pressure", r.ep, r.order_p)
    end

    ms = ManufacturedSolution(generic = true)
    println("\nMAC2, the density carried by the flow (walls, RK3-CN, t = $tend), N = $ns")
    r = mms_convergence(n -> MAC2(n), ns; pb = carried(ms), tend)
    show_orders("velocity", r.eu, r.order_u)
    show_orders("pressure", r.ep, r.order_p)
    show_orders("density", r.ec.ρ, r.order_c.ρ)

    # At a steady state, on the walls of the manufactured solution (to N = 64: the steady state takes
    # longer to reach on each finer grid).
    println("\nMAC2, steady manufactured solution (walls), ρ(x, y), N = $(ns[1:end-1])")
    r = mms_convergence(n -> MAC2(n), ns[1:end-1]; pb = manufactured_density(ManufacturedSolution()))
    show_orders("velocity", r.eu, r.order_u)
    show_orders("pressure", r.ep, r.order_p)

    # Each scheme with the travelling density, and RK3 and RK3-CN with the carried one; four steps
    # for these, enough for RK3's error to show its second order (that of the pressure term's split).
    tms = ManufacturedSolution(generic = true, transient = true)
    pb = manufactured_density(tms; transient = true)
    println("\nMAC2, temporal convergence with ρ(x, y, t) (transient, N = 16)")
    for ts in (Euler(), AB2(), RK3(), RK3CN())
        n0 = ceil(Int, 0.5 / ICFD.stable_dt(MAC2(16), pb, ts))
        r = mms_temporal_order(MAC2(16), ts; pb, ns = ts isa Union{RK3, RK3CN} ? (n0, 2n0, 4n0, 8n0) : (n0, 2n0, 4n0))
        show_orders("$(nameof(typeof(ts))), steps $(r.ns)", r.e, r.order)
        show_orders("$(nameof(typeof(ts))), pressure", r.ep, r.order_p)
    end
    println("\nMAC2, temporal convergence with the density carried by the flow (transient, N = 16)")
    for ts in (RK3(), RK3CN())
        r = mms_temporal_order(MAC2(16), ts; pb = carried(tms; transient = true))
        show_orders("$(nameof(typeof(ts))), velocity", r.e, r.order)
        show_orders("$(nameof(typeof(ts))), pressure", r.ep, r.order_p)
        show_orders("$(nameof(typeof(ts))), density", r.ec.ρ, r.order_c.ρ)
    end
end

# The same on the DGSEM, K × K elements of degree p for MAC2's N × N cells, and so on; the scalar
# without diffusion, which the DGSEM's upwind flux carries, converges more slowly than the velocity.
function dgsem_density_mms(; ns = (4, 8, 16), p = 3, tend = 0.25)
    println("\nDGSEM, p = $p, manufactured solutions with a variable density (RK3-CN, t = $tend), K = $ns")
    # Every flow takes steps of tend/500: the DGSEM computes Poiseuille's flow to rounding in space,
    # so the default step, which shrinks with the elements, leaves it only the error from time.
    for (name, pb, cells, _) in flows(tend), (lab, transient) in (("ρ(x, y)", false), ("ρ(x, y, t)", true))
        r = mms_convergence(n -> DGSEM(cells(n)..., p), ns; pb = manufactured_density(pb; transient), tend, dt = tend / 500)
        show_orders("$name, $lab, velocity", r.eu, r.order_u)
        show_orders("$name, $lab, pressure", r.ep, r.order_p)
    end
    println("\nDGSEM, p = $p, the density carried by the flow (walls, RK3-CN, t = $tend), K = $ns")
    r = mms_convergence(n -> DGSEM(n, p), ns; pb = carried(ManufacturedSolution(generic = true)), tend)
    show_orders("velocity", r.eu, r.order_u)
    show_orders("pressure", r.ep, r.order_p)
    show_orders("density", r.ec.ρ, r.order_c.ρ)
    tms = ManufacturedSolution(generic = true, transient = true)
    pb = manufactured_density(tms; transient = true)
    println("\nDGSEM, p = $p, temporal convergence with ρ(x, y, t) (transient, K = 4, and 8 for RK3-CN)")
    for (ts, T) in ((Euler(), 0.1), (AB2(), 0.1), (RK3(), 0.5), (RK3CN(), 0.5))
        r = mms_temporal_order(DGSEM(ts isa RK3CN ? 8 : 4, p), ts; pb, T)
        show_orders("$(nameof(typeof(ts))), T = $T", r.e, r.order)
        show_orders("$(nameof(typeof(ts))), pressure", r.ep, r.order_p)
    end
    r = mms_temporal_order(DGSEM(8, p), RK3CN(); pb = carried(tms; transient = true))
    println("\nDGSEM, p = $p, temporal convergence with the density carried by the flow (transient, K = 8)")
    show_orders("RK3CN, velocity", r.e, r.order)
    show_orders("RK3CN, pressure", r.ep, r.order_p)
    show_orders("RK3CN, density", r.ec.ρ, r.order_c.ρ)
end

"dgsem" in ARGS || density_mms()
"mac2" in ARGS || dgsem_density_mms()
