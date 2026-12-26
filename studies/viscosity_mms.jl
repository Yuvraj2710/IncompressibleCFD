using IncompressibleCFD

# The variable viscosity (viscosity.jl) on MAC2 (mac/stress.jl) and the DGSEM (dgsem/properties.jl):
# the order of accuracy against
# manufactured solutions in a fluid whose viscosity is prescribed, ν(x, y) varying by ±50%
# (manufactured_viscosity's default), and in a Carreau fluid whose viscosity varies tenfold with the
# strain rate, through every kind of side; the pressure's order at a steady state; and the temporal
# order of each scheme with a viscosity that also varies in time. With the argument `dgsem` only the
# DGSEM's, with `mac2` only MAC2's.
const ICFD = IncompressibleCFD
show_orders(name, e, o) = println(rpad(name, 52), " error ", round.(e, sigdigits = 3), "  order ", round.(o, digits = 2))

# From 2ν where the fluid is at rest down to 0.2ν, with the relaxation time the problem's own.
carreau(pb) = (ν = ICFD.viscosity(pb); Carreau(zero_shear = 2ν, infinite_shear = 0.2ν,
                                             time = minimum(ICFD.domain(pb)) / ICFD.velocity_scale(pb), index = 0.5))

# From the exact solution at t = 0 to tend. The flows whose exact solutions are steady take the
# default step; those that change in time (Couette's decays to the linear profile) take tend/500,
# so that the spatial error dominates: at the default step, which shrinks with the cells, the
# temporal error still lowers the observed orders on these grids, the pressure's above all.
flows(tend) = (("walls", ManufacturedSolution(generic = true), n -> (n, n), nothing),
               ("walls, 2 × 1 domain", ManufacturedSolution(generic = true, Lx = 2.0), n -> (2n, n), nothing),
               ("inflow, outflow, walls (Poiseuille)", PoiseuilleFlow(periodic = false), n -> (2n, n), nothing),
               ("inflow on every side (Kovasznay)", KovasznayFlow(), n -> (3n ÷ 2, 2n), nothing),
               ("periodic across, walls (Couette)", CouetteFlow(), n -> (n, n), tend / 500),
               ("periodic (Taylor–Green)", TaylorGreenVortex(periodic = true), n -> (n, n), tend / 500),
               ("free-slip walls (Taylor–Green)", TaylorGreenVortex(), n -> (n, n), tend / 500),
               ("oscillating wall, free-slip (Stokes)", StokesSecondProblem(), n -> (n, n), tend / 500))

# A viscosity that varies in time as well, so that each scheme's handling of it is tested.
function time_varying()
    field = PrescribedViscosity((x, y, t) -> 0.01 * (1 + 0.5 * sin(2π * x + 0.3) * cos(2π * y + 0.7) * cos(2t));
                                bounds = (0.005, 0.015))
    return manufactured_viscosity(ManufacturedSolution(transient = true); viscosity = field)
end

function viscosity_mms(; ns = (16, 32, 64, 128), tend = 0.25)
    println("MAC2, manufactured solutions with a variable viscosity (RK3-CN, t = $tend), N = $ns")
    for (name, pb, cells, dt) in flows(tend), (lab, model) in (("ν(x, y)", nothing), ("Carreau", carreau(pb)))
        r = mms_convergence(n -> MAC2(cells(n)...), ns; pb = manufactured_viscosity(pb; viscosity = model), tend, dt)
        show_orders("$name, $lab, velocity", r.eu, r.order_u)
        show_orders("$name, $lab, pressure", r.ep, r.order_p)
    end

    # At a steady state, on the walls of the manufactured solution, the pressure too (to N = 64: the
    # steady state takes longer to reach on each finer grid).
    ms = ManufacturedSolution()
    println("\nMAC2, steady manufactured solution (walls), N = $(ns[1:end-1])")
    for (lab, model) in (("ν(x, y)", nothing), ("Carreau", carreau(ms)))
        r = mms_convergence(n -> MAC2(n), ns[1:end-1]; pb = manufactured_viscosity(ms; viscosity = model))
        show_orders("$lab, velocity", r.eu, r.order_u)
        show_orders("$lab, pressure", r.ep, r.order_p)
    end

    pb = time_varying()
    println("\nMAC2, temporal convergence with ν(x, y, t) (transient, N = 16)")
    for ts in (Euler(), AB2(), RK3(), RK3CN())
        r = mms_temporal_order(MAC2(16), ts; pb)
        show_orders("$(nameof(typeof(ts)))", r.e, r.order)
        show_orders("$(nameof(typeof(ts))), pressure", r.ep, r.order_p)
    end
    # RK3CN shows its second order from 32 cells on (studies/mms.jl).
    r = mms_temporal_order(MAC2(32), RK3CN(); pb)
    show_orders("RK3CN, N = 32", r.e, r.order)
    show_orders("RK3CN, pressure, N = 32", r.ep, r.order_p)
end

# The same on the DGSEM, K × K elements of degree p for MAC2's N × N cells, and so on.
function dgsem_viscosity_mms(; ns = (4, 8, 16), p = 3, tend = 0.25)
    println("\nDGSEM, p = $p, manufactured solutions with a variable viscosity (RK3-CN, t = $tend), K = $ns")
    for (name, pb, cells, dt) in flows(tend), (lab, model) in (("ν(x, y)", nothing), ("Carreau", carreau(pb)))
        r = mms_convergence(n -> DGSEM(cells(n)..., p), ns; pb = manufactured_viscosity(pb; viscosity = model), tend, dt)
        show_orders("$name, $lab, velocity", r.eu, r.order_u)
        show_orders("$name, $lab, pressure", r.ep, r.order_p)
    end
    pb = time_varying()
    println("\nDGSEM, p = $p, temporal convergence with ν(x, y, t) (transient, K = 4, and 8 for RK3-CN)")
    for ts in (Euler(), AB2(), RK3(), RK3CN())
        r = mms_temporal_order(DGSEM(ts isa RK3CN ? 8 : 4, p), ts; pb)
        show_orders("$(nameof(typeof(ts)))", r.e, r.order)
        show_orders("$(nameof(typeof(ts))), pressure", r.ep, r.order_p)
    end
end

"dgsem" in ARGS || viscosity_mms()
"mac2" in ARGS || dgsem_viscosity_mms()
