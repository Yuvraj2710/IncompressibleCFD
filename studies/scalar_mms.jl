using IncompressibleCFD

# MAC2's transported scalars (scalars.jl): the order of accuracy against manufactured scalars,
# carried by flows whose velocity is known exactly, through every kind of side; the temporal order
# of each time scheme; and how far each convection scheme lets a front between 0 and 1 overshoot.
sides(south, east, north, west) = (; south, east, north, west)
show_orders(name, e, o) = println(rpad(name, 44), " error ", round.(e, sigdigits = 3), "  order ", round.(o, digits = 2))

function scalar_mms(; ns = (16, 32, 64, 128), κ = 0.02, tend = 0.25)
    # Each run starts from the exact scalar and stops at tend, with each grid's default step.
    ms, po = ManufacturedSolution(generic = true), PoiseuilleFlow(periodic = false)
    cases = (("walls, Dirichlet", ms, sides(:dirichlet, :dirichlet, :dirichlet, :dirichlet), n -> (n, n)),
             ("walls, Neumann on three", ms, sides(:neumann, :neumann, :dirichlet, :neumann), n -> (n, n)),
             ("inflow, outflow (Neumann), walls", po, sides(:neumann, :neumann, :dirichlet, :dirichlet), n -> (2n, n)),
             ("periodic", TaylorGreenVortex(periodic = true), sides(:periodic, :periodic, :periodic, :periodic), n -> (n, n)),
             ("periodic across, walls", CouetteFlow(), sides(:neumann, :periodic, :dirichlet, :periodic), n -> (n, n)))
    println("MAC2, spatial convergence of a manufactured scalar (κ = $κ, RK3-CN, t = $tend), N = $ns")
    for scheme in (Central(), VanLeer()), (name, pb, s, cells) in cases
        sc = manufactured_scalar(pb; diffusivity = κ, sides = s)
        r = mms_convergence(n -> MAC2(cells(n)...; scheme), ns; pb = WithScalars(pb, (; c = sc)), tend)
        show_orders("$(nameof(typeof(scheme))), $name", r.ec.c, r.order_c.c)
    end

    tms = ManufacturedSolution(transient = true)
    pb = WithScalars(tms, (; c = manufactured_scalar(tms; transient = true, sides = sides(:dirichlet, :neumann, :dirichlet, :neumann))))
    println("\nMAC2, temporal convergence of the scalar (transient, N = 16)")
    for ts in (Euler(), AB2(), RK3(), RK3CN())
        r = mms_temporal_order(MAC2(16), ts; pb)
        show_orders(string(nameof(typeof(ts))), r.ec.c, r.order_c.c)
    end

    # A front, 1 for x < 1/2 and 0 beyond, carried around the cavity at Re = 100 without diffusion
    # (insulated walls, N = 64, t = 1).
    front = Scalar(diffusivity = 0.0, bcs = sides(Neumann(), Neumann(), Neumann(), Neumann()), initial = (x, y) -> x < 0.5 ? 1.0 : 0.0)
    pb = WithScalars(LidDrivenCavity(), (; T = front))
    println("\nA front carried around the cavity (N = 64, t = 1): the scalar's range, ideally [0, 1]")
    for ts in (RK3(), RK3CN()), scheme in (Central(), Blend(1.0), VanLeer(), Koren(), Minmod(), Superbee(), MC())
        T = simulate(pb, MAC2(64; scalar_scheme = scheme), ts; tend = 1.0).state.C.T[2:end-1, 2:end-1]
        println(rpad("$(nameof(typeof(ts))), $(nameof(typeof(scheme)))", 20), " min ", round(minimum(T), sigdigits = 3),
                "  max - 1 ", round(maximum(T) - 1, sigdigits = 3))
    end
end

scalar_mms()
