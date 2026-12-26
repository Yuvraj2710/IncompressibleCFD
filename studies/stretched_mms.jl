using IncompressibleCFD
include(joinpath(@__DIR__, "..", "examples", "lid_driven_cavity", "helpers.jl"))   # reference, centreline_errors

# MAC2 on stretched grids (mac/grid.jl): the order of accuracy against manufactured solutions on
# cells clustered toward both sides of each direction, toward one side, or laid out by maps of
# one's own, through every kind of side; with a transported scalar, with TVD convection, and with a
# variable viscosity and density; the pressure's order at a steady state; the temporal order of
# each scheme; and what clustering buys, in Stokes' second problem and in the lid-driven cavity at
# Re = 1000. Then the DGSEM on elements spaced alike (dgsem/line.jl). With the argument `dgsem` only
# the DGSEM's, with `mac2` only MAC2's.
const ICFD = IncompressibleCFD
show_orders(name, e, o) = println(rpad(name, 64), " error ", round.(e, sigdigits = 3), "  order ", round.(o, digits = 2))

# Cells clustered toward both sides of each direction (β = 1.5); toward the west and the north
# (β = 2); and laid out by maps: a cubic along x, and along y a geometric progression, each cell
# e^(2/n) times as wide as the one below it. Across a periodic side the last cells meet the first.
const SPACINGS = (("both sides", (x = ClusteredSpacing(1.5), y = ClusteredSpacing(1.5))),
                  ("west and north", (x = ClusteredSpacing(2.0; toward = :west), y = ClusteredSpacing(2.0; toward = :north))),
                  ("maps", (x = MappedSpacing(ξ -> ξ^2 * (3 - 2ξ) * 0.6 + 0.4ξ), y = MappedSpacing(ξ -> expm1(2ξ) / expm1(2)))))

# From 2ν where the fluid is at rest down to 0.2ν, with the relaxation time the problem's own
# (studies/viscosity_mms.jl).
carreau(pb) = (ν = ICFD.viscosity(pb); Carreau(zero_shear = 2ν, infinite_shear = 0.2ν,
                                             time = minimum(ICFD.domain(pb)) / ICFD.velocity_scale(pb), index = 0.5))

# From the exact solution at t = 0 to tend, with the steps of studies/viscosity_mms.jl: the default
# for the flows whose exact solutions are steady, tend/500 for those that change in time.
cases(tend) = (("walls", ManufacturedSolution(generic = true), n -> (n, n), nothing),
               ("walls, 2 × 1 domain", ManufacturedSolution(generic = true, Lx = 2.0), n -> (2n, n), nothing),
               ("inflow, outflow, walls (Poiseuille)", PoiseuilleFlow(periodic = false), n -> (2n, n), nothing),
               ("inflow on every side (Kovasznay)", KovasznayFlow(), n -> (3n ÷ 2, 2n), nothing),
               ("periodic across, walls (Couette)", CouetteFlow(), n -> (n, n), tend / 500),
               ("periodic (Taylor–Green)", TaylorGreenVortex(periodic = true), n -> (n, n), tend / 500),
               ("free-slip walls (Taylor–Green)", TaylorGreenVortex(), n -> (n, n), tend / 500),
               ("oscillating wall, free-slip (Stokes)", StokesSecondProblem(), n -> (n, n), tend / 500))

function stretched_mms(; ns = (16, 32, 64, 128), tend = 0.25)
    println("Narrowest and widest cells over the uniform ones' width (n = 64), along x, then along y")
    for (name, sp) in SPACINGS
        g = Grid(64, 64; sp...)
        w(a) = round.(extrema(a.w[2:65]) .* 64, digits = 3)
        println(rpad(name, 16), w(g.xaxis), "  ", w(g.yaxis))
    end

    println("\nMAC2 on stretched grids, manufactured solutions (RK3-CN, t = $tend), N = $ns, and on uniform cells")
    for (name, pb, cells, dt) in cases(tend), (lab, sp) in (SPACINGS..., ("uniform", (;)))
        r = mms_convergence(n -> MAC2(cells(n)...; sp...), ns; pb, tend, dt)
        show_orders("$name, $lab, velocity", r.eu, r.order_u)
        show_orders("$name, $lab, pressure", r.ep, r.order_p)
    end

    # A transported scalar under Dirichlet and Neumann sides, diffused implicitly through the dense
    # lines by RK3-CN and explicitly by RK3.
    ms = ManufacturedSolution(generic = true)
    sc = WithScalars(ms, (; c = manufactured_scalar(ms; sides = (south = :neumann, east = :dirichlet, north = :neumann, west = :dirichlet))))
    println("\nMAC2 on stretched grids, a transported scalar (walls, t = $tend), N = $ns")
    for ts in (RK3CN(), RK3()), (lab, sp) in SPACINGS
        r = mms_convergence(n -> MAC2(n; sp...), ns; pb = sc, ts, tend)
        show_orders("$(nameof(typeof(ts))), $lab, velocity", r.eu, r.order_u)
        show_orders("$(nameof(typeof(ts))), $lab, scalar", r.ec.c, r.order_c.c)
    end

    # The TVD limiters take their ratios of differences along the indices, which stays second order
    # where the spacing is smooth. Across a periodic side the widths of cells clustered toward one
    # end jump (14-fold west and north, 7-fold along the geometric map), and there they clip. A
    # scalar under Dirichlet sides, carried by the manufactured flow between walls and by the
    # periodic Taylor–Green vortex, with uniform cells for comparison; the velocity's order with the
    # vortex only, since next to a wall the velocity's limiters fall back to upwind.
    println("\nMAC2 on stretched grids, TVD convection (κ = 0.02, RK3-CN, t = $tend), N = $ns")
    tg = TaylorGreenVortex(periodic = true)
    for scheme in (VanLeer(), Koren()), (name, pb, s) in (("walls", ms, :dirichlet), ("periodic", tg, :periodic)),
        (lab, sp) in (("uniform", (;)), SPACINGS...)
        c = manufactured_scalar(pb; diffusivity = 0.02, sides = (south = s, east = s, north = s, west = s))
        r = mms_convergence(n -> MAC2(n; scheme, sp...), ns; pb = WithScalars(pb, (; c)), tend)
        s === :periodic && show_orders("$(nameof(typeof(scheme))), $name, $lab, velocity", r.eu, r.order_u)
        show_orders("$(nameof(typeof(scheme))), $name, $lab, scalar", r.ec.c, r.order_c.c)
    end

    println("\nMAC2 on stretched grids, a variable viscosity and density (walls, RK3-CN, t = $tend), N = $ns")
    for (name, pb) in (("ν(x, y)", manufactured_viscosity(ms)), ("Carreau", manufactured_viscosity(ms; viscosity = carreau(ms))),
                       ("ρ(x, y, t)", manufactured_density(ms; transient = true)),
                       ("Carreau, ρ(x, y, t)", manufactured_density(manufactured_viscosity(ms; viscosity = carreau(ms)); transient = true))),
        (lab, sp) in SPACINGS
        r = mms_convergence(n -> MAC2(n; sp...), ns; pb, tend)
        show_orders("$name, $lab, velocity", r.eu, r.order_u)
        show_orders("$name, $lab, pressure", r.ep, r.order_p)
    end

    # At a steady state, on the walls of the manufactured solution (to N = 64: the steady state takes
    # longer to reach on each finer grid).
    println("\nMAC2 on stretched grids, steady manufactured solution (walls), N = $(ns[1:end-1])")
    for (lab, sp) in SPACINGS
        r = mms_convergence(n -> MAC2(n; sp...), ns[1:end-1]; pb = ManufacturedSolution())
        show_orders("$lab, velocity", r.eu, r.order_u)
        show_orders("$lab, pressure", r.ep, r.order_p)
    end

    println("\nMAC2 on stretched grids (both sides), temporal convergence (transient, N = 16)")
    d = MAC2(16; SPACINGS[1][2]...)
    for ts in (Euler(), AB2(), RK3(), RK3CN())
        r = mms_temporal_order(d, ts; pb = ManufacturedSolution(generic = true, transient = true))
        show_orders("$(nameof(typeof(ts))), steps $(r.ns)", r.e, r.order)
        show_orders("$(nameof(typeof(ts))), pressure", r.ep, r.order_p)
    end

    # Stokes' second problem: the layer next to the oscillating wall is √(2ν/ω) deep, 0.18 at
    # Re = 10 and 0.056 at Re = 100; on uniform cells and on cells clustered toward that wall.
    println("\nStokes' second problem on N × 2N cells, uniform or clustered toward the oscillating wall (β = 2), t = $tend")
    for Re in (10.0, 100.0)
        pb = StokesSecondProblem(; Re)
        conv(sp) = mms_convergence(n -> MAC2(n, 2n; y = sp), ns; pb, tend, dt = tend / 500)
        u, c = conv(UniformSpacing()), conv(ClusteredSpacing(2.0; toward = :south))
        show_orders("Re = $Re, uniform, velocity", u.eu, u.order_u)
        show_orders("Re = $Re, clustered, velocity", c.eu, c.order_u)
        println(rpad("Re = $Re, uniform error / clustered error", 64), " ", round.(u.eu ./ c.eu, digits = 1))
    end

    # The lid-driven cavity at Re = 1000 against Botella & Peyret (1998) on 64 × 64 cells, uniform or
    # clustered toward every wall, where the boundary layers and the lid's corners are. The default
    # step follows the narrowest cells.
    ref = (reference("botella_re1000_u.csv"), reference("botella_re1000_v.csv"))
    println("\nLid-driven cavity, Re = 1000, 64 × 64 cells (van Leer, RK3-CN, tol = 1e-6), centreline errors against Botella & Peyret")
    for β in (0.0, 1.0, 1.5, 2.0)
        sp = β == 0 ? UniformSpacing() : ClusteredSpacing(β)
        s = simulate(LidDrivenCavity(Re = 1000.0), MAC2(64; scheme = VanLeer(), x = sp, y = sp), RK3CN(); tol = 1e-6)
        e = centreline_errors(s, ref...)
        println(rpad(β == 0 ? "uniform" : "β = $β", 12), "u ", round(e.u, sigdigits = 3), "  v ", round(e.v, sigdigits = 3),
                "  dt ", round(s.dt, sigdigits = 3), "  steps ", s.iters)
    end
end

# The DGSEM of degree p on K × K elements spaced as MAC2's N × N cells, and so on.
function dgsem_stretched_mms(; ns = (4, 8, 16), p = 3, tend = 0.25)
    println("\nDGSEM, p = $p, on unequal elements, manufactured solutions (RK3-CN, t = $tend), K = $ns, and on equal ones")
    for (name, pb, cells, dt) in cases(tend), (lab, sp) in (SPACINGS..., ("uniform", (;)))
        r = mms_convergence(n -> DGSEM(cells(n)..., p; sp...), ns; pb, tend, dt)
        show_orders("$name, $lab, velocity", r.eu, r.order_u)
        show_orders("$name, $lab, pressure", r.ep, r.order_p)
    end
    # Elements whose sizes change sharply show their order from more of them.
    println("\nDGSEM, p = $p, west and north, and maps, K = $(2 .* ns)")
    for (name, pb, cells, dt) in cases(tend)[[1, 2, 4, 7]], (lab, sp) in SPACINGS[2:3]
        r = mms_convergence(n -> DGSEM(cells(n)..., p; sp...), 2 .* ns; pb, tend, dt)
        show_orders("$name, $lab, velocity", r.eu, r.order_u)
        show_orders("$name, $lab, pressure", r.ep, r.order_p)
    end

    ms = ManufacturedSolution(generic = true)
    sides = (south = :neumann, east = :dirichlet, north = :neumann, west = :dirichlet)
    sc = WithScalars(ms, (; c = manufactured_scalar(ms; sides)))
    println("\nDGSEM, p = $p, on unequal elements, a transported scalar (walls, t = $tend), K = $ns")
    for ts in (RK3CN(), RK3()), (lab, sp) in SPACINGS
        r = mms_convergence(n -> DGSEM(n, p; sp...), ns; pb = sc, ts, tend)
        show_orders("$(nameof(typeof(ts))), $lab, velocity", r.eu, r.order_u)
        show_orders("$(nameof(typeof(ts))), $lab, scalar", r.ec.c, r.order_c.c)
    end

    println("\nDGSEM, p = $p, on unequal elements, a variable viscosity and density (walls, RK3-CN, t = $tend), K = $ns")
    for (name, pb) in (("Carreau", manufactured_viscosity(ms; viscosity = carreau(ms))),
                       ("ρ(x, y, t)", manufactured_density(ms; transient = true))), (lab, sp) in SPACINGS
        r = mms_convergence(n -> DGSEM(n, p; sp...), ns; pb, tend, dt = tend / 500)
        show_orders("$name, $lab, velocity", r.eu, r.order_u)
        show_orders("$name, $lab, pressure", r.ep, r.order_p)
    end

    println("\nDGSEM, p = $p, on unequal elements (both sides), temporal convergence (transient, K = 4, and 8 for RK3-CN)")
    for ts in (Euler(), AB2(), RK3(), RK3CN())
        r = mms_temporal_order(DGSEM(ts isa RK3CN ? 8 : 4, p; SPACINGS[1][2]...), ts;
                               pb = ManufacturedSolution(generic = true, transient = true))
        show_orders("$(nameof(typeof(ts))), steps $(r.ns)", r.e, r.order)
        show_orders("$(nameof(typeof(ts))), pressure", r.ep, r.order_p)
    end

    println("\nStokes' second problem on K × 2K elements, equal or clustered toward the oscillating wall (β = 2), p = $p, t = $tend")
    for Re in (10.0, 100.0)
        pb = StokesSecondProblem(; Re)
        conv(sp) = mms_convergence(n -> DGSEM(n, 2n, p; y = sp), ns .÷ 2; pb, tend, dt = tend / 500)
        u, c = conv(UniformSpacing()), conv(ClusteredSpacing(2.0; toward = :south))
        show_orders("Re = $Re, uniform, velocity", u.eu, u.order_u)
        show_orders("Re = $Re, clustered, velocity", c.eu, c.order_u)
        println(rpad("Re = $Re, uniform error / clustered error", 64), " ", round.(u.eu ./ c.eu, digits = 1))
    end
end

"dgsem" in ARGS || stretched_mms()
"mac2" in ARGS || dgsem_stretched_mms()
