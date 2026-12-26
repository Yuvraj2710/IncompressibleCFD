# Buoyancy (src/scalars.jl, src/buoyant_flows.jl, MAC2's and the DGSEM's add_buoyancy!): the
# declarations and checks, the force at the faces, the conduction state at rest, and MAC2's
# convergence to coupled manufactured solutions in space and time; then the same for the DGSEM,
# with its wall_gradient. Uses the helpers of test_scalars.jl and test_boundary_conditions.jl.

const ICFD = IncompressibleCFD

# A discretization that transports scalars but does not let them push the flow.
struct PassiveOnly <: ICFD.Discretization end
ICFD.supports_scalars(::PassiveOnly, pb) = true

@testset "buoyancy is declared per scalar and checked" begin
    b = Buoyancy()
    @test (b.expansion, b.gravity, b.reference) == (1.0, (0.0, -1.0), 0.0)
    @test ICFD.buoyancy_vector(b) == (0.0, 1.0)                           # f = c ĵ
    @test ICFD.buoyancy_vector(Buoyancy(expansion = 2, gravity = (3, -4))) == (-6.0, 8.0)
    @test_throws ArgumentError Buoyancy(expansion = NaN)
    @test_throws ArgumentError Buoyancy(gravity = (0.0, -Inf))
    @test_throws ArgumentError Buoyancy(gravity = (0.0, -1.0, 0.0))
    @test_throws ArgumentError Buoyancy(reference = Inf)

    pb = LidDrivenCavity()
    passive = WithScalars(pb, (; T = insulated(0.1)))
    active = WithScalars(pb, (; T = insulated(0.1; buoyancy = Buoyancy()), Y = insulated(0.0)))
    @test !ICFD.has_buoyancy(pb) && !ICFD.has_buoyancy(passive) && ICFD.has_buoyancy(active)
    @test @inferred(ICFD.has_buoyancy(active))

    # MAC2 and the DGSEM apply it; MAC4 refuses the scalars first, and a discretization that
    # transports scalars without applying buoyancy says which method it lacks.
    @test ICFD.supports_buoyancy(MAC2(8), active) && ICFD.supports_buoyancy(DGSEM(2, 3), active)
    @test !ICFD.supports_buoyancy(MAC4(8), active)
    @test_throws "does not transport scalars" simulate(active, MAC4(8), RK3CN(); tend = 0.01)
    @test ICFD.check_scalars(PassiveOnly(), passive) === nothing
    @test_throws "supports_buoyancy" ICFD.check_scalars(PassiveOnly(), active)
    @test_throws "add_buoyancy!" ICFD.add_buoyancy!((), PassiveOnly(), nothing, nothing, active, 0.0)
end

@testset "the buoyant problems" begin
    pb = DifferentiallyHeatedCavity(Ra = 1e5, Pr = 0.71, H = 8)
    T = ICFD.scalars(pb).T
    @test ICFD.domain(pb) == (1.0, 8.0) && ICFD.has_cavity_walls(pb) && ICFD.lid_speed(pb, 1.0) == 0.0
    @test ICFD.viscosity(pb) == sqrt(0.71 / 1e5) && T.diffusivity == 1 / sqrt(1e5 * 0.71)
    @test T.bcs.west.value(0.3, 1.0) == 0.5 && T.bcs.east.value(0.3, 1.0) == -0.5
    @test T.bcs.south isa Neumann && T.bcs.north isa Neumann && T.buoyancy == Buoyancy()
    # the velocity scale grows with the height: the layers on the walls accelerate over it
    @test ICFD.velocity_scale(pb) ≈ 1.4 && ICFD.velocity_scale(DifferentiallyHeatedCavity()) == 0.35
    @test_throws ArgumentError DifferentiallyHeatedCavity(Ra = -1.0)
    @test_throws ArgumentError DifferentiallyHeatedCavity(H = Inf)
    # conducting ends: the floor and the ceiling fall linearly from the hot wall to the cold one
    T = ICFD.scalars(DifferentiallyHeatedCavity(H = 4.0, ends = :conducting)).T
    @test T.bcs.south isa Dirichlet && T.bcs.north isa Dirichlet && T.bcs.west.value(0.3, 1.0) == 0.5
    @test T.bcs.south.value(0.0, 0.0) == 0.5 && T.bcs.north.value(1.0, 2.0) == -0.5 && T.bcs.south.value(0.25, 0.0) == 0.25
    @test ICFD.scalars(DifferentiallyHeatedCavity(ends = :insulated)).T.bcs.north isa Neumann
    @test_throws ArgumentError DifferentiallyHeatedCavity(ends = :adiabatic)

    rb = RayleighBenard(Ra = 2000, L = 2.0, periodic = true, perturbation = 0.1)
    T = ICFD.scalars(rb).T
    @test ICFD.domain(rb) == (2.0, 1.0) && ICFD.boundary_conditions(rb).east isa Periodic && T.bcs.west isa Periodic
    @test T.bcs.south.value(0.0, 0.0) == 0.5 && T.bcs.north.value(0.0, 0.0) == -0.5
    @test T.initial(0.5, 0.25) ≈ 0.25 + 0.1 * cos(π / 2) * sin(π / 4)
    box = RayleighBenard(Ra = 2000, perturbation = 0.1)
    @test ICFD.has_cavity_walls(box) && ICFD.scalars(box).T.bcs.east isa Neumann
    @test ICFD.scalars(box).T.initial(0.0, 0.5) ≈ 0.1                      # warmest at the west wall
    @test_throws ArgumentError RayleighBenard(Pr = 0.0)
    @test_throws ArgumentError RayleighBenard(perturbation = NaN)
end

# The force at a face is the mean of the two cells either side, exact for a linear scalar: so it
# must be exact at every unknown face, the ghosts standing in beyond each kind of side.
@testset "MAC2's buoyancy at the faces is exact for a linear scalar" begin
    Lx, Ly, Nx, Ny = 1.5, 1.0, 6, 4
    b = Buoyancy(expansion = 2.0, gravity = (0.6, -0.8), reference = 0.3)
    bx, by = ICFD.buoyancy_vector(b)
    ends(kind) = kind === :periodic ? ICFD.Wrapped() : kind === :open ? ICFD.Open() : ICFD.Closed()
    # (kinds of the west/east, south/north sides; the scalar's linear field, constant along the
    # periodic directions)
    for (we, sn) in (((:closed, :closed), (:closed, :closed)), ((:closed, :open), (:closed, :closed)),
                     ((:periodic, :periodic), (:closed, :closed)), ((:closed, :closed), (:periodic, :periodic)),
                     ((:closed, :open), (:periodic, :periodic)))
        gx = we[1] === :periodic ? 0.0 : 0.7
        gy = sn[1] === :periodic ? 0.0 : -1.3
        c(x, y) = 0.2 + gx * x + gy * y
        g = Grid(Nx, Ny, Lx, Ly, (west = ends(we[1]), east = ends(we[2]), south = ends(sn[1]), north = ends(sn[2])))
        for (dkind, nkind) in ((:dirichlet, :dirichlet), (:neumann, :dirichlet), (:dirichlet, :neumann))
            kind(e, k) = e === :periodic ? :periodic : k
            kinds = scalar_sides(kind(sn[1], dkind), kind(we[2], nkind), kind(sn[2], nkind), kind(we[1], dkind))
            bcs = linear_bcs(kinds, 0.2, gx, gy, Lx, Ly)
            C = fill_cells!(zeros(Nx + 2, Ny + 2), g, c)
            ICFD.scalar_bc!(C, g, bcs, 0.0)
            Fu, Fv = zeros(Nx + 1, Ny + 2), zeros(Nx + 2, Ny + 1)
            ICFD.add_buoyancy!(Fu, Fv, C, g, b)
            @test maximum(abs(Fu[i, j] - bx * (c(ICFD.uface(g, i, j)...) - 0.3)) for j in 2:Ny+1, i in ICFD.u_unknowns(g)) < 1e-14
            @test maximum(abs(Fv[i, j] - by * (c(ICFD.vface(g, i, j)...) - 0.3)) for j in ICFD.v_unknowns(g), i in 2:Nx+1) < 1e-14
            # and nothing elsewhere: the known faces keep what they had
            known_u = setdiff(1:Nx+1, ICFD.u_unknowns(g))
            @test all(iszero, Fu[known_u, :]) && all(iszero, Fu[:, [1, Ny + 2]])
        end
    end
    F = (ones(3, 4), ones(4, 3))
    @test ICFD.add_buoyancy!(F[1], F[2], zeros(4, 4), Grid(2, 2), nothing) === nothing && F == (ones(3, 4), ones(4, 3))
end

@testset "wall_gradient is the discretization's own wall gradient" begin
    Lx, Ly, Nx, Ny = 1.5, 1.0, 6, 4
    g = Grid(Nx, Ny, Lx, Ly)
    pb = WithScalars(LidDrivenCavity(Lx = Lx, Ly = Ly), (; c = Scalar(diffusivity = 0.1,
                     bcs = linear_bcs(scalar_sides(:dirichlet, :neumann, :dirichlet, :dirichlet), 0.2, 0.7, -1.3, Lx, Ly))))
    st = ICFD.initial_state(MAC2(Nx, Ny), pb)
    fill_cells!(st.C.c, st.grid, (x, y) -> 0.2 + 0.7x - 1.3y)
    ICFD.scalar_bc!(st.C.c, st.grid, ICFD.scalars(pb).c.bcs, 0.0)
    # exact for a linear scalar: the outward derivatives are -gy, gx, gy and -gx
    for (side, q, n) in ((:south, 1.3, Nx), (:east, 0.7, Ny), (:north, -1.3, Nx), (:west, -0.7, Ny))
        w = wall_gradient(st, :c, side)
        @test length(w) == n && maximum(abs, w .- q) < 1e-12
    end
    @test_throws ArgumentError wall_gradient(st, :c, :top)
end

# The conduction state, θ = 1/2 − y at rest, is an exact steady solution at every Ra: its buoyancy
# θ(y) ĵ is a gradient, which the pressure takes up exactly, the discrete pressure gradient at each
# V face matching the face's mean of the two cells. Every scheme keeps it from the first step.
# (RK3CN once started from zero pressure, and its first implicit viscous solve smoothed the
# buoyancy near the no-slip side walls into a part the projection could not remove, 1e-3 here.)
@testset "the conduction state stays at rest" begin
    box = RayleighBenard(Ra = 1e3, perturbation = 0.0)
    periodic = RayleighBenard(Ra = 5e3, L = 2.0, periodic = true, perturbation = 0.0)
    for pb in (box, periodic), ts in (AB2(), RK3(), RK3CN())
        st = simulate(pb, MAC2(16, 8), ts; tend = 2.0).state
        g = st.grid
        @test maximum(abs, st.U) < 1e-13 && maximum(abs, st.V) < 1e-13
        @test maximum(abs(st.C.T[i, j] - (0.5 - (j - 1.5) * g.dy)) for i in 2:g.Nx+1, j in 2:g.Ny+1) < 1e-13
        @test maximum(abs((st.P[i, j+1] - st.P[i, j]) / g.dy - (0.5 - j * g.dy)) for i in 1:g.Nx, j in 1:g.Ny-1) < 1e-10
    end
end

@testset "a MAC2 step with buoyancy allocates nothing" begin
    function step_allocs(pb, d, ts)
        st, ws = ICFD.initial_state(d, pb), ICFD.workspace(d, pb, ts)
        tw = ICFD.TimeWorkspace(ICFD.velocity(st), ICFD.scalar_fields(st))
        ICFD.advance!(st, tw, ws, d, pb, ts, 1, 0.0, 1e-3)
        return @allocated ICFD.advance!(st, tw, ws, d, pb, ts, 2, 1e-3, 1e-3)
    end
    ms = ManufacturedSolution(transient = true)
    for pb in (DifferentiallyHeatedCavity(Ra = 1e4), RayleighBenard(L = 2.0, periodic = true), manufactured_buoyancy(ms)),
        ts in (RK3CN(), AB2(), RK3())
        @test step_allocs(pb, MAC2(8), ts) == 0
    end
end

# Second order through every kind of side. The buoyancy is oblique (manufactured_buoyancy's
# default), so it acts on both velocity components, and along a periodic direction too.
@testset "MAC2 is second order on coupled manufactured solutions" begin
    ms, po = ManufacturedSolution(generic = true), PoiseuilleFlow(periodic = false)
    cases = ((ms, scalar_sides(:dirichlet, :neumann, :dirichlet, :neumann), n -> (n, n)),
             (po, scalar_sides(:neumann, :neumann, :dirichlet, :dirichlet), n -> (2n, n)),      # inflow west, outflow east
             (TaylorGreenVortex(periodic = true), scalar_sides(:periodic, :periodic, :periodic, :periodic), n -> (n, n)),
             (CouetteFlow(), scalar_sides(:neumann, :periodic, :dirichlet, :periodic), n -> (n, n)))
    for (pb, sides, cellcounts) in cases
        r = mms_convergence(n -> MAC2(cellcounts(n)...), (16, 32, 64); pb = manufactured_buoyancy(pb; diffusivity = 0.02, sides),
                            tend = 0.25)
        @test r.order_u[end] > 1.9 && r.order_c.c[end] > 1.9         # 1.91 to 2.01 observed
    end
    # the pressure too, at a steady state, away from inflow corners
    r = mms_convergence(n -> MAC2(n), (8, 16, 32); pb = manufactured_buoyancy(ManufacturedSolution()))
    @test r.order_u[end] > 1.9 && r.order_p[end] > 1.9 && r.order_c.c[end] > 1.9   # 1.96, 2.08 and 2.03 observed
end

# Each scheme's order in the velocity and the scalar, the scalars' only check of the time schemes.
# RK3CN's velocity needs 32 cells to show its order: 2.64 on 8 cells, 2.45 on 16, 2.06 on 32.
@testset "time schemes keep their order with buoyancy" begin
    ms = ManufacturedSolution(transient = true)
    pb = manufactured_buoyancy(ms; transient = true, sides = scalar_sides(:dirichlet, :neumann, :dirichlet, :neumann))
    for (ts, p) in ((Euler(), 1), (AB2(), 2), (RK3(), 3), (RK3CN(), 2))
        r = mms_temporal_order(MAC2(ts isa RK3CN ? 32 : 8), ts; pb)
        @test abs(r.order[end] - p) < 0.15 && abs(r.order_c.c[end] - p) < 0.15
        @test abs(r.order_p[end] - min(p, 2)) < 0.15     # the pressure: 1.05, 2.00, 1.99 and 2.00 observed
    end
end

# --- The DGSEM --------------------------------------------------------------------------------
# Where its scalars are, at the velocity nodes: no averaging, so the force is exact for any scalar.
@testset "the DGSEM's buoyancy is exact at its nodes" begin
    b = Buoyancy(expansion = 2.0, gravity = (0.6, -0.8), reference = 0.3)
    bx, by = ICFD.buoyancy_vector(b)
    pb = WithScalars(LidDrivenCavity(Lx = 1.5), (; T = insulated(0.1; buoyancy = b), Y = insulated(0.1)))
    d = DGSEM(3, 2, 3)
    st, ws = ICFD.initial_state(d, pb), ICFD.workspace(d, pb, RK3CN())
    rng = MersenneTwister(4)
    st.C.T .= randn(rng, size(st.C.T))
    st.C.Y .= randn(rng, size(st.C.Y))
    F = (ones(size(st.U)), ones(size(st.V)))
    ICFD.add_buoyancy!(F, d, ws, st, pb, 0.0)
    @test F[1] == 1 .+ bx .* (st.C.T .- 0.3) && F[2] == 1 .+ by .* (st.C.T .- 0.3)    # Y, passive, adds nothing
    @test allocs(ICFD.add_buoyancy!, F, d, ws, st, pb, 0.0) == 0
end

# The flux through each wall that the scalar's Laplacian takes: exact for a linear scalar on each
# kind of wall, a Neumann side's data, and on every mesh and under every pair of conditions, the
# total through the sides that are not periodic is what the Laplacian takes from the scalar, so
# that at a steady state the fluxes balance.
@testset "wall_gradient is the DGSEM's own wall flux" begin
    for (Kx, Ky, p, Lx, Ly) in DG_MESHES
        gx, gy = 0.7, -1.3
        for kinds in WALL_KINDS
            pb, d, st, ws = dg_scalar_setup(walled(kinds), linear_bcs(kinds, 0.2, gx, gy, Lx, Ly), Kx, Ky, p, Lx, Ly,
                                            MersenneTwister(1))
            st.C.c .= at_nodes(st, (x, y) -> 0.2 + gx * x + gy * y)
            ICFD.apply_scalar_bc!(d, ws, st, pb, 0.0)
            for (side, q, n) in ((:south, -gy, st.mesh.x.N), (:east, gx, st.mesh.y.N), (:north, gy, st.mesh.x.N),
                                 (:west, -gx, st.mesh.y.N))
                w = wall_gradient(st, :c, side)
                @test length(w) == n && maximum(abs, w .- q) < 1e-11
            end
        end
        for (k, kinds) in enumerate(ALL_KINDS)
            pb, d, st, ws = dg_scalar_setup(walled(kinds), varying_bcs(kinds), Kx, Ky, p, Lx, Ly, MersenneTwister(k))
            st.C.c .= randn(MersenneTwister(k), size(st.C.c))
            L = map(similar, st.C)
            ICFD.scalar_laplacian!(L, d, ws, st, pb, 0.3)            # leaves the side data at 0.3
            m, total = st.mesh, 0.0
            for side in (:south, :east, :north, :west)
                if kinds[side] === :periodic
                    @test_throws ArgumentError wall_gradient(st, :c, side)
                    continue
                end
                w = wall_gradient(st, :c, side)
                kinds[side] === :neumann && @test w == getfield(st.cs.c, side) && w !== getfield(st.cs.c, side)
                total += sum((side === :south || side === :north ? m.x.ω : m.y.ω) .* w)
            end
            @test total ≈ weighted_sum(m, L.c) rtol = 1e-12 atol = 1e-12
        end
    end
    pb, d, st, ws = dg_scalar_setup(walled(INSULATED), INSULATED, 2, 2, 3, 1.0, 1.0, MersenneTwister(1))
    @test_throws ArgumentError wall_gradient(st, :c, :top)
end

# As on MAC2: the conduction state's buoyancy is a gradient, which the pressure (of degree p - 1,
# quadratic here) takes up exactly; every scheme keeps it at rest from the first step.
@testset "the conduction state stays at rest on the DGSEM" begin
    box = RayleighBenard(Ra = 1e3, perturbation = 0.0)
    periodic = RayleighBenard(Ra = 5e3, L = 2.0, periodic = true, perturbation = 0.0)
    for pb in (box, periodic), ts in (AB2(), RK3(), RK3CN())
        st = simulate(pb, DGSEM(4, 2, 3), ts; tend = 2.0).state
        m = st.mesh
        @test maximum(abs, st.U) < 1e-13 && maximum(abs, st.V) < 1e-13
        @test maximum(abs(st.C.T[I, J] - (0.5 - ICFD.nodexy(m, I, J)[2])) for I in axes(st.C.T, 1), J in axes(st.C.T, 2)) < 1e-13
        p(I, J) = (y = ICFD.pressure_nodexy(m, I, J)[2]; y / 2 - y^2 / 2)              # ∂p/∂y = θ, up to a constant
        @test maximum(abs((st.P[I, J] - st.P[1, 1]) - (p(I, J) - p(1, 1))) for I in axes(st.P, 1), J in axes(st.P, 2)) < 1e-12
    end
end

# Every problem under RK3CN and the other schemes on the last, as in test_boundary_conditions.jl.
@testset "a DGSEM step with buoyancy allocates nothing" begin
    function step_allocs(pb, d, ts)
        st, ws = ICFD.initial_state(d, pb), ICFD.workspace(d, pb, ts)
        tw = ICFD.TimeWorkspace(ICFD.velocity(st), ICFD.scalar_fields(st))
        ICFD.advance!(st, tw, ws, d, pb, ts, 1, 0.0, 1e-3)
        return @allocated ICFD.advance!(st, tw, ws, d, pb, ts, 2, 1e-3, 1e-3)
    end
    coupled = manufactured_buoyancy(ManufacturedSolution(transient = true))
    for (pb, d) in ((DifferentiallyHeatedCavity(Ra = 1e4), DGSEM(3, 3)), (RayleighBenard(), DGSEM(4, 2, 3)),
                    (RayleighBenard(L = 2.0, periodic = true), DGSEM(4, 2, 3)), (coupled, DGSEM(3, 3)))
        @test step_allocs(pb, d, RK3CN()) == 0
    end
    for ts in (Euler(), AB2(), RK3())
        @test step_allocs(coupled, DGSEM(3, 3), ts) == 0
    end
end

# About p + 1 at p = 3, at a steady state, through every kind of side; the buoyancy is oblique, as
# on MAC2. On Poiseuille's and Couette's flows the velocity's error is the scalar's, carried by the
# buoyancy (the DGSEM computes those flows exactly by themselves).
@testset "the DGSEM converges at p + 1 on coupled manufactured solutions" begin
    ms, po = ManufacturedSolution(), PoiseuilleFlow(periodic = false)
    cases = ((ms, scalar_sides(:dirichlet, :neumann, :dirichlet, :neumann), K -> (K, K)),
             (po, scalar_sides(:dirichlet, :neumann, :dirichlet, :dirichlet), K -> (2K, K)),   # inflow west, outflow east
             (CouetteFlow(), scalar_sides(:neumann, :periodic, :dirichlet, :periodic), K -> (K, K)))
    # observed: 3.93, 5.96 and 5.85 in the velocity, 3.98, 4.04 and 4.07 in the scalar
    for (pb, sides, elements) in cases
        r = mms_convergence(K -> DGSEM(elements(K)..., 3), (2, 4, 8); pb = manufactured_buoyancy(pb; diffusivity = 0.02, sides),
                            tol = 1e-12)
        @test r.order_u[end] > 3.4 && r.order_c.c[end] > 3.6
    end
end

# The same on the DGSEM.
@testset "time schemes keep their order with buoyancy on the DGSEM" begin
    ms = ManufacturedSolution(transient = true)
    pb = manufactured_buoyancy(ms; transient = true, sides = scalar_sides(:dirichlet, :neumann, :dirichlet, :neumann))
    # observed: 1.06, 2.00, 3.05 and 1.99 in the velocity, 1.05, 2.00, 3.04 and 2.02 in the scalar
    for (ts, q) in ((Euler(), 1), (AB2(), 2), (RK3(), 3), (RK3CN(), 2))
        r = mms_temporal_order(DGSEM(ts isa RK3CN ? 8 : 4, 3), ts; pb)
        @test abs(r.order[end] - q) < 0.15 && abs(r.order_c.c[end] - q) < 0.15
        @test abs(r.order_p[end] - min(q, 2)) < 0.15     # the pressure: 1.05, 2.01, 2.00 and 2.00 observed
    end
end
