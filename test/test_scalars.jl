# Transported scalars (src/scalars.jl, src/mac/scalar_transport.jl): their declaration and checks,
# MAC2's scalar operators one by one (ghost cells, convection, the Laplacian, the implicit diffusion
# solve), the time loop with scalars, and MAC2's convergence to manufactured scalars through each
# kind of side, in space and in time.
using Random

scalar_sides(south, east, north, west) = (; south, east, north, west)
const INSULATED = scalar_sides(Neumann(), Neumann(), Neumann(), Neumann())
insulated(κ; kw...) = Scalar(; diffusivity = κ, bcs = INSULATED, kw...)

# Data along a side, a + b s + c sin(3s + t) at the position s along it: one type for the data of
# every side, so that each operator compiles once per combination of the sides' kinds.
struct SideData
    a::Float64
    b::Float64
    c::Float64
end
SideData(a, b) = SideData(a, b, 0.0)
(f::SideData)(s, t) = f.a + f.b * s + f.c * sin(3s + t)

# A scalar's conditions from each side's kind (:dirichlet, :neumann or :periodic), the data of each
# kind given per side.
function scalar_bcs(kinds, values, slopes)
    bc(side) = kinds[side] === :periodic ? Periodic() : kinds[side] === :dirichlet ? Dirichlet(values[side]) : Neumann(slopes[side])
    return scalar_sides(bc(:south), bc(:east), bc(:north), bc(:west))
end
# Those of the linear field c0 + gx x + gy y on [0, Lx] x [0, Ly]: its values on the sides, and its
# outward normal derivatives.
linear_bcs(kinds, c0, gx, gy, Lx, Ly) =
    scalar_bcs(kinds, scalar_sides(SideData(c0, gx), SideData(c0 + gx * Lx, gy), SideData(c0 + gy * Ly, gx), SideData(c0, gy)),
               scalar_sides(SideData(-gy, 0.0), SideData(gx, 0.0), SideData(gy, 0.0), SideData(-gx, 0.0)))
# And data that vary along the sides and in time.
varying_bcs(kinds) = scalar_bcs(kinds, scalar_sides(SideData(1, 0.5, 1), SideData(0, -1, 2), SideData(-2, 0, 0.5), SideData(0.3, 0.2, -1)),
                                scalar_sides(SideData(0.5, 1, -1), SideData(-1, 0, 1), SideData(0, 2, 0.7), SideData(1, -0.4, 0.2)))
# The grid's ends matching a scalar's conditions: wrapped where periodic, closed elsewhere.
scalar_grid(bcs, Nx, Ny, Lx, Ly) =
    Grid(Nx, Ny, Lx, Ly, map(bc -> bc isa Periodic ? IncompressibleCFD.Wrapped() : IncompressibleCFD.Closed(),
                             (west = bcs.west, east = bcs.east, south = bcs.south, north = bcs.north)))
fill_cells!(C, g, f) = (for j in 2:g.Ny+1, i in 2:g.Nx+1; C[i, j] = f(IncompressibleCFD.centre(g, i, j)...); end; C)
cells(C) = C[2:end-1, 2:end-1]
# The ghosts beyond the four sides (not the corners, which no stencil reads).
ghost_cells(Nx, Ny) = [[(1, j) for j in 2:Ny+1]; [(Nx + 2, j) for j in 2:Ny+1]; [(i, 1) for i in 2:Nx+1]; [(i, Ny + 2) for i in 2:Nx+1]]

const WALL_KINDS = vec([scalar_sides(s, e, n, w) for s in (:dirichlet, :neumann), e in (:dirichlet, :neumann),
                                                     n in (:dirichlet, :neumann), w in (:dirichlet, :neumann)])
const PAIRS = ((:dirichlet, :dirichlet), (:dirichlet, :neumann), (:neumann, :dirichlet), (:neumann, :neumann),
               (:periodic, :periodic))
const ALL_KINDS = vec([scalar_sides(s, e, n, w) for (w, e) in PAIRS, (s, n) in PAIRS])

@testset "scalars are declared per problem and checked" begin
    pb = LidDrivenCavity()
    @test IncompressibleCFD.scalars(pb) == (;) && !IncompressibleCFD.has_scalars(pb)
    @test_throws ArgumentError Scalar(diffusivity = -1.0, bcs = INSULATED)
    @test_throws ArgumentError Scalar(diffusivity = Inf, bcs = INSULATED)
    @test_throws ArgumentError Scalar(diffusivity = NaN, bcs = INSULATED)
    @test Dirichlet(2).value(0.3, 1.0) === 2.0
    @test Neumann().derivative(0.3, 1.0) === 0.0 && Neumann(-1.5).derivative(0.0, 0.0) === -1.5

    w = WithScalars(pb, (; T = insulated(0.1), Y = insulated(0.0)))
    @test IncompressibleCFD.has_scalars(w) && IncompressibleCFD.diffusivities(w) == (T = 0.1, Y = 0.0)
    for f in (:domain, :viscosity, :velocity_scale, :boundary_conditions, :has_forcing, :has_initial_velocity,
              :has_exact_solution, :ramp_time, :has_cavity_walls)
        @test getfield(IncompressibleCFD, f)(w) == getfield(IncompressibleCFD, f)(pb)
    end
    @test IncompressibleCFD.lid_speed(w, 0.3) == IncompressibleCFD.lid_speed(pb, 0.3)

    run(sc; p = pb, d = MAC2(8)) = simulate(WithScalars(p, sc), d, RK3CN(); tend = 0.01)
    @test_throws "NamedTuple of Scalar" run((; T = 1.0))
    @test_throws "south, east, north and west" run((; T = Scalar(diffusivity = 0.1, bcs = (south = Neumann(), north = Neumann()))))
    @test_throws "Dirichlet, Neumann or Periodic" run((; T = Scalar(diffusivity = 0.1, bcs = scalar_sides(Neumann(), NoSlip(), Neumann(), Neumann()))))
    @test_throws "periodic on the sides where the flow is" run((; T = Scalar(diffusivity = 0.1, bcs = scalar_sides(Neumann(), Periodic(), Neumann(), Periodic()))))
    @test_throws "periodic on the sides where the flow is" run((; T = insulated(0.1)); p = TaylorGreenVortex(periodic = true))
    # Only MAC2 transports them; MAC4 and the DGSEM say so before anything runs.
    @test_throws "does not transport scalars" run((; T = insulated(0.1)); d = MAC4(8))
    @test_throws "does not transport scalars" run((; T = insulated(0.1)); d = DGSEM(2, 2))
    @test MAC2(8; scheme = VanLeer()).scalar_scheme === VanLeer() && MAC2(8; scalar_scheme = Koren()).scheme === Central()

    ms = ManufacturedSolution()
    @test_throws "has no exact solution" manufactured_scalar(pb)
    @test_throws ArgumentError manufactured_scalar(ms; sides = scalar_sides(:periodic, :dirichlet, :dirichlet, :dirichlet))
    @test_throws ArgumentError manufactured_scalar(ms; sides = scalar_sides(:robin, :dirichlet, :dirichlet, :dirichlet))
    @test_throws ArgumentError manufactured_scalar(ms; sides = (south = :dirichlet,))
    @test_throws ArgumentError manufactured_scalar(TaylorGreenVortex(periodic = true); sides = scalar_sides(:dirichlet, :periodic, :periodic, :periodic))
end

# The manufactured scalar's derivatives, its sides' data and its source, against differences.
@testset "a manufactured scalar's data are its own" begin
    pb = ManufacturedSolution(generic = true, transient = true, Lx = 1.5)
    κ = 0.07
    s = manufactured_scalar(pb; diffusivity = κ, transient = true,
                            sides = scalar_sides(:dirichlet, :neumann, :neumann, :dirichlet))
    m = IncompressibleCFD.ManufacturedField(1.5, 1.0, 0.5, 0.3, true)
    c(x, y, t) = s.exact(x, y, t)
    h = 1e-4
    for (x, y, t) in ((0.3, 0.7, 0.2), (1.1, 0.05, 1.3), (0.0, 1.0, 0.6))
        q, qt, qx, qy, lap = m(x, y, t)
        @test q ≈ c(x, y, t)
        @test qt ≈ (c(x, y, t + h) - c(x, y, t - h)) / 2h rtol = 1e-6
        @test qx ≈ (c(x + h, y, t) - c(x - h, y, t)) / 2h rtol = 1e-6
        @test qy ≈ (c(x, y + h, t) - c(x, y - h, t)) / 2h rtol = 1e-6
        @test lap ≈ (c(x + h, y, t) + c(x - h, y, t) + c(x, y + h, t) + c(x, y - h, t) - 4c(x, y, t)) / h^2 rtol = 1e-4
        u, v = IncompressibleCFD.exact_solution(pb, x, y, t)
        @test s.source(x, y, t) ≈ qt + u * qx + v * qy - κ * lap
    end
    @test s.initial(0.4, 0.9) == c(0.4, 0.9, 0.0)
    t = 0.8
    @test s.bcs.south.value(0.3, t) ≈ c(0.3, 0.0, t) && s.bcs.west.value(0.6, t) ≈ c(0.0, 0.6, t)
    @test s.bcs.east.derivative(0.6, t) ≈ m(1.5, 0.6, t)[3]           # outward: +x on the east
    @test s.bcs.north.derivative(0.3, t) ≈ m(0.3, 1.0, t)[4]          # and +y on the north
    w = manufactured_scalar(pb; sides = scalar_sides(:neumann, :dirichlet, :dirichlet, :neumann))
    @test w.bcs.south.derivative(0.3, 0.0) ≈ -m(0.3, 0.0, 0.0)[4] && w.bcs.west.derivative(0.6, 0.0) ≈ -m(0.0, 0.6, 0.0)[3]
end

# Linear fields are reproduced by every condition's ghost, quadratic ones by Neumann's, so the
# five-point Laplacian is exact on them; periodic ghosts are copies.
@testset "MAC2's scalar ghosts carry each side's condition" begin
    Lx, Ly, Nx, Ny = 1.5, 1.0, 6, 4
    lin(x, y) = 1 + 0.3x - 0.7y
    quad(x, y) = x^2 - 2x * y + 3y^2 + 0.5x            # ∇quad = (2x - 2y + 0.5, -2x + 6y), ∇²quad = 8
    for kinds in WALL_KINDS
        bcs = linear_bcs(kinds, 1.0, 0.3, -0.7, Lx, Ly)
        g = scalar_grid(bcs, Nx, Ny, Lx, Ly)
        C = fill_cells!(zeros(Nx + 2, Ny + 2), g, lin)
        IncompressibleCFD.scalar_bc!(C, g, bcs, 0.0)
        @test all(((i, j),) -> C[i, j] ≈ lin(IncompressibleCFD.centre(g, i, j)...), ghost_cells(Nx, Ny))
        L = zeros(Nx + 2, Ny + 2)
        IncompressibleCFD.scalar_laplacian!(L, C, g)
        @test maximum(abs, cells(L)) < 1e-12
    end
    bcs = map(Neumann, scalar_sides(SideData(0, 2), SideData(2Lx + 0.5, -2), SideData(6Ly, -2), SideData(-0.5, 2)))
    g = scalar_grid(bcs, Nx, Ny, Lx, Ly)
    C = fill_cells!(zeros(Nx + 2, Ny + 2), g, quad)
    IncompressibleCFD.scalar_bc!(C, g, bcs, 0.0)
    @test all(((i, j),) -> C[i, j] ≈ quad(IncompressibleCFD.centre(g, i, j)...), ghost_cells(Nx, Ny))
    L = zeros(Nx + 2, Ny + 2)
    IncompressibleCFD.scalar_laplacian!(L, C, g)
    @test all(≈(8.0), cells(L))
    @test allocs(IncompressibleCFD.scalar_bc!, C, g, bcs, 0.0) == 0

    bcs = scalar_sides(Neumann(), Periodic(), Dirichlet(1.0), Periodic())
    g = scalar_grid(bcs, Nx, Ny, Lx, Ly)
    C = randn(MersenneTwister(1), Nx + 2, Ny + 2)
    IncompressibleCFD.scalar_bc!(C, g, bcs, 0.0)
    @test C[1, 2:Ny+1] == C[Nx+1, 2:Ny+1] && C[Nx+2, 2:Ny+1] == C[2, 2:Ny+1]
end

# A random velocity, discretely solenoidal, from a stream function ψ at the cell corners: U = ∂ψ/∂y
# and V = -∂ψ/∂x. Across a periodic side ψ grows by a constant, so that the velocity is periodic;
# with closed = true, nothing flows through the other sides, on which ψ is zero.
function solenoidal(rng, g, kinds; closed = false)
    Nx, Ny = g.Nx, g.Ny
    ψ = randn(rng, Nx + 1, Ny + 1)
    xp, yp = kinds.west === :periodic, kinds.south === :periodic
    xp && (ψ[Nx+1, :] .= ψ[1, :] .+ (closed ? 0.0 : 0.7))
    yp && (ψ[:, Ny+1] .= ψ[:, 1] .- (closed ? 0.0 : 0.4))
    closed && !xp && (ψ[1, :] .= 0; ψ[Nx+1, :] .= 0)
    closed && !yp && (ψ[:, 1] .= 0; ψ[:, Ny+1] .= 0)
    U, V = zeros(Nx + 1, Ny + 2), zeros(Nx + 2, Ny + 1)
    for j in 2:Ny+1, f in 1:Nx+1
        U[f, j] = (ψ[f, j] - ψ[f, j-1]) / g.dy
    end
    for f in 1:Ny+1, i in 2:Nx+1
        V[i, f] = -(ψ[i, f] - ψ[i-1, f]) / g.dx
    end
    return U, V
end

# The fluxes through the faces: a uniform scalar is not convected, whatever the velocity; with a
# solenoidal velocity a face between two cells gives both the same flux, so that only the sides'
# fluxes remain, each carrying the side's own value of the scalar; and the limiters, which take the
# ghosts as their far neighbours, are exact on linear fields as central differences are.
@testset "MAC2's scalar convection is conservative and consistent" begin
    rng = MersenneTwister(7)
    Lx, Ly, Nx, Ny, t = 1.5, 1.0, 8, 6, 0.3
    # The net flux out through the sides that are not periodic: the value on a Dirichlet side,
    # c + h q / 2 on a Neumann one (c the cell next to it, h its size across the side).
    side_value(bc::Dirichlet, c, h, s) = bc.value(s, t)
    side_value(bc::Neumann, c, h, s) = c + h / 2 * bc.derivative(s, t)
    function outflow(C, U, V, g, bcs)
        f = 0.0
        for j in 2:Ny+1
            y = (j - 1.5) * g.dy
            bcs.east isa Periodic || (f += g.dy * U[Nx+1, j] * side_value(bcs.east, C[Nx+1, j], g.dx, y))
            bcs.west isa Periodic || (f -= g.dy * U[1, j] * side_value(bcs.west, C[2, j], g.dx, y))
        end
        for i in 2:Nx+1
            x = (i - 1.5) * g.dx
            bcs.north isa Periodic || (f += g.dx * V[i, Ny+1] * side_value(bcs.north, C[i, Ny+1], g.dy, x))
            bcs.south isa Periodic || (f -= g.dx * V[i, 1] * side_value(bcs.south, C[i, 2], g.dy, x))
        end
        return f
    end
    # Central and van Leer under every combination of sides, the other schemes under one.
    cases = [[(kinds, s) for kinds in ALL_KINDS for s in (Central(), VanLeer())];
             [(scalar_sides(:neumann, :periodic, :dirichlet, :periodic), s) for s in (Blend(0.4), Koren(), Minmod(), Superbee(), MC())]]
    for (kinds, s) in cases
        bcs = varying_bcs(kinds)
        g = scalar_grid(bcs, Nx, Ny, Lx, Ly)
        K = zeros(Nx + 2, Ny + 2)
        IncompressibleCFD.scalar_convection!(K, ones(Nx + 2, Ny + 2), randn(rng, Nx + 1, Ny + 2), randn(rng, Nx + 2, Ny + 1),
                                             g, linear_bcs(kinds, 1.0, 0.0, 0.0, Lx, Ly), s, t)
        @test maximum(abs, cells(K)) < 1e-12
        C = randn(rng, Nx + 2, Ny + 2)
        IncompressibleCFD.scalar_bc!(C, g, bcs, t)
        U, V = solenoidal(rng, g, kinds)
        IncompressibleCFD.scalar_convection!(K, C, U, V, g, bcs, s, t)
        @test sum(cells(K)) * g.dx * g.dy ≈ outflow(C, U, V, g, bcs) atol = 1e-12
        U, V = solenoidal(rng, g, kinds; closed = true)
        IncompressibleCFD.scalar_convection!(K, C, U, V, g, bcs, s, t)
        @test abs(sum(cells(K))) < 1e-12 * sum(abs, cells(K))
        @test allocs(IncompressibleCFD.scalar_convection!, K, C, U, V, g, bcs, s, t) == 0
        # A uniform flow carrying a linear field (not periodic, nor reproduced by Blend's upwinding).
        (any(==(:periodic), kinds) || s isa Blend) && continue
        bcs = linear_bcs(kinds, 2.0, -0.4, 0.9, Lx, Ly)
        C = fill_cells!(zeros(Nx + 2, Ny + 2), g, (x, y) -> 2 - 0.4x + 0.9y)
        IncompressibleCFD.scalar_bc!(C, g, bcs, t)
        IncompressibleCFD.scalar_convection!(K, C, fill(0.7, Nx + 1, Ny + 2), fill(-1.3, Nx + 2, Ny + 1), g, bcs, s, t)
        @test all(≈(0.7 * -0.4 + -1.3 * 0.9), cells(K))
    end
    # Every limiter is exact on a linear field, its far neighbours at the sides being ghosts.
    kinds = scalar_sides(:dirichlet, :neumann, :neumann, :dirichlet)
    bcs = linear_bcs(kinds, 2.0, -0.4, 0.9, Lx, Ly)
    g = scalar_grid(bcs, Nx, Ny, Lx, Ly)
    C, K = fill_cells!(zeros(Nx + 2, Ny + 2), g, (x, y) -> 2 - 0.4x + 0.9y), zeros(Nx + 2, Ny + 2)
    IncompressibleCFD.scalar_bc!(C, g, bcs, t)
    for s in (Koren(), Minmod(), Superbee(), MC())
        IncompressibleCFD.scalar_convection!(K, C, fill(-0.7, Nx + 1, Ny + 2), fill(1.3, Nx + 2, Ny + 1), g, bcs, s, t)
        @test all(≈(-0.7 * -0.4 + 1.3 * 0.9), cells(K))
    end
end

@testset "MAC2's implicit scalar diffusion inverts I - cL under every pair of conditions" begin
    rng = MersenneTwister(3)
    Lx, Ly, Nx, Ny, c, t = 1.5, 1.0, 8, 6, 0.013, 0.4
    for kinds in ALL_KINDS
        bcs = varying_bcs(kinds)
        g = scalar_grid(bcs, Nx, Ny, Lx, Ly)
        C, L = randn(rng, Nx + 2, Ny + 2), zeros(Nx + 2, Ny + 2)
        IncompressibleCFD.scalar_bc!(C, g, bcs, t)
        IncompressibleCFD.scalar_laplacian!(L, C, g)
        X = C .- c .* L
        fd, R = IncompressibleCFD.scalar_fastdiag(g, bcs), zeros(Nx, Ny)
        IncompressibleCFD.scalar_implicit!(X, fd, R, g, bcs, c, t)
        @test cells(X) ≈ cells(C)
        @test allocs(IncompressibleCFD.scalar_implicit!, X, fd, R, g, bcs, c, t) == 0
    end
end

# The scalars are passive: they leave the flow as it was, bit for bit.
@testset "scalars leave the flow alone" begin
    for (pb, d) in ((LidDrivenCavity(Re = 400.0), MAC2(16; scheme = VanLeer())), (TaylorGreenVortex(periodic = true), MAC2(16)),
                    (BackwardFacingStep(L = 2.0), MAC2(16, 8))), ts in (AB2(), RK3(), RK3CN())
        bcs = map(bc -> bc isa Periodic ? Periodic() : Neumann(), IncompressibleCFD.boundary_conditions(pb))
        sc = (; T = Scalar(; diffusivity = 0.05, bcs, initial = (x, y) -> sin(2x) * cos(3y)))
        a = simulate(pb, d, ts; dt = 5e-4, tend = 0.02).state
        b = simulate(WithScalars(pb, sc), d, ts; dt = 5e-4, tend = 0.02).state
        @test a.U == b.U && a.V == b.V && a.P == b.P
    end
end

@testset "a MAC2 step with scalars allocates nothing" begin
    function step_allocs(pb, d, ts)
        st, ws = IncompressibleCFD.initial_state(d, pb), IncompressibleCFD.workspace(d, pb, ts)
        tw = IncompressibleCFD.TimeWorkspace(IncompressibleCFD.velocity(st), IncompressibleCFD.scalar_fields(st))
        IncompressibleCFD.advance!(st, tw, ws, d, pb, ts, 1, 0.0, 1e-3)
        return @allocated IncompressibleCFD.advance!(st, tw, ws, d, pb, ts, 2, 1e-3, 1e-3)
    end
    ms = ManufacturedSolution(transient = true)
    mixed = manufactured_scalar(ms; sides = scalar_sides(:neumann, :dirichlet, :neumann, :dirichlet))
    for pb in (WithScalars(ms, (; c = manufactured_scalar(ms), d = mixed)),
               WithScalars(BackwardFacingStep(L = 2.0), (; T = Scalar(diffusivity = 0.01,
                           bcs = scalar_sides(Neumann(0.5), Neumann(), Dirichlet(0.0), Dirichlet((s, t) -> s * (1 - s)))))),
               WithScalars(TaylorGreenVortex(periodic = true), (; T = Scalar(diffusivity = 0.02, bcs = map(_ -> Periodic(), INSULATED),
                                                                              source = (x, y, t) -> x * y * cos(t)))))
        for (scheme, ts) in ((Central(), RK3CN()), (VanLeer(), AB2()), (Koren(), RK3()))
            @test step_allocs(pb, MAC2(8; scheme), ts) == 0
        end
    end
    # Nor does simulate's loop, which keeps the scalars for the residual: more steps, the same bytes.
    pb, d = WithScalars(ms, (; c = manufactured_scalar(ms), d = mixed)), MAC2(8)
    bytes(n; kw...) = @allocated simulate(pb, d, RK3CN(); dt = 1e-3, kw..., maxit = n)
    bytes(5; tend = 5e-3); bytes(5; tol = 0.0)
    @test bytes(10; tend = 1e-2) == bytes(20; tend = 2e-2)
    @test bytes(10; tol = 0.0) == bytes(20; tol = 0.0)
end

# The step starts impulsively, its inflow entering a fluid at rest whose velocity is not solenoidal
# until the first projection.
@testset "a uniform scalar stays uniform, and insulated walls conserve it" begin
    for (pb, d) in ((LidDrivenCavity(), MAC2(16)), (BackwardFacingStep(L = 2.0), MAC2(16, 8; scheme = VanLeer())),
                    (TaylorGreenVortex(periodic = true), MAC2(16; scheme = Koren())))
        flow = IncompressibleCFD.boundary_conditions(pb)
        bcs = map(bc -> bc isa Periodic ? Periodic() : bc isa Inflow ? Dirichlet(1.0) : Neumann(), flow)
        for ts in (AB2(), RK3CN())
            s = simulate(WithScalars(pb, (; T = Scalar(; diffusivity = 0.01, bcs, initial = (x, y) -> 1.0))), d, ts; tend = 0.2)
            @test maximum(abs, cells(s.state.C.T) .- 1) < 1e-12
        end
    end
    c0(x, y) = sin(3x) * cos(2y) + x
    for ts in (AB2(), RK3(), RK3CN()), scheme in (Central(), VanLeer())
        pb = WithScalars(LidDrivenCavity(), (; T = insulated(0.02; initial = c0)))
        d = MAC2(16; scheme)
        total(st) = sum(cells(st.C.T))
        s = simulate(pb, d, ts; tend = 0.3)
        @test total(s.state) ≈ total(IncompressibleCFD.initial_state(d, pb)) rtol = 1e-12
    end
end

# The limiters, and upwinding, keep a front between 0 and 1 within those bounds (to 7e-10 observed),
# where central differences overshoot by a quarter.
@testset "TVD convection keeps a scalar within its bounds" begin
    front(x, y) = x < 0.5 ? 1.0 : 0.0
    pb = WithScalars(LidDrivenCavity(), (; T = insulated(0.0; initial = front)))
    bounds(s, ts) = extrema(cells(simulate(pb, MAC2(16; scalar_scheme = s), ts; tend = 0.5).state.C.T))
    for ts in (RK3(), RK3CN())
        for s in (Blend(1.0), VanLeer(), Koren(), Minmod(), Superbee(), MC())
            lo, hi = bounds(s, ts)
            @test lo > -1e-6 && hi < 1 + 1e-6
        end
        lo, hi = bounds(Central(), ts)
        @test lo < -0.1 && hi > 1.1
    end
end

# A flow steady from the start, carrying a scalar that is not: simulate stops when both are steady.
@testset "a steady run waits for its scalars" begin
    pb = WithScalars(PoiseuilleFlow(), (; T = Scalar(diffusivity = 0.1, bcs = scalar_sides(Dirichlet(0.0), Periodic(), Dirichlet(1.0), Periodic()))))
    s = simulate(pb, MAC2(8, 8), RK3CN(); tol = 1e-9)
    g = s.state.grid
    @test s.iters > 20 && s.residual <= 1e-9
    @test maximum(abs, [s.state.C.T[i, j] - (j - 1.5) * g.dy for i in 2:g.Nx+1, j in 2:g.Ny+1]) < 1e-8
end

@testset "the default step accounts for each scalar" begin
    pb, d = LidDrivenCavity(), MAC2(16)                    # U = 1, ν = 0.01, h = 1/16
    dt(p, ts) = IncompressibleCFD.stable_dt(d, p, ts)
    with(κ) = WithScalars(pb, (; T = insulated(κ)))
    @test dt(with(1e-4), Euler()) == 0.5 * 2e-4            # Euler with central convection: dt <= 2κ/U²
    @test dt(with(1e-4), RK3()) == dt(pb, RK3())            # which does not bind RK3
    @test dt(with(1.0), RK3()) < dt(pb, RK3())              # explicit diffusion, κ > ν: binds
    @test dt(with(1.0), RK3CN()) == dt(pb, RK3CN())         # implicit: does not
    @test dt(WithScalars(pb, (; T = insulated(0.02), Y = insulated(1e-4))), AB2()) == dt(with(1e-4), AB2())
    @test_throws "scalar diffusivities" simulate(with(0.0), d, Euler(); tend = 0.1)
    @test_throws "only if a TVD limiter convects it" simulate(with(0.0), d, AB2(); tend = 0.1)
    @test dt(with(0.0), RK3()) == dt(pb, RK3())
    # A TVD limiter needs no diffusion, so with one Euler and AB2 take the velocity's step, unless
    # the scalar's diffusion binds; at that step the limiter keeps the scalar within its bounds
    # (from 1/32 to 31/32 here), which central differences overshoot (to -0.059 and -0.040).
    tvd = MAC2(16; scalar_scheme = VanLeer())
    for ts in (Euler(), AB2())
        @test IncompressibleCFD.stable_dt(tvd, with(0.0), ts) == IncompressibleCFD.stable_dt(tvd, with(1e-4), ts) == dt(pb, ts)
        @test IncompressibleCFD.stable_dt(tvd, with(1.0), ts) < dt(pb, ts)
        ramp = WithScalars(pb, (; c = Scalar(diffusivity = 0.0, bcs = INSULATED, initial = (x, y) -> x)))
        c = simulate(ramp, tvd, ts; tend = 2.0).state.C.c[2:end-1, 2:end-1]
        @test 1/32 - 1e-12 < minimum(c) && maximum(c) < 31/32 + 1e-12
    end
end

# Second order through every kind of side, the flow's velocity known exactly (examples/exact_solutions/).
@testset "MAC2 is second order on manufactured scalars through each kind of side" begin
    ms, po = ManufacturedSolution(generic = true), PoiseuilleFlow(periodic = false)
    cases = ((ms, scalar_sides(:dirichlet, :dirichlet, :dirichlet, :dirichlet), n -> (n, n)),
             (ms, scalar_sides(:neumann, :neumann, :dirichlet, :neumann), n -> (n, n)),
             (po, scalar_sides(:neumann, :neumann, :dirichlet, :dirichlet), n -> (2n, n)),      # inflow west, outflow east
             (TaylorGreenVortex(periodic = true), scalar_sides(:periodic, :periodic, :periodic, :periodic), n -> (n, n)),
             (CouetteFlow(), scalar_sides(:neumann, :periodic, :dirichlet, :periodic), n -> (n, n)))
    for (pb, sides, cellcounts) in cases, scheme in (Central(), VanLeer())
        sc = manufactured_scalar(pb; diffusivity = 0.02, sides)
        r = mms_convergence(n -> MAC2(cellcounts(n)...; scheme), (16, 32, 64); pb = WithScalars(pb, (; c = sc)), tend = 0.25)
        @test r.order_c.c[end] > 1.9                        # 1.91 to 2.42 observed
    end
end

@testset "time schemes keep their order on scalars" begin
    ms = ManufacturedSolution(transient = true)
    pb = WithScalars(ms, (; c = manufactured_scalar(ms; transient = true, sides = scalar_sides(:dirichlet, :neumann, :dirichlet, :neumann))))
    for (ts, p) in ((Euler(), 1), (AB2(), 2), (RK3(), 3), (RK3CN(), 2))
        r = mms_temporal_order(MAC2(8), ts; pb)
        @test abs(r.order_c.c[end] - p) < 0.15                # 1.05, 2.00, 3.05 and 2.04 observed
    end
end
