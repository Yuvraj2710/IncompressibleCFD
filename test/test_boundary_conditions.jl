# Boundary conditions per side (src/boundary_conditions.jl): the cavity's walls by default, each
# discretization refusing the conditions it does not impose, and MAC2's and the DGSEM's walls,
# periodic sides, inflow and outflow, operator by operator and against manufactured solutions. The
# flows with exact solutions are checked here to solve Navier–Stokes and meet their sides'
# conditions; the convergence to them is checked in examples/exact_solutions/.
using Random

# The problem pb with the boundary conditions bcs in place of its own.
struct WithBCs{P<:Problem, B} <: Problem
    pb::P
    bcs::B
end
for f in (:domain, :viscosity, :velocity_scale, :has_forcing, :has_initial_velocity, :has_exact_solution, :ramp_time)
    @eval IncompressibleCFD.$f(w::WithBCs) = IncompressibleCFD.$f(w.pb)
end
IncompressibleCFD.lid_speed(w::WithBCs, t) = IncompressibleCFD.lid_speed(w.pb, t)
IncompressibleCFD.forcing(w::WithBCs, x, y, t) = IncompressibleCFD.forcing(w.pb, x, y, t)
IncompressibleCFD.initial_velocity(w::WithBCs, x, y) = IncompressibleCFD.initial_velocity(w.pb, x, y)
IncompressibleCFD.exact_solution(w::WithBCs, x, y, t) = IncompressibleCFD.exact_solution(w.pb, x, y, t)
IncompressibleCFD.boundary_conditions(w::WithBCs) = w.bcs

sides(south, east, north, west) = (; south, east, north, west)
const FREE = sides(FreeSlip(), FreeSlip(), FreeSlip(), FreeSlip())
const PERIODIC = sides(Periodic(), Periodic(), Periodic(), Periodic())
sliding(a) = NoSlip((s, t) -> a * (1 + s^2) * sin(1 + t))       # varies along the wall and in time
inflow(a) = Inflow((s, t) -> (a * (1 + s) * cos(t), a * (2 - s^2) * sin(1 + t)))
exact(pb, side) = IncompressibleCFD.exact_inflow(pb, side)
grid_for(bcs, Nx, Ny, Lx, Ly) = Grid(Nx, Ny, Lx, Ly, IncompressibleCFD.grid_ends(bcs))
random_state(Nx, Ny, rng) = (randn(rng, Nx + 1, Ny + 2), randn(rng, Nx + 2, Ny + 1))

# Every kind of side, in different places and combinations.
const MIXED = (
    sides(sliding(1.0), sliding(-2.0), sliding(3.0), sliding(0.5)), FREE, PERIODIC,
    sides(sliding(1.0), Periodic(), FreeSlip(), Periodic()),
    sides(inflow(0.7), Periodic(), Outflow(), Periodic()),
    sides(Periodic(), Outflow(), Periodic(), inflow(-0.4)),
    sides(sliding(1.0), Outflow(), FreeSlip(), inflow(0.7)),
    sides(Outflow(), Outflow(), Outflow(), Outflow()),
    sides(inflow(1.0), inflow(-0.4), inflow(0.6), inflow(0.2)),
    sides(Outflow(), Periodic(), inflow(0.5), Periodic()))

# The same conditions after exchanging x and y: west becomes south and north east, and an inflow's
# velocity (u, v) becomes (v, u).
swap(bc) = bc
swap(bc::Inflow) = Inflow((s, t) -> reverse(bc.velocity(s, t)))
transposed(bcs) = sides(swap(bcs.west), swap(bcs.north), swap(bcs.east), swap(bcs.south))

# No-slip walls sliding at the vortex's own tangential velocity, which varies along each wall and
# decays in time.
function sliding_walls(pb::TaylorGreenVortex)
    L, q = pb.L, (x, y, t) -> IncompressibleCFD.exact_solution(pb, x, y, t)
    return sides(NoSlip((x, t) -> q(x, 0.0, t)[1]), NoSlip((y, t) -> q(L, y, t)[2]),
                 NoSlip((x, t) -> q(x, L, t)[1]), NoSlip((y, t) -> q(0.0, y, t)[2]))
end

@testset "the cavity's walls are every problem's default" begin
    pb = LidDrivenCavity(ulid = 2.0, tramp = 1.0)
    bcs = IncompressibleCFD.boundary_conditions(pb)
    @test all(bc -> bc isa NoSlip, bcs)
    for t in (0.0, 0.5, 2.0), s in (0.0, 0.3, 1.0)
        @test bcs.north.wall_velocity(s, t) == IncompressibleCFD.lid_speed(pb, t)
        @test bcs.south.wall_velocity(s, t) == bcs.east.wall_velocity(s, t) == bcs.west.wall_velocity(s, t) == 0
    end
    @test IncompressibleCFD.has_cavity_walls(pb) && IncompressibleCFD.has_cavity_walls(ManufacturedSolution())
    @test !IncompressibleCFD.has_cavity_walls(WithBCs(pb, FREE))
    @test !IncompressibleCFD.has_cavity_walls(WithBCs(pb, sides(NoSlip(0.5), NoSlip(), NoSlip(), NoSlip())))
    # built once per step by MAC2's apply_bc!, so it must not allocate
    d = MAC2(8)
    st = IncompressibleCFD.initial_state(d, pb)
    for p in (pb, WithBCs(pb, sides(sliding(1.0), FreeSlip(), sliding(2.0), FreeSlip())))
        @test allocs(IncompressibleCFD.apply_bc!, d, st, p, 0.3) == 0
    end
end

@testset "a discretization refuses the boundary conditions it does not impose" begin
    mms = ManufacturedSolution()
    for pb in (WithBCs(mms, sides(NoSlip(0.5), NoSlip(), NoSlip(), NoSlip())), WithBCs(mms, FREE), WithBCs(mms, PERIODIC))
        @test occursin("MAC4 does not impose the boundary conditions of WithBCs", errmsg(() -> simulate(pb, MAC4(8))))
        @test occursin("MAC4 does not impose", errmsg(() -> IncompressibleCFD.workspace(MAC4(8), pb, RK3CN())))
    end
    @test all(bcs -> IncompressibleCFD.supports_boundary_conditions(DGSEM(2, 2), WithBCs(mms, bcs)), MIXED)   # the DGSEM imposes every one
    # MAC2 imposes every condition, but its conjugate-gradient solver only those that keep every
    # normal face known
    for bc in (NoSlip(0.5), FreeSlip(), Periodic(), Inflow((s, t) -> (1.0, 0.0)), Outflow())
        pb = WithBCs(mms, sides(NoSlip(), bc, NoSlip(), bc))
        @test IncompressibleCFD.supports_boundary_conditions(MAC2(8), pb)
        @test IncompressibleCFD.supports_boundary_conditions(MAC2(8, psolver = :cg), pb) == !(bc isa Union{Periodic, Outflow})
    end
    @test occursin("MAC2 and the DGSEM impose every condition, but MAC2 with psolver = :cg only walls and inflow",
                   errmsg(() -> simulate(WithBCs(mms, sides(NoSlip(), Outflow(), NoSlip(), NoSlip())), MAC2(8, psolver = :cg))))
    for d in (MAC2(8), DGSEM(2, 2))
        malformed(bcs) = errmsg(() -> simulate(WithBCs(mms, bcs), d))
        @test occursin("on both west and east", malformed(sides(NoSlip(), Periodic(), NoSlip(), NoSlip())))
        @test occursin("on both south and north", malformed(sides(NoSlip(), NoSlip(), Periodic(), NoSlip())))
        @test occursin("NamedTuple of the sides", malformed((south = NoSlip(), north = NoSlip())))
        @test occursin("east is Float64", malformed(sides(NoSlip(), 0.0, NoSlip(), NoSlip())))
    end
end

# A no-slip wall puts the mean of the ghost and the interior value at the wall's velocity, here
# different on every side, varying along it and in time; a free-slip wall mirrors the interior
# (zero shear). Both zero the normal velocity on the wall faces.
@testset "MAC2 imposes no-slip and free-slip walls on every side" begin
    g = Grid(10, 6, 2.0, 0.6)
    Nx, Ny = g.Nx, g.Ny
    rng = MersenneTwister(4)
    walls_zero(U, V) = all(iszero, U[[1, Nx + 1], 2:Ny+1]) && all(iszero, V[2:Nx+1, [1, Ny + 1]])   # corners unused
    moving = sides(sliding(1.0), sliding(-2.0), sliding(3.0), sliding(0.5))
    t = 0.7
    U, V = random_state(Nx, Ny, rng)
    IncompressibleCFD.apply_bc!(U, V, g, moving, t)
    @test walls_zero(U, V)
    xu, yv = (1:Nx-1) .* g.dx, (1:Ny-1) .* g.dy                       # interior U and V faces
    @test (U[2:Nx, 1] .+ U[2:Nx, 2]) ./ 2 ≈ moving.south.wall_velocity.(xu, t)
    @test (U[2:Nx, Ny+2] .+ U[2:Nx, Ny+1]) ./ 2 ≈ moving.north.wall_velocity.(xu, t)
    @test (V[1, 2:Ny] .+ V[2, 2:Ny]) ./ 2 ≈ moving.west.wall_velocity.(yv, t)
    @test (V[Nx+2, 2:Ny] .+ V[Nx+1, 2:Ny]) ./ 2 ≈ moving.east.wall_velocity.(yv, t)
    U, V = random_state(Nx, Ny, rng)
    IncompressibleCFD.apply_bc!(U, V, g, FREE, t)
    @test walls_zero(U, V)
    @test U[2:Nx, 1] == U[2:Nx, 2] && U[2:Nx, Ny+2] == U[2:Nx, Ny+1]
    @test V[1, 2:Ny] == V[2, 2:Ny] && V[Nx+2, 2:Ny] == V[Nx+1, 2:Ny]
end

# A wrapped grid's face 1 copies face N+1, and its ghosts continue the rows periodically; an inflow
# sets the normal faces and, through the ghosts, the tangential velocity; an outflow leaves its
# normal faces alone (they are unknowns) and mirrors the tangential velocity. Each in x and in y.
@testset "MAC2 imposes periodic sides, inflow and outflow" begin
    Nx, Ny, Lx, Ly, t = 10, 6, 2.0, 0.6, 0.7
    rng = MersenneTwister(5)
    f = (s, t) -> ((1 + s) * cos(t), (2 - s^2) * sin(1 + t))
    # periodic along x, inflow on the south, outflow on the north
    bcs = sides(Inflow(f), Periodic(), Outflow(), Periodic())
    g = grid_for(bcs, Nx, Ny, Lx, Ly)
    U, V = random_state(Nx, Ny, rng)
    U0, V0 = copy(U), copy(V)
    IncompressibleCFD.apply_bc!(U, V, g, bcs, t)
    @test U[2:Nx+1, 2:Ny+1] == U0[2:Nx+1, 2:Ny+1] && V[2:Nx+1, 2:Ny+1] == V0[2:Nx+1, 2:Ny+1]   # the unknowns
    @test U[1, 2:Ny+1] == U[Nx+1, 2:Ny+1]
    @test V[1, :] == V[Nx+1, :] && V[Nx+2, :] == V[2, :]
    @test V[2:Nx+1, 1] == [f((i - 1.5) * g.dx, t)[2] for i in 2:Nx+1]
    @test (U[:, 1] .+ U[:, 2]) ./ 2 ≈ first.(f.((0:Nx) .* g.dx, t))
    @test U[:, Ny+2] == U[:, Ny+1]
    @test allocs(IncompressibleCFD.apply_bc!, U, V, g, bcs, t) == 0
    # periodic along y, inflow on the west, outflow on the east
    bcs = sides(Periodic(), Outflow(), Periodic(), Inflow(f))
    g = grid_for(bcs, Nx, Ny, Lx, Ly)
    U, V = random_state(Nx, Ny, rng)
    U0, V0 = copy(U), copy(V)
    IncompressibleCFD.apply_bc!(U, V, g, bcs, t)
    @test U[2:Nx+1, 2:Ny+1] == U0[2:Nx+1, 2:Ny+1] && V[2:Nx+1, 2:Ny+1] == V0[2:Nx+1, 2:Ny+1]
    @test V[:, 1] == V[:, Ny+1]
    @test U[:, 1] == U[:, Ny+1] && U[:, Ny+2] == U[:, 2]
    @test U[1, 2:Ny+1] == [f((j - 1.5) * g.dy, t)[1] for j in 2:Ny+1]
    @test (V[1, 2:Ny+1] .+ V[2, 2:Ny+1]) ./ 2 ≈ last.(f.((1:Ny) .* g.dy, t))
    @test V[Nx+2, :] == V[Nx+1, :]
    @test allocs(IncompressibleCFD.apply_bc!, U, V, g, bcs, t) == 0
    # past an outflow the inflow's normal row continues without normal derivative
    bcs = sides(Inflow(f), NoSlip(), NoSlip(), Outflow())
    U, V = random_state(Nx, Ny, rng)
    IncompressibleCFD.apply_bc!(U, V, grid_for(bcs, Nx, Ny, Lx, Ly), bcs, t)
    @test V[1, 1] == V[2, 1]
end

# Central differences are exact on a linear, divergence-free flow, and so must they be at an
# outflow: the faces beyond it continue linearly, so the outflow face's control volume balances mass
# as the cell inside it does (convected_u and convected_v, boundary.jl). Taken as the mirror image
# there, they lost u ∂u/∂x on the outflow faces, and at Re = 800 a checkerboard grew at the outflow
# (examples/backward_facing_step/). The limiters, second order on smooth flows, are exact there too.
@testset "convection is exact on a linear flow at an outflow" begin
    Nx, Ny, Lx, Ly = 10, 8, 2.0, 1.0
    a, b, c, d = 1.0, 0.3, -0.4, 0.2
    for (cy, bcs) in ((0.0, sides(Outflow(), Outflow(), Outflow(), Outflow())), (c, :inflow_but_east))
        q(x, y) = (a + b * x + cy * y, d - b * y)                         # ∂u/∂x + ∂v/∂y = 0
        on(side) = Inflow((s, t) -> side === :west ? q(0.0, s) : side === :south ? q(s, 0.0) : q(s, Ly))
        bcs === :inflow_but_east && (bcs = sides(on(:south), Outflow(), on(:north), on(:west)))
        g = grid_for(bcs, Nx, Ny, Lx, Ly)
        U, V = zeros(Nx + 1, Ny + 2), zeros(Nx + 2, Ny + 1)
        iu, iv = IncompressibleCFD.u_unknowns(g), IncompressibleCFD.v_unknowns(g)
        for j in 2:Ny+1, i in iu
            U[i, j] = q(IncompressibleCFD.uface(g, i, j)...)[1]
        end
        for j in iv, i in 2:Nx+1
            V[i, j] = q(IncompressibleCFD.vface(g, i, j)...)[2]
        end
        IncompressibleCFD.apply_bc!(U, V, g, bcs, 0.0)
        exact_u(i, j) = ((u, v) = q(IncompressibleCFD.uface(g, i, j)...); u * b + v * cy)   # (u·∇)u
        exact_v(i, j) = -b * q(IncompressibleCFD.vface(g, i, j)...)[2]                     # (u·∇)v
        Cu, Cv = zero(U), zero(V)
        IncompressibleCFD.convection!(Cu, Cv, U, V, g, Central())
        @test maximum(abs(Cu[i, j] - exact_u(i, j)) for j in 2:Ny+1, i in iu) < 1e-13
        @test maximum(abs(Cv[i, j] - exact_v(i, j)) for j in iv, i in 2:Nx+1) < 1e-13
        @test iu[end] == Nx + 1                                           # the outflow faces were checked
        for s in (VanLeer(), Koren(), Minmod(), Superbee(), MC())          # away from the closed sides
            IncompressibleCFD.convection!(Cu, Cv, U, V, g, s)
            @test maximum(abs(Cu[Nx+1, j] - exact_u(Nx + 1, j)) for j in 3:Ny) < 1e-13
            @test maximum(abs(Cv[Nx+1, j] - exact_v(Nx + 1, j)) for j in 3:Ny-1) < 1e-13
        end
    end
end

# How a grid ends follows from its conditions, and the solvers refuse a grid that ends otherwise.
@testset "a grid ends as its sides' conditions say" begin
    E = IncompressibleCFD
    @test E.grid_ends(sides(NoSlip(), FreeSlip(), inflow(1.0), Outflow())) ==
          (west = E.Open(), east = E.Closed(), south = E.Closed(), north = E.Closed())
    @test E.grid_ends(PERIODIC) == (west = E.Wrapped(), east = E.Wrapped(), south = E.Wrapped(), north = E.Wrapped())
    @test Grid(8, 6).ends == E.CLOSED
    @test E.u_unknowns(grid_for(sides(NoSlip(), Outflow(), NoSlip(), Outflow()), 8, 6, 1.0, 1.0)) == 1:9
    @test E.u_unknowns(grid_for(PERIODIC, 8, 6, 1.0, 1.0)) == 2:9 && E.v_unknowns(grid_for(PERIODIC, 8, 6, 1.0, 1.0)) == 2:7
    @test E.u_unknowns(Grid(8, 6)) == 2:8 && E.v_unknowns(Grid(8, 6)) == 2:6
    @test_throws ArgumentError Grid(8, 6, 1.0, 1.0, (west = E.Wrapped(), east = E.Closed(), south = E.Closed(), north = E.Closed()))
    @test_throws ArgumentError Grid(8, 6, 1.0, 1.0, (west = E.Closed(), east = E.Closed()))
    U, V = random_state(8, 6, MersenneTwister(1))
    @test occursin("but the boundary conditions end it as", errmsg(() -> E.apply_bc!(U, V, Grid(8, 6), PERIODIC, 0.0)))
    @test_throws ArgumentError E.Helmholtz(Grid(8, 6), PERIODIC)
    @test_throws ArgumentError E.exact_inflow(CouetteFlow(), :up)
end

# The implicit viscous solve must invert I - cL, L being laplacian! under the same conditions and
# boundary values, on rectangles.
@testset "the Helmholtz solve inverts I - cL under each side's condition" begin
    for (Nx, Ny, Lx, Ly) in ((12, 8, 1.0, 1.0), (10, 6, 2.0, 0.7)), bcs in MIXED, c in (0.013, 5.0)
        g = grid_for(bcs, Nx, Ny, Lx, Ly)
        U, V = random_state(Nx, Ny, MersenneTwister(Nx + Ny))
        IncompressibleCFD.apply_bc!(U, V, g, bcs, 0.4)
        Lu, Lv = zero(U), zero(V)
        IncompressibleCFD.laplacian!(Lu, Lv, U, V, g)
        W, X = U .- c .* Lu, V .- c .* Lv
        IncompressibleCFD.helmholtz!(W, X, IncompressibleCFD.Helmholtz(g, bcs), g, c, bcs, 0.4)
        iu, iv = IncompressibleCFD.u_unknowns(g), IncompressibleCFD.v_unknowns(g)
        @test maximum(abs, W[iu, 2:Ny+1] .- U[iu, 2:Ny+1]) < 1e-12
        @test maximum(abs, X[2:Nx+1, iv] .- V[2:Nx+1, iv]) < 1e-12
    end
end

# The projection removes the divergence; a grid closed on every side keeps the net inflow through
# its sides, spread uniformly (it is zero for walls), and its pressure equation drops it.
@testset "the projection makes the velocity divergence-free under each side's condition" begin
    for (Nx, Ny, Lx, Ly) in ((12, 8, 1.0, 1.0), (10, 6, 2.0, 0.7)), bcs in MIXED
        g = grid_for(bcs, Nx, Ny, Lx, Ly)
        U, V = random_state(Nx, Ny, MersenneTwister(3))
        IncompressibleCFD.apply_bc!(U, V, g, bcs, 0.4)
        D = zeros(Nx, Ny)
        IncompressibleCFD.divergence!(D, U, V, g)
        net = all(e -> e isa IncompressibleCFD.Closed, g.ends) ? sum(D) / length(D) : 0.0
        IncompressibleCFD.project!(U, V, zeros(Nx, Ny), IncompressibleCFD.FFTSolver(g), g, 0.3, bcs, 0.4)
        IncompressibleCFD.divergence!(D, U, V, g)
        @test maximum(abs, D .- net) < 1e-11
        W, X = copy(U), copy(V)
        IncompressibleCFD.apply_bc!(W, X, g, bcs, 0.4)
        @test W == U && X == V                                       # and leaves the conditions met
    end
end

# On a periodic grid every operator commutes with translations by whole cells: they read the
# copies and the faces beyond the arrays where the translated field has its own values.
@testset "on a periodic grid MAC2's operators commute with translations" begin
    Nx, Ny = 8, 6
    g = grid_for(PERIODIC, Nx, Ny, 1.0, 0.75)
    rng = MersenneTwister(9)
    U, V = random_state(Nx, Ny, rng)
    P = randn(rng, Nx, Ny)
    IncompressibleCFD.apply_bc!(U, V, g, PERIODIC, 0.0)
    unknowns(A) = A[2:Nx+1, 2:Ny+1]
    for (a, b) in ((1, 0), (0, 1), (3, 2))
        move(A) = circshift(A, (a, b))
        W, X = zero(U), zero(V)
        W[2:Nx+1, 2:Ny+1] .= move(unknowns(U))
        X[2:Nx+1, 2:Ny+1] .= move(unknowns(V))
        IncompressibleCFD.apply_bc!(W, X, g, PERIODIC, 0.0)
        for s in (Central(), Blend(0.5), VanLeer(), Superbee())
            Cu, Cv, Cw, Cx = zero(U), zero(V), zero(W), zero(X)
            IncompressibleCFD.convection!(Cu, Cv, U, V, g, s)
            IncompressibleCFD.convection!(Cw, Cx, W, X, g, s)
            @test unknowns(Cw) == move(unknowns(Cu)) && unknowns(Cx) == move(unknowns(Cv))
        end
        Lu, Lv, Lw, Lx = zero(U), zero(V), zero(W), zero(X)
        IncompressibleCFD.laplacian!(Lu, Lv, U, V, g)
        IncompressibleCFD.laplacian!(Lw, Lx, W, X, g)
        @test unknowns(Lw) == move(unknowns(Lu)) && unknowns(Lx) == move(unknowns(Lv))
        D, Dm = zeros(Nx, Ny), zeros(Nx, Ny)
        IncompressibleCFD.divergence!(D, U, V, g)
        IncompressibleCFD.divergence!(Dm, W, X, g)
        @test Dm == move(D)
        Gu, Gv, Gw, Gx = zero(U), zero(V), zero(W), zero(X)
        IncompressibleCFD.add_pressure_gradient!(Gu, Gv, P, g, 1.0)
        IncompressibleCFD.add_pressure_gradient!(Gw, Gx, move(P), g, 1.0)
        @test unknowns(Gw) == move(unknowns(Gu)) && unknowns(Gx) == move(unknowns(Gv))
        A, Y, B, Z = copy(U), copy(V), copy(W), copy(X)
        Ψ, Ψm = zeros(Nx, Ny), zeros(Nx, Ny)
        IncompressibleCFD.project!(A, Y, Ψ, IncompressibleCFD.FFTSolver(g), g, 0.3, PERIODIC, 0.0)
        IncompressibleCFD.project!(B, Z, Ψm, IncompressibleCFD.FFTSolver(g), g, 0.3, PERIODIC, 0.0)
        @test Ψm ≈ move(Ψ) rtol = 1e-12
        @test unknowns(B) ≈ move(unknowns(A)) rtol = 1e-12
        @test unknowns(Z) ≈ move(unknowns(Y)) rtol = 1e-12
        A, Y, B, Z = copy(U), copy(V), copy(W), copy(X)
        hz = IncompressibleCFD.Helmholtz(g, PERIODIC)
        IncompressibleCFD.helmholtz!(A, Y, hz, g, 0.07, PERIODIC, 0.0)
        IncompressibleCFD.helmholtz!(B, Z, hz, g, 0.07, PERIODIC, 0.0)
        @test unknowns(B) ≈ move(unknowns(A)) rtol = 1e-12
        @test unknowns(Z) ≈ move(unknowns(Y)) rtol = 1e-12
    end
end

# Exchanging x and y maps U and V on the Nx x Ny grid of Lx x Ly to Vᵀ and Uᵀ on the Ny x Nx grid of
# Ly x Lx, and each side's condition to the opposite direction's (transposed): under every
# condition the operators must commute with the exchange.
@testset "under every condition MAC2's operators commute with exchanging x and y" begin
    T = permutedims
    same(A, B) = isapprox(A, B; rtol = 1e-12)
    for bcs in MIXED, (Nx, Ny, Lx, Ly) in ((12, 8, 1.0, 1.0), (10, 6, 2.0, 0.7))
        bt = transposed(bcs)
        g, gt = grid_for(bcs, Nx, Ny, Lx, Ly), grid_for(bt, Ny, Nx, Ly, Lx)
        rng = MersenneTwister(Nx * Ny)
        U, V = random_state(Nx, Ny, rng)
        IncompressibleCFD.apply_bc!(U, V, g, bcs, 0.4)
        Ut, Vt = T(V), T(U)
        IncompressibleCFD.apply_bc!(Ut, Vt, gt, bt, 0.4)
        corners(A) = A[[1, end], [1, end]]
        @test Ut[2:end-1, :] == T(V)[2:end-1, :] && Ut[:, 2:end-1] == T(V)[:, 2:end-1]   # all but the corners
        @test Vt[2:end-1, :] == T(U)[2:end-1, :] && Vt[:, 2:end-1] == T(U)[:, 2:end-1]
        iu, iv, iut, ivt = (IncompressibleCFD.u_unknowns(g), 2:Ny+1), (2:Nx+1, IncompressibleCFD.v_unknowns(g)),
                           (IncompressibleCFD.u_unknowns(gt), 2:Nx+1), (2:Ny+1, IncompressibleCFD.v_unknowns(gt))
        for s in (Central(), Blend(0.5), VanLeer(), Koren(), Minmod(), Superbee(), MC())
            Cu, Cv, Cut, Cvt = zero(U), zero(V), zero(Ut), zero(Vt)
            IncompressibleCFD.convection!(Cu, Cv, U, V, g, s)
            IncompressibleCFD.convection!(Cut, Cvt, Ut, Vt, gt, s)
            @test same(Cut[iut...], T(Cv[iv...])) && same(Cvt[ivt...], T(Cu[iu...]))
        end
        Lu, Lv, Lut, Lvt = zero(U), zero(V), zero(Ut), zero(Vt)
        IncompressibleCFD.laplacian!(Lu, Lv, U, V, g)
        IncompressibleCFD.laplacian!(Lut, Lvt, Ut, Vt, gt)
        @test same(Lut[iut...], T(Lv[iv...])) && same(Lvt[ivt...], T(Lu[iu...]))
        P = randn(rng, Nx, Ny)
        Gu, Gv, Gut, Gvt = zero(U), zero(V), zero(Ut), zero(Vt)
        IncompressibleCFD.add_pressure_gradient!(Gu, Gv, P, g, 1.0)
        IncompressibleCFD.add_pressure_gradient!(Gut, Gvt, T(P), gt, 1.0)
        @test same(Gut[iut...], T(Gv[iv...])) && same(Gvt[ivt...], T(Gu[iu...]))
        A, Y, At, Yt = copy(U), copy(V), copy(Ut), copy(Vt)
        Φ, Φt = zeros(Nx, Ny), zeros(Ny, Nx)
        IncompressibleCFD.project!(A, Y, Φ, IncompressibleCFD.FFTSolver(g), g, 0.3, bcs, 0.4)
        IncompressibleCFD.project!(At, Yt, Φt, IncompressibleCFD.FFTSolver(gt), gt, 0.3, bt, 0.4)
        @test same(Φt, T(Φ)) && same(At[iut...], T(Y[iv...])) && same(Yt[ivt...], T(A[iu...]))
        A, Y, At, Yt = copy(U), copy(V), copy(Ut), copy(Vt)
        IncompressibleCFD.helmholtz!(A, Y, IncompressibleCFD.Helmholtz(g, bcs), g, 0.07, bcs, 0.4)
        IncompressibleCFD.helmholtz!(At, Yt, IncompressibleCFD.Helmholtz(gt, bt), gt, 0.07, bt, 0.4)
        @test same(At[iut...], T(Y[iv...])) && same(Yt[ivt...], T(A[iu...]))
    end
end

# The time loop must not allocate (interface.jl), whatever the conditions. The DGSEM takes every
# problem and every mixture of sides under RK3CN, which has explicit stages and implicit solves, and
# the other schemes under four different sides, two of them varying in time, with a forcing.
@testset "a MAC2 or DGSEM step allocates nothing under any condition" begin
    function step_allocs(pb, d, ts)
        st, ws = IncompressibleCFD.initial_state(d, pb), IncompressibleCFD.workspace(d, pb, ts)
        tw = IncompressibleCFD.TimeWorkspace(IncompressibleCFD.velocity(st))
        IncompressibleCFD.advance!(st, tw, ws, d, pb, ts, 1, 0.0, 1e-3)
        return @allocated IncompressibleCFD.advance!(st, tw, ws, d, pb, ts, 2, 1e-3, 1e-3)
    end
    for pb in (LidDrivenCavity(), ManufacturedSolution(transient = true), TaylorGreenVortex(), TaylorGreenVortex(periodic = true),
               CouetteFlow(), PoiseuilleFlow(), PoiseuilleFlow(periodic = false), KovasznayFlow(), StokesSecondProblem(),
               BackwardFacingStep(L = 2.0))
        @test (@inferred IncompressibleCFD.boundary_conditions(pb)) isa NamedTuple   # their type follows from pb's
        for (scheme, ts) in ((Central(), RK3CN()), (VanLeer(), AB2()))
            @test step_allocs(pb, MAC2(8; scheme), ts) == 0
        end
        @test step_allocs(pb, DGSEM(3, 2, 3), RK3CN()) == 0
    end
    for bcs in MIXED
        @test step_allocs(WithBCs(LidDrivenCavity(), bcs), DGSEM(3, 2, 3), RK3CN()) == 0
    end
    forced = WithBCs(ManufacturedSolution(transient = true), sides(sliding(1.0), Outflow(), FreeSlip(), inflow(0.7)))
    for ts in (Euler(), AB2(), RK3())
        @test step_allocs(forced, DGSEM(3, 2, 3), ts) == 0
    end
end

# u_t + (u·∇)u + (∇p - ν∇²u)/ρ - f and ∇·u of the exact solution, by fourth-order differences, ρ
# being the density at (x, y, t).
function ns_residual(pb, x, y, t; e = 1e-3, ρ = 1.0)
    ν = IncompressibleCFD.viscosity(pb)
    Q(a, b, c) = IncompressibleCFD.exact_solution(pb, x + a, y + b, t + c)
    D(a, b, c) = (.-Q(2a, 2b, 2c) .+ 8 .* Q(a, b, c) .- 8 .* Q(-a, -b, -c) .+ Q(-2a, -2b, -2c)) ./ 12e
    D2(a, b) = (.-Q(2a, 2b, 0) .+ 16 .* Q(a, b, 0) .- 30 .* Q(0, 0, 0) .+ 16 .* Q(-a, -b, 0) .- Q(-2a, -2b, 0)) ./ 12e^2
    (u, v, _), qt, qx, qy, lap = Q(0, 0, 0), D(0, 0, e), D(e, 0, 0), D(0, e, 0), D2(e, 0) .+ D2(0, e)
    f = IncompressibleCFD.has_forcing(pb) ? IncompressibleCFD.forcing(pb, x, y, t) : (0.0, 0.0)
    return (qt[1] + u * qx[1] + v * qy[1] + (qx[3] - ν * lap[1]) / ρ - f[1],
            qt[2] + u * qx[2] + v * qy[2] + (qy[3] - ν * lap[2]) / ρ - f[2], qx[1] + qy[2])
end

@testset "the exact solutions solve Navier–Stokes" begin
    for pb in (TaylorGreenVortex(Re = 37.0, U0 = 1.3, L = 2.0), TaylorGreenVortex(Re = 37.0, U0 = -0.8, L = 1.5, periodic = true),
               CouetteFlow(Re = 7.0, U = 1.3, A = 0.4, H = 0.8, L = 2.0), PoiseuilleFlow(Re = 13.0, U = 0.9, H = 0.7, L = 3.0),
               PoiseuilleFlow(Re = 13.0, U = 0.9, H = 0.7, L = 3.0, periodic = false), KovasznayFlow(), KovasznayFlow(Re = 10.0),
               StokesSecondProblem(Re = 9.0, U = 1.2, ω = 5.0, H = 0.9, L = 1.4))
        Lx, Ly = IncompressibleCFD.domain(pb)
        for (a, b, t) in ((0.13, 0.44, 0.0), (0.5, 0.83, 0.37), (0.91, 0.07, 1.3))
            r = ns_residual(pb, a * Lx, b * Ly, t)
            @test abs(r[1]) < 1e-6 && abs(r[2]) < 1e-6 && abs(r[3]) < 1e-8
        end
    end
end

@testset "the exact solutions meet their sides' conditions" begin
    E, e = IncompressibleCFD, 1e-3
    q(pb, x, y, t) = E.exact_solution(pb, x, y, t)
    # Taylor–Green: no normal velocity and no shear on the walls, periodic with period 2L
    pb = TaylorGreenVortex(Re = 37.0, U0 = 1.3, L = 2.0)
    for s in (0.3, 1.1, 1.9), t in (0.0, 0.8), w in (0.0, 2.0)
        @test q(pb, w, s, t)[1] == 0 && q(pb, s, w, t)[2] == 0
        @test abs(q(pb, w + e, s, t)[2] - q(pb, w - e, s, t)[2]) < 1e-12 && abs(q(pb, s, w + e, t)[1] - q(pb, s, w - e, t)[1]) < 1e-12
    end
    @test E.velocity_scale(pb) == q(pb, 1.0, 0.0, 0.0)[1] == 1.3            # U0, at (L/2, 0)
    @test E.domain(TaylorGreenVortex()) == (1.0π, 1.0π) && E.domain(TaylorGreenVortex(periodic = true)) == (2.0π, 2.0π)
    @test E.viscosity(TaylorGreenVortex(Re = 50.0)) ≈ 1 / 50                # Re = U0 / (k ν), k = 1
    @test E.boundary_conditions(TaylorGreenVortex(periodic = true)) == PERIODIC
    pp = TaylorGreenVortex(periodic = true, L = 2.0)
    @test all(abs.(q(pp, 0.3, 1.1, 0.5) .- q(pp, 4.3, 1.1, 0.5)) .< 1e-14)
    @test all(abs.(q(pp, 0.3, 1.1, 0.5) .- q(pp, 0.3, 5.1, 0.5)) .< 1e-14)
    # Couette: the walls at rest and sliding at U, the decaying mode zero on both
    pb = CouetteFlow(Re = 7.0, U = 1.3, A = 0.4, H = 0.8, L = 2.0)
    bcs = E.boundary_conditions(pb)
    for x in (0.0, 0.7), t in (0.0, 0.9)
        @test abs(q(pb, x, 0.0, t)[1]) < 1e-15 && q(pb, x, 0.8, t)[1] ≈ 1.3 == bcs.north.wall_velocity(x, t)
    end
    @test bcs.east isa Periodic && bcs.west isa Periodic && bcs.south.wall_velocity(0.3, 0.1) == 0
    # Poiseuille: no slip, the parabola coming in through the west side, p = 0 on the outflow
    pb = PoiseuilleFlow(Re = 13.0, U = 0.9, H = 0.7, L = 3.0, periodic = false)
    bcs = E.boundary_conditions(pb)
    @test bcs.east isa Outflow && bcs.south.wall_velocity(1.0, 0.0) == 0
    for y in (0.0, 0.2, 0.35, 0.7)
        @test bcs.west.velocity(y, 0.0) == q(pb, 0.0, y, 0.0)[1:2]
        @test q(pb, 3.0, y, 0.0)[3] == 0 && q(pb, 2.0, y, 0.0)[1] == q(pb, 0.0, y, 0.0)[1]
    end
    @test q(pb, 1.0, 0.35, 0.0)[1] ≈ 0.9 && q(pb, 1.0, 0.0, 0.0)[1] == q(pb, 1.0, 0.7, 0.0)[1] == 0
    @test E.forcing(PoiseuilleFlow(Re = 13.0, U = 0.9, H = 0.7), 0.5, 0.2, 0.0) == (E.pressure_gradient(pb), 0.0)
    # Kovasznay: the exact velocity on every side, its largest speed the velocity scale
    pb = KovasznayFlow()
    bcs = E.boundary_conditions(pb)
    for s in (0.0, 0.4, 1.5)
        @test bcs.south.velocity(s, 0.0) == q(pb, s, 0.0, 0.0)[1:2] && bcs.north.velocity(s, 0.0) == q(pb, s, 2.0, 0.0)[1:2]
        @test bcs.west.velocity(s, 0.0) == q(pb, 0.0, s, 0.0)[1:2] && bcs.east.velocity(s, 0.0) == q(pb, 1.5, s, 0.0)[1:2]
    end
    umax = maximum(maximum(abs, q(pb, x, y, 0.0)[1:2]) for x in range(0, 1.5, length = 151), y in range(0, 2, length = 201))
    @test umax <= E.velocity_scale(pb) <= (1 + 1e-12) * umax
    # Stokes' second problem: the wall oscillating at U cos ωt, no shear on the top
    pb = StokesSecondProblem(Re = 9.0, U = 1.2, ω = 5.0, H = 0.9, L = 1.4)
    bcs = E.boundary_conditions(pb)
    for t in (0.0, 0.3, 1.1)
        @test q(pb, 0.4, 0.0, t)[1] ≈ 1.2cos(5t) atol = 1e-14
        @test bcs.south.wall_velocity(0.4, t) == 1.2cos(5t)
        @test abs(q(pb, 0.4, 0.9 + e, t)[1] - q(pb, 0.4, 0.9 - e, t)[1]) < 1e-12
    end
    @test bcs.north isa FreeSlip && E.stokes_depth(pb) ≈ sqrt(2 * 0.12 / 5.0)
end

# Gartling's step: the parabola through the upper half of the inlet, of mean 1 and maximum 3/2 at its
# middle (Simpson's rule integrates it exactly), the step's face below it and the channel's walls at
# rest, and an outflow.
@testset "the backward-facing step is Gartling's" begin
    E = IncompressibleCFD
    pb = BackwardFacingStep()
    @test E.domain(pb) == (30.0, 1.0) && E.viscosity(pb) == 1 / 800
    @test E.domain(BackwardFacingStep(L = 15.0)) == (15.0, 1.0) && E.viscosity(BackwardFacingStep(Re = 400.0)) == 1 / 400
    bcs = E.boundary_conditions(pb)
    @test bcs.south == bcs.north == NoSlip() && bcs.east isa Outflow
    inflow(y) = bcs.west.velocity(y, 0.7)
    @test all(inflow(y) == (0.0, 0.0) for y in (0.0, 0.3, 0.5, 1.0))
    @test inflow(0.75) == (1.5, 0.0) == (E.velocity_scale(pb), 0.0)
    @test (inflow(0.5)[1] + 4inflow(0.75)[1] + inflow(1.0)[1]) / 6 * 0.5 == 0.5        # the flux through the inlet
    @test !E.has_initial_velocity(pb) && !E.has_forcing(pb) && !E.has_exact_solution(pb)
end

# The ghost-cell closure of a no-slip wall has an O(1) truncation error in the first row of faces,
# which spreads into a layer of thickness √(νt): the order shows once the grid resolves it (at
# Re = 100 and t = 1 it is still 1.7 from N = 32 to 64). With walls that move, the pressure's time
# error is larger, hence the smaller step.
@testset "MAC2 is second order with no-slip walls moving on every side" begin
    tg = TaylorGreenVortex(Re = 10.0)
    r = mms_convergence(n -> MAC2(n), (16, 32); pb = WithBCs(tg, sliding_walls(tg)), tend = 2.0, dt = 2.0 / 3200)
    @test r.order_u[1] > 1.9 && r.order_p[1] > 1.9                    # 1.95 and 2.02 observed
end

# Manufactured flows for each kind of side: the stream function ψ = U0 y + A g(t) X(x/Lx) Y(y/Ly)
# (u = ψ_y, v = -ψ_x) with g = cos t, and the pressure p = P0 g(t) PX(x/Lx) PY(y/Ly), the body force
# making them exact. Each factor returns its value and first three derivatives, and is chosen for
# the sides: periodic, zero on a wall, or with no first and second derivatives at an outflow.
struct StreamFlow{FX, FY, PX, PY} <: Problem
    ν::Float64
    U0::Float64
    A::Float64
    P0::Float64
    Lx::Float64
    Ly::Float64
    X::FX
    Y::FY
    PX::PX
    PY::PY
end
IncompressibleCFD.domain(f::StreamFlow) = (f.Lx, f.Ly)
IncompressibleCFD.viscosity(f::StreamFlow) = f.ν
IncompressibleCFD.velocity_scale(f::StreamFlow) = abs(f.U0) + 10abs(f.A)
IncompressibleCFD.has_forcing(::StreamFlow) = true
IncompressibleCFD.has_initial_velocity(::StreamFlow) = true
IncompressibleCFD.has_exact_solution(::StreamFlow) = true
IncompressibleCFD.initial_velocity(f::StreamFlow, x, y) = IncompressibleCFD.exact_solution(f, x, y, 0.0)[1:2]
function IncompressibleCFD.exact_solution(f::StreamFlow, x, y, t)
    a = f.A * cos(t)
    X, X1 = f.X(x / f.Lx)
    Y, Y1 = f.Y(y / f.Ly)
    return (f.U0 + a * X * Y1 / f.Ly, -a * X1 * Y / f.Lx, f.P0 * cos(t) * f.PX(x / f.Lx)[1] * f.PY(y / f.Ly)[1])
end
function IncompressibleCFD.forcing(f::StreamFlow, x, y, t)
    Lx, Ly, ν = f.Lx, f.Ly, f.ν
    a, at = f.A * cos(t), -f.A * sin(t)
    X, X1, X2, X3 = f.X(x / Lx)
    Y, Y1, Y2, Y3 = f.Y(y / Ly)
    PX, PX1 = f.PX(x / Lx)
    PY, PY1 = f.PY(y / Ly)
    u, v = f.U0 + a * X * Y1 / Ly, -a * X1 * Y / Lx
    ux, uy = a * X1 * Y1 / (Lx * Ly), a * X * Y2 / Ly^2
    vx, vy = -a * X2 * Y / Lx^2, -a * X1 * Y1 / (Lx * Ly)
    lapu = a * (X2 * Y1 / (Lx^2 * Ly) + X * Y3 / Ly^3)
    lapv = -a * (X3 * Y / Lx^3 + X1 * Y2 / (Lx * Ly^2))
    px, py = f.P0 * cos(t) * PX1 * PY / Lx, f.P0 * cos(t) * PX * PY1 / Ly
    return (at * X * Y1 / Ly + u * ux + v * uy + px - ν * lapu, -at * X1 * Y / Lx + u * vx + v * vy + py - ν * lapv)
end
periodic_mode(s) = (sinpi(2s) + 0.2cospi(4s), 2π * cospi(2s) - 0.8π * sinpi(4s),
                    -4π^2 * sinpi(2s) - 3.2π^2 * cospi(4s), -8π^3 * cospi(2s) + 12.8π^3 * sinpi(4s))
outflow_end(s) = (1 + (1 - s)^3, -3(1 - s)^2, 6(1 - s), -6.0)            # no f', f'' at s = 1
function wall_mode(s)                                                      # f = 0 at 0 and 1, f'' = 0 at 1
    q = (sinpi(s), π * cospi(s), -π^2 * sinpi(s), -π^3 * cospi(s))
    w = (1 + s - s^2 / 2, 1 - s, -1.0, 0.0)
    return (q[1] * w[1], q[2] * w[1] + q[1] * w[2], q[3] * w[1] + 2q[2] * w[2] + q[1] * w[3],
            q[4] * w[1] + 3q[3] * w[2] + 3q[2] * w[3] + q[1] * w[4])
end
p_periodic(s) = (cospi(2s + 0.3), -2π * sinpi(2s + 0.3))
p_outflow(s) = (1 - s, -1.0)                                                # zero at s = 1
p_generic(s) = (1 + s - s^2, 1 - 2s)

# The flow with x and y exchanged.
struct Transposed{P<:Problem} <: Problem
    pb::P
end
IncompressibleCFD.domain(T::Transposed) = reverse(IncompressibleCFD.domain(T.pb))
for f in (:viscosity, :velocity_scale, :has_forcing, :has_initial_velocity, :has_exact_solution)
    @eval IncompressibleCFD.$f(T::Transposed) = IncompressibleCFD.$f(T.pb)
end
IncompressibleCFD.initial_velocity(T::Transposed, x, y) = reverse(IncompressibleCFD.initial_velocity(T.pb, y, x))
IncompressibleCFD.forcing(T::Transposed, x, y, t) = reverse(IncompressibleCFD.forcing(T.pb, y, x, t))
IncompressibleCFD.exact_solution(T::Transposed, x, y, t) = ((u, v, p) = IncompressibleCFD.exact_solution(T.pb, y, x, t); (v, u, p))

@testset "the manufactured flows solve Navier–Stokes with their forcing" begin
    for pb in (StreamFlow(0.05, 1.0, 0.1, 0.5, 2.0, 1.0, outflow_end, periodic_mode, p_outflow, p_periodic),
               Transposed(StreamFlow(0.05, 0.5, 0.3, 0.5, 1.0, 0.5, periodic_mode, wall_mode, p_periodic, p_generic)))
        Lx, Ly = IncompressibleCFD.domain(pb)
        for (a, b, t) in ((0.13, 0.44, 0.0), (0.5, 0.83, 0.37), (0.91, 0.07, 1.3))
            r = ns_residual(pb, a * Lx, b * Ly, t)
            @test abs(r[1]) < 1e-6 && abs(r[2]) < 1e-6 && abs(r[3]) < 1e-8
        end
    end
end

# Second order for each kind of side, with no corner (the other direction is periodic), in both
# orientations: the transposed runs repeat the errors to rounding. The pressure converges more slowly
# next to an inflow (orders 1.68, 1.81 and 1.88 from n = 16 to 128).
@testset "MAC2 is second order on manufactured flows through each kind of side" begin
    run(pb, bcs) = mms_convergence(n -> MAC2(n), (16, 32, 64); pb = WithBCs(pb, bcs), tend = 0.5, dt = 1e-3)
    in_out = StreamFlow(0.05, 1.0, 0.1, 0.5, 1.0, 1.0, outflow_end, periodic_mode, p_outflow, p_periodic)
    walls = StreamFlow(0.05, 0.5, 0.3, 0.5, 1.0, 1.0, periodic_mode, wall_mode, p_periodic, p_generic)
    for (pb, bcs, op) in ((in_out, sides(Periodic(), Outflow(), Periodic(), exact(in_out, :west)), 1.6),
                          (walls, sides(NoSlip((x, t) -> IncompressibleCFD.exact_solution(walls, x, 0.0, t)[1]), Periodic(),
                                        FreeSlip(), Periodic()), 1.8))
        r = run(pb, bcs)
        @test all(>(1.95), r.order_u) && all(>(op), r.order_p)        # 1.97-2.03 and 1.68-1.92 observed
        rt = run(Transposed(pb), transposed(bcs))
        @test all(isapprox.(rt.eu, r.eu; rtol = 1e-8)) && all(isapprox.(rt.ep, r.ep; rtol = 1e-8))
    end
end

# --- The DGSEM ------------------------------------------------------------------------------------
# The DGSEM imposes every condition weakly, in its fluxes and Nitsche's terms (src/dgsem/), with the
# sides' data at the time each operator is taken. Its operators on random velocities under each
# side's condition, on a square of 3 x 2 elements and a 2 x 0.7 rectangle of 4 x 3; the largest
# residuals of 200 draws of each (4000 in all) are noted.
const DG_MESHES = ((3, 2, 3, 1.0, 1.0), (4, 3, 2, 2.0, 0.7))           # Kx, Ky, p, Lx, Ly

# The problem with the conditions bcs on Lx x Ly, the DGSEM's state, random from rng, and workspace.
function dg_setup(bcs, Kx, Ky, p, Lx, Ly, rng)
    pb, d = WithBCs(LidDrivenCavity(Lx = Lx, Ly = Ly), bcs), DGSEM(Kx, Ky, p)
    st, ws = IncompressibleCFD.initial_state(d, pb), IncompressibleCFD.workspace(d, pb, RK3CN())
    st.U .= randn(rng, size(st.U))
    st.V .= randn(rng, size(st.V))
    st.P .= randn(rng, size(st.P))
    return pb, d, st, ws
end

@testset "the DGSEM's Helmholtz solve inverts I - cL under each side's condition" begin
    for m in DG_MESHES, (k, bcs) in enumerate(MIXED), c in (0.013, 5.0)
        pb, d, st, ws = dg_setup(bcs, m..., MersenneTwister(k))
        U, V = copy(st.U), copy(st.V)
        L = (similar(U), similar(V))
        IncompressibleCFD.laplacian!(L, d, ws, st, pb, 0.4)
        st.U .= U .- c .* L[1]
        st.V .= V .- c .* L[2]
        IncompressibleCFD.implicit_viscous!(d, ws, st, c, pb, 0.4)
        @test max(maximum(abs, st.U .- U), maximum(abs, st.V .- V)) < 1e-11 * c * max(maximum(abs, L[1]), maximum(abs, L[2]))  # 4.5e-13
    end
end

# The projection removes the divergence, the sides' normal velocity included; closed on every side,
# the velocity keeps the net inflow, spread uniformly (zero but for an inflow), which the pressure
# equation drops, as on MAC2.
@testset "the DGSEM's projection makes the velocity divergence-free under each side's condition" begin
    for m in DG_MESHES, (k, bcs) in enumerate(MIXED)
        pb, d, st, ws = dg_setup(bcs, m..., MersenneTwister(k))
        mesh = st.mesh
        D = zero(st.P)
        IncompressibleCFD.side_data!(ws, pb, 0.4)
        IncompressibleCFD.divergence!(D, mesh, st.U, st.V, st.T, ws.sides)
        net = :neumann in (mesh.x.ends..., mesh.y.ends...) ? 0.0 : IncompressibleCFD.pressure_mean(mesh, D)
        @test (abs(net) > 0.1) == (bcs === MIXED[9])                      # the box with an inflow on every side
        d0 = maximum(abs, D)
        IncompressibleCFD.project!(d, ws, st, 0.3, pb, 0.4)
        @test maximum(abs, IncompressibleCFD.divergence!(D, mesh, st.U, st.V, st.T, ws.sides) .- net) < 1e-12 * d0  # 3.5e-14
    end
end

# On a periodic mesh every operator commutes with translations by whole elements, the face across
# the sides joining the last element to the first as any other.
@testset "on a periodic mesh the DGSEM's operators commute with translations" begin
    pb, d, st, ws = dg_setup(PERIODIC, 4, 3, 3, 1.0, 0.75, MersenneTwister(9))
    U, V, P = copy(st.U), copy(st.V), copy(st.P)
    mt = IncompressibleCFD.initial_state(d, pb)
    rel(A, B) = maximum(abs, A .- B) / maximum(abs, B)
    E = IncompressibleCFD
    for (a, b) in ((1, 0), (0, 1), (3, 2))
        move(A) = circshift(A, (a * (d.p + 1), b * (d.p + 1)))
        movep(A) = circshift(A, (a * d.p, b * d.p))
        st.U .= U; st.V .= V; st.P .= P
        mt.U .= move(U); mt.V .= move(V); mt.P .= movep(P)
        C, Cm = (zero(U), zero(V)), (zero(U), zero(V))
        for op! in (E.convection!, E.laplacian!)
            op!(C, d, ws, st, pb, 0.0)
            op!(Cm, d, ws, mt, pb, 0.0)
            @test rel(Cm[1], move(C[1])) < 1e-12 && rel(Cm[2], move(C[2])) < 1e-12        # 4e-16
        end
        G, Gm = (zero(U), zero(V)), (zero(U), zero(V))
        E.add_gradient!(G..., st.mesh, st.P, 1.0, st.T)
        E.add_gradient!(Gm..., mt.mesh, mt.P, 1.0, mt.T)
        @test rel(Gm[1], move(G[1])) < 1e-12 && rel(Gm[2], move(G[2])) < 1e-12            # 4e-16
        E.project!(d, ws, st, 0.3, pb, 0.0)
        Φ = copy(ws.Φ)
        E.project!(d, ws, mt, 0.3, pb, 0.0)
        @test rel(ws.Φ, movep(Φ)) < 1e-12 && rel(mt.U, move(st.U)) < 1e-12 && rel(mt.V, move(st.V)) < 1e-12   # 1.4e-14
        E.implicit_viscous!(d, ws, st, 0.07, pb, 0.0)
        E.implicit_viscous!(d, ws, mt, 0.07, pb, 0.0)
        @test rel(mt.U, move(st.U)) < 1e-11 && rel(mt.V, move(st.V)) < 1e-11            # 5.7e-13
    end
end

# Exchanging x and y maps U and V on Kx x Ky elements of Lx x Ly to Vᵀ and Uᵀ on Ky x Kx elements of
# Ly x Lx, and each side's condition to the opposite direction's (transposed): under every condition
# the operators commute with the exchange, and the default step is the same.
@testset "under every condition the DGSEM's operators commute with exchanging x and y" begin
    T, E = permutedims, IncompressibleCFD
    rel(A, B) = maximum(abs, A .- B) / maximum(abs, B)
    for (Kx, Ky, p, Lx, Ly) in DG_MESHES, (k, bcs) in enumerate(MIXED)
        pb, d, a, wa = dg_setup(bcs, Kx, Ky, p, Lx, Ly, MersenneTwister(k))
        pt, dtr = WithBCs(LidDrivenCavity(Lx = Ly, Ly = Lx), transposed(bcs)), DGSEM(Ky, Kx, p)
        b, wb = E.initial_state(dtr, pt), E.workspace(dtr, pt, RK3CN())
        b.U .= T(a.V); b.V .= T(a.U); b.P .= T(a.P)
        U, V = copy(a.U), copy(a.V)
        Ca, Cb = (zero(a.U), zero(a.V)), (zero(b.U), zero(b.V))
        for op! in (E.convection!, E.laplacian!)
            op!(Ca, d, wa, a, pb, 0.4)
            op!(Cb, dtr, wb, b, pt, 0.4)
            @test rel(Cb[1], T(Ca[2])) < 1e-12 && rel(Cb[2], T(Ca[1])) < 1e-12              # 6e-16
        end
        E.add_pressure_gradient!(d, a, 1.0)
        E.add_pressure_gradient!(dtr, b, 1.0)
        @test rel(b.U, T(a.V)) < 1e-12 && rel(b.V, T(a.U)) < 1e-12                       # 6e-16
        a.U .= U; a.V .= V; b.U .= T(V); b.V .= T(U)
        E.project!(d, wa, a, 0.3, pb, 0.4)
        E.project!(dtr, wb, b, 0.3, pt, 0.4)
        @test rel(wb.Φ, T(wa.Φ)) < 1e-12 && rel(b.U, T(a.V)) < 1e-12 && rel(b.V, T(a.U)) < 1e-12      # 8.5e-15
        E.implicit_viscous!(d, wa, a, 0.07, pb, 0.4)
        E.implicit_viscous!(dtr, wb, b, 0.07, pt, 0.4)
        @test rel(b.U, T(a.V)) < 1e-12 && rel(b.V, T(a.U)) < 1e-12                       # 2.6e-14
        @test all(E.stable_dt(d, pb, ts) == E.stable_dt(dtr, pt, ts) for ts in (Euler(), AB2(), RK3(), RK3CN()))
    end
end

# Order p + 1 in the velocity on the manufactured flows through each kind of side, in both
# orientations, which repeat the errors to rounding; as for MAC2 above, at p = 3.
@testset "the DGSEM converges at p + 1 on manufactured flows through each kind of side" begin
    run(pb, bcs) = mms_convergence(K -> DGSEM(K, 3), (4, 8); pb = WithBCs(pb, bcs), tend = 0.5, dt = 1e-3)
    in_out = StreamFlow(0.05, 1.0, 0.1, 0.5, 1.0, 1.0, outflow_end, periodic_mode, p_outflow, p_periodic)
    walls = StreamFlow(0.05, 0.5, 0.3, 0.5, 1.0, 1.0, periodic_mode, wall_mode, p_periodic, p_generic)
    for (pb, bcs) in ((in_out, sides(Periodic(), Outflow(), Periodic(), exact(in_out, :west))),
                      (walls, sides(NoSlip((x, t) -> IncompressibleCFD.exact_solution(walls, x, 0.0, t)[1]), Periodic(),
                                    FreeSlip(), Periodic())))
        r = run(pb, bcs)
        @test r.order_u[1] > 4.2 && r.order_p[1] > 3.2                   # 4.55, 4.40 and 3.42, 4.35 observed
        rt = run(Transposed(pb), transposed(bcs))
        @test all(isapprox.(rt.eu, r.eu; rtol = 1e-8)) && all(isapprox.(rt.ep, r.ep; rtol = 1e-8))
    end
end
