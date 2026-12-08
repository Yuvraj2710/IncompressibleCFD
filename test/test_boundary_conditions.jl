# Boundary conditions per side (src/boundary_conditions.jl): the cavity's walls by default, each
# discretization refusing the conditions it does not impose, and MAC2's no-slip and free-slip walls.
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
sliding(a) = NoSlip((s, t) -> a * (1 + s^2) * sin(1 + t))       # varies along the wall and in time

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
    st = IncompressibleCFD.initial_state(MAC2(8), pb)
    for p in (pb, WithBCs(pb, sides(sliding(1.0), FreeSlip(), sliding(2.0), FreeSlip())))
        IncompressibleCFD.apply_bc!(MAC2(8), st, p, 0.3)
        @test (@allocated IncompressibleCFD.apply_bc!(MAC2(8), st, p, 0.3)) == 0
    end
end

@testset "a discretization refuses the boundary conditions it does not impose" begin
    mms = ManufacturedSolution()
    for pb in (WithBCs(mms, sides(NoSlip(0.5), NoSlip(), NoSlip(), NoSlip())), WithBCs(mms, FREE))
        @test occursin("MAC4 does not impose the boundary conditions of WithBCs", errmsg(() -> simulate(pb, MAC4(8))))
        @test occursin("DGSEM does not impose the boundary conditions", errmsg(() -> simulate(pb, DGSEM(2, 2))))
        @test occursin("MAC4 does not impose", errmsg(() -> IncompressibleCFD.workspace(MAC4(8), pb, RK3CN())))
        @test occursin("DGSEM does not impose", errmsg(() -> IncompressibleCFD.workspace(DGSEM(2, 2), pb, RK3())))
        @test IncompressibleCFD.supports_boundary_conditions(MAC2(8), pb)
    end
    for bc in (Periodic(), Inflow((s, t) -> (1.0, 0.0)), Outflow())          # not in MAC2 yet
        @test occursin("MAC2 does not impose", errmsg(() -> simulate(WithBCs(mms, sides(NoSlip(), bc, NoSlip(), bc)), MAC2(8))))
    end
    malformed(bcs) = errmsg(() -> simulate(WithBCs(mms, bcs), MAC2(8)))
    @test occursin("on both west and east", malformed(sides(NoSlip(), Periodic(), NoSlip(), NoSlip())))
    @test occursin("on both south and north", malformed(sides(NoSlip(), NoSlip(), Periodic(), NoSlip())))
    @test occursin("NamedTuple of the sides", malformed((south = NoSlip(), north = NoSlip())))
    @test occursin("east is Float64", malformed(sides(NoSlip(), 0.0, NoSlip(), NoSlip())))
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
    U, V = randn(rng, Nx + 1, Ny + 2), randn(rng, Nx + 2, Ny + 1)
    IncompressibleCFD.apply_bc!(U, V, g, moving, t)
    @test walls_zero(U, V)
    xu, yv = (1:Nx-1) .* g.dx, (1:Ny-1) .* g.dy                       # interior U and V faces
    @test (U[2:Nx, 1] .+ U[2:Nx, 2]) ./ 2 ≈ moving.south.wall_velocity.(xu, t)
    @test (U[2:Nx, Ny+2] .+ U[2:Nx, Ny+1]) ./ 2 ≈ moving.north.wall_velocity.(xu, t)
    @test (V[1, 2:Ny] .+ V[2, 2:Ny]) ./ 2 ≈ moving.west.wall_velocity.(yv, t)
    @test (V[Nx+2, 2:Ny] .+ V[Nx+1, 2:Ny]) ./ 2 ≈ moving.east.wall_velocity.(yv, t)
    U, V = randn(rng, Nx + 1, Ny + 2), randn(rng, Nx + 2, Ny + 1)
    IncompressibleCFD.apply_bc!(U, V, g, FREE, t)
    @test walls_zero(U, V)
    @test U[2:Nx, 1] == U[2:Nx, 2] && U[2:Nx, Ny+2] == U[2:Nx, Ny+1]
    @test V[1, 2:Ny] == V[2, 2:Ny] && V[Nx+2, 2:Ny] == V[Nx+1, 2:Ny]
end

# The implicit viscous solve must invert I - cL, L being laplacian! under the same conditions and
# wall velocities, on rectangles.
@testset "the Helmholtz solve inverts I - cL under each side's condition" begin
    cases = (sides(sliding(1.0), sliding(-2.0), sliding(3.0), sliding(0.5)), FREE,
             sides(FreeSlip(), sliding(1.5), FreeSlip(), sliding(-1.0)),
             sides(sliding(0.7), FreeSlip(), sliding(-0.3), FreeSlip()))
    for (Nx, Ny, Lx, Ly) in ((12, 8, 1.0, 1.0), (10, 6, 2.0, 0.7)), bcs in cases, c in (0.013, 5.0)
        g = Grid(Nx, Ny, Lx, Ly)
        rng = MersenneTwister(Nx + Ny)
        U, V = randn(rng, Nx + 1, Ny + 2), randn(rng, Nx + 2, Ny + 1)
        IncompressibleCFD.apply_bc!(U, V, g, bcs, 0.4)
        Lu, Lv = zero(U), zero(V)
        IncompressibleCFD.laplacian!(Lu, Lv, U, V, g)
        W, X = U .- c .* Lu, V .- c .* Lv
        IncompressibleCFD.helmholtz!(W, X, IncompressibleCFD.Helmholtz(g, bcs), g, c, bcs, 0.4)
        @test maximum(abs, W[2:Nx, 2:Ny+1] .- U[2:Nx, 2:Ny+1]) < 1e-12
        @test maximum(abs, X[2:Nx+1, 2:Ny] .- V[2:Nx+1, 2:Ny]) < 1e-12
    end
end

@testset "the Taylor–Green vortex solves Navier–Stokes under free-slip walls" begin
    pb = TaylorGreenVortex(Re = 37.0, U0 = 1.3, L = 2.0)
    ν, e = IncompressibleCFD.viscosity(pb), 1e-3                       # differencing step
    q(x, y, t) = IncompressibleCFD.exact_solution(pb, x, y, t)        # (u, v, p)
    for (x, y, t) in ((0.31, 0.77, 0.4), (1.8, 0.12, 1.7), (0.05, 1.5, 2.9))
        Q(a, b, c) = q(x + a, y + b, t + c)
        D(a, b, c) = (.-Q(2a, 2b, 2c) .+ 8 .* Q(a, b, c) .- 8 .* Q(-a, -b, -c) .+ Q(-2a, -2b, -2c)) ./ 12e
        D2(a, b) = (.-Q(2a, 2b, 0) .+ 16 .* Q(a, b, 0) .- 30 .* Q(0, 0, 0) .+ 16 .* Q(-a, -b, 0) .- Q(-2a, -2b, 0)) ./ 12e^2
        (u, v, _), qt, qx, qy, lap = Q(0, 0, 0), D(0, 0, e), D(e, 0, 0), D(0, e, 0), D2(e, 0) .+ D2(0, e)
        @test abs(qt[1] + u * qx[1] + v * qy[1] + qx[3] - ν * lap[1]) < 1e-6
        @test abs(qt[2] + u * qx[2] + v * qy[2] + qy[3] - ν * lap[2]) < 1e-6
        @test abs(qx[1] + qy[2]) < 1e-8
    end
    for s in (0.3, 1.1, 1.9), t in (0.0, 0.8), w in (0.0, 2.0)        # no normal velocity, no shear
        @test q(w, s, t)[1] == 0 && q(s, w, t)[2] == 0
        @test abs(q(w + e, s, t)[2] - q(w - e, s, t)[2]) < 1e-12 && abs(q(s, w + e, t)[1] - q(s, w - e, t)[1]) < 1e-12
    end
    @test IncompressibleCFD.velocity_scale(pb) == q(1.0, 0.0, 0.0)[1] == 1.3            # U0, at (L/2, 0)
    @test IncompressibleCFD.domain(TaylorGreenVortex()) == (1.0π, 1.0π)
    @test IncompressibleCFD.viscosity(TaylorGreenVortex(Re = 50.0)) ≈ 1 / 50       # Re = U0 / (k ν), k = 1
end

# The pressure is first order in time (ROADMAP), so the steps are small enough for the spatial error
# to dominate it.
@testset "MAC2 is second order on the Taylor–Green vortex with free-slip walls" begin
    for ts in (RK3CN(), AB2())
        r = mms_convergence(n -> MAC2(n), (16, 32, 64); pb = TaylorGreenVortex(Re = 100.0), ts, tend = 1.0, dt = 2.5e-3)
        @test all(>(1.9), r.order_u) && all(>(1.9), r.order_p)        # 1.98-2.09 observed
    end
end

# The ghost-cell closure of a no-slip wall has an O(1) truncation error in the first row of faces,
# which spreads into a layer of thickness √(νt): the order shows once the grid resolves it (at
# Re = 100 and t = 1 it is still 1.7 from N = 32 to 64). With walls that move, the pressure's time
# error is larger, hence the smaller step.
@testset "MAC2 is second order with no-slip walls moving on every side" begin
    tg = TaylorGreenVortex(Re = 10.0)
    r = mms_convergence(n -> MAC2(n), (16, 32); pb = WithBCs(tg, sliding_walls(tg)), tend = 2.0, dt = 2.0 / 3200)
    @test r.order_u[1] > 1.9 && r.order_p[1] > 1.9                    # 1.95 and 2.03 observed
end
