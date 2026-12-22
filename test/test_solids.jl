# Solid blocks (src/solids.jl, src/mac/solids.jl): the blocks and the problems that carry them, their
# cells and faces on MAC2's grid, what MAC2 takes along with them, and channels beside a block that
# match the narrower channels without one to rounding error, the block's side standing for a wall:
# one projection, then steps, laminar, with the k-ε model and its wall functions, and with the k-ω
# models and Spalart–Allmaras. And steps that allocate nothing. The laminar backward-facing step
# with an inlet channel and the turbulent step are the examples examples/backward_facing_step and
# examples/turbulent_backward_step.

@testset "solid blocks and the problems that carry them" begin
    b = SolidBlock((0, 1), (0.5, 2.0))
    @test b.x === (0.0, 1.0) && b.y === (0.5, 2.0)
    for (x, y) in (((1.0, 0.0), (0.0, 1.0)), ((0.0, 1.0), (1.0, 1.0)), ((0.0, NaN), (0.0, 1.0)), ((0.0, 1.0, 2.0), (0.0, 1.0)))
        @test_throws ArgumentError SolidBlock(x, y)
    end
    pb = PoiseuilleFlow(periodic = false)
    @test solids(pb) == () && !ICFD.has_solids(pb)
    w = WithSolids(pb, b)
    @test solids(w) == (b,) && ICFD.has_solids(w)
    c = SolidBlock((1.5, 2.0), (0.0, 0.5))
    @test solids(WithSolids(w, c)) == (b, c)
    @test_throws ArgumentError WithSolids(pb)
    @test ICFD.domain(w) == ICFD.domain(pb) && ICFD.viscosity(w) == ICFD.viscosity(pb) &&
          ICFD.boundary_conditions(w) == ICFD.boundary_conditions(pb) && ICFD.has_initial_velocity(w)
    # the other features' wrappers keep the blocks
    @test solids(WithViscosity(w, KEpsilon())) == (b,) && solids(WithScalars(w, (; T = Scalar(diffusivity = 0.1, bcs = INSULATED)))) == (b,)
    # the laminar step's inlet channel stands on one, which its type carries
    @test solids(BackwardFacingStep()) == () && ICFD.domain(BackwardFacingStep()) == (30.0, 1.0)
    @test (@inferred solids(BackwardFacingStep(inlet = 5.0, L = 20.0))) == (SolidBlock((0.0, 5.0), (0.0, 0.5)),)
    @test ICFD.domain(BackwardFacingStep(inlet = 5.0, L = 20.0)) == (25.0, 1.0)
    @test_throws ArgumentError BackwardFacingStep(inlet = -1.0)
    @test BackwardFacingStep(400, 15) === BackwardFacingStep(Re = 400.0, L = 15.0)     # the positional form as before
    # and the turbulent step on another
    ts = TurbulentBackwardStep(upstream = 20.0, downstream = 30.0)
    @test solids(ts) == (SolidBlock((0.0, 20.0), (0.0, 1.0)),) && ICFD.domain(ts) == (50.0, 9.0)
    @test ICFD.viscosity(ts) == 1 / 34_300 && ICFD.has_turbulence(ts)
    k, ε = 1.5 * 0.01^2, 0.09 * (1.5 * 0.01^2)^2 / (10 / 34_300)
    m = ICFD.viscosity_model(ts)
    @test m.bcs.k.west.value(5.0, 0.0) ≈ k && m.bcs.ε.west.value(5.0, 0.0) ≈ ε && m.bcs.k.south isa Neumann
    @test m.initial == (k = k, ε = ε)
    own = (south = Neumann(), east = Neumann(), north = Neumann(), west = Dirichlet(1e-3))
    @test ICFD.viscosity_model(TurbulentBackwardStep(model = KEpsilon(bcs = (k = own, ε = own)))).bcs.k === own
    inflow = ICFD.boundary_conditions(ts).west.velocity
    @test inflow(5.0, 0.0) == (1.0, 0.0) && inflow(0.5, 0.0) == (0.0, 0.0)
    for kw in ((Re = 0.0,), (upstream = -1.0,), (Tu = NaN,), (ratio = Inf,))
        @test_throws ArgumentError TurbulentBackwardStep(; kw...)
    end
    @test_throws ArgumentError TurbulentBackwardStep(model = KEpsilon(wall_functions = false))
    # the k-ω models' ω = k/ν_t at the inflow and k zero on the floor and ceiling; Spalart–Allmaras's
    # ν̃ whose ν_t is the inflow's
    νt = 10 / 34_300
    for model in (KOmega(), KOmegaSST())
        m = ICFD.viscosity_model(TurbulentBackwardStep(; model))
        @test m.bcs.k.west.value(5.0, 0.0) ≈ k && m.bcs.ω.west.value(5.0, 0.0) ≈ k / νt && m.initial == (k = k, ω = k / νt)
        @test m.bcs.k.south == m.bcs.k.north == Dirichlet(0.0) && m.bcs.ω.south isa Neumann && m.wall_treatment
    end
    m = ICFD.viscosity_model(TurbulentBackwardStep(model = SpalartAllmaras()))
    ν̃ = m.bcs.ν̃.west.value(5.0, 0.0)
    @test ICFD.eddy_viscosity(m, ν̃, 1 / 34_300) ≈ νt rtol = 1e-12
    @test m.initial == (ν̃ = ν̃,) && m.bcs.ν̃.north == Dirichlet(0.0)
    @test_throws ArgumentError TurbulentBackwardStep(model = KOmega(wall_treatment = false))
    @test_throws ArgumentError TurbulentBackwardStep(model = ChienKEpsilon())
end

@testset "a block's cells and faces on MAC2's grid" begin
    pb = PoiseuilleFlow(periodic = false)                              # [0, 2] x [0, 1], an outflow east
    grid(blocks...; d = MAC2(16, 8)) = ICFD.grid(d, WithSolids(pb, blocks...))
    s = grid(SolidBlock((0.5, 1.0), (0.25, 0.5))).solids               # 4 x 2 cells
    @test s.blocks == [(6, 9, 4, 5)] && count(s.solid) == 8           # cell i lies between faces i - 1 and i
    # the U faces of its rows: three inside each row next to the fluid's across the block's top or
    # bottom, two on its west and east sides; the V faces of its columns: one inside each end column
    # next to the fluid's across its west or east side, and the rest zero; every cell next to fluid
    @test length(s.ughost) == 6 && length(s.uzero) == 4 && length(s.vghost) == 2 && length(s.vzero) == 10
    @test all(((f, n, c),) -> abs(f[2] - n[2]) == 1 && c == -1, s.ughost) && length(s.cghost) == 8
    @test (CartesianIndex(9, 5), CartesianIndex(10, 5), CartesianIndex(9, 6)) in s.cghost   # a corner: two fluid cells
    # on a stretched grid a ghost is the image that vanishes on the side
    d = MAC2(16, 8; y = ClusteredSpacing(2.0))
    yf = cell_faces(ICFD.grid(d, pb)).y
    g = grid(SolidBlock((0.5, 1.0), (yf[3], yf[5])); d)
    @test all(((f, n, c),) -> c ≈ -ICFD.width(g.yaxis, f[2]) / ICFD.width(g.yaxis, n[2]) && c != -1, g.solids.ughost)
    # a block on closed sides takes ghosts on them, next to the sides' faces of the fluid: U's on the
    # inflow, V's on the south wall
    s = grid(SolidBlock((0.0, 0.5), (0.0, 0.25))).solids
    @test s.sghost == ([(CartesianIndex(1, 3), CartesianIndex(1, 4), -1.0)], [(CartesianIndex(5, 1), CartesianIndex(6, 1), -1.0)])
    # its edges on grid lines, two cells or more each way, apart from other blocks, in the domain
    msg(blocks...) = errmsg(() -> grid(blocks...))
    @test occursin("no grid line lies at x = 1.05", msg(SolidBlock((0.5, 1.05), (0.25, 0.5))))
    @test occursin("at least two cells across", msg(SolidBlock((0.5, 1.0), (0.25, 0.375))))
    @test occursin("neither overlap nor touch", msg(SolidBlock((0.5, 1.0), (0.25, 0.5)), SolidBlock((1.0, 1.5), (0.5, 0.75))))
    @test occursin("outside [0, 2.0]", msg(SolidBlock((1.5, 2.5), (0.0, 0.5))))
    w = WithSolids(pb, SolidBlock((0.5, 1.0), (0.25, 0.5)))
    @test ICFD.supports_solids(MAC2(16, 8), w) && !ICFD.supports_solids(MAC4(16), w)
    @test occursin("does not support solid blocks", errmsg(() -> ICFD.check_solids(DGSEM(4, 2, 3), w)))
end

@testset "what MAC2 takes along with solid blocks" begin
    pb = WithSolids(PoiseuilleFlow(periodic = false), SolidBlock((0.5, 1.0), (0.25, 0.5)))
    run1(pb, d = MAC2(16, 8), ts = RK3()) = errmsg(() -> simulate(pb, d, ts; dt = 1e-3, maxit = 1))
    @test occursin("explicit time schemes", run1(pb, MAC2(16, 8), RK3CN()))
    cavity = WithSolids(LidDrivenCavity(), SolidBlock((0.25, 0.5), (0.25, 0.5)))
    @test occursin("direct pressure solver", run1(cavity, MAC2(8; psolver = :cg)))
    @test occursin("scalars", run1(WithScalars(pb, (; T = Scalar(diffusivity = 0.1, bcs = INSULATED)))))
    @test occursin("variable density", run1(WithDensity(pb, PrescribedDensity((x, y, t) -> 1 + x; bounds = (1, 3)))))
    @test occursin("k-ε model with wall functions", run1(WithViscosity(pb, PowerLaw(consistency = 0.1, index = 0.5, bounds = (0, 5)))))
    walls = (south = Dirichlet(0.0), east = Neumann(), north = Dirichlet(0.0), west = Dirichlet(1e-3))
    @test occursin("without wall functions", run1(WithViscosity(pb, KEpsilon(wall_functions = false, bcs = (k = walls, ε = walls)))))
    @test occursin("has a LowReKEpsilon", run1(WithViscosity(pb, ChienKEpsilon(bcs = (k = walls, ε = walls)))))
    @test occursin("needs an open side", run1(cavity, MAC2(8)))
    # the k-ε model's wall functions see a block's sides inside the domain only
    @test occursin("on a periodic side", run1(WithSolids(TurbulentChannel(L = 2.0), SolidBlock((0.0, 0.5), (0.5, 1.0))), MAC2(16, 16)))
    # the k-ω models and Spalart–Allmaras, whose wall distances see a block's sides inside the domain only
    walls = (south = Dirichlet(0.0), east = Neumann(), north = Dirichlet(0.0), west = Dirichlet(1e-3))
    @test run1(WithViscosity(pb, SpalartAllmaras(bcs = (ν̃ = walls,)))) == ""
    @test run1(WithViscosity(pb, KOmegaSST(bcs = (k = walls, ω = merge(walls, (south = Neumann(), north = Neumann())))))) == ""
    @test occursin("on a periodic side", run1(WithSolids(TurbulentChannel(L = 2.0, model = KOmega()), SolidBlock((0.0, 0.5), (0.5, 1.0))),
                                              MAC2(16, 16)))
end

# A channel 1 wide and 2 long beside a solid block h thick, h = 0 being the plain channel: along x
# with the block in its bottom rows, or along y with the block in its west columns, or with far the
# block in its top rows or east columns. A parabola flows in, out through an outflow, from a
# disturbed start; model is nothing or a turbulence model, whose fields start disturbed too.
struct BlockChannel{M} <: Problem
    h::Float64
    along::Symbol
    far::Bool
    model::M
end
across(c::BlockChannel) = c.far ? 0.0 : c.h                       # where the channel starts across
ICFD.domain(c::BlockChannel) = c.along === :x ? (2.0, 1 + c.h) : (1 + c.h, 2.0)
ICFD.viscosity(c::BlockChannel) = 1 / (c.model === nothing ? 20 : 2e4)
ICFD.velocity_scale(::BlockChannel) = 1.5
ICFD.viscosity_model(c::BlockChannel) = c.model
parabola(c, s) = (r = s - across(c); 0 < r < 1 ? 6r * (1 - r) : 0.0)
function ICFD.boundary_conditions(c::BlockChannel)
    c.along === :x && return (south = NoSlip(), east = Outflow(), north = NoSlip(), west = Inflow((s, t) -> (parabola(c, s), 0.0)))
    return (south = Inflow((s, t) -> (0.0, parabola(c, s))), east = NoSlip(), north = Outflow(), west = NoSlip())
end
ICFD.has_initial_velocity(::BlockChannel) = true
function ICFD.initial_velocity(c::BlockChannel, x, y)
    a, s = c.along === :x ? (x, y) : (y, x)
    r = s - across(c)
    u = parabola(c, s) * (1 + 0.3 * sin(π * a)) + (0 < r < 1 ? 0.2 * sin(π * r) * cos(3a) : 0.0)
    w = 0 < r < 1 ? 0.1 * sin(2π * r) * sin(2a) : 0.0
    return c.along === :x ? (u, w) : (w, u)
end
function ICFD.solids(c::BlockChannel)
    c.h == 0 && return ()
    s = c.far ? (1.0, 1 + c.h) : (0.0, c.h)
    return c.along === :x ? (SolidBlock((0.0, 2.0), s),) : (SolidBlock(s, (0.0, 2.0)),)
end
# The channel's model of a kind: the k-ε model with wall functions, Wilcox's k-ω, SST or
# Spalart–Allmaras, its fields given at the inflow and k and ν̃ zero on the walls where the models
# resolve the sublayer.
function block_channel_model(along, h, far, kind = :kepsilon)
    N, Z, inflow = Neumann(), Dirichlet(0.0), along === :x ? :west : :south
    walls = along === :x ? (:south, :north) : (:west, :east)
    sides(v; wall = N) = merge((south = N, east = N, north = N, west = N), NamedTuple{walls}((wall, wall)),
                               NamedTuple{(inflow,)}((Dirichlet(v),)))
    f0(a, r) = 1 + 0.5 * sin(3a) * cos(2r)
    shift = far ? 0.0 : h
    disturbed(c) = (x, y) -> c * (along === :x ? f0(x, y - shift) : f0(y, x - shift))
    kind === :kepsilon && return KEpsilon(bcs = (k = sides(0.01), ε = sides(0.002)), initial = (k = disturbed(0.01), ε = 0.002))
    kind === :sa && return SpalartAllmaras(bcs = (ν̃ = sides(5e-4; wall = Z),), initial = (ν̃ = disturbed(5e-4),))
    bcs, initial = (k = sides(0.01; wall = Z), ω = sides(1.0)), (k = disturbed(0.01), ω = 1.0)
    return kind === :komega ? KOmega(; bcs, initial) : KOmegaSST(; bcs, initial)
end

# The block channel's fields less the plain channel's, over the plain channel's cells and faces.
function block_channel_differences(along, far, kind = nothing; nb = 4, n = 16, steps = 20, dt = 4e-3)
    h = nb / n
    model(h) = kind === nothing ? nothing : block_channel_model(along, h, far, kind)
    plain, blocked = BlockChannel(0.0, along, far, model(0.0)), BlockChannel(h, along, far, model(h))
    d(m) = along === :x ? MAC2(2n, n + m) : MAC2(n + m, 2n)
    a = simulate(plain, d(0), RK3(); dt, tend = steps * dt)
    b = simulate(blocked, d(nb), RK3(); dt, tend = steps * dt)
    A, B = a.state, b.state
    o = far ? 0 : nb
    at(X, I) = X[along === :x ? I + CartesianIndex(0, o) : I + CartesianIndex(o, 0)]
    # every face but the walls' (zero in both) and the ghosts beyond them
    du = maximum(abs(at(B.U, I) - A.U[I]) for I in CartesianIndices(A.U) if along === :y || 1 < I[2] < size(A.U, 2))
    dv = maximum(abs(at(B.V, I) - A.V[I]) for I in CartesianIndices(A.V) if along === :x || 1 < I[1] < size(A.V, 1))
    dp = maximum(abs(at(B.P, I) - A.P[I]) for I in CartesianIndices(A.P))
    kind === nothing && return (; du, dv, dp, divmax = b.divmax)
    cells = CartesianIndices((2:size(A.P, 1)+1, 2:size(A.P, 2)+1))
    df = map(f -> maximum(abs(at(B.T[f], I) - A.T[f][I]) for I in cells) / maximum(abs, A.T[f]), keys(A.T))
    near, side = along === :x ? (far ? (:north, :south) : (:south, :north)) : (far ? (:east, :west) : (:west, :east))
    dτ = maximum(abs, wall_shear_stress(B, blocked, 1, side) - wall_shear_stress(A, plain, near))
    return (; du, dv, dp, divmax = b.divmax, df, dτ, τ = maximum(abs, wall_shear_stress(A, plain, near)))
end

@testset "a channel beside a solid block is the channel without it" begin
    # one projection: the pressure solves the narrower channel's problem, which the solid cells do
    # not enter (their pressure is zero), and leaves every fluid cell free of divergence
    for (along, far) in ((:x, false), (:y, true))
        nb, n = 4, 16
        plain, blocked = BlockChannel(0.0, along, far, nothing), BlockChannel(nb / n, along, far, nothing)
        sts = map(((pb, m),) -> begin
                d = along === :x ? MAC2(2n, n + m) : MAC2(n + m, 2n)
                st, ws = ICFD.initial_state(d, pb), ICFD.workspace(d, pb, RK3())
                ICFD.apply_bc!(d, st, pb, 0.0)
                ICFD.project!(d, ws, st, 1e-2, pb, 0.0)
                (st, ICFD.max_divergence(d, ws, st))
            end, ((plain, 0), (blocked, nb)))
        (A, da), (B, db) = sts
        o = far ? 0 : nb
        P = along === :x ? B.P[:, o+1:o+n] : B.P[o+1:o+n, :]
        @test maximum(abs, P - A.P) < 1e-12 && da < 1e-12 && db < 1e-12
        @test maximum(abs, along === :x ? B.P[:, (far ? n : 0) .+ (1:nb)] : B.P[(far ? n : 0) .+ (1:nb), :]) < 1e-12
    end
    # steps, laminar and with each turbulence model, with the block on each of the channel's four
    # sides: the block's top, bottom, east and west sides each stand for a wall (the fields' relative
    # differences)
    for along in (:x, :y), far in (false, true)
        r = block_channel_differences(along, far)
        @test r.du < 1e-13 && r.dv < 1e-13 && r.dp < 1e-12 && r.divmax < 1e-12
        for kind in (:kepsilon, :komega, :sst, :sa)
            r = block_channel_differences(along, far, kind)
            @test r.du < 1e-13 && r.dv < 1e-13 && r.dp < 1e-12 && r.divmax < 1e-12
            @test all(<(1e-12), r.df) && r.dτ < 1e-14 * r.τ / 1e-3
        end
    end
    @test occursin("there is no solid block 2", errmsg(() -> wall_shear_stress(ICFD.initial_state(MAC2(32, 20), BlockChannel(0.25, :x, false, block_channel_model(:x, 0.25, false))), BlockChannel(0.25, :x, false, block_channel_model(:x, 0.25, false)), 2, :north)))
end

@testset "a MAC2 step with solid blocks allocates nothing" begin
    # behind a function barrier, as simulate's time loop: Julia 1.10 infers the workspace's type,
    # which d.psolver's value decides, only as MACWorkspace{...} where S for the larger models
    function measure_step(st, tw, ws, d, pb, ts)
        ICFD.advance!(st, tw, ws, d, pb, ts, 1, 0.0, 1e-3)
        bytes = @allocated ICFD.advance!(st, tw, ws, d, pb, ts, 2, 1e-3, 1e-3)
        ICFD.has_turbulence(pb) || return bytes
        ICFD.advance_turbulence!(d, ws, st, pb, 1e-3, 1e-3)
        return bytes + @allocated ICFD.advance_turbulence!(d, ws, st, pb, 2e-3, 1e-3)
    end
    function step_allocs(pb, d, ts)
        st, ws = ICFD.initial_state(d, pb), ICFD.workspace(d, pb, ts)
        return measure_step(st, ICFD.TimeWorkspace(ICFD.velocity(st), ICFD.scalar_fields(st)), ws, d, pb, ts)
    end
    for (pb, d) in ((BackwardFacingStep(inlet = 1.0, L = 3.0), MAC2(32, 8)),
                    (TurbulentBackwardStep(upstream = 4.0, downstream = 8.0), MAC2(24, 18)),
                    (TurbulentBackwardStep(upstream = 4.0, downstream = 8.0, model = KOmegaSST()), MAC2(24, 18)),
                    (TurbulentBackwardStep(upstream = 4.0, downstream = 8.0, model = SpalartAllmaras()), MAC2(24, 18)))
        for ts in (AB2(), RK3())
            @test step_allocs(pb, d, ts) == 0
        end
    end
end
