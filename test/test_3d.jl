# MAC2 in 3D (src/problems3.jl, src/mac/*3*.jl): what a problem in 3D may ask for, a 2D flow
# extruded along z against MAC2 in 2D, exact and manufactured solutions at second order, the solves,
# and steps that allocate nothing.
const ICFD = IncompressibleCFD

@testset "what a problem in 3D may ask for" begin
    @test MAC2(8).Nz == 8 && MAC2(8, 6).Nz == 0 && MAC2(8, 6, 4).Nz == 4
    @test_throws ArgumentError simulate(LidDrivenCavity3D(), MAC2(8, 8), RK3CN(); tend = 0.01)
    @test_throws ArgumentError Grid3(8, 8, 7)
    @test_throws ArgumentError MAC2(8, 8, 6; z = ClusteredSpacing(0.0))
    @test_throws ErrorException simulate(LidDrivenCavity3D(), MAC4(8), RK3CN(); tend = 0.01)
    @test_throws ErrorException simulate(WithViscosity(LidDrivenCavity3D(), Carreau(zero_shear = 0.01, time = 1.0, index = 0.5)),
                                         MAC2(8), RK3CN(); tend = 0.01)
    @test_throws ArgumentError simulate(LidDrivenCavity3D(), MAC2(8; scheme = VanLeer()), RK3CN(); tend = 0.01)
    @test_throws ArgumentError simulate(LidDrivenCavity3D(), MAC2(8; psolver = :cg), RK3CN(); tend = 0.01)
    insulated = (south = Neumann(0.0), east = Neumann(0.0), north = Neumann(0.0), west = Neumann(0.0))
    @test_throws ErrorException simulate(WithScalars(LidDrivenCavity3D(), (T = Scalar(diffusivity = 0.01, bcs = insulated),)), MAC2(8),
                                         RK3CN(); tend = 0.01)
    bcs = ICFD.all_faces(NoSlip())
    ICFD.validate_bcs(bcs)
    ICFD.validate_bcs(merge(bcs, (north = NoSlip((s1, s2, t) -> (1.0, 0.5)), west = Periodic(), east = Periodic())))
    @test_throws ErrorException ICFD.validate_bcs(merge(bcs, (west = Periodic(),)))          # periodic on one side only
    @test_throws ErrorException ICFD.validate_bcs(merge(bcs, (west = Inflow((y, z, t) -> (1.0, 0.0, 0.0)),)))
    @test_throws ErrorException ICFD.validate_bcs(merge(bcs, (east = Outflow(),)))
    @test_throws ErrorException ICFD.validate_bcs(merge(bcs, (north = NoSlip((s, t) -> 1.0),)))  # a wall's velocity in 2D
end

@testset "a 2D flow extruded along z repeats MAC2 in 2D" begin
    cases = [(LidDrivenCavity(Re = 100.0), MAC2(16), MAC2(16, 16, 4)),
             (TaylorGreenVortex(periodic = true), MAC2(16), MAC2(16, 16, 4)),
             (TaylorGreenVortex(), MAC2(12, 16), MAC2(12, 16, 2)),
             (CouetteFlow(), MAC2(8, 12; y = ClusteredSpacing(1.5)), MAC2(8, 12, 2; y = ClusteredSpacing(1.5))),
             (PoiseuilleFlow(), MAC2(16, 8; y = ClusteredSpacing(1.5)), MAC2(16, 8, 4; y = ClusteredSpacing(1.5)))]
    for (pb, d2, d3) in cases, ts in (Euler(), AB2(), RK3(), RK3CN())
        dt = 0.5 * ICFD.stable_dt(d2, pb, ts)
        s2 = simulate(pb, d2, ts; tend = 20dt, dt)
        s3 = simulate(Extruded(pb; Lz = 0.25), d3, ts; tend = 20dt, dt)
        U3, V3, W3, P3 = s3.state.U, s3.state.V, s3.state.W, s3.state.P
        scale = maximum(abs, s2.state.U) + maximum(abs, s2.state.V)
        e = maximum(k -> max(maximum(abs, U3[:, :, k] .- s2.state.U), maximum(abs, V3[:, :, k] .- s2.state.V)), 2:d3.Nz+1)
        ep = maximum(k -> maximum(abs, (P3[:, :, k] .- sum(P3[:, :, k]) / length(s2.state.P)) .-
                                       (s2.state.P .- sum(s2.state.P) / length(s2.state.P))), 1:d3.Nz)
        @test e <= 1e-12 * scale && maximum(abs, W3) == 0 && ep <= 1e-11 * (1 + maximum(abs, s2.state.P))
        @test maximum(abs, s3.u_cl .- s2.u_cl) <= 1e-12 * scale
    end
end

@testset "exact and manufactured solutions in 3D converge at second order" begin
    r = mms_convergence(n -> MAC2(n), (8, 16); pb = BeltramiFlow(Re = 100.0), tend = 0.5)
    @test all(>(1.85), r.order_u) && all(>(1.85), r.order_p)
    r = mms_convergence(n -> MAC2(n), (8, 16); pb = BeltramiFlow(Re = 100.0), ts = RK3(), tend = 0.5)
    @test all(>(1.85), r.order_u)
    mms = ManufacturedSolution3D(Re = 10.0, transient = true)
    c = ClusteredSpacing(1.2)
    for make in (n -> MAC2(n), n -> MAC2(n; x = c, y = c, z = c))
        r = mms_convergence(make, (8, 16); pb = mms, tend = 0.5)
        @test all(>(1.85), r.order_u) && all(>(1.65), r.order_p)
    end
    box = ManufacturedSolution3D(Re = 10.0, transient = true, Lx = 2.0, Lz = 1.5)
    r = mms_convergence(n -> MAC2(2n, n, 3n ÷ 2), (8, 16); pb = box, tend = 0.5)
    @test all(>(1.85), r.order_u) && all(>(1.85), r.order_p)
end

@testset "the solves in 3D" begin
    walls = ICFD.all_faces(NoSlip())
    periodic = merge(walls, (west = Periodic(), east = Periodic(), back = Periodic(), front = Periodic()))
    for (bcs, spacing) in ((walls, UniformSpacing()), (walls, ClusteredSpacing(1.3)), (periodic, ClusteredSpacing(1.3)))
        g = Grid3(8, 6, 10, 1.0, 0.7, 1.3, ICFD.grid_ends3(bcs); y = spacing)
        s = ICFD.FFTSolver3(g)
        R = [sin(1.3i + 0.7j - 0.4k) for i in 1:8, j in 1:6, k in 1:10]
        R .-= sum(R .* [ICFD.width(g.xaxis, i + 1) * ICFD.width(g.yaxis, j + 1) * ICFD.width(g.zaxis, k + 1) for i in 1:8, j in 1:6, k in 1:10]) /
              (1.0 * 0.7 * 1.3)
        X = zeros(8, 6, 10)
        ICFD.solve_poisson!(X, R, s.fd)
        # the discrete Laplacian of X, the divergence of its gradient on the faces, gives R back
        f = Fields3(g)
        ICFD.add_pressure_gradient!(f.U, f.V, f.W, X, g, 1.0)
        ICFD.apply_bc!(f.U, f.V, f.W, g, bcs, 0.0)
        D = zeros(8, 6, 10)
        ICFD.divergence!(D, f.U, f.V, f.W, g)
        @test maximum(abs, D .- R) < 1e-10 * maximum(abs, R)
    end
end

@testset "a MAC2 step in 3D allocates nothing" begin
    function step_allocs(pb, d, ts)
        st, ws = ICFD.initial_state(d, pb), ICFD.workspace(d, pb, ts)
        tw = ICFD.TimeWorkspace(ICFD.velocity(st), ICFD.scalar_fields(st), nothing)
        ICFD.advance!(st, tw, ws, d, pb, ts, 1, 0.0, 1e-3)
        ICFD.advance!(st, tw, ws, d, pb, ts, 2, 1e-3, 1e-3)
        return @allocated ICFD.advance!(st, tw, ws, d, pb, ts, 3, 2e-3, 1e-3)
    end
    for ts in (Euler(), AB2(), RK3(), RK3CN())
        @test step_allocs(LidDrivenCavity3D(), MAC2(8), ts) == 0
        @test step_allocs(BeltramiFlow(), MAC2(8, 6, 4; y = ClusteredSpacing(1.2)), ts) == 0
    end
end
