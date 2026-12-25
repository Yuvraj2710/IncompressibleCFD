# MAC2 in 3D (src/problems3.jl, src/mac/*3*.jl) and large-eddy simulation (src/les.jl,
# src/mac/stress3.jl): what a problem in 3D may ask for, the channel and the regularized lid, a 2D
# flow extruded along z against MAC2 in 2D, exact and manufactured solutions at second order, the
# solves, the models against their definitions, the stress with an eddy viscosity, and steps that
# allocate nothing.
const ICFD = IncompressibleCFD
const LA = IncompressibleCFD.LinearAlgebra

# A prescribed eddy viscosity ν_t = f(x, y, z), for the stress's tests.
struct FixedEddy{F} <: LESModel
    f::F
end
ICFD.eddy_viscosity(m::FixedEddy, G, h, x) = m.f(x...)[1]

# ν_t = ν0 (1 + a sin(2πx + 0.3) cos(2πy + 0.7) cos(2πz + 0.2)) on the unit cube, and its gradient.
struct EddyField
    ν0::Float64
    a::Float64
end
function (e::EddyField)(x, y, z)
    sx, cx = sincospi(2x + 0.3 / π); sy, cy = sincospi(2y + 0.7 / π); sz, cz = sincospi(2z + 0.2 / π)
    return e.ν0 * (1 + e.a * sx * cy * cz), 2π * e.ν0 * e.a .* (cx * cy * cz, -sx * sy * cz, -sx * cy * sz)
end

# The manufactured solution in 3D with the eddy viscosity e: its force less ∇·[2ν_t S(u)] =
# 2 (∇ν_t)·S + ν_t ∇²u along the exact, solenoidal u, so that its exact solution holds.
struct EddyManufactured <: ICFD.Problem3D
    pb::ManufacturedSolution3D
    e::EddyField
end
ICFD.viscosity_model(m::EddyManufactured) = FixedEddy(m.e)
for f in (:domain, :viscosity, :velocity_scale, :boundary_conditions, :has_initial_velocity, :has_exact_solution)
    @eval ICFD.$f(m::EddyManufactured) = ICFD.$f(m.pb)
end
ICFD.has_forcing(::EddyManufactured) = true
ICFD.initial_velocity(m::EddyManufactured, x, y, z) = ICFD.initial_velocity(m.pb, x, y, z)
ICFD.exact_solution(m::EddyManufactured, x, y, z, t) = ICFD.exact_solution(m.pb, x, y, z, t)
function ICFD.forcing(m::EddyManufactured, x, y, z, t)
    pb = m.pb
    _, G, lap = ICFD.mms3_fields(pb, x, y, z, pb.A * ICFD.mms_g(pb, t))
    νt, dν = m.e(x, y, z)
    f = ICFD.forcing(pb, x, y, z, t)
    return ntuple(a -> f[a] - (dν[1] * (G[a][1] + G[1][a]) + dν[2] * (G[a][2] + G[2][a]) + dν[3] * (G[a][3] + G[3][a]) + νt * lap[a]), 3)
end

@testset "what a problem in 3D may ask for" begin
    @test MAC2(8).Nz == 8 && MAC2(8, 6).Nz == 0 && MAC2(8, 6, 4).Nz == 4
    @test_throws ArgumentError simulate(LidDrivenCavity3D(), MAC2(8, 8), RK3CN(); tend = 0.01)
    @test_throws ArgumentError Grid3(8, 8, 7)
    @test_throws ArgumentError MAC2(8, 8, 6; z = ClusteredSpacing(0.0))
    @test_throws ErrorException simulate(LidDrivenCavity3D(), MAC4(8), RK3CN(); tend = 0.01)
    @test_throws ArgumentError simulate(WithViscosity(LidDrivenCavity(), WALE()), MAC2(8), RK3CN(); tend = 0.01)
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
    @test_throws ArgumentError DynamicSmagorinsky(average = (:x, :x))
    @test_throws ArgumentError DynamicSmagorinsky(average = (:r,))
    @test_throws ArgumentError WALE(constant = -1)
end

@testset "the channel and the regularized lid in 3D" begin
    @test_throws ArgumentError TurbulentChannel3D(Re_τ = 0)
    @test_throws ArgumentError TurbulentChannel3D(Lz = Inf)
    @test_throws ArgumentError TurbulentChannel3D(amplitude = -0.1)
    pb, calm = TurbulentChannel3D(), TurbulentChannel3D(amplitude = 0)
    @test ICFD.domain(pb) == (2π, 2.0, Float64(π)) && ICFD.viscosity(pb) == 1 / 180 && ICFD.forcing(pb, 0.1, 0.2, 0.3, 0.0) == (1.0, 0.0, 0.0)
    ICFD.validate_bcs(ICFD.boundary_conditions(pb))
    u0(p, x, y, z) = ICFD.initial_velocity(p, x, y, z)
    # the perturbation vanishes at the walls, has no divergence, and is periodic along x and z
    h, pts = 1e-4, [(x, y, z) for x in (0.0, 1.1, 4.0), y in (0.2, 0.9, 1.7), z in (0.0, 0.8, 2.9)]
    @test all(p -> u0(pb, p[1], 0.0, p[3]) == (0.0, 0.0, 0.0) && u0(pb, p[1], 2.0, p[3]) == (0.0, 0.0, 0.0), pts)
    divergence(x, y, z) = ((u0(pb, x + h, y, z)[1] - u0(pb, x - h, y, z)[1]) + (u0(pb, x, y + h, z)[2] - u0(pb, x, y - h, z)[2]) +
                           (u0(pb, x, y, z + h)[3] - u0(pb, x, y, z - h)[3])) / 2h
    @test maximum(p -> abs(divergence(p...)), pts) < 1e-6
    @test all(p -> all(isapprox.(u0(pb, p[1] + 2π, p[2], p[3] - π), u0(pb, p...); atol = 1e-12)), pts)
    # it has no mean over the planes along the walls, so the bulk velocity is the 1/7 law's, U_b
    xs, zs = range(0, 2π, length = 25)[1:24], range(0, π, length = 25)[1:24]
    @test maximum(c -> abs(sum(u0(pb, x, 0.4, z)[c] - u0(calm, x, 0.4, z)[c] for x in xs, z in zs)), 1:3) < 1e-12 * 24^2
    @test u0(calm, 0.0, 1.0, 0.0)[1] ≈ 8 / 7 * ICFD.channel_bulk(180.0) && u0(calm, 0.0, 0.3, 0.0)[2:3] == (0.0, 0.0)
    # with the dynamic model averaged over the planes along the walls, one coefficient for each plane
    p = WithViscosity(pb, DynamicSmagorinsky(average = (:x, :z)))
    d = MAC2(8, 12, 8; y = ClusteredSpacing(1.5))
    s = simulate(p, d, RK3CN(); tend = 0.05, dt = 0.01)
    w = ICFD.workspace(d, p, RK3CN())
    ICFD.stress_divergence!(map(zero, ICFD.velocity(s.state)), d, w, s.state, p, s.t)
    C = (w.visc.νc[2:end-1, 2:end-1, 2:end-1] .- ICFD.viscosity(p)) ./ w.visc.dyn.D[2:end-1, 2:end-1, 2:end-1]
    @test any(c -> c > 0, filter(!isnan, C))
    @test all(j -> (c = filter(!isnan, C[:, j, :]); isempty(c) || maximum(c) - minimum(c) < 1e-12), 1:12)
    # the regularized lid: its full speed in the middle, at rest along its edges and beyond them, and
    # quadratically so near them, its gradient vanishing there too
    lid = LidDrivenCavity3D(Re = 12_000.0, Lx = 2.0, regularized = true)
    f(x, z) = ICFD.lid_profile(lid, x, z)
    @test f(1.0, 0.5) == 1 && f(0.0, 0.3) == f(1.3, 1.0) == f(-0.1, 0.5) == f(0.4, 1.2) == 0
    @test f(1e-6, 0.5) < 1e-9 && f(1.4, 1 - 1e-7) < 1e-9 && 0 < f(0.3, 0.2) < 1
    @test ICFD.boundary_conditions(lid).north.wall_velocity(1.0, 0.5, 0.0) == (1.0, 0.0)
    @test ICFD.lid_profile(LidDrivenCavity3D(), 0.0, 0.0) == 1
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
    # the stress with a variable eddy viscosity, from 0.1 to 0.3 against ν = 0.1
    r = mms_convergence(n -> MAC2(n), (8, 16); pb = EddyManufactured(mms, EddyField(0.2, 0.5)), tend = 0.5)
    @test all(>(1.85), r.order_u) && all(>(1.85), r.order_p)
    r = mms_convergence(n -> MAC2(n; x = c, y = c, z = c), (8, 16); pb = EddyManufactured(mms, EddyField(0.2, 0.5)), tend = 0.5)
    @test all(>(1.8), r.order_u)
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

@testset "the models of large-eddy simulation" begin
    h, x = (0.1, 0.1, 0.1), (0.0, 0.0, 0.0)
    shear = ((0.0, 3.0, 0.0), (0.0, 0.0, 0.0), (0.0, 0.0, 0.0))
    @test ICFD.eddy_viscosity(Smagorinsky(), shear, h, x) ≈ (0.18 * 0.1)^2 * 3
    @test ICFD.eddy_viscosity(Smagorinsky(damping = (x, y, z) -> 0.5), shear, h, x) ≈ (0.09 * 0.1)^2 * 3
    @test ICFD.eddy_viscosity(WALE(), shear, h, x) == 0 && ICFD.eddy_viscosity(Vreman(), shear, h, x) == 0
    @test ICFD.eddy_viscosity(WALE(), ntuple(_ -> (0.0, 0.0, 0.0), 3), h, x) == 0
    @test ICFD.eddy_viscosity(Vreman(), ntuple(_ -> (0.0, 0.0, 0.0), 3), h, x) == 0
    A = [0.3 -1.2 0.5; 0.8 0.1 -0.7; -0.4 0.9 -0.4]                      # traceless
    G = Tuple(Tuple(A[a, :]) for a in 1:3)
    S, Ω = (A + A') / 2, (A - A') / 2
    I1, I2, I5 = LA.tr(S^2), LA.tr(Ω^2), LA.tr(S^2 * Ω^2)
    J = (I1 + I2)^2 / 6 + 2 * (I5 - I1 * I2 / 2)                            # S^d:S^d in invariants
    @test ICFD.eddy_viscosity(WALE(), G, h, x) ≈ (WALE().constant * 0.1)^2 * J^1.5 / (I1^2.5 + J^1.25)
    β = A * LA.Diagonal([0.01, 0.04, 0.09]) * A'                            # Δ_m² α_mi α_mj, α = Aᵀ
    B = β[1, 1] * β[2, 2] - β[1, 2]^2 + β[1, 1] * β[3, 3] - β[1, 3]^2 + β[2, 2] * β[3, 3] - β[2, 3]^2
    @test ICFD.eddy_viscosity(Vreman(), G, (0.1, 0.2, 0.3), x) ≈ 0.07 * sqrt(B / sum(abs2, A))
    @test ICFD.eddy_viscosity(Smagorinsky(), G, (0.1, 0.2, 0.3), x) ≈ (0.18 * cbrt(0.006))^2 * sqrt(2 * sum(abs2, S))
    # invariant under rotations of the axes, the filter being isotropic
    Q = [cos(0.4) -sin(0.4) 0; sin(0.4) cos(0.4) 0; 0 0 1] * [1 0 0; 0 cos(1.1) -sin(1.1); 0 sin(1.1) cos(1.1)]
    R = Q * A * Q'
    GR = Tuple(Tuple(R[a, :]) for a in 1:3)
    for m in (Smagorinsky(), WALE(), Vreman())
        @test ICFD.eddy_viscosity(m, GR, h, x) ≈ ICFD.eddy_viscosity(m, G, h, x) rtol = 1e-12
    end
end

@testset "the stress with an eddy viscosity" begin
    # with ν_t = 0 it is ν∇²u on a projected velocity
    pb = WithViscosity(LidDrivenCavity3D(Re = 400.0), FixedEddy((x, y, z) -> 0.0))
    d = MAC2(12, 8, 10; x = ClusteredSpacing(1.5))
    s = simulate(pb, d, RK3CN(); tend = 0.1)
    ws = ICFD.workspace(d, pb, RK3CN())
    S, L = map(zero, ICFD.velocity(s.state)), map(zero, ICFD.velocity(s.state))
    @test ICFD.stress_divergence!(S, d, ws, s.state, pb, s.t) == ICFD.viscosity(pb)
    ICFD.laplacian!(L, d, ws, s.state, pb, s.t)
    @test maximum(maximum(abs, a .- ICFD.viscosity(pb) .* b) for (a, b) in zip(S, L)) < 1e-12
    # the models on a cavity at Re = 5000: a nonnegative, finite eddy viscosity, and with the dynamic
    # model averaged along z, one coefficient for every cell of a line along z
    for m in (Smagorinsky(), WALE(), Vreman(), DynamicSmagorinsky(), DynamicSmagorinsky(average = (:z,)))
        p = WithViscosity(LidDrivenCavity3D(Re = 5000.0), m)
        d = MAC2(12)
        s = simulate(p, d, RK3CN(); tend = 0.5)
        w = ICFD.workspace(d, p, RK3CN())
        νmax = ICFD.stress_divergence!(map(zero, ICFD.velocity(s.state)), d, w, s.state, p, s.t)
        νt = w.visc.νc .- ICFD.viscosity(p)
        @test all(isfinite, νt) && minimum(νt) >= 0 && νmax == maximum(w.visc.νc) > ICFD.viscosity(p)
        if m isa DynamicSmagorinsky && m.averaged[3]
            C = (w.visc.νc[2:end-1, 2:end-1, 2:end-1] .- ICFD.viscosity(p)) ./ w.visc.dyn.D[2:end-1, 2:end-1, 2:end-1]
            @test all(i -> all(j -> all(isnan, C[i, j, :]) || maximum(C[i, j, :]) - minimum(C[i, j, :]) < 1e-12, 1:12), 1:12)
        end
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
    for m in (Smagorinsky(), WALE(), Vreman(), DynamicSmagorinsky(), DynamicSmagorinsky(average = (:x, :z)))
        @test step_allocs(WithViscosity(LidDrivenCavity3D(), m), MAC2(8), RK3CN()) == 0
    end
end
