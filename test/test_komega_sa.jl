# The models that resolve the viscous sublayer without damping functions (src/komega.jl,
# src/spalart_allmaras.jl, src/mac/wall_resolved.jl, src/mac/komega.jl, src/mac/spalart_allmaras.jl):
# Wilcox's k-ω, Menter's SST and Spalart–Allmaras. Their constants and point functions, the slope of
# Spalart–Allmaras's terms, their conditions, the wall distances and ω's wall values, manufactured
# solutions (second order in space), and steps that allocate nothing. The channel against the DNS is
# the example examples/turbulent_channel.

# Conditions of k and ω for a channel without the wall treatment.
function own_bcs_channel()
    P = Periodic()
    return (k = (south = Dirichlet(0.0), east = P, north = Dirichlet(0.0), west = P),
            ω = (south = Dirichlet(1e3), east = P, north = Dirichlet(1e3), west = P))
end

@testset "the k-ω models" begin
    m = KOmega()
    @test (m.βstar, m.β0, m.γ, m.σk, m.σω, m.σd0, m.Clim) == (0.09, 0.0708, 13 / 25, 0.6, 0.5, 0.125, 7 / 8)
    @test !m.production_limiter && m.wall_treatment && m.scheme isa VanLeer && ICFD.wall_β(m) == 0.0708
    s = KOmegaSST()
    @test (s.σk1, s.σω1, s.β1, s.σk2, s.σω2, s.β2, s.a1) == (0.85, 0.5, 0.075, 1.0, 0.856, 0.0828, 0.31)
    @test s.γ1 ≈ 0.5532 atol = 1e-4                                                 # βi/β* - σωi κ²/√β*
    @test s.γ2 ≈ 0.4404 atol = 1e-4
    @test s.production_limiter && s.wall_treatment && ICFD.wall_β(s) == 0.075
    @test ICFD.field_names(m) == ICFD.field_names(s) == (:k, :ω)
    for bad in ((; β0 = -1.0), (; Clim = 0.0), (; σd0 = -0.1), (; γ = Inf))
        @test_throws ArgumentError KOmega(; bad...)
    end
    @test_throws ArgumentError KOmegaSST(a1 = 0.0)
    @test_throws ArgumentError KOmega(initial = (k = 1.0,))                         # ω's too
    # ν_t = k/ω̂, the stress limiter ω̂ = max(ω, Clim √(γ̇²/β*)); SST's a1 k/max(a1 ω, Ω F2)
    @test ICFD.eddy_viscosity(m, 2.0, 4.0, 0.0) == 0.5
    @test ICFD.eddy_viscosity(m, 2.0, 4.0, 0.09 * (8 / 0.875)^2) ≈ 0.25
    @test ICFD.eddy_viscosity(m, 0.0, 4.0, 1.0) == 0 && ICFD.eddy_viscosity(m, -1.0, 4.0, 1.0) == 0
    @test ICFD.eddy_viscosity(s, 2.0, 4.0, 0.0, 1.0) ≈ 0.5
    @test ICFD.eddy_viscosity(s, 2.0, 4.0, 10.0, 1.0) ≈ 0.062 && ICFD.eddy_viscosity(s, 2.0, 4.0, 10.0, 0.0) ≈ 0.5
    # F1 and F2: one at a wall, zero away from every wall
    @test ICFD.sst_F1(s, 1e-2, 10.0, 1e-4, 1e-5, 0.0) ≈ 1 && ICFD.sst_F2(s, 1e-2, 10.0, 1e-4, 1e-5) ≈ 1
    @test ICFD.sst_F1(s, 1e-2, 10.0, Inf, 1e-5, 0.0) == 0 && ICFD.sst_F2(s, 1e-2, 10.0, Inf, 1e-5) == 0
    @test 0 < ICFD.sst_F1(s, 1e-2, 10.0, 0.3, 1e-5, 0.0) < 1
    @test ICFD.blend(1.0, 2.0, 3.0) == 2 && ICFD.blend(0.0, 2.0, 3.0) == 3
end

@testset "Spalart–Allmaras" begin
    m = SpalartAllmaras()
    @test (m.cb1, m.σ, m.cb2, m.κ, m.cw2, m.cw3, m.cv1, m.ct3, m.ct4, m.c2, m.c3) ==
          (0.1355, 2 / 3, 0.622, 0.41, 0.3, 2.0, 7.1, 1.2, 0.5, 0.7, 0.9)
    @test m.cw1 ≈ 3.2391 atol = 1e-4
    @test ICFD.field_names(m) == (:ν̃,)
    @test_throws ArgumentError SpalartAllmaras(cv1 = -1.0)
    @test_throws ArgumentError SpalartAllmaras(ct3 = -1.0)
    @test SpalartAllmaras(ct3 = 0).ct3 == 0                                         # SA-noft2
    @test ICFD.sa_fv1(m, 7.1) ≈ 0.5 && ICFD.sa_fv2(m, 0.0) == 1 && ICFD.sa_ft2(m, 0.0) == 1.2
    @test ICFD.eddy_viscosity(m, 7.1e-3, 1e-3) ≈ 3.55e-3 && ICFD.eddy_viscosity(m, -1.0, 1e-3) == 0
    # S̃'s limiter: continuous where it starts, S̄ = -c2 Ω, and S̃ between 0.1Ω and 0.3Ω beyond
    @test ICFD.sa_S̃(m, 1.0, -0.7) ≈ 0.3
    @test ICFD.sa_S̃(m, 1.0, -0.7 - 1e-9) ≈ 0.3 atol = 1e-8
    @test all(S̄ -> 0.1 < ICFD.sa_S̃(m, 2.0, S̄) / 2 < 0.3, (-1.5, -10.0, -1e6))
    # fw = 1 at r = 1, and r is capped at 10, where S̃ vanishes too
    @test ICFD.sa_fw(m, 0.41^2 * 0.25, 1.0, 0.5) ≈ 1
    @test ICFD.sa_fw(m, 1.0, 1e-9, 1.0) == ICFD.sa_fw(m, 1.0, 0.0, 1.0) ≈ ICFD.sa_fw(m, 10.0, 1 / 0.41^2, 1.0)
    # in the log layer, ν̃ = κ y u_τ and Ω = u_τ/(κ y), the terms balance the diffusion's
    # (1 + cb2) κ² u_τ²/σ (cw1's definition) as χ grows
    for y in (0.1, 1.0)
        P, E = ICFD.sa_rates(m, 0.41y, 1 / (0.41y), y, 0.41y / 1e4)
        @test abs((P - E) * 0.41y + 1.622 * 0.41^2 / m.σ) < 1e-3                  # 1.5e-4 observed
    end
    # away from every wall only the production remains
    P, E = ICFD.sa_rates(m, 1e-2, 2.0, Inf, 1e-3)
    @test P ≈ m.cb1 * 2 && E == 0
    # the slope of the terms Q = (P - E) ν̃ through every function of ν̃ in them, against differences
    Q(ν̃, Ω, d, ν) = ((P, E) = ICFD.sa_rates(m, ν̃, Ω, d, ν); (P - E) * ν̃)
    ν = 1 / 392.24
    for χ in (1e-3, 0.5, 2.9, 20.0, 100.0), Ω in (0.0, 1.0, 400.0), d in (1e-3, 0.0178, 1.0, Inf)
        ν̃ = χ * ν
        δ = 1e-6 * ν̃
        @test ICFD.sa_slope(m, ν̃, Ω, d, ν) ≈ (Q(ν̃ + δ, Ω, d, ν) - Q(ν̃ - δ, Ω, d, ν)) / 2δ rtol = 1e-6 atol = 1e-9
    end
    # in the buffer layer the destruction grows so steeply that the slope is many times the rate
    P, E = ICFD.sa_rates(m, 2.9ν, 0.84 / ν, 7ν, ν)
    @test -ICFD.sa_slope(m, 2.9ν, 0.84 / ν, 7ν, ν) > 10E
end

@testset "the conditions of the k-ω models and Spalart–Allmaras" begin
    channel = ICFD.boundary_conditions(TurbulentChannel())
    for m in (KOmega(), KOmegaSST())
        b = ICFD.turbulence_bcs(m, channel)
        @test b.k.south == Dirichlet(0.0) && b.k.north == Dirichlet(0.0) && b.ω.south isa Neumann
        @test b.k.east isa Periodic && b.ω.west isa Periodic
    end
    b = ICFD.turbulence_bcs(SpalartAllmaras(), channel)
    @test b.ν̃.south == Dirichlet(0.0) && b.ν̃.east isa Periodic
    inflow = (south = NoSlip(), east = Outflow(), north = FreeSlip(), west = Inflow((y, t) -> (1.0, 0.0)))
    for m in (KOmega(), KOmegaSST(), SpalartAllmaras())
        @test occursin("an inflow needs", errmsg(() -> ICFD.turbulence_bcs(m, inflow)))
    end
    b = ICFD.turbulence_bcs(SpalartAllmaras(), merge(inflow, (west = Periodic(), east = Periodic())))
    @test b.ν̃.north isa Neumann                                                    # a free-slip wall
    @test occursin("without the wall treatment", errmsg(() -> ICFD.turbulence_bcs(KOmega(wall_treatment = false), channel)))
    own = own_bcs_channel()
    @test ICFD.turbulence_bcs(KOmega(wall_treatment = false, bcs = own), channel) === own
    # the initial fields: by default k₀ = 1.5 (0.05 U)² and the length 0.07ℓ, ℓ = 1 the channel's length
    pb = TurbulentChannel(model = KOmega())
    k, ω = ICFD.initial_turbulence(KOmega(), pb)
    k0 = 1.5 * (0.05 * ICFD.velocity_scale(pb))^2
    @test k(0.3, 0.4) ≈ k0 && ω(0.3, 0.4) ≈ sqrt(k0) / (0.09^0.25 * 0.07)
    (ν̃,) = ICFD.initial_turbulence(SpalartAllmaras(), pb)
    @test ν̃(0.3, 0.4) ≈ 0.09^0.25 * sqrt(k0) * 0.07                                # the k-ε models' ν_t
    k, ω = ICFD.initial_turbulence(KOmega(initial = (k = 2.0, ω = (x, y) -> x + y)), pb)
    @test k(0.3, 0.4) == 2 && ω(0.3, 0.4) ≈ 0.7
end

@testset "the wall distances and ω's wall values" begin
    g = ICFD.grid(MAC2(4, 8), TurbulentChannel())                       # [0, 4] x [0, 2], cells 0.25 high
    flow = ICFD.boundary_conditions(TurbulentChannel())
    d = ICFD.wall_distances(g, flow, nothing)
    y = [ICFD.cell_at(g.yaxis, j) for j in 2:9]
    @test all(d[i, j] ≈ min(y[j-1], 2 - y[j-1]) for i in 2:5, j in 2:9)
    dn = ICFD.wall_cell_distances(g, flow)
    @test all(==(0.125), dn[2:5, [2, 9]]) && all(isinf, dn[2:5, 3:8])
    # a solid block's sides are walls too: distance to the rectangle [0.5, 1] x [0.25, 0.5]
    pb = WithSolids(PoiseuilleFlow(periodic = false), SolidBlock((0.5, 1.0), (0.25, 0.5)))
    g = ICFD.grid(MAC2(16, 8), pb)                                       # [0, 2] x [0, 1], cells 0.125
    d = ICFD.wall_distances(g, ICFD.boundary_conditions(pb), nothing)
    @test d[5, 4] ≈ 0.0625 && d[5, 6] ≈ hypot(0.0625, 0.0625) && d[7, 7] ≈ 0.1875 && d[12, 2] ≈ 0.0625
    dn = ICFD.wall_cell_distances(g, ICFD.boundary_conditions(pb))
    @test dn[5, 4] == dn[10, 5] == dn[7, 6] == dn[7, 3] == 0.0625 && isinf(dn[5, 6]) && isinf(dn[7, 4])   # not in it
    # the problem's own distance, as a manufactured solution has
    @test ICFD.wall_distance(manufactured_turbulence(model = KOmega())) isa ICFD.ManufacturedDistance
    @test ICFD.wall_distance(manufactured_turbulence()) === nothing && ICFD.wall_distance(TurbulentChannel()) === nothing
    d = ICFD.wall_distances(ICFD.grid(MAC2(8), ManufacturedSolution()), ICFD.boundary_conditions(ManufacturedSolution()),
                            (x, y) -> x + 2y)
    @test d[3, 4] ≈ 0.1875 + 2 * 0.3125
    # ω's sublayer value at the cells next to the walls, 6ν/(β y_p²), and none without the treatment
    pb = TurbulentChannel(model = KOmega())
    g = ICFD.grid(MAC2(4, 8), pb)
    ν = ICFD.viscosity(pb)
    for m in (KOmega(), KOmegaSST())
        ωw = ICFD.wall_omega(g, m, flow, ν)
        @test all(≈(6ν / (ICFD.wall_β(m) * 0.125^2)), ωw[2:5, [2, 9]]) && all(iszero, ωw[2:5, 3:8])
    end
    @test all(iszero, ICFD.wall_omega(g, KOmega(wall_treatment = false, bcs = own_bcs_channel()), flow, ν))
    # and the state starts with them
    st = ICFD.initial_state(MAC2(4, 8), pb)
    @test st.T.ω[3, 2] ≈ 6ν / (0.0708 * 0.125^2) && st.T.k[3, 3] > 0
end

@testset "a discretization refuses the k-ω models and Spalart–Allmaras" begin
    for m in (KOmega(), KOmegaSST(), SpalartAllmaras())
        pb = WithViscosity(LidDrivenCavity(Re = 1e4), m)
        for d in (MAC4(8), DGSEM(2, 2))
            @test occursin("does not support turbulence models", errmsg(() -> simulate(pb, d, RK3CN(); maxit = 1)))
        end
        s = simulate(pb, MAC2(8), RK3CN(); maxit = 2)
        @test s.iters == 2 && all(isfinite, s.state.U)
    end
end

@testset "MAC2 is second order with the k-ω models and Spalart–Allmaras" begin
    for model in (KOmega(), KOmegaSST())
        pb = manufactured_turbulence(; model)
        m = ICFD.viscosity_model(pb)
        @test !m.wall_treatment && m.bcs.k.south isa Dirichlet && m.bcs.ω.north isa Dirichlet && ICFD.has_exact_solution(pb)
        @test m.exact.k(0.3, 0.6, 0.0) > 0 && m.exact.ω(0.3, 0.6, 0.0) > 0
        r = mms_convergence(n -> MAC2(n), (16, 32, 64); pb, tend = 0.5)
        # observed for both: u 2.13, 1.97; p 2.06, 2.01; k 2.26, 2.04 and 2.09, 2.10; ω 1.74, 2.05 and 1.73, 2.07
        @test all(>(1.9), r.order_u) && all(>(1.95), r.order_p)
        @test all(>(2.0), r.order_t.k) && all(>(1.7), r.order_t.ω) && r.order_t.ω[end] > 2
    end
    pb = manufactured_turbulence(; model = SpalartAllmaras())
    m = ICFD.viscosity_model(pb)
    @test m.bcs.ν̃.east isa Dirichlet && m.exact.ν̃(0.3, 0.6, 0.0) > 0
    r = mms_convergence(n -> MAC2(n), (16, 32, 64); pb, tend = 0.5)
    # observed: u 1.59, 1.96; p 0.89, 1.82; ν̃ 2.34, 2.12 (and on 64 to 128 cells 2.00, 1.99 and 2.05)
    @test r.order_u[end] > 1.9 && r.order_p[end] > 1.75 && all(>(2.0), r.order_t.ν̃)
    @test_throws ArgumentError manufactured_turbulence(; model = KOmega(), k0 = -1.0)
    @test_throws ArgumentError manufactured_turbulence(manufactured_viscosity(ManufacturedSolution()); model = KOmega())
end

@testset "a MAC2 step with the k-ω models or Spalart–Allmaras allocates nothing" begin
    # The steps behind a function barrier, as simulate's time loop takes them: the workspace's type
    # depends on the value of d.psolver, which Julia 1.10 infers for these models' workspaces as
    # MACWorkspace{...} where S, and it would call the steps dynamically.
    function measure_step(st, tw, ws, d, pb, ts)
        ICFD.advance!(st, tw, ws, d, pb, ts, 1, 0.0, 1e-3)
        ICFD.advance_turbulence!(d, ws, st, pb, 1e-3, 1e-3)
        return (@allocated ICFD.advance!(st, tw, ws, d, pb, ts, 2, 1e-3, 1e-3)) +
               (@allocated ICFD.advance_turbulence!(d, ws, st, pb, 2e-3, 1e-3))
    end
    function step_allocs(pb, d, ts)
        st, ws = ICFD.initial_state(d, pb), ICFD.workspace(d, pb, ts)
        return measure_step(st, ICFD.TimeWorkspace(ICFD.velocity(st), ICFD.scalar_fields(st)), ws, d, pb, ts)
    end
    for model in (KOmega(), KOmegaSST(), SpalartAllmaras())
        for (pb, d) in ((TurbulentChannel(; model), MAC2(4, 16; y = ClusteredSpacing(2.0))),
                        (manufactured_turbulence(; model), MAC2(8)),
                        (WithViscosity(LidDrivenCavity(Re = 1e4), model), MAC2(8)))
            for ts in (RK3CN(), AB2())
                @test step_allocs(pb, d, ts) == 0
            end
        end
        # nor does simulate's loop: more steps, the same bytes
        pb, d = TurbulentChannel(; model), MAC2(4, 16; y = ClusteredSpacing(2.0))
        bytes(n) = @allocated simulate(pb, d, RK3CN(); dt = 1e-3, tol = 0.0, maxit = n)
        bytes(5)
        @test bytes(10) == bytes(20)
    end
end
