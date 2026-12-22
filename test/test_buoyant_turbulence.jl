# Scalars and buoyancy in turbulent flows (src/scalars.jl, src/timestepping.jl,
# src/mac/scalar_transport.jl, src/mac/turbulence.jl, src/mac/komega.jl): a scalar's turbulent
# diffusivity κ + ν_t/σ_t, the buoyancy's production of k and its terms in ε and ω, steps that
# allocate nothing, and manufactured solutions with a buoyant scalar for every model (second order
# in space). The tall cavity against Betts & Bokhari's measurements is the example
# examples/turbulent_tall_cavity.

@testset "a scalar's turbulent Prandtl number" begin
    sides = (south = Neumann(), east = Neumann(), north = Neumann(), west = Neumann())
    @test Scalar(diffusivity = 0.1, bcs = sides).turbulent_prandtl == 0.9
    @test Scalar(diffusivity = 0.1, bcs = sides, turbulent_prandtl = 0.85).turbulent_prandtl == 0.85
    for σ in (0.0, -1.0, Inf, NaN)
        @test_throws ArgumentError Scalar(diffusivity = 0.1, bcs = sides, turbulent_prandtl = σ)
    end
    pb = DifferentiallyHeatedCavity()
    @test !ICFD.variable_diffusion(pb) && ICFD.variable_diffusion(WithViscosity(pb, KOmegaSST()))
    @test !ICFD.variable_diffusion(WithViscosity(LidDrivenCavity(), KEpsilon()))       # no scalar
    @test !ICFD.variable_diffusion(WithViscosity(pb, PowerLaw(consistency = 0.01, index = 1.5)))   # no turbulence
end

@testset "MAC2's turbulent diffusion of a scalar" begin
    # With ν_t uniform the diffusion is (κ + ν_t/σ_t) times the Laplacian, on a stretched grid too,
    # and the largest diffusivity is that; with ν_t varying, a face takes the mean of its two cells.
    g = Grid(8, 6, 2.0, 1.0; x = ClusteredSpacing(1.5), y = ClusteredSpacing(1.0; toward = :south))
    C = [sin(1.3i) + cos(0.7j) for i in 1:10, j in 1:8]
    S, L = zeros(10, 8), zeros(10, 8)
    κ, σ = 0.02, 0.8
    @test ICFD.turbulent_diffusion!(S, C, fill(0.1, 10, 8), κ, σ, g) ≈ κ + 0.1 / σ
    ICFD.scalar_laplacian!(L, C, g)
    @test S[2:9, 2:7] ≈ (κ + 0.1 / σ) .* L[2:9, 2:7] rtol = 1e-13
    νt = [0.01 * i + 0.02 * j for i in 1:10, j in 1:8]
    ICFD.turbulent_diffusion!(S, C, νt, κ, σ, g)
    ax, ay = g.xaxis, g.yaxis
    D(a, b) = κ + (a + b) / 2σ
    i, j = 4, 3
    flux(c1, c2, h, Dface) = Dface * (c2 - c1) / h
    sx = (flux(C[i, j], C[i+1, j], ICFD.gap(ax, i), D(νt[i, j], νt[i+1, j])) -
          flux(C[i-1, j], C[i, j], ICFD.gap(ax, i - 1), D(νt[i-1, j], νt[i, j]))) / ICFD.width(ax, i)
    sy = (flux(C[i, j], C[i, j+1], ICFD.gap(ay, j), D(νt[i, j], νt[i, j+1])) -
          flux(C[i, j-1], C[i, j], ICFD.gap(ay, j - 1), D(νt[i, j-1], νt[i, j]))) / ICFD.width(ay, j)
    @test S[i, j] ≈ sx + sy rtol = 1e-13
end

@testset "the buoyancy's production of k" begin
    # A linearly stratified scalar: B = -b·∇c/σ_t, b the force per unit of c; C3 = tanh(|u_b|/|u_⊥|)
    # is 1 for a flow along b (either way), 0 across it, tanh(1) at 45°, and 0 at rest.
    g = Grid(6, 6, 1.0, 1.0)
    xs, ys = [ICFD.cell_at(g.xaxis, i) for i in 1:8], [ICFD.cell_at(g.yaxis, j) for j in 1:8]
    C = [0.3 + 2 * x - 3 * y for x in xs, y in ys]                    # ∇c = (2, -3)
    s = Scalar(diffusivity = 0.0, bcs = (south = Neumann(), east = Neumann(), north = Neumann(), west = Neumann()),
               buoyancy = Buoyancy(expansion = 2.0, gravity = (0.6, -0.8)), turbulent_prandtl = 0.8)
    passive = Scalar(diffusivity = 0.1, bcs = s.bcs)
    B, B3 = zeros(8, 8), zeros(8, 8)
    b = ICFD.buoyancy_vector(s.buoyancy)                              # (-1.2, 1.6)
    expected = -(2b[1] - 3b[2]) / 0.8
    for (u, v, c3) in ((0.6, -0.8, 1.0), (0.8, 0.6, 0.0), (0.2, 1.4, tanh(1.0)), (0.0, 0.0, 0.0))
        U, V = fill(u, 7, 8), fill(v, 8, 7)                           # b is along (-0.6, 0.8)
        ICFD.buoyancy_production!(B, B3, (; c = C, d = C), (; c = s, d = passive), U, V, g)
        @test B[2:7, 2:7] ≈ fill(expected, 6, 6) rtol = 1e-12
        @test B3[2:7, 2:7] ≈ fill(c3 * expected, 6, 6) atol = 1e-12
    end
    @test expected ≈ 9.0
    # Split by sign: a positive term adds to the field's rate, a negative one destroys it at the term
    # over the field. Here G = ν_t B = 0.3, and ε's term C1 ε (ν_t/k) X = 1.44 · 4 · 0.2 · (-1) is a
    # destruction at the rate 1.44 · 0.2.
    rk, bk, rε, bε = ICFD.add_buoyancy(1.0, 2.0, 0.1, 3.0, -1.0, 0.5, 4.0, 1.44)
    @test (rk, bk, rε) == (1.0 + 0.1 * 3.0, 0.0, 2.0) && bε ≈ 1.44 * 0.1 * 1.0 / 0.5
    rk, bk, rε, bε = ICFD.add_buoyancy(1.0, 2.0, 0.1, -3.0, 1.0, 0.5, 4.0, 1.44)
    @test rk == 1.0 && bk ≈ 0.1 * 3.0 / 0.5 && rε ≈ 2.0 + 1.44 * 4.0 * 0.1 / 0.5 && bε == 0
end

@testset "a MAC2 step with a buoyant scalar in a turbulent flow allocates nothing" begin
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
    cavity = DifferentiallyHeatedCavity(Ra = 1e6, H = 4.0, ends = :conducting)
    for model in (KEpsilon(), LaunderSharmaKEpsilon(), KOmegaSST(), SpalartAllmaras())
        d = MAC2(8, 16; x = ClusteredSpacing(1.5))
        for ts in (RK3CN(), AB2())
            @test step_allocs(WithViscosity(cavity, model), d, ts) == 0
        end
    end
end

@testset "MAC2 is second order with a buoyant scalar in every turbulence model" begin
    # The channel at Re = 100, where the buoyancy's production of k is about half the shear's (more
    # than twice it for the low-Reynolds-number models). Observed orders on 16, 32 and 64 cells:
    # u 1.98 to 2.03, p 1.90 to 1.98, the scalar 1.97 to 2.01; k 1.91 to 2.03, ε 1.90 to 2.23, ω 1.88
    # to 2.10, ν̃ 2.06 and 2.33.
    b = Buoyancy(expansion = 2.0, gravity = (0.6, -0.8), reference = 0.3)
    for model in (KEpsilon(), LaunderSharmaKEpsilon(), ChienKEpsilon(), KOmega(), KOmegaSST(), SpalartAllmaras())
        pb = manufactured_turbulence(; model, buoyancy = b)
        c = ICFD.scalars(pb).c
        @test c.buoyancy === b && c.turbulent_prandtl == 0.9 && c.diffusivity == 0.01 && ICFD.has_buoyancy(pb)
        @test ICFD.boundary_conditions(pb).west isa Periodic && ICFD.wall_distance(pb) == ICFD.wall_distance(pb.pb)
        r = mms_convergence(n -> MAC2(n), (16, 32, 64); pb, tend = 0.5)
        @test all(>(1.95), r.order_u) && all(>(1.85), r.order_p) && all(>(1.95), r.order_c.c)
        @test all(o -> all(>(1.85), o), r.order_t)
    end
    @test_throws ArgumentError manufactured_turbulence(; model = KOmega(), buoyancy = Buoyancy(), turbulent_prandtl = 0.0)
    @test_throws ArgumentError manufactured_turbulence(; model = KEpsilon(), buoyancy = Buoyancy(), diffusivity = -1.0)
end
