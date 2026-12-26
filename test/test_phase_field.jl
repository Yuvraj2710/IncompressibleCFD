# Phase fields (src/phase_field.jl, src/mac/phase_field.jl): the Cahn–Hilliard model's parameters and
# what it refuses; MAC2's Cahn–Hilliard terms, which converge at second order and take the same
# operator as the implicit solve; a drop at rest, which comes to rest to rounding error with the
# pressure μ₀φ + constant; steps that allocate nothing; second order in space and time against the
# manufactured phase field; and the default step.
using Random

@testset "a phase field's parameters" begin
    ch = CahnHilliard(mobility = 1e-3, width = 0.02, tension = 2.0)
    @test (ch.mobility, ch.width, ch.tension) == (1e-3, 0.02, 2.0)
    @test ICFD.mixing_energy(ch) ≈ 3 * 2.0 * 0.02 / (2 * sqrt(2))
    good = (mobility = 1e-3, width = 0.02, tension = 1.0)
    for bad in ((mobility = 0.0,), (width = -0.1,), (tension = Inf,), (mobility = NaN,))
        @test_throws ArgumentError CahnHilliard(; merge(good, bad)...)
    end
    φ = PhaseField(; good...)
    @test φ.diffusivity == 0 && φ.cahn_hilliard isa CahnHilliard && all(b -> b isa Neumann, φ.bcs)
    @test φ.initial(0.3, 0.7) == -1
    # Across a flat interface at rest φ = tanh(n/(√2ε)) solves ε²φ'' = φ³ - φ, so μ = 0, and with λ =
    # mixing_energy its free energy per unit length, λ ∫ φ'² dn, is the surface tension.
    ε = 0.02
    f(n) = ICFD.interface_profile(n, ε)
    δ = 1e-4
    for n in (-0.03, 0.0, 0.011)
        @test ε^2 * (f(n + δ) - 2f(n) + f(n - δ)) / δ^2 ≈ f(n)^3 - f(n) atol = 1e-5
    end
    ns = range(-0.5, 0.5, length = 200_001)
    @test ICFD.mixing_energy(CahnHilliard(; good...)) * sum(n -> ((1 - f(n)^2) / (sqrt(2) * ε))^2, ns) * step(ns) ≈ 1.0 rtol = 1e-8
end

@testset "what a phase field refuses" begin
    in_cavity(bcs) = WithScalars(LidDrivenCavity(), (; φ = PhaseField(; mobility = 1e-3, width = 0.1, tension = 1.0, bcs)))
    run(pb, d = MAC2(8)) = simulate(pb, d, RK3CN(); dt = 1e-3, tend = 1e-3)
    with_south(s) = (south = s, east = Neumann(), north = Neumann(), west = Neumann())
    @test_throws "a phase field's sides are Neumann()" run(in_cavity(with_south(Dirichlet(1.0))))
    @test_throws "a phase field's sides are Neumann()" run(in_cavity(with_south(Neumann(0.5))))
    drop = StaticDrop(width = 0.1)
    @test_throws "turbulent" run(WithViscosity(drop, KEpsilon()))
    @test_throws "same density" run(WithDensity(drop, PrescribedDensity((x, y, t) -> 1.0)))
    @test_throws "does not carry phase fields" run(drop, DGSEM(2, 3))
    @test_throws "does not transport scalars" run(drop, MAC4(8))
    @test_throws ArgumentError StaticDrop(R = 0.5)
    @test_throws ArgumentError StaticDrop(viscosity = 0.0)
    @test_throws ArgumentError CapillaryWave(amplitude = 2.0)
    @test_throws ArgumentError CapillaryWave(H = -1.0)
    @test_throws ArgumentError chemical_potential(ICFD.initial_state(MAC2(8), DifferentiallyHeatedCavity()),
                                                  DifferentiallyHeatedCavity(), :T)
    @test_throws ArgumentError manufactured_phase_field(LidDrivenCavity())
end

# The cells of a phase field's array (with ghosts) on grid g, from f(x, y).
cells_of(f, g) = [f(ICFD.centre(g, i, j)...) for i in 1:g.Nx+2, j in 1:g.Ny+2]

@testset "MAC2's Cahn–Hilliard terms" begin
    # On φ = cos(πx) cos(2πy), whose normal derivative and that of ∇²φ vanish on the unit square's
    # walls: N = M (λ/ε²) Lφ³ and B = L²φ converge to their limits at second order (φ³ has modes up to
    # 6π, so from 32 cells on).
    pb = StaticDrop(width = 0.1, mobility = 0.01)
    s = pb.scalars.φ
    ch = s.cahn_hilliard
    k = ch.mobility * ICFD.mixing_energy(ch) / ch.width^2
    errs = map((32, 64)) do n
        g = ICFD.grid(MAC2(n), pb)
        C = cells_of((x, y) -> cospi(x) * cospi(2y), g)
        ICFD.scalar_bc!(C, g, s.bcs, 0.0)
        N, B, P, Q = (zero(C) for _ in 1:4)
        stiff = ICFD.phase_field_terms!(N, B, C, P, Q, g, s.bcs, ch, 0.0)
        @test stiff == 3k * maximum(abs2, C[2:end-1, 2:end-1])
        # N's exact value: M (λ/ε²) ∇²φ³, with ∇²φ³ = 3φ² ∇²φ + 6φ |∇φ|²
        lapφ3(x, y) = (φ = cospi(x) * cospi(2y); 3φ^2 * (-5π^2 * φ) +
                       6φ * ((π * sinpi(x) * cospi(2y))^2 + (2π * cospi(x) * sinpi(2y))^2))
        inner(A) = A[2:end-1, 2:end-1]
        (maximum(abs, inner(B) .- 25π^4 .* inner(C)), maximum(abs, inner(N) .- k .* inner(cells_of(lapφ3, g))))
    end
    @test log2(errs[1][1] / errs[2][1]) > 1.9
    @test log2(errs[1][2] / errs[2][2]) > 1.9
    # The implicit solve inverts I - h (a - Mλ/ε²) L + h Mλ L² with the explicit terms' L and L²: on
    # uniform and stretched grids, between walls and across periodic sides.
    rng = MersenneTwister(5)
    for (d, periodic) in ((MAC2(12, 10), false), (MAC2(12, 10; x = ClusteredSpacing(1.5), y = ClusteredSpacing(2.0)), false),
                          (MAC2(12, 10), true))
        pd = StaticDrop(width = 0.1, mobility = 0.01, periodic = periodic)
        s, g = pd.scalars.φ, ICFD.grid(d, pd)
        ch = s.cahn_hilliard
        Mλ = ch.mobility * ICFD.mixing_energy(ch)
        R = randn(rng, g.Nx, g.Ny)
        C = zeros(g.Nx + 2, g.Ny + 2)
        C[2:end-1, 2:end-1] .= R
        h, a = 0.01, 0.3
        ICFD.phase_field_implicit!(C, ICFD.scalar_fastdiag(g, s.bcs), zeros(g.Nx, g.Ny), g, ch, a, h)
        ICFD.scalar_bc!(C, g, s.bcs, 0.0)
        N, B, P, Q, L = (zero(C) for _ in 1:5)
        ICFD.phase_field_terms!(N, B, C, P, Q, g, s.bcs, ch, 0.0)
        ICFD.scalar_laplacian!(L, C, g)
        res = C .- h * (a - Mλ / ch.width^2) .* L .+ h * Mλ .* B
        @test maximum(abs, res[2:end-1, 2:end-1] .- R) < 1e-10
    end
end

# At rest the chemical potential is uniform, and the capillary force μ₀∇φ then a gradient that the
# pressure balances exactly: the drop comes to rest to rounding error, with p = μ₀φ + constant, its
# volume kept, whether the walls are closed or periodic.
@testset "a drop at rest comes to rest" begin
    for periodic in (false, true)
        pb = StaticDrop(width = 0.06, mobility = 0.03, periodic = periodic)
        s = simulate(pb, MAC2(32), RK3CN(); dt = 2e-3, tol = 1e-10)
        @test s.residual <= 1e-10
        st = s.state
        μ = chemical_potential(st, pb, :φ)
        φ = st.C.φ[2:end-1, 2:end-1]
        φ0 = [pb.scalars.φ.initial(ICFD.centre(st.grid, i, j)...) for i in 2:33, j in 2:33]
        @test abs(sum(φ) - sum(φ0)) < 1e-12 * length(φ)
        @test maximum(μ) - minimum(μ) < 1e-9
        @test max(maximum(abs, st.U), maximum(abs, st.V)) < 1e-10
        P = st.P .- μ[1] .* φ
        @test maximum(P) - minimum(P) < 1e-9
    end
end

@testset "a MAC2 step with a phase field allocates nothing" begin
    function step_allocs(pb, d, ts)
        st, ws = ICFD.initial_state(d, pb), ICFD.workspace(d, pb, ts)
        tw = ICFD.TimeWorkspace(ICFD.velocity(st), ICFD.scalar_fields(st))
        ICFD.advance!(st, tw, ws, d, pb, ts, 1, 0.0, 1e-4)
        return @allocated ICFD.advance!(st, tw, ws, d, pb, ts, 2, 1e-4, 1e-4)
    end
    for periodic in (false, true), ts in (RK3CN(), AB2(), RK3(), Euler())
        @test step_allocs(StaticDrop(width = 0.1, periodic = periodic), MAC2(16, 12), ts) == 0
    end
end

# The manufactured phase field never settles: MAC2 keeps φ's mean, which the source, taken at the
# cells, changes at a rate O(h²). From the exact state, the errors at t = 0.25 converge at second
# order, between walls (the generic manufactured flow) and across periodic sides (the Taylor–Green
# vortex); and in time, on a fixed grid.
@testset "MAC2 converges at second order with a manufactured phase field" begin
    for base in (ManufacturedSolution(generic = true, transient = true), TaylorGreenVortex(periodic = true))
        pb = manufactured_phase_field(base; transient = true)
        r = mms_convergence(n -> MAC2(n), (16, 32); pb, ts = RK3CN(), tend = 0.25, dt = 0.25 / 160)
        @test r.order_u[1] > 1.9
        @test r.order_p[1] > 1.9
        @test r.order_c.φ[1] > 1.9
    end
    pb = manufactured_phase_field(ManufacturedSolution(transient = true); transient = true)
    r = mms_temporal_order(MAC2(16), RK3CN(); pb, T = 0.25, ns = (10, 20), nref = 160)
    @test r.order[1] > 1.9
    @test r.order_c.φ[1] > 1.9
    @test r.order_p[1] > 1.85                         # 2.02 observed
end

@testset "a phase field's default step" begin
    # The capillary limit √3/ω, ω = √(σk³/2) at k = π/h, binds RK3CN for a drop at rest; the explicit
    # schemes also keep within the Cahn–Hilliard terms' limit, ε⁴/(2Mλ) times 0.5, 0.4 and 0.2,
    # whether the phase field is convected centrally or with a limiter.
    pb = StaticDrop(width = 0.02, mobility = 0.1, viscosity = 0.1)
    ch = pb.scalars.φ.cahn_hilliard
    Mλ = ch.mobility * ICFD.mixing_energy(ch)
    k = π * 64
    @test ICFD.stable_dt(MAC2(64), pb, RK3CN()) ≈ sqrt(3) / sqrt(k^3 / 2)
    for (ts, f) in ((Euler(), 0.5), (RK3(), 0.4), (AB2(), 0.2)), d in (MAC2(64), MAC2(64; scalar_scheme = VanLeer()))
        @test ICFD.stable_dt(d, pb, ts) ≈ f * ch.width^4 / (2Mλ)
    end
end
