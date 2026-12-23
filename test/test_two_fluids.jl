# Two fluids of their own densities and viscosities (two_fluids.jl, mac/two_fluids.jl): the
# arguments and what they refuse; the density and viscosity models a phase field's TwoFluids
# gives; the default step; the first projection settled by conjugate gradients, as by repeating
# it; a drop at rest staying at rest; steps that allocate nothing; and second order in space
# against the manufactured phase field with two fluids.

@testset "two fluids' arguments" begin
    f = TwoFluids(densities = (1000, 1), viscosities = (10, 0.1))
    @test f.densities === (1000.0, 1.0) && f.viscosities === (10.0, 0.1)
    for bad in ((densities = (1.0, 0.0), viscosities = (1.0, 1.0)), (densities = (1.0, 1.0), viscosities = (1.0, Inf)),
                (densities = (1.0, 2.0, 3.0), viscosities = (1.0, 1.0)), (densities = (1.0, 2.0), viscosities = (-1.0, 1.0)))
        @test_throws ArgumentError TwoFluids(; bad...)
    end
    @test_throws ArgumentError RisingBubble(case = 3)
    for bad in ((atwood = 1.0,), (atwood = 0.0,), (reynolds = 0.0,), (reynolds = Inf,), (amplitude = 2.0,), (amplitude = NaN,))
        @test_throws ArgumentError RayleighTaylor(; bad...)
    end
    run(pb) = simulate(pb, MAC2(8), RK3CN(); dt = 1e-3, tend = 1e-3)
    drop = StaticDrop(width = 0.1, fluids = f)
    @test_throws "own density" run(WithDensity(drop, PrescribedDensity((x, y, t) -> 1.0)))
    @test_throws "own density" run(WithViscosity(drop, PowerLaw(consistency = 0.1, index = 0.5, bounds = (0.0, 1.0))))
    ψ = PhaseField(mobility = 1e-3, width = 0.1, tension = 1.0, fluids = f)
    @test_throws "only one phase field" run(WithScalars(LidDrivenCavity(), (; φ = ψ, ψ)))
end

@testset "a phase field's fluids" begin
    pb = RisingBubble(case = 2)
    @test ICFD.has_variable_density(pb) && ICFD.has_variable_viscosity(pb)
    ρ, μ = ICFD.density_model(pb), ICFD.viscosity_model(pb)
    @test ρ isa ICFD.PhaseDensity{:φ} && μ isa ICFD.PhaseViscosity{:φ}
    @test ICFD.density_bounds(pb) == (1.0, 1000.0) && ICFD.viscosity_bounds(pb) == (0.1, 10.0)
    # linear in φ, the fluid around (φ = 1) and the bubble (φ = -1), clamped beyond
    @test ρ(0.0, 0.0, 0.0, (; φ = 1.0)) == 1000 && ρ(0.0, 0.0, 0.0, (; φ = -1.0)) == 1
    @test ρ(0.0, 0.0, 0.0, (; φ = 0.0)) == 500.5 && ρ(0.0, 0.0, 0.0, (; φ = -1.05)) == 1
    @test ICFD.kinematic_bounds(ρ, μ) == (0.01, 0.1)
    # the Rayleigh–Taylor instability: densities 1 ± A, the kinematic viscosity 1/Re in both, the
    # heavier fluid above the interface y = 2 + a₀ cos(2πx)
    rt = RayleighTaylor(atwood = 0.5, reynolds = 100, amplitude = 0.1, width = 0.01)
    @test ICFD.density_bounds(rt) == (0.5, 1.5) && ICFD.kinematic_bounds(ICFD.density_model(rt), ICFD.viscosity_model(rt)) == (0.01, 0.01)
    φ0 = rt.scalars.φ.initial
    @test φ0(0.0, 2.2) > 0.99 && φ0(0.0, 2.0) < -0.99 && φ0(0.5, 2.0) > 0.99 && φ0(0.5, 1.8) < -0.99
    @test abs(φ0(0.25, 2.0)) < 1e-12 && ICFD.domain(rt) == (1.0, 4.0) && ICFD.forcing(rt, 0.3, 1.0, 0.0) == (0.0, -1.0)
    # a phase field without TwoFluids leaves the density and viscosity alone
    @test !ICFD.has_variable_density(StaticDrop()) && !ICFD.has_variable_viscosity(StaticDrop())
    ψ = PhaseField(mobility = 1e-3, width = 0.1, tension = 1.0, fluids = TwoFluids(densities = (2, 1), viscosities = (1, 1)))
    @test ICFD.density_model(WithScalars(LidDrivenCavity(), (; φ = ψ))) isa ICFD.PhaseDensity
    # the capillary limit √3/ω, ω = √(σk³/(ρ₁ + ρ₂)) at k = π/h, binds RK3CN for the bubble
    k = π * 64
    @test ICFD.stable_dt(MAC2(64, 128), pb, RK3CN()) ≈ sqrt(3) / sqrt(1.96 * k^3 / 1001)
end

@testset "the first projection settles by conjugate gradients" begin
    # with the fast pressure solve (conjugate gradients) as with psolver = :cg (the projection repeated)
    pb = RisingBubble(case = 1, width = 2 / 32, mobility = 1e-5)
    a = simulate(pb, MAC2(32, 64), RK3CN(); dt = 0.005, tend = 0.005)
    b = simulate(pb, MAC2(32, 64; psolver = :cg), RK3CN(); dt = 0.005, tend = 0.005)
    @test maximum(abs, a.state.V .- b.state.V) < 1e-9 * maximum(abs, a.state.V)
    dp(s) = s.state.P .- sum(s.state.P) / length(s.state.P)
    @test maximum(abs, dp(a) .- dp(b)) < 1e-9 * maximum(abs, a.state.P)
    # densities 1000:1, where the repetitions would take some 25 000
    @test_logs simulate(RisingBubble(case = 2, width = 2 / 32), MAC2(32, 64), RK3CN(); tend = 0.02)
end

@testset "a drop at rest in another fluid stays at rest" begin
    # The capillary force μ₀∇φ/ρ of a drop at rest is the pressure term (1/ρ)∇p of p = μ₀φ, both
    # with the density at the face.
    for periodic in (false, true)
        pb = StaticDrop(width = 0.06, mobility = 0.03, periodic = periodic,
                        fluids = TwoFluids(densities = (10.0, 1.0), viscosities = (0.5, 0.05)))
        s = simulate(pb, MAC2(32), RK3CN(); dt = 2e-3, tol = 1e-10)
        @test s.residual <= 1e-10
        st = s.state
        μ = chemical_potential(st, pb, :φ)
        @test maximum(μ) - minimum(μ) < 1e-9
        @test max(maximum(abs, st.U), maximum(abs, st.V)) < 1e-10
        P = st.P .- μ[1] .* st.C.φ[2:end-1, 2:end-1]
        @test maximum(P) - minimum(P) < 1e-9
    end
end

@testset "a MAC2 step with two fluids allocates nothing" begin
    function step_allocs(pb, d, ts)
        st, ws = ICFD.initial_state(d, pb), ICFD.workspace(d, pb, ts)
        tw = ICFD.TimeWorkspace(ICFD.velocity(st), ICFD.scalar_fields(st), ICFD.pressure(st))
        ICFD.advance!(st, tw, ws, d, pb, ts, 1, 0.0, 1e-4)
        return @allocated ICFD.advance!(st, tw, ws, d, pb, ts, 2, 1e-4, 1e-4)
    end
    fluids = TwoFluids(densities = (10.0, 1.0), viscosities = (0.5, 0.05))
    for periodic in (false, true), ts in (RK3CN(), AB2(), RK3(), Euler())
        @test step_allocs(StaticDrop(; width = 0.1, periodic, fluids), MAC2(16, 12), ts) == 0
    end
end

# With two fluids, densities 10 and 1 and viscosities 0.05 and 0.005, from the exact state to
# t = 0.25, the errors converge at second order between walls (the generic manufactured flow) and
# across periodic sides (the Taylor–Green vortex).
@testset "MAC2 converges at second order with two fluids" begin
    fluids = TwoFluids(densities = (10.0, 1.0), viscosities = (0.05, 0.005))
    for base in (ManufacturedSolution(generic = true, transient = true), TaylorGreenVortex(periodic = true))
        pb = manufactured_phase_field(base; transient = true, fluids)
        r = mms_convergence(n -> MAC2(n), (16, 32); pb, tend = 0.25)
        @test r.order_u[1] > 1.85
        @test r.order_p[1] > 1.85
        @test r.order_c.φ[1] > 1.75
    end
end
