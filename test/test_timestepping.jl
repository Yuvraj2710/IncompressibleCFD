using Random

@testset "Helmholtz solve inverts I - cL under the wall conditions" begin
    for (N, c, ulid) in ((8, 0.013, 1.0), (16, 5.0, -0.4))   # moderate and very stiff c
        g = Grid(N); rng = MersenneTwister(N)
        U = zeros(N + 1, N + 2); V = zeros(N + 2, N + 1)
        U[2:N, 2:N+1] .= randn(rng, N - 1, N); V[2:N+1, 2:N] .= randn(rng, N, N - 1)
        IncompressibleCFD.apply_bc!(U, V, g, walls(ulid), 0.0)
        Lu = zero(U); Lv = zero(V); IncompressibleCFD.laplacian!(Lu, Lv, U, V, g)
        W = U .- c .* Lu; X = V .- c .* Lv                    # (I - cL)u, lid ghost included
        IncompressibleCFD.helmholtz!(W, X, IncompressibleCFD.Helmholtz(g, walls()), g, c, walls(ulid), 0.0)
        @test maximum(abs, W[2:N, 2:N+1] .- U[2:N, 2:N+1]) < 1e-12
        @test maximum(abs, X[2:N+1, 2:N] .- V[2:N+1, 2:N]) < 1e-12
    end
end

@testset "Adams-Bashforth weights" begin
    @test IncompressibleCFD.ab_coeffs(Euler(), 5) == (1.0, 0.0)
    @test IncompressibleCFD.ab_coeffs(AB2(), 1)   == (1.0, 0.0)
    @test IncompressibleCFD.ab_coeffs(AB2(), 2)   == (1.5, -0.5)
end

@testset "RK3 coefficients and default steps" begin
    @test all(IncompressibleCFD.RK3_α .≈ (IncompressibleCFD.RK3_γ .+ IncompressibleCFD.RK3_ρ) ./ 2)
    @test sum(2 .* IncompressibleCFD.RK3_α) ≈ 1
    g, p = Grid(64), IncompressibleCFD.Params(Re = 100.0)      # RK3's viscous limit binds here
    @test IncompressibleCFD.stable_dt(g, p, RK3(), Central()) ≈ 0.7 * 2.51 * g.dx^2 / (8p.nu)
    @test IncompressibleCFD.stable_dt(g, p, RK3(), VanLeer()) ≈ 0.4 * 2.51 * g.dx^2 / (8p.nu)
    @test IncompressibleCFD.stable_dt(g, p, RK3CN(), Central()) ≈ 1.5 * sqrt(3) * g.dx / 2
    @test IncompressibleCFD.stable_dt(g, p, RK3CN(), VanLeer()) ≈ 0.8 * sqrt(3) * g.dx / 2
    @test IncompressibleCFD.stable_dt(g, p, AB2(), VanLeer(); safety = 0.3) == IncompressibleCFD.stable_dt(g, p, AB2(); safety = 0.3)
end

# On cells of Δx ≠ Δy the limits use h_c = 2 / (1/Δx + 1/Δy) and h_ν² = 2 / (1/Δx² + 1/Δy²).
@testset "default steps on cells of Δx ≠ Δy" begin
    g = Grid(16, 8)                                               # Δx = 1/16, Δy = 1/8
    @test IncompressibleCFD.hconv(g) ≈ 1 / 12
    @test IncompressibleCFD.hvisc2(g) ≈ 1 / 160
    p, q = IncompressibleCFD.Params(Re = 100.0), IncompressibleCFD.Params(Re = 10.0)
    @test IncompressibleCFD.stable_dt(g, p, RK3CN(), Central()) ≈ 1.5 * sqrt(3) / 24          # convective limit
    @test IncompressibleCFD.stable_dt(g, q, RK3(), Central()) ≈ 0.7 * 2.51 / (160 * 8 * 0.1)   # viscous limits
    @test IncompressibleCFD.stable_dt(g, q, AB2()) ≈ 0.5 / (160 * 8 * 0.1)
    @test IncompressibleCFD.stable_dt(g, q, Euler()) ≈ 0.5 / (160 * 4 * 0.1)
    @test IncompressibleCFD.stable_dt(g, IncompressibleCFD.Params(Re = 1000.0), RK3(), Central()) ≈ 0.7 * sqrt(3) / 24
    g2 = Grid(8, 8, 2.0, 1.0)                                      # N x N cells on a 2:1 domain: 1/4 by 1/8
    @test IncompressibleCFD.hconv(g2) ≈ 1 / 6 && IncompressibleCFD.hvisc2(g2) ≈ 1 / 40
    for ts in (Euler(), AB2(), RK3(), RK3CN())                     # the same with Δx and Δy exchanged
        @test IncompressibleCFD.stable_dt(g, q, ts, Central()) == IncompressibleCFD.stable_dt(Grid(8, 16), q, ts, Central())
    end
    # Square cells keep the square-grid lengths exactly, so the default steps do not change by a
    # bit; the general formula for h_ν² differs from Δx² in the last bit for some N.
    @test all(N -> IncompressibleCFD.hconv(Grid(N)) === 1 / N && IncompressibleCFD.hvisc2(Grid(N)) === (1 / N)^2, 2:2:400)
end

@testset "RK3 runs stably at its default step" begin
    # Where the safety factors bind: RK3 with a limiter, and RK3's viscous limit (N = 64).
    for kw in ((N = 32, scheme = VanLeer()), (N = 64, scheme = Central()))
        s = solve_cavity(; Re = 100.0, tscheme = RK3(), tol = 1e-5, kw...)
        @test s.residual <= 1e-5
    end
end

@testset "steady state does not depend on the time scheme" begin
    a = solve_cavity(N = 24, Re = 100.0, tol = 1e-7, tscheme = Euler())
    b = solve_cavity(N = 24, Re = 100.0, tol = 1e-7, tscheme = AB2())
    @test maximum(abs, a.u_cl .- b.u_cl) < 2e-3      # loose; tighten once you see the real gap
    @test a.divmax < 1e-6 && b.divmax < 1e-6
    zm(P) = P .- sum(P) / length(P)
    for ts in (RK3(), RK3CN())                        # same discrete steady equations
        c = solve_cavity(N = 24, Re = 100.0, tol = 1e-7, tscheme = ts)
        @test maximum(abs, c.u_cl .- b.u_cl) < 1e-6
        @test maximum(abs, zm(c.fields.P) .- zm(b.fields.P)) < 1e-7   # ~1e-9 observed
        @test c.divmax < 1e-8
    end
    # Re = 1000 with van Leer: the only test running the default AB2 to a high-Re steady state.
    hi = solve_cavity(N = 32, Re = 1000.0, scheme = VanLeer(), tol = 1e-4)
    cn = solve_cavity(N = 32, Re = 1000.0, scheme = VanLeer(), tscheme = RK3CN(), tol = 1e-4)
    @test maximum(abs, hi.u_cl .- cn.u_cl) < 1e-4    # 1.7e-6 observed
end

@testset "temporal order: RK3 third, RK3CN second order in u" begin
    # Lid ramped up smoothly, so a lid value taken at the wrong substep time drops the order to 1.
    sol(ts, n) = solve_cavity(N = 16, Re = 100.0, tend = 0.4, dt = 0.4 / n, tramp = 0.2, tscheme = ts)
    run(ts, n) = sol(ts, n).fields.U
    order(ts) = (ref = run(ts, 1600); log2(maximum(abs, run(ts, 100) .- ref) / maximum(abs, run(ts, 200) .- ref)))
    @test order(RK3()) > 2.8                          # 3.01 observed
    @test 1.8 < order(RK3CN()) < 2.3                  # 2.02 observed
    # Same physical solution as AB2 at the same time; catches a substep clock off by a factor.
    ab = run(AB2(), 1600)
    for (ts, tol) in ((RK3(), 1e-6), (RK3CN(), 2e-6)) # 7.9e-8 and 3.0e-7 observed
        s = sol(ts, 200)
        @test s.t ≈ 0.4
        @test maximum(abs, s.fields.U .- ab) < tol
    end
end

# simulate leaves in the state the pressure, and MAC2's bodies' forces, extrapolated to the step's
# end from the last two steps' (driver.jl), but starts each step from the scheme's own: its velocity
# is that of the time scheme stepped by hand, bit for bit, and its multipliers are the hand-stepped
# ones extrapolated (after the first step, the step's own).
@testset "simulate's pressure at the state's time, and the time scheme's velocity" begin
    function by_hand(pb, d, ts, dt, n)
        st, ws = IncompressibleCFD.initial_state(d, pb), IncompressibleCFD.workspace(d, pb, ts)
        tw = IncompressibleCFD.TimeWorkspace(IncompressibleCFD.velocity(st), IncompressibleCFD.scalar_fields(st))
        IncompressibleCFD.apply_bc!(d, st, pb, 0.0)
        IncompressibleCFD.has_initial_velocity(pb) && IncompressibleCFD.project!(d, ws, st, dt, pb, 0.0)
        t, ms, cs = 0.0, [], Float64[]
        for it in 1:n
            t = IncompressibleCFD.advance!(st, tw, ws, d, pb, ts, it, t, dt)
            push!(ms, map(copy, IncompressibleCFD.multipliers(st)))
            push!(cs, t - IncompressibleCFD.pressure_lag(ts, it) * dt)
        end
        return st, ms, cs, t
    end
    mms = ManufacturedSolution(transient = true)
    for (pb, d, ts) in ((mms, MAC2(16), RK3CN()), (mms, MAC2(16), AB2()), (CylinderInChannel(case = 3), MAC2(110, 20), RK3()),
                        (mms, DGSEM(4, 3), RK3()))
        for n in (1, 2, 5)
            dt = 1e-3
            s = simulate(pb, d, ts; dt, tend = n * dt)
            st, ms, cs, t = by_hand(pb, d, ts, dt, n)
            w = n == 1 ? 0.0 : (t - cs[n]) / (cs[n] - cs[n-1])
            expected = n == 1 ? ms[1] : map((A, B) -> A .+ w .* (A .- B), ms[n], ms[n-1])
            @test isequal(IncompressibleCFD.velocity(s.state), IncompressibleCFD.velocity(st))
            @test isequal(IncompressibleCFD.multipliers(s.state), expected)
        end
    end
    @test length(IncompressibleCFD.multipliers(simulate(CylinderInChannel(case = 3), MAC2(110, 20), RK3(); dt = 1e-3, tend = 1e-3).state)) == 2
end

# A fluid at rest in a closed box under gravity, (0, -1) per unit mass, which test_density.jl and
# test_stretched.jl stratify.
struct StillBox <: Problem end
IncompressibleCFD.viscosity(::StillBox) = 0.01
IncompressibleCFD.velocity_scale(::StillBox) = 1.0
IncompressibleCFD.lid_speed(::StillBox, t) = 0.0
IncompressibleCFD.has_forcing(::StillBox) = true
IncompressibleCFD.forcing(::StillBox, x, y, t) = (0.0, -1.0)

# Every scheme keeps it at rest from the first step, its pressure balancing its weight. RK3CN's
# first step starts from that pressure (initial_pressure!): from the pressure zero, its implicit
# viscous solve set the fluid moving next to the walls (by 2.2e-4 after a step of 0.01 on 32 × 32
# cells).
@testset "a fluid at rest under gravity stays at rest" begin
    for N in (16, 32), ts in (Euler(), AB2(), RK3(), RK3CN()), tend in (0.01, 0.5)
        s = simulate(StillBox(), MAC2(N), ts; tend, dt = 0.01)
        g, P = s.state.grid, s.state.P
        @test maximum(abs, s.state.U) < 1e-14 && maximum(abs, s.state.V) < 1e-14
        @test maximum(abs, diff(P; dims = 2) ./ g.dy .+ 1) < 1e-12 && maximum(abs, diff(P; dims = 1)) < 1e-12
    end
end
