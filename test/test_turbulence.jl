# The k-ε models (src/turbulence.jl, src/mac/turbulence.jl). The standard model: its constants and
# wall functions, the conditions of k and ε, the problems that carry it, MAC2's viscosity and wall
# stress with it, the decay of homogeneous turbulence (the time integration of k and ε) and a
# manufactured solution (second order in space). The low-Reynolds-number models: their constants and
# damping functions, conditions, ghosts at a wall, implicit diffusion across y, Chien's y⁺, a laminar
# cavity, and manufactured solutions on uniform and stretched grids. And steps that allocate nothing. The
# channel against the DNS is the example examples/turbulent_channel.

@testset "the k-ε model" begin
    m = KEpsilon()
    @test (m.Cμ, m.C1, m.C2, m.σk, m.σε, m.κ, m.E) == (0.09, 1.44, 1.92, 1.0, 1.3, 0.41, 9.8)
    @test m.wall_functions && m.scheme isa VanLeer
    @test m.ylam ≈ log(m.E * m.ylam) / m.κ rtol = 1e-14                # where the log law meets u⁺ = y⁺
    @test 11.5 < m.ylam < 11.6
    @test ICFD.eddy_viscosity(m, 2.0, 0.5) ≈ 0.09 * 4 / 0.5
    # at a cell it is zero where ε is not positive, as at a ghost beyond an inflow next to a wall
    @test ICFD.cell_eddy_viscosity(m, 2.0, 0.5) == ICFD.eddy_viscosity(m, 2.0, 0.5)
    @test ICFD.cell_eddy_viscosity(m, 2.0, 0.0) == 0 && ICFD.cell_eddy_viscosity(m, 2.0, -1e-9) == 0
    for kw in ((Cμ = 0.0,), (C2 = -1.0,), (σε = Inf,), (κ = NaN,), (E = 1.0,))
        @test_throws ArgumentError KEpsilon(; kw...)
    end
    @test_throws ArgumentError KEpsilon(scheme = :upwind)
    @test_throws ArgumentError KEpsilon(bcs = (k = 1.0,))
    @test_throws ArgumentError KEpsilon(initial = (ε = 1.0, k = 1.0))
    @test occursin("comes from the fields the flow carries", errmsg(() -> m(0.0, 0.0, 0.0, 1.0)))

    # Above y_lam the wall's viscosity gives the log law's shear stress: u_p on the log law of
    # friction velocity u* = Cμ^(1/4) √k makes it u*², and then the wall cell's production is its ε.
    ν, yp = 1e-3, 0.05
    for k in (0.5, 1.0, 3.0)                                           # y* = 19 to 47
        us = m.Cμ^0.25 * sqrt(k)
        up = us * log(m.E * us * yp / ν) / m.κ
        @test ICFD.wall_viscosity(m, ν, k, yp) * up / yp ≈ us^2 rtol = 1e-12
        @test ICFD.wall_production(m, us^2, k, yp) ≈ ICFD.wall_dissipation(m, k, yp) rtol = 1e-12
    end
    klam = (m.ylam * ν / (yp * m.Cμ^0.25))^2                           # y* = y_lam
    @test ICFD.wall_viscosity(m, ν, 0.999klam, yp) == ν                 # viscous below,
    @test ICFD.wall_viscosity(m, ν, 1.001klam, yp) ≈ ν rtol = 1e-3      # and continuous
    @test ICFD.wall_viscosity(m, ν, 0.0, yp) == ν && ICFD.wall_dissipation(m, 0.0, yp) == 0
end

@testset "the conditions of k and ε" begin
    bcs = ICFD.turbulence_bcs(KEpsilon(), ICFD.boundary_conditions(TurbulentChannel()))
    @test bcs.k === bcs.ε
    @test bcs.k.south isa Neumann && bcs.k.north isa Neumann && bcs.k.east isa Periodic && bcs.k.west isa Periodic
    run1(pb, d = MAC2(4, 8)) = errmsg(() -> simulate(pb, d, RK3CN(); maxit = 1))
    # a wall without wall functions, and an inflow, need conditions of their own
    @test occursin("without wall functions", run1(TurbulentChannel(model = KEpsilon(wall_functions = false))))
    @test occursin("an inflow needs the values of k and ε", run1(WithViscosity(PoiseuilleFlow(periodic = false), KEpsilon()), MAC2(8, 4)))
    # given ones are periodic where the flow is, and scalar conditions
    insulated = (south = Neumann(), east = Neumann(), north = Neumann(), west = Neumann())
    @test occursin("periodic on the sides where the flow is", run1(TurbulentChannel(model = KEpsilon(bcs = (k = insulated, ε = insulated)))))
    bad = (south = NoSlip(), east = Periodic(), north = Neumann(), west = Periodic())
    @test occursin("must be Dirichlet, Neumann or Periodic", run1(TurbulentChannel(model = KEpsilon(bcs = (k = bad, ε = bad)))))

    # The ghosts: each side's, and at the corners the linear extrapolation, so that from Dirichlet
    # sides of a linear field every ghost is exact; across a periodic side, a period away.
    f(x, y) = 1 + 2x - 3y
    g = ICFD.grid(MAC2(6, 4), LidDrivenCavity())
    exact = [f(ICFD.cell_at(g.xaxis, i), ICFD.cell_at(g.yaxis, j)) for i in 1:g.Nx+2, j in 1:g.Ny+2]
    C = copy(exact)
    C[1, :] .= NaN; C[end, :] .= NaN; C[:, 1] .= NaN; C[:, end] .= NaN
    sides = (south = Dirichlet((s, t) -> f(s, 0.0)), east = Dirichlet((s, t) -> f(1.0, s)),
             north = Dirichlet((s, t) -> f(s, 1.0)), west = Dirichlet((s, t) -> f(0.0, s)))
    ICFD.turbulence_bc!(C, g, sides, 0.0)
    @test C ≈ exact rtol = 1e-14
    periodic = (south = Neumann(), east = Periodic(), north = Neumann(), west = Periodic())
    ICFD.turbulence_bc!(C, g, periodic, 0.0)
    Nx, Ny = g.Nx, g.Ny
    @test C[1, 1] == C[Nx+1, 1] && C[Nx+2, 1] == C[2, 1] && C[1, Ny+2] == C[Nx+1, Ny+2] && C[Nx+2, Ny+2] == C[2, Ny+2]
    @test allocs(ICFD.turbulence_bc!, C, g, sides, 0.0) == 0
end

@testset "a problem carries its turbulence model" begin
    pb = TurbulentChannel(Re_τ = 2000, L = 3)
    @test ICFD.has_turbulence(pb) && ICFD.has_variable_viscosity(pb) && ICFD.viscosity_model(pb) isa KEpsilon
    @test (@inferred ICFD.has_turbulence(pb)) && !(@inferred ICFD.has_turbulence(LidDrivenCavity()))
    @test ICFD.domain(pb) == (3.0, 2.0) && ICFD.viscosity(pb) == 1 / 2000 && ICFD.forcing(pb, 0.3, 0.7, 1.0) == (1.0, 0.0)
    Ub = ICFD.velocity_scale(pb)
    @test Ub ≈ log(2000) / 0.41 + 5.2 - 1 / 0.41
    # it starts from the 1/7 power law at the bulk velocity U_b, symmetric about the centreline
    h = 2 / 200_000
    @test sum(ICFD.initial_velocity(pb, 0.0, (j - 0.5) * h)[1] for j in 1:200_000) * h / 2 ≈ Ub rtol = 1e-5
    @test ICFD.initial_velocity(pb, 0.0, 0.4) == ICFD.initial_velocity(pb, 0.0, 1.6)
    @test_throws ArgumentError TurbulentChannel(Re_τ = 0)
    @test_throws ArgumentError TurbulentChannel(L = Inf)
    # the default fields at t = 0: an intensity of 5% of U and a length of 7% of the smaller side
    fk, fε = ICFD.initial_turbulence(KEpsilon(), pb)
    @test fk(0.1, 0.2) ≈ 1.5 * (0.05Ub)^2 && fε(0.1, 0.2) ≈ 0.09^0.75 * fk(0.0, 0.0)^1.5 / (0.07 * 2)
    fk, fε = ICFD.initial_turbulence(KEpsilon(initial = (k = 2.0, ε = (x, y) -> x + y)), pb)
    @test fk(0.1, 0.2) == 2 && fε(0.1, 0.2) ≈ 0.3
    # any problem takes one through WithViscosity, but not with a variable density
    @test ICFD.has_turbulence(WithViscosity(LidDrivenCavity(), KEpsilon()))
    dense = WithDensity(pb, PrescribedDensity((x, y, t) -> 1 + 0.1y; bounds = (1, 1.2)))
    @test occursin("constant density", errmsg(() -> simulate(dense, MAC2(4, 8), RK3CN(); maxit = 1)))
end

@testset "a discretization refuses a turbulence model it does not support" begin
    pb = WithViscosity(LidDrivenCavity(Re = 1e4), KEpsilon())
    for d in (MAC4(8), DGSEM(2, 2))
        @test occursin("does not support turbulence models", errmsg(() -> simulate(pb, d, RK3CN(); maxit = 1)))
    end
    @test simulate(pb, MAC2(8), RK3CN(); maxit = 1).iters == 1
    # the eddy viscosity has no bound known in advance, so the explicit schemes need dt
    @test occursin("viscosity between 0.0 and Inf", errmsg(() -> simulate(pb, MAC2(8), RK3(); maxit = 1)))
    @test simulate(pb, MAC2(8), RK3(); maxit = 1, dt = 1e-3).iters == 1
end

# The momentum's viscosity is ν + ν_t at the cells, the mean of four cells at a node, and the wall's
# from the log law at a wall node, whose shear stress wall_shear_stress gives.
@testset "MAC2's viscosity and wall stress with the k-ε model" begin
    pb = TurbulentChannel(Re_τ = 500)
    m, ν = ICFD.viscosity_model(pb), 1 / 500
    d = MAC2(6, 8)
    st, ws = ICFD.initial_state(d, pb), ICFD.workspace(d, pb, RK3CN())
    g = st.grid
    k, ε = st.T.k, st.T.ε
    for j in 1:g.Ny+2, i in 1:g.Nx+2                                     # varying both ways, ghosts too
        k[i, j] = 1 + 0.1i + 0.05j^2
        ε[i, j] = 2 + 0.2j + 0.03i^2
    end
    ICFD.apply_bc!(d, st, pb, 0.0)
    S = (zero(st.U), zero(st.V))
    νmax = ICFD.stress_divergence!(S, d, ws, st, pb, 0.0)
    νc, νn = ws.visc.νc, ws.visc.νn
    @test all(νc[i, j] ≈ ν + 0.09k[i, j]^2 / ε[i, j] for i in 1:g.Nx+2, j in 1:g.Ny+2)
    @test all(νn[i, j] ≈ (νc[i, j] + νc[i+1, j] + νc[i, j+1] + νc[i+1, j+1]) / 4 for i in 1:g.Nx+1, j in 2:g.Ny)
    yp = ICFD.width(g.yaxis, 2) / 2
    @test all(νn[i, 1] == ICFD.wall_viscosity(m, ν, (k[i, 2] + k[i+1, 2]) / 2, yp) > 2ν for i in 1:g.Nx+1)   # y* ≈ 40
    @test all(νn[i, g.Ny+1] == ICFD.wall_viscosity(m, ν, (k[i, g.Ny+1] + k[i+1, g.Ny+1]) / 2, yp) for i in 1:g.Nx+1)
    @test νmax == max(maximum(νc), maximum(νn))
    @test ICFD.eddy_viscosity(st, pb) ≈ [0.09k[i, j]^2 / ε[i, j] for i in 2:g.Nx+1, j in 2:g.Ny+1]
    # u_p at y_p next to the wall at rest: ν_w u_p/y_p along each wall, its ends left out
    @test wall_shear_stress(st, pb, :south) ≈ [νn[i, 1] * st.U[i, 2] / yp for i in 2:g.Nx]
    @test wall_shear_stress(st, pb, :north) ≈ [νn[i, g.Ny+1] * st.U[i, g.Ny+1] / yp for i in 2:g.Nx]
    @test_throws ArgumentError wall_shear_stress(st, pb, :top)
    @test allocs(ICFD.stress_divergence!, S, d, ws, st, pb, 0.0) == 0
end

# A cavity has cells next to two walls, which take the larger production and ε of the two: here
# the walls' distances differ, y_p = Δx/2 = 1/16 from the side walls and Δy/2 = 1/12 from the lid
# and the floor, and the cells next to a wall take the log law's ε from their k.
@testset "the cells next to the walls take the log law's ε" begin
    pb = WithViscosity(LidDrivenCavity(Re = 1e4), KEpsilon())
    s = simulate(pb, MAC2(8, 6), RK3CN(); maxit = 200)
    k, ε = s.state.T.k, s.state.T.ε
    @test all(isfinite, k) && all(isfinite, ε) && all(>(0), k) && all(>(0), ε)
    m = KEpsilon()
    εw(k, yp) = m.Cμ^0.75 * k^1.5 / (m.κ * yp)
    @test all(ε[i, j] ≈ εw(k[i, j], 1 / 12) for i in 3:8, j in (2, 7))          # the floor and the lid
    @test all(ε[i, j] ≈ εw(k[i, j], 1 / 16) for i in (2, 9), j in 2:7)          # the side walls, and the corners
    @test !any(ε[i, j] ≈ εw(k[i, j], 1 / 12) || ε[i, j] ≈ εw(k[i, j], 1 / 16) for i in 3:8, j in 3:6)
end

# With the fluid at rest and k and ε uniform, the model is the decay of homogeneous turbulence,
# dk/dt = -ε and dε/dt = -C2 ε²/k, whose solution is k = k₀ (1 + t/τ)^-n and ε = ε₀ (1 + t/τ)^-(n+1),
# n = 1/(C2 - 1) and τ = n k₀/ε₀. MAC2 takes the destruction point-implicitly: first order in time,
# which k's error reaches from below (orders 0.88, 0.94, 0.97 and 0.99 from dt = 0.1 to 0.00625).
@testset "the decay of homogeneous turbulence is first order in time" begin
    k0, ε0, T = 1.0, 0.5, 1.0
    m = KEpsilon(initial = (k = k0, ε = ε0))
    pb = WithViscosity(TaylorGreenVortex(periodic = true, U0 = 0.0), m)
    n = 1 / (m.C2 - 1)
    τ = n * k0 / ε0
    errs = map((0.05, 0.025, 0.0125)) do dt
        st = simulate(pb, MAC2(4), RK3CN(); tend = T, dt).state
        k, ε = st.T.k[2:end-1, 2:end-1], st.T.ε[2:end-1, 2:end-1]
        @test maximum(abs, st.U) == 0 && all(==(k[1]), k) && all(==(ε[1]), ε)
        (abs(k[1] - k0 * (1 + T / τ)^-n), abs(ε[1] - ε0 * (1 + T / τ)^-(n + 1)))
    end
    ek, eε = first.(errs), last.(errs)
    @test all(o -> abs(o - 1) < 0.075, log2.(ek[1:2] ./ ek[2:3]))     # 0.94 and 0.97 observed
    @test all(o -> abs(o - 1) < 0.075, log2.(eε[1:2] ./ eε[2:3]))     # 1.01 and 1.005
    @test ek[end] < 3e-4 && eε[end] < 5e-4                            # 1.9e-4 and 3.0e-4
end

# manufactured_turbulence from the exact state to t = 0.5: MAC2 is second order for the velocity,
# the pressure, k and ε, which take their exact values on the sides.
@testset "MAC2 is second order with the k-ε model" begin
    pb = manufactured_turbulence()
    m = ICFD.viscosity_model(pb)
    @test !m.wall_functions && m.bcs.k.south isa Dirichlet && ICFD.has_exact_solution(pb)
    @test m.exact.k(0.3, 0.6, 0.0) > 0 && m.exact.ε(0.3, 0.6, 0.0) > 0
    r = mms_convergence(n -> MAC2(n), (16, 32, 64); pb, tend = 0.5)
    @test all(>(1.9), r.order_u) && all(>(1.95), r.order_p)                # 2.08, 1.97 and 2.04, 2.00 observed
    @test all(>(2.0), r.order_t.k) && all(>(1.8), r.order_t.ε)             # 2.33, 2.05 and 1.84, 1.89
    @test isempty(mms_convergence(n -> MAC2(n), (8,); tend = 0.01).et)     # none without a turbulence model
    @test_throws ErrorException manufactured_turbulence(LidDrivenCavity())  # no exact solution
    @test_throws ArgumentError manufactured_turbulence(manufactured_viscosity(ManufacturedSolution()))
    @test_throws ArgumentError manufactured_turbulence(; k0 = -1.0)
end

@testset "the low-Reynolds-number k-ε models" begin
    ls, ch = LaunderSharmaKEpsilon(), ChienKEpsilon()
    @test ls isa ICFD.AbstractKEpsilon && ch isa ICFD.AbstractKEpsilon && !(ls isa KEpsilon)
    @test (ls.Cμ, ls.C1, ls.C2, ls.σk, ls.σε) == (0.09, 1.44, 1.92, 1.0, 1.3) && ls.scheme isa VanLeer
    @test (ch.Cμ, ch.C1, ch.C2, ch.σk, ch.σε) == (0.09, 1.35, 1.8, 1.0, 1.3) && ch.scheme isa VanLeer
    @test ChienKEpsilon(C2 = 1.9).C2 == 1.9 && LaunderSharmaKEpsilon(scheme = Central()).scheme isa Central
    for M in (LaunderSharmaKEpsilon, ChienKEpsilon)
        for kw in ((Cμ = 0.0,), (C1 = -1.0,), (σε = Inf,), (σk = NaN,))
            @test_throws ArgumentError M(; kw...)
        end
        @test_throws ArgumentError M(scheme = :upwind)
        @test_throws ArgumentError M(initial = (ε = 1.0, k = 1.0))
    end
    # ν_t = Cμ fμ k²/ε̃, Launder and Sharma's fμ from Re_t = k²/(ν ε̃) and Chien's from y⁺; zero where k is
    ν, k, ε = 1e-3, 0.02, 0.5                                          # Re_t = 0.8
    @test ICFD.eddy_viscosity(ls, k, ε, ν, 0.0) ≈ 0.09 * exp(-3.4 / 1.016^2) * k^2 / ε rtol = 1e-14
    @test ICFD.eddy_viscosity(ch, k, ε, ν, 10.0) ≈ 0.09 * (1 - exp(-0.115)) * k^2 / ε rtol = 1e-14
    @test ICFD.eddy_viscosity(ls, 0.0, ε, ν, 0.0) == 0 && ICFD.eddy_viscosity(ch, -1e-9, ε, ν, 10.0) == 0
    # far from the walls, where Re_t and y⁺ are large, both take the standard model's ν_t
    @test ICFD.eddy_viscosity(ls, 1.0, 1.0, 1e-6, 0.0) ≈ 0.09 rtol = 1e-7      # Re_t = 10⁶
    @test ICFD.eddy_viscosity(ch, 1.0, 1.0, 1e-6, 1e4) == 0.09
    @test ICFD.damping_2(ls.damping, 0.0) ≈ 0.7 && ICFD.damping_2(ls.damping, 10.0) == 1
    @test ch.C2 * ICFD.damping_2(ch.damping, 0.0) ≈ 1.4 && ICFD.damping_2(ch.damping, 60.0) == 1
    @test ICFD.uses_wall_distance(ch) && !ICFD.uses_wall_distance(ls) && !ICFD.uses_wall_distance(KEpsilon())
end

@testset "the conditions of a low-Reynolds-number model" begin
    run1(pb, d) = errmsg(() -> simulate(pb, d, RK3CN(); maxit = 1))
    for m in (LaunderSharmaKEpsilon(), ChienKEpsilon())
        # k and ε̃ vanish on a no-slip wall, moving or not, and have no flux through the other sides
        bcs = ICFD.turbulence_bcs(m, (south = NoSlip(), east = Outflow(), north = FreeSlip(), west = NoSlip(1.0)))
        @test bcs.k === bcs.ε
        @test bcs.k.south isa Dirichlet && bcs.k.west isa Dirichlet
        @test bcs.k.south.value(0.3, 1.0) == 0 && bcs.k.west.value(0.3, 1.0) == 0
        @test bcs.k.east isa Neumann && bcs.k.north isa Neumann
        @test ICFD.turbulence_bcs(m, ICFD.boundary_conditions(TurbulentChannel())).k.east isa Periodic
        @test occursin("an inflow needs the values of k and ε", run1(WithViscosity(PoiseuilleFlow(periodic = false), m), MAC2(8, 4)))
    end
    # Chien's u_τ takes the three cells nearest a wall
    @test occursin("at least 4 cells across the walls", run1(TurbulentChannel(model = ChienKEpsilon()), MAC2(4, 2)))
    @test simulate(TurbulentChannel(model = ChienKEpsilon()), MAC2(2, 4), RK3CN(); maxit = 1).iters == 1   # no walls along x
end

# Beyond a no-slip wall where k or ε̃ vanishes, a low-Reynolds-number model's ghost is the value of
# the parabola through the wall's value and the two cells nearest: exact for a field that varies as
# y² there, on a stretched grid too.
@testset "a low-Reynolds-number model's ghosts at a wall" begin
    pb = TurbulentChannel(model = LaunderSharmaKEpsilon())
    flow = ICFD.boundary_conditions(pb)
    bcs = ICFD.turbulence_bcs(pb.model, flow).k
    f(x, y) = (1 + 0.3cospi(2x)) * y * (2 - y)
    for d in (MAC2(4, 8), MAC2(4, 8; y = ClusteredSpacing(2.0)))
        g = ICFD.grid(d, pb)
        exact = [f(ICFD.cell_at(g.xaxis, i), ICFD.cell_at(g.yaxis, j)) for i in 1:g.Nx+2, j in 1:g.Ny+2]
        C = copy(exact)
        C[:, 1] .= NaN; C[:, end] .= NaN; C[1, :] .= NaN; C[end, :] .= NaN
        ICFD.model_bc!(C, g, bcs, flow, 0.0, pb.model)
        @test C[2:end-1, :] ≈ exact[2:end-1, :] rtol = 1e-12
        @test C[1, 2:end-1] == C[end-1, 2:end-1]                         # periodic along x
        @test allocs(ICFD.model_bc!, C, g, bcs, flow, 0.0, pb.model) == 0
    end
end

# A low-Reynolds-number model diffuses k and ε̃ across y implicitly: implicit_y! solves
# a c - h ∂/∂y((ν + ν_t/σ) ∂c/∂y) = b column by column, so that c satisfies it with face_diffusion's
# differences and the ghosts that model_bc! gives: on a wall where the field is given (the parabola's
# ghost), on another side where it is given (the mirror image), where its derivative is given, and
# across periodic sides.
@testset "a low-Reynolds-number model's implicit diffusion across y" begin
    m, ν, σ, h, t = ChienKEpsilon(), 1e-3, 1.3, 0.05, 0.7
    chan = ICFD.boundary_conditions(TurbulentChannel())
    open = (south = FreeSlip(), east = Periodic(), north = Outflow(), west = Periodic())
    given = (south = Dirichlet((s, t) -> 0.2 + s * t), east = Periodic(), north = Neumann((s, t) -> 0.7 - s), west = Periodic())
    periodic = (south = Periodic(), east = Periodic(), north = Periodic(), west = Periodic())
    clustered = MAC2(6, 10; y = ClusteredSpacing(2.0))
    for (flow, bcs, pb, d) in ((chan, ICFD.turbulence_bcs(m, chan).k, TurbulentChannel(), clustered),
                               (chan, given, TurbulentChannel(), clustered), (open, given, TurbulentChannel(), clustered),
                               (periodic, periodic, WithViscosity(TaylorGreenVortex(periodic = true), m), MAC2(6, 10)))
        g = ICFD.grid(d, pb)
        Nx, Ny = g.Nx, g.Ny
        ex = ICFD.model_fields(g, m, flow)
        νt = [0.01 * (1 + sin(i + 2j)^2) for i in 1:Nx+2, j in 1:Ny+2]
        a = [1 + 0.5cos(3i + j)^2 for i in 1:Nx+2, j in 1:Ny+2]
        b = [1 + sin(i * j) for i in 1:Nx+2, j in 1:Ny+2]
        c = copy(b)
        ICFD.implicit_y!(c, a, νt, ν, σ, g, bcs, flow, h, t, ex)
        ICFD.model_bc!(c, g, bcs, flow, t, m)
        ly(i, j) = ICFD.face_diffusion(c, νt, ν, σ, g, i, j) - ICFD.x_diffusion(c, νt, ν, σ, g, i, j)
        @test maximum(abs(a[i, j] * c[i, j] - h * ly(i, j) - b[i, j]) for i in 2:Nx+1, j in 2:Ny+1) < 1e-12
        bcs === given || @test all(>(0), c[2:Nx+1, 2:Ny+1])               # from b ≥ 0 and zero or no sides
        @test allocs(ICFD.implicit_y!, copy(b), a, νt, ν, σ, g, bcs, flow, h, t, ex) == 0
    end
end

# Chien's y⁺ = u_τ d/ν: u_τ comes from the parabola through the velocity at the three cells nearest
# the wall, exact for the laminar channel's u = y(2 - y)/(2ν), whose u_τ is 1, and d is the distance
# to the nearest no-slip wall.
@testset "Chien's y⁺" begin
    pb = TurbulentChannel(Re_τ = 400, model = ChienKEpsilon())
    flow = ICFD.boundary_conditions(pb)
    for d in (MAC2(4, 10), MAC2(4, 10; y = ClusteredSpacing(2.0)))
        st = ICFD.initial_state(d, pb)
        g = st.grid
        for j in axes(st.U, 2), i in axes(st.U, 1)
            y = ICFD.cell_at(g.yaxis, j)
            st.U[i, j] = 400 * y * (2 - y) / 2
        end
        ex = ICFD.model_fields(g, pb.model, flow)
        ICFD.yplus!(ex, st.U, st.V, g, 1 / 400, flow)
        @test ex.uτ[1, 2:g.Nx+1] ≈ ones(g.Nx) rtol = 1e-12
        @test ex.uτ[2, 2:g.Nx+1] ≈ ones(g.Nx) rtol = 1e-12
        y = [ICFD.cell_at(g.yaxis, j) for j in 2:g.Ny+1]
        @test ex.d[2:g.Nx+1, 2:g.Ny+1] ≈ repeat(min.(y, 2 .- y)', g.Nx) rtol = 1e-14
        @test ex.yp[2:g.Nx+1, 2:g.Ny+1] ≈ 400 .* ex.d[2:g.Nx+1, 2:g.Ny+1] rtol = 1e-12
        @test ICFD.eddy_viscosity(st, pb) ≈ [ICFD.eddy_viscosity(pb.model, st.T.k[i, j], st.T.ε[i, j], 1 / 400, ex.yp[i, j])
                                              for i in 2:g.Nx+1, j in 2:g.Ny+1]
    end
    # in a cavity, the distance to the nearest of its four walls
    g = ICFD.grid(MAC2(6, 8), LidDrivenCavity())
    ex = ICFD.model_fields(g, ChienKEpsilon(), ICFD.boundary_conditions(LidDrivenCavity()))
    @test all(ex.d[i, j] ≈ minimum((x, 1 - x, y, 1 - y)) for i in 2:7, j in 2:9 for (x, y) in (ICFD.centre(g, i, j),))
end

# A cavity at Re = 100 has walls on all four sides, along x as well, where the diffusion stays
# explicit, and a moving lid. Its flow is laminar, and the low-Reynolds-number models' turbulence dies
# away: after 200 steps (t = 16) k is down by eight orders of magnitude, ν_t is negligible and the
# velocity is the laminar flow's.
@testset "the low-Reynolds-number models laminarize in a cavity at Re = 100" begin
    laminar = simulate(LidDrivenCavity(Re = 100), MAC2(16), RK3CN(); tol = 0.0, maxit = 200)
    for m in (LaunderSharmaKEpsilon(), ChienKEpsilon())
        pb = WithViscosity(LidDrivenCavity(Re = 100), m)
        s = simulate(pb, MAC2(16), RK3CN(); tol = 0.0, maxit = 200)
        k, ε = s.state.T.k[2:end-1, 2:end-1], s.state.T.ε[2:end-1, 2:end-1]
        k0 = ICFD.initial_turbulence(m, pb)[1](0.5, 0.5)
        @test all(>(0), k) && all(>(0), ε) && maximum(k) < 1e-7 * k0                # 8.4e-9 and 4.4e-9 k0 observed
        @test maximum(ICFD.eddy_viscosity(s.state, pb)) < 1e-9 * ICFD.viscosity(pb)
        @test maximum(abs, s.state.U .- laminar.state.U) < 1e-7                         # 6.0e-9 and 2.1e-8
    end
end

# manufactured_turbulence with a low-Reynolds-number model on the channel, from the exact state to
# t = 0.5 on grids uniform and clustered at the walls: MAC2 is second order for the velocity, the
# pressure, k and ε̃, which vanish on the walls.
@testset "MAC2 is second order with the low-Reynolds-number models" begin
    for model in (LaunderSharmaKEpsilon(), ChienKEpsilon())
        pb = manufactured_turbulence(; model)
        m = ICFD.viscosity_model(pb)
        @test m.damping === model.damping && m.bcs === nothing && ICFD.has_exact_solution(pb)
        @test m.exact.k(0.3, 0.0, 0.0) == 0 && abs(m.exact.ε(0.3, 1.0, 0.0)) < 1e-12 && m.exact.k(0.3, 0.5, 0.0) > 0
        for grid in (n -> MAC2(n), n -> MAC2(n; y = ClusteredSpacing(1.5)))
            r = mms_convergence(grid, (16, 32, 64); pb, tend = 0.5)
            # the lowest observed: 1.77 for u, 1.70 for p, 1.83 for k and 1.89 for ε̃
            @test all(>(1.75), r.order_u) && all(>(1.65), r.order_p)
            @test all(>(1.8), r.order_t.k) && all(>(1.85), r.order_t.ε)
        end
    end
    @test_throws ArgumentError manufactured_turbulence(ManufacturedSolution(); model = ChienKEpsilon())   # not a channel
end

@testset "a MAC2 step with a k-ε model allocates nothing" begin
    function step_allocs(pb, d, ts)
        st, ws = ICFD.initial_state(d, pb), ICFD.workspace(d, pb, ts)
        tw = ICFD.TimeWorkspace(ICFD.velocity(st), ICFD.scalar_fields(st))
        ICFD.advance!(st, tw, ws, d, pb, ts, 1, 0.0, 1e-3)
        ICFD.advance_turbulence!(d, ws, st, pb, 1e-3, 1e-3)
        return (@allocated ICFD.advance!(st, tw, ws, d, pb, ts, 2, 1e-3, 1e-3)) +
               (@allocated ICFD.advance_turbulence!(d, ws, st, pb, 2e-3, 1e-3))
    end
    for (pb, d) in ((TurbulentChannel(), MAC2(4, 8)), (manufactured_turbulence(), MAC2(8)),
                    (WithViscosity(LidDrivenCavity(Re = 1e4), KEpsilon()), MAC2(8)),
                    (TurbulentChannel(model = LaunderSharmaKEpsilon()), MAC2(4, 16; y = ClusteredSpacing(2.0))),
                    (TurbulentChannel(model = ChienKEpsilon()), MAC2(4, 16)),
                    (manufactured_turbulence(model = ChienKEpsilon()), MAC2(8)),
                    (WithViscosity(LidDrivenCavity(Re = 1e4), LaunderSharmaKEpsilon()), MAC2(8)))
        for ts in (RK3CN(), AB2())
            @test step_allocs(pb, d, ts) == 0
        end
    end
    # nor does simulate's loop: more steps, the same bytes
    pb, d = TurbulentChannel(), MAC2(4, 8)
    bytes(n; kw...) = @allocated simulate(pb, d, RK3CN(); dt = 1e-3, kw..., maxit = n)
    bytes(5; tend = 5e-3); bytes(5; tol = 0.0)
    @test bytes(10; tend = 1e-2) == bytes(20; tend = 2e-2)
    @test bytes(10; tol = 0.0) == bytes(20; tol = 0.0)
end
