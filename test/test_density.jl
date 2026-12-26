# Variable density (src/density.jl, src/mac/density.jl): the models and the problems that carry
# them, MAC2's projection with the coefficient 1/ρ at the start of a run, flows a density cannot
# disturb (a uniform density, a stratified fluid at rest, a simple shear), and manufactured
# solutions through every kind of side, in space and in time, the density prescribed or carried by
# the flow; and RK3CN at its default step with a viscosity that varies too.

@testset "density models" begin
    f = PrescribedDensity((x, y, t) -> 1 + x * y + t; bounds = (1, 4))
    @test f(0.5, 2.0, 0.25, (;)) == 2.25 && ICFD.density_bounds(f) == (1.0, 4.0)
    @test ICFD.density_bounds(PrescribedDensity((x, y, t) -> 1.0)) == (0.0, Inf)
    s = ScalarDensity(c -> 1 + 0.5 * c.T; bounds = (0.5, 1.5))
    @test s(0.3, 0.4, 0.0, (; T = 0.6)) ≈ 1.3 && ICFD.density_bounds(s) == (0.5, 1.5)
    for bounds in ((-1, 2), (2, 1), (0, NaN))
        @test_throws ArgumentError PrescribedDensity((x, y, t) -> 1.0; bounds)
        @test_throws ArgumentError ScalarDensity(c -> 1.0; bounds)
    end
end

@testset "a problem carries its density model" begin
    cav = LidDrivenCavity(Re = 100.0)
    model = PrescribedDensity((x, y, t) -> 1 + x; bounds = (1, 2))
    pb = WithDensity(cav, model)
    @test !ICFD.has_variable_density(cav) && ICFD.density_bounds(cav) == (1.0, 1.0)
    @test ICFD.has_variable_density(pb) && ICFD.density_model(pb) === model && ICFD.density_bounds(pb) == (1.0, 2.0)
    @test ICFD.viscosity(pb) == 0.01 && ICFD.has_cavity_walls(pb) && ICFD.lid_speed(pb, 1.0) == 1.0
    @test (@inferred ICFD.has_variable_density(pb)) && !(@inferred ICFD.has_variable_density(cav))
    # with scalars and a viscosity model, wrapped in any order
    T = insulated(0.01)
    b = Bingham(viscosity = 0.01, yield_stress = 0.1, regularization = 300)
    for w in (WithScalars(WithViscosity(pb, b), (; T)), WithViscosity(WithScalars(pb, (; T)), b),
              WithDensity(WithViscosity(WithScalars(cav, (; T)), b), model))
        @test ICFD.density_model(w) === model && ICFD.viscosity_model(w) === b && keys(ICFD.scalars(w)) == (:T,)
        @test ICFD.has_cavity_walls(w) && (@inferred ICFD.has_variable_density(w))
    end
    @test ICFD.density_model(manufactured_buoyancy(WithDensity(ManufacturedSolution(), model))) === model
    m = manufactured_density(ManufacturedSolution(Lx = 2.0))
    @test ICFD.density_bounds(m) == (0.5, 1.5) && ICFD.domain(m) == (2.0, 1.0) && ICFD.has_forcing(m)
    @test ICFD.density_bounds(manufactured_density(ManufacturedSolution(); a = -0.25)) == (0.75, 1.25)
    both = manufactured_density(manufactured_viscosity(ManufacturedSolution()))
    @test ICFD.has_variable_density(both) && ICFD.has_variable_viscosity(both)
    @test_throws ArgumentError manufactured_density(ManufacturedSolution(); a = 1.0)
    @test_throws ArgumentError manufactured_density(manufactured_buoyancy(ManufacturedSolution()))   # its scalar pushes the flow
    @test_throws ArgumentError manufactured_viscosity(m)          # the viscosity's force first, then the density's
    @test_throws ErrorException manufactured_density(cav)         # no exact solution
end

# A problem whose density_model is not a DensityModel.
struct BadDensity <: Problem end
ICFD.viscosity(::BadDensity) = 0.01
ICFD.velocity_scale(::BadDensity) = 1.0
ICFD.lid_speed(::BadDensity, t) = 1.0
ICFD.density_model(::BadDensity) = (x, y, t, c) -> 1.0

@testset "a discretization refuses a variable density it does not support" begin
    pb = WithDensity(LidDrivenCavity(), PrescribedDensity((x, y, t) -> 1 + x; bounds = (1, 2)))
    @test occursin("does not support a variable density", errmsg(() -> simulate(pb, MAC4(8), RK3CN(); maxit = 1)))
    @test occursin("(MAC2 and the DGSEM do)", errmsg(() -> simulate(pb, MAC4(8), RK3CN(); maxit = 1)))
    @test all(d -> simulate(pb, d, RK3CN(); maxit = 1).iters == 1, (MAC2(8), DGSEM(2, 2)))
    @test occursin("must return a DensityModel", errmsg(() -> simulate(BadDensity(), MAC2(8), RK3CN(); maxit = 1)))
    unscalared = WithDensity(LidDrivenCavity(), ScalarDensity(c -> 1.0))
    @test occursin("follows the transported scalars", errmsg(() -> simulate(unscalared, MAC2(8), RK3CN(); maxit = 1)))
    negative = WithDensity(LidDrivenCavity(), PrescribedDensity((x, y, t) -> x - 0.5))
    @test occursin("the density must be positive", errmsg(() -> simulate(negative, MAC2(8), RK3CN(); maxit = 1)))
    # an explicit scheme's default step needs the model's bounds
    loose = WithDensity(LidDrivenCavity(), PrescribedDensity((x, y, t) -> 1 + x))
    @test occursin("density between 0.0 and Inf", errmsg(() -> simulate(loose, MAC2(8), RK3(); maxit = 1)))
    @test simulate(loose, MAC2(8), RK3CN(); maxit = 1).iters == 1
end

# The force of manufactured_density makes the exact solution solve the equations with its density,
# ∂u/∂t + u·∇u = (1/ρ)(-∇p + ν∇²u) + f, as fourth-order differences of it find; its acceleration
# Du/Dt is exact for ManufacturedSolution, and from differences in time otherwise.
@testset "the manufactured density's force balances the equations with that density" begin
    for pb in (ManufacturedSolution(generic = true, transient = true, Lx = 2.0), ManufacturedSolution())
        Lx, Ly = ICFD.domain(pb)
        for (a, b, t) in ((0.13, 0.44, 0.0), (0.91, 0.07, 1.3))
            analytic = ICFD.exact_acceleration(pb, a * Lx, b * Ly, t, 1e-3, 1e-4)
            fd = invoke(ICFD.exact_acceleration, Tuple{Problem, Any, Any, Any, Any, Any}, pb, a * Lx, b * Ly, t, 1e-3, 1e-4)
            @test all(isapprox.(analytic, fd; atol = 1e-7))
        end
    end
    for pb in (ManufacturedSolution(generic = true, transient = true, Lx = 2.0),
               StreamFlow(0.05, 1.0, 0.1, 0.5, 2.0, 1.0, outflow_end, periodic_mode, p_outflow, p_periodic))
        m = manufactured_density(pb; transient = true)
        Lx, Ly = ICFD.domain(pb)
        for (a, b, t) in ((0.13, 0.44, 0.0), (0.5, 0.83, 0.37), (0.91, 0.07, 1.3))
            x, y = a * Lx, b * Ly
            r = ns_residual(m, x, y, t; ρ = ICFD.exact_density(m, x, y, t))
            @test abs(r[1]) < 1e-6 && abs(r[2]) < 1e-6
        end
    end
end

# The first projection of a run starts from the pressure zero; settled, it is the projection with
# the coefficient 1/ρ: the velocity changed by -dt (1/ρ)∇p for the pressure p it leaves, and as
# divergence-free as the sides allow (all inflows, whose fluxes do not balance, leave the same
# divergence as a projection with a constant coefficient). The density varies threefold. The
# conjugate gradients take fewer than 30 iterations (16 or 17 observed), and the repetition that
# checks them finds nothing left. With the conjugate-gradient pressure solver, on its walls and
# inflows, the projection is repeated alone, each repetition shrinking the error by at least 2/3:
# fewer than 62 reach 10⁻¹¹ (49 or 50 observed).
@testset "the first projection settles to the one with the coefficient 1/ρ" begin
    model = PrescribedDensity((x, y, t) -> 1 + 0.5 * sin(2π * x + 0.5) * cos(2π * y + 0.9); bounds = (0.5, 1.5))
    function settles(k, bcs, d, most)
        pb = WithDensity(WithBCs(LidDrivenCavity(), bcs), model)
        st, ws = ICFD.initial_state(d, pb), ICFD.workspace(d, pb, AB2())
        g, rng, dt, t = st.grid, MersenneTwister(k), 0.1, 0.3
        ICFD.update_density!(d, ws, st, pb, t)
        ICFD.update_density!(d, ws, st, pb, t)
        st.U .= randn(rng, size(st.U)); st.V .= randn(rng, size(st.V))
        ICFD.apply_bc!(d, st, pb, t)
        U0, V0 = copy(st.U), copy(st.V)
        ICFD.project!(d, ws, st, dt, pb, t)
        ICFD.update_pressure!(d, ws, st, 0.0)
        div0 = ICFD.max_divergence(d, ws, st)
        @test ICFD.settle_pressure!(d, ws, st, dt, pb, t) < most
        Gu, Gv = zero(st.U), zero(st.V)
        ICFD.add_pressure_gradient!(Gu, Gv, st.P, g, dt, ws.dens.iu, ws.dens.iv)
        scale = max(maximum(abs, Gu), maximum(abs, Gv))
        @test maximum(abs(U0[i, j] - st.U[i, j] - Gu[i, j]) for i in ICFD.u_unknowns(g), j in 2:g.Ny+1) < 1e-9 * scale
        @test maximum(abs(V0[i, j] - st.V[i, j] - Gv[i, j]) for i in 2:g.Nx+1, j in ICFD.v_unknowns(g)) < 1e-9 * scale
        @test ICFD.max_divergence(d, ws, st) < div0 + 1e-12
    end
    for (k, bcs) in enumerate(MIXED)
        settles(k, bcs, MAC2(12, 8), 30)
    end
    for k in (1, 2, 9)                      # walls, free-slip walls and inflows
        settles(k, MIXED[k], MAC2(12, 8; psolver = :cg), 62)
    end
end

# A uniform density ρ divides the pressure and the viscous term alike: the flow is that of the
# constant density with the viscosity ν/ρ, its pressure ρ times that one's.
@testset "a uniform density is the constant density's flow at ν/ρ" begin
    two = PrescribedDensity((x, y, t) -> 2.0; bounds = (2, 2))
    for ts in (RK3CN(), AB2())
        a = simulate(LidDrivenCavity(Re = 200.0), MAC2(16), ts; tol = 1e-9)
        b = simulate(WithDensity(LidDrivenCavity(Re = 100.0), two), MAC2(16), ts; tol = 1e-9)
        @test maximum(abs, a.state.U .- b.state.U) < 1e-11 && maximum(abs, a.state.V .- b.state.V) < 1e-11
        @test maximum(abs, 2 .* a.state.P .- b.state.P) < 1e-11
    end
end

# A fluid whose density varies with height alone stays at rest under gravity (StillBox,
# test_timestepping.jl), the pressure balancing its weight, dp/dy = -ρ at every face: from the
# first step, which settles the pressure to that, whether the density is prescribed or carried by
# the flow.
@testset "a stratified fluid at rest stays at rest" begin
    ρ(y) = 2 - tanh((y - 0.5) / 0.1)                              # heavier below, from 3 to 1
    prescribed = WithDensity(StillBox(), PrescribedDensity((x, y, t) -> ρ(y); bounds = (1, 3)))
    carried = WithDensity(WithScalars(StillBox(), (; ρ = insulated(0.0; initial = (x, y) -> ρ(y)))),
                          ScalarDensity(c -> c.ρ; bounds = (1, 3)))
    for pb in (prescribed, carried), ts in (Euler(), AB2(), RK3(), RK3CN())
        s = simulate(pb, MAC2(12, 16), ts; tend = 1.0, dt = 0.01)
        g, P = s.state.grid, s.state.P
        @test maximum(abs, s.state.U) < 1e-14 && maximum(abs, s.state.V) < 1e-14
        yc = [(j - 0.5) * g.dy for j in 1:g.Ny]
        @test maximum(abs((P[i, j+1] - P[i, j]) / g.dy + (ρ(yc[j]) + ρ(yc[j+1])) / 2) for i in 1:g.Nx, j in 1:g.Ny-1) < 1e-13
        @test maximum(abs, diff(P; dims = 1)) < 1e-13
    end
end

# The steady Couette flow balances no force, so the density cannot disturb it, though it varies in
# x, y and t: every scheme keeps it to rounding.
@testset "a simple shear is exact for any density" begin
    pb = WithDensity(CouetteFlow(A = 0.0, U = 2.0, H = 0.5),
                     PrescribedDensity((x, y, t) -> 1.5 + 0.5 * sin(2π * x + 3y + t); bounds = (1, 2)))
    d = MAC2(8, 12)
    for ts in (Euler(), AB2(), RK3(), RK3CN())
        s = simulate(pb, d, ts; tend = 0.5)
        @test ICFD.velocity_error(d, s.state, pb, s.t) < 1e-13 && maximum(abs, s.state.P) < 1e-13
    end
end

@testset "a MAC2 or DGSEM step with a variable density allocates nothing" begin
    function step_allocs(pb, d, ts)
        st, ws = ICFD.initial_state(d, pb), ICFD.workspace(d, pb, ts)
        tw = ICFD.TimeWorkspace(ICFD.velocity(st), ICFD.scalar_fields(st), ICFD.pressure(st))
        ICFD.advance!(st, tw, ws, d, pb, ts, 1, 0.0, 1e-3)
        ICFD.advance!(st, tw, ws, d, pb, ts, 2, 1e-3, 1e-3)
        settling = @allocated ICFD.advance!(st, tw, ws, d, pb, ts, 1, 2e-3, 1e-3)     # the first step's
        return settling + @allocated ICFD.advance!(st, tw, ws, d, pb, ts, 2, 3e-3, 1e-3)
    end
    cavity = WithDensity(LidDrivenCavity(), PrescribedDensity((x, y, t) -> 1 + 0.5 * x * y; bounds = (1, 1.5)))
    outflow = manufactured_density(PoiseuilleFlow(periodic = false))
    ms = ManufacturedSolution(generic = true)
    carried = manufactured_density(WithScalars(manufactured_viscosity(ms), (; ρ = manufactured_scalar(ms; a = 0.3, b = 0.2)));
                                   density = ScalarDensity(c -> c.ρ; bounds = (0.5, 1.5)))
    for pb in (cavity, outflow, carried), ts in (Euler(), AB2(), RK3(), RK3CN())
        @test step_allocs(pb, MAC2(8), ts) == 0
        @test step_allocs(pb, DGSEM(3, 2, 3), ts) == 0
    end
end

# Second order through every kind of side, with a density varying threefold: steady or travelling,
# with a Carreau fluid's viscosity too, or carried by the flow as a scalar without diffusion. The
# pressure is checked as with a variable viscosity (test_viscosity.jl): not for Poiseuille's and
# Couette's flows, and more loosely next to an inflow.
@testset "MAC2 is second order with a variable density through each kind of side" begin
    carreau(pb) = (ν = ICFD.viscosity(pb); Carreau(zero_shear = 2ν, infinite_shear = 0.2ν,
                                                  time = minimum(ICFD.domain(pb)) / ICFD.velocity_scale(pb), index = 0.5))
    ms = ManufacturedSolution(generic = true)
    wide = ManufacturedSolution(generic = true, Lx = 2.0)
    for (pb, cells, p) in ((manufactured_density(ms), n -> (n, n), true),
                           (manufactured_density(manufactured_viscosity(wide; viscosity = carreau(wide)); transient = true), n -> (2n, n), true),
                           (manufactured_density(PoiseuilleFlow(periodic = false)), n -> (2n, n), false),
                           (manufactured_density(CouetteFlow(); transient = true), n -> (n, n), false))
        r = mms_convergence(n -> MAC2(cells(n)...), (16, 32, 64); pb, tend = 0.25)
        @test r.order_u[end] > 1.9                                    # 1.92 to 2.00 observed
        p && @test r.order_p[end] > 1.9                               # 2.03 and 2.00
    end
    carried = manufactured_density(WithScalars(ms, (; ρ = manufactured_scalar(ms; diffusivity = 0.0, a = 0.3, b = 0.2)));
                                   density = ScalarDensity(c -> c.ρ; bounds = (0.5, 1.5)))
    r = mms_convergence(n -> MAC2(n), (16, 32, 64); pb = carried, tend = 0.25)
    @test r.order_u[end] > 1.9 && r.order_p[end] > 1.9 && r.order_c.ρ[end] > 1.9   # 1.99, 2.02 and 2.19
    # and the manufactured flows of test_boundary_conditions.jl, in both orientations, the density
    # transposed with them: the transposed runs repeat the errors to rounding
    ρ(x, y, t) = 1 + 0.5 * sin(2π * x + 0.5) * cos(2π * y + 0.9) * cos(t)
    in_out = StreamFlow(0.05, 1.0, 0.1, 0.5, 1.0, 1.0, outflow_end, periodic_mode, p_outflow, p_periodic)
    walls = StreamFlow(0.05, 0.5, 0.3, 0.5, 1.0, 1.0, periodic_mode, wall_mode, p_periodic, p_generic)
    for (pb, bcs, op) in ((in_out, sides(Periodic(), Outflow(), Periodic(), exact(in_out, :west)), 1.6),
                          (walls, sides(NoSlip((x, t) -> ICFD.exact_solution(walls, x, 0.0, t)[1]), Periodic(), FreeSlip(), Periodic()), 1.8))
        run(pb, bcs, f) = mms_convergence(n -> MAC2(n), (16, 32, 64); tend = 0.5, dt = 5e-3,
                                          pb = manufactured_density(WithBCs(pb, bcs); density = PrescribedDensity(f; bounds = (0.5, 1.5))))
        r, rt = run(pb, bcs, ρ), run(Transposed(pb), transposed(bcs), (x, y, t) -> ρ(y, x, t))
        @test all(>(1.95), r.order_u) && all(>(op), r.order_p)        # 1.98 to 2.01, and 1.65 to 1.92
        @test all(isapprox.(rt.eu, r.eu; rtol = 1e-8)) && all(isapprox.(rt.ep, r.ep; rtol = 1e-8))
    end
end

# Second order in time but for Euler, the density travelling (studies/density_mms.jl): RK3 loses
# its third order to the split of the pressure term, whose error is O(dt³) a substep. The explicit
# schemes take a short time T, their steps being small for stability.
@testset "time schemes are second order with a variable density" begin
    tms = ManufacturedSolution(generic = true, transient = true)
    pb = manufactured_density(tms; transient = true)
    for (d, ts, T, p) in ((MAC2(8), Euler(), 0.1, 1), (MAC2(8), AB2(), 0.1, 2), (MAC2(16), RK3(), 0.5, 2), (MAC2(16), RK3CN(), 0.5, 2))
        r = mms_temporal_order(d, ts; pb, T)
        @test p == 1 ? abs(r.order[end] - 1) < 0.15 : r.order[end] > 1.9     # 1.05, 2.00, 2.25 and 3.00 observed
        @test p == 1 ? abs(r.order_p[end] - 1) < 0.15 : r.order_p[end] > 1.85  # 1.05, 2.00, 1.98 and 1.94
    end
    # with the density carried by the flow, updated at each substep's end from the scalar there
    carried = manufactured_density(WithScalars(tms, (; ρ = manufactured_scalar(tms; diffusivity = 0.0, a = 0.3, b = 0.2, transient = true)));
                                   density = ScalarDensity(c -> c.ρ; bounds = (0.5, 1.5)))
    r = mms_temporal_order(MAC2(16), RK3CN(); pb = carried)
    @test r.order[end] > 1.9 && r.order_c.ρ[end] > 1.9                                       # 2.96 and 2.89
    @test r.order_p[end] > 1.85                                                              # 1.96
end

# RK3CN at its default step with both a viscosity and a density that vary: a Carreau fluid whose
# viscosity falls tenfold with the rate of strain, and a steady ν(x, y) as wide, with ρ from 0.5
# to 1.5. While its pressure update corrected for the Crank–Nicolson half with the viscosity it
# solves for implicitly, ν₀ = 1.2 νmax/ρmin, rather than with the viscous term's own, these runs
# diverged (at steps 68 and 48); now they reach RK3's errors.
@testset "RK3CN takes a variable viscosity and density at its default step" begin
    ms = ManufacturedSolution(generic = true)
    carreau = Carreau(zero_shear = 0.2, infinite_shear = 0.02, time = 1.0, index = 0.5)
    field = PrescribedViscosity((x, y, t) -> 0.11 + 0.09 * sin(2π * x + 0.3) * cos(2π * y + 0.7); bounds = (0.02, 0.2))
    d = MAC2(64)
    for (model, e) in ((carreau, 1.2e-2), (field, 6.6e-3))       # RK3's 1.166e-2 and 6.41e-3
        pb = manufactured_density(manufactured_viscosity(ms; viscosity = model); transient = true)
        s = simulate(pb, d, RK3CN(); tend = 0.25)
        @test ICFD.velocity_error(d, s.state, pb, s.t) < e
    end
end

# The DGSEM's first projection settles as MAC2's does, through every kind of side, the error
# shrinking at least by 2/3 a repetition: 46 to 53 observed.
@testset "the DGSEM's first projection settles to the one with the coefficient 1/ρ" begin
    model = PrescribedDensity((x, y, t) -> 1 + 0.5 * sin(2π * x + 0.5) * cos(2π * y + 0.9); bounds = (0.5, 1.5))
    d = DGSEM(3, 2, 3)
    for (k, bcs) in enumerate(MIXED)
        pb = WithDensity(WithBCs(LidDrivenCavity(), bcs), model)
        st, ws = ICFD.initial_state(d, pb), ICFD.workspace(d, pb, AB2())
        rng, dt, t = MersenneTwister(k), 0.1, 0.3
        ICFD.update_density!(d, ws, st, pb, t)
        ICFD.update_density!(d, ws, st, pb, t)
        st.U .= randn(rng, size(st.U)); st.V .= randn(rng, size(st.V))
        U0, V0 = copy(st.U), copy(st.V)
        ICFD.project!(d, ws, st, dt, pb, t)
        ICFD.update_pressure!(d, ws, st, 0.0)
        div0 = ICFD.max_divergence(d, ws, st)
        @test ICFD.settle_pressure!(d, ws, st, dt, pb, t) < 62
        Gu, Gv = zero(st.U), zero(st.V)
        ICFD.add_pressure_acceleration!(Gu, Gv, st.mesh, st.P, dt, ws.dens, st.T)
        scale = max(maximum(abs, Gu), maximum(abs, Gv))
        @test maximum(abs, U0 .- st.U .- Gu) < 1e-9 * scale && maximum(abs, V0 .- st.V .- Gv) < 1e-9 * scale   # 1.7e-10 at most
        @test ICFD.max_divergence(d, ws, st) < div0 + 1e-12
    end
end

# Order p + 1 in the velocity and the pressure with a variable density, as for MAC2 above, at p = 3:
# steady, or travelling with a Carreau fluid's viscosity too, or carried by the flow as a scalar
# without diffusion (which the DGSEM's upwind flux carries at order 2.86, as it does without a
# density); Poiseuille's flow is reproduced to rounding, and Couette's, which changes in time, shows
# its order with a step below the default.
@testset "the DGSEM converges at p + 1 with a variable density" begin
    carreau(pb) = (ν = ICFD.viscosity(pb); Carreau(zero_shear = 2ν, infinite_shear = 0.2ν,
                                                  time = minimum(ICFD.domain(pb)) / ICFD.velocity_scale(pb), index = 0.5))
    ms, wide = ManufacturedSolution(generic = true), ManufacturedSolution(generic = true, Lx = 2.0)
    carried = manufactured_density(WithScalars(ms, (; ρ = manufactured_scalar(ms; diffusivity = 0.0, a = 0.3, b = 0.2)));
                                   density = ScalarDensity(c -> c.ρ; bounds = (0.5, 1.5)))
    for (pb, cells) in ((manufactured_density(ms), n -> (n, n)), (carried, n -> (n, n)),
                        (manufactured_density(manufactured_viscosity(wide; viscosity = carreau(wide)); transient = true), n -> (2n, n)))
        r = mms_convergence(n -> DGSEM(cells(n)..., 3), (4, 8, 16); pb, tend = 0.25)
        @test r.order_u[end] > 4.1 && r.order_p[end] > 3.9            # 4.33 to 4.98, and 4.07 to 5.88 observed
    end
    poiseuille = manufactured_density(PoiseuilleFlow(periodic = false))
    d = DGSEM(8, 4, 3)
    s = simulate(poiseuille, d, RK3CN(); tend = 0.25)
    @test ICFD.velocity_error(d, s.state, poiseuille, s.t) < 1e-13 && ICFD.pressure_error(d, s.state, poiseuille, s.t) < 1e-12
    r = mms_convergence(n -> DGSEM(n, 3), (4, 8); pb = manufactured_density(CouetteFlow(); transient = true), tend = 0.25, dt = 6.25e-4)
    @test r.order_u[1] > 4.8                                          # 4.95
end

# The DGSEM's time schemes with a variable density, as MAC2's above: second order but for Euler, and
# with the density carried by the flow.
@testset "the DGSEM's time schemes are second order with a variable density" begin
    tms = ManufacturedSolution(generic = true, transient = true)
    pb = manufactured_density(tms; transient = true)
    for (d, ts, T, p) in ((DGSEM(4, 3), Euler(), 0.1, 1), (DGSEM(4, 3), AB2(), 0.1, 2), (DGSEM(4, 3), RK3(), 0.5, 2),
                          (DGSEM(8, 3), RK3CN(), 0.5, 2))
        r = mms_temporal_order(d, ts; pb, T)
        @test p == 1 ? abs(r.order[end] - 1) < 0.15 : r.order[end] > 1.9     # 1.06, 2.00, 2.02 and 1.94 observed
        @test p == 1 ? abs(r.order_p[end] - 1) < 0.15 : r.order_p[end] > 1.9  # 1.05, 2.00, 2.02 and 1.98
    end
    carried = manufactured_density(WithScalars(tms, (; ρ = manufactured_scalar(tms; diffusivity = 0.0, a = 0.3, b = 0.2, transient = true)));
                                   density = ScalarDensity(c -> c.ρ; bounds = (0.5, 1.5)))
    r = mms_temporal_order(DGSEM(8, 3), RK3CN(); pb = carried)
    @test r.order[end] > 1.9 && r.order_p[end] > 1.9 && r.order_c.ρ[end] > 2.7                # 1.93, 1.99 and 2.83
end

# RK3CN at its default step on the DGSEM with both a viscosity and a density that vary, as on MAC2
# above: it reaches the errors of RK3 (1.6853e-2 and 7.982e-4, in 25 596 steps against 246).
@testset "the DGSEM's RK3CN takes a variable viscosity and density at its default step" begin
    ms = ManufacturedSolution(generic = true)
    carreau = Carreau(zero_shear = 0.2, infinite_shear = 0.02, time = 1.0, index = 0.5)
    field = PrescribedViscosity((x, y, t) -> 0.11 + 0.09 * sin(2π * x + 0.3) * cos(2π * y + 0.7); bounds = (0.02, 0.2))
    d = DGSEM(16, 3)
    for (model, e) in ((carreau, 1.7e-2), (field, 8.1e-4))           # 1.6853e-2 and 7.980e-4
        pb = manufactured_density(manufactured_viscosity(ms; viscosity = model); transient = true)
        s = simulate(pb, d, RK3CN(); tend = 0.25)
        @test ICFD.velocity_error(d, s.state, pb, s.t) < e
    end
end
