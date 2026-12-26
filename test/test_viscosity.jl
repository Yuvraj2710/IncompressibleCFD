# Variable viscosity (src/viscosity.jl, src/mac/stress.jl): the models and the problems that carry
# them, MAC2's viscous stress against ν∇²u where ν is constant, the time schemes' paths for it
# (RK3CN's predictor–corrector above all), and manufactured solutions through every kind of side.

@testset "viscosity models" begin
    f = PrescribedViscosity((x, y, t) -> 1 + x * y + t; bounds = (1, 4))
    @test f(0.5, 2.0, 0.25, 7.0) == 2.25 && ICFD.viscosity_bounds(f) == (1.0, 4.0)
    @test ICFD.viscosity_bounds(PrescribedViscosity((x, y, t) -> 1.0)) == (0.0, Inf)
    for bounds in ((-1, 2), (2, 1), (0, NaN))
        @test_throws ArgumentError PrescribedViscosity((x, y, t) -> 1.0; bounds)
    end

    thin = PowerLaw(consistency = 0.1, index = 0.5, bounds = (0, 5))
    @test thin(0, 0, 0, 4.0) ≈ 0.05 && thin(0, 0, 0, 0.0) == 5 && thin(0, 0, 0, 1e-6) == 5
    thick = PowerLaw(consistency = 0.1, index = 1.5, bounds = (1e-3, Inf))
    @test thick(0, 0, 0, 4.0) ≈ 0.2 && thick(0, 0, 0, 0.0) == 1e-3
    @test PowerLaw(consistency = 0.1, index = 1)(0, 0, 0, 0.0) == 0.1          # Newtonian
    @test_throws ArgumentError PowerLaw(consistency = 0.1, index = 0.5)        # shear-thinning, no upper bound
    @test_throws ArgumentError PowerLaw(consistency = 0.0, index = 1.5)

    b = Bingham(viscosity = 0.01, yield_stress = 0.1, regularization = 300)
    @test b(0, 0, 0, 0.0) ≈ 0.01 + 0.1 * 300 && ICFD.viscosity_bounds(b) == (0.01, 0.01 + 0.1 * 300)
    @test b(0, 0, 0, 1e-12) ≈ b(0, 0, 0, 0.0)                                   # continuous at rest
    @test b(0, 0, 0, 2.0) ≈ 0.01 + 0.1 / 2 rtol = 1e-12                       # Bingham's law where γ̇ ≫ 1/m
    @test 0.01 * 2.0 + 0.1 > b(0, 0, 0, 2e-3) * 2e-3                          # stress below τy + νp γ̇ in between
    @test_throws ArgumentError Bingham(viscosity = 0.01, yield_stress = -0.1, regularization = 300)

    c = Carreau(zero_shear = 1.0, infinite_shear = 0.1, time = 2.0, index = 0.5)
    @test c(0, 0, 0, 0.0) == 1 && isapprox(c(0, 0, 0, 1e9), 0.1; rtol = 1e-3) && c(0, 0, 0, 0.5) ≈ 0.1 + 0.9 / 2^0.25
    @test ICFD.viscosity_bounds(c) == (0.1, 1.0)
    @test_throws ArgumentError Carreau(zero_shear = 0.1, infinite_shear = 1.0, time = 2.0, index = 0.5)
    @test_throws ArgumentError Carreau(zero_shear = 1.0, time = 2.0, index = 1.5)
end

@testset "a problem carries its viscosity model" begin
    cav = LidDrivenCavity(Re = 100.0)
    b = Bingham(viscosity = 0.01, yield_stress = 0.1, regularization = 300)
    pb = WithViscosity(cav, b)
    @test !ICFD.has_variable_viscosity(cav) && ICFD.viscosity_bounds(cav) == (0.01, 0.01)
    @test ICFD.has_variable_viscosity(pb) && ICFD.viscosity_model(pb) === b
    @test ICFD.viscosity(pb) == 0.01 && ICFD.has_cavity_walls(pb) && ICFD.lid_speed(pb, 1.0) == 1.0
    @test ICFD.viscosity_bounds(pb) == ICFD.viscosity_bounds(b)
    @test (@inferred ICFD.has_variable_viscosity(pb)) && !(@inferred ICFD.has_variable_viscosity(cav))
    # with scalars, either way round
    T = Scalar(diffusivity = 0.01, bcs = scalar_sides(Dirichlet(1.0), Neumann(), Dirichlet(0.0), Neumann()))
    for w in (WithScalars(pb, (; T)), WithViscosity(WithScalars(cav, (; T)), b))
        @test ICFD.viscosity_model(w) === b && keys(ICFD.scalars(w)) == (:T,) && ICFD.has_cavity_walls(w)
    end
    @test ICFD.viscosity_model(manufactured_buoyancy(WithViscosity(ManufacturedSolution(), b))) === b
    m = manufactured_viscosity(ManufacturedSolution(Lx = 2.0))
    @test ICFD.viscosity_bounds(m) == (0.005, 0.015) && ICFD.domain(m) == (2.0, 1.0)
    @test_throws ArgumentError manufactured_viscosity(ManufacturedSolution(); a = 1.0)
    @test_throws ErrorException manufactured_viscosity(cav)                     # no exact solution
end

# A problem whose viscosity_model is not a ViscosityModel.
struct BadModel <: Problem end
ICFD.viscosity(::BadModel) = 0.01
ICFD.velocity_scale(::BadModel) = 1.0
ICFD.lid_speed(::BadModel, t) = 1.0
ICFD.viscosity_model(::BadModel) = (x, y, t, γ̇) -> 0.01

@testset "a discretization refuses a variable viscosity it does not support" begin
    pb = WithViscosity(LidDrivenCavity(), Bingham(viscosity = 0.01, yield_stress = 0.1, regularization = 300))
    @test occursin("does not support a variable viscosity", errmsg(() -> simulate(pb, MAC4(8), RK3CN(); maxit = 1)))
    @test occursin("(MAC2 and the DGSEM do)", errmsg(() -> simulate(pb, MAC4(8), RK3CN(); maxit = 1)))
    @test all(d -> simulate(pb, d, RK3CN(); maxit = 1).iters == 1, (MAC2(8), DGSEM(2, 2)))
    @test occursin("must return a ViscosityModel", errmsg(() -> simulate(BadModel(), MAC2(8), RK3CN(); maxit = 1)))
    # an explicit scheme's default step needs the model's bounds
    shear = WithViscosity(LidDrivenCavity(), PowerLaw(consistency = 0.01, index = 1.5))
    @test occursin("viscosity between 0.0 and Inf", errmsg(() -> simulate(shear, MAC2(8), RK3(); maxit = 1)))
    @test simulate(shear, MAC2(8), RK3CN(); maxit = 1).iters == 1
end

# Where ν is constant, ∇·[2ν S(u)] = ν(∇²u + ∇(∇·u)), which MAC2's stress repeats to rounding on a
# projected velocity at every unknown face but those on an outflow (where ∇·u beyond the side, from
# the mirror image, is not zero).
@testset "MAC2's stress is ν∇²u where ν is constant and the velocity solenoidal" begin
    ν = 0.37
    for (Nx, Ny, Lx, Ly) in ((12, 8, 1.0, 1.0), (10, 6, 2.0, 0.7)), bcs in MIXED
        pb = WithViscosity(WithBCs(LidDrivenCavity(), bcs), PrescribedViscosity((x, y, t) -> ν))
        d = MAC2(Nx, Ny)
        st, ws = ICFD.initial_state(d, pb), ICFD.workspace(d, pb, RK3CN())
        g, rng = st.grid, MersenneTwister(Nx)
        st.U .= randn(rng, size(st.U)); st.V .= randn(rng, size(st.V))
        ICFD.apply_bc!(d, st, pb, 0.3)
        ICFD.project!(d, ws, st, 1.0, pb, 0.3)
        S, L = (zero(st.U), zero(st.V)), (zero(st.U), zero(st.V))
        @test ICFD.stress_divergence!(S, d, ws, st, pb, 0.3) == ν
        ICFD.laplacian!(L, d, ws, st, pb, 0.3)
        (; west, east, south, north) = g.ends
        iu = setdiff(ICFD.u_unknowns(g), west isa ICFD.Open ? (1,) : (), east isa ICFD.Open ? (Nx + 1,) : ())
        jv = setdiff(ICFD.v_unknowns(g), south isa ICFD.Open ? (1,) : (), north isa ICFD.Open ? (Ny + 1,) : ())
        scale = ν * max(maximum(abs, L[1]), maximum(abs, L[2]))
        @test maximum(abs(S[1][i, j] - ν * L[1][i, j]) for i in iu, j in 2:Ny+1) < 1e-13 * scale
        @test maximum(abs(S[2][i, j] - ν * L[2][i, j]) for i in 2:Nx+1, j in jv) < 1e-13 * scale
        @test allocs(ICFD.stress_divergence!, S, d, ws, st, pb, 0.3) == 0
    end
end

# A simple shear has the same strain rate everywhere, so the same viscosity, whatever the fluid:
# MAC2 finds that strain rate at every cell and node, walls and corners included, and the steady
# Couette flow stays exact.
@testset "a simple shear is exact for any fluid" begin
    models = (Bingham(viscosity = 0.01, yield_stress = 0.1, regularization = 300),
              PowerLaw(consistency = 0.05, index = 0.5, bounds = (0, 10)), PowerLaw(consistency = 0.05, index = 1.5))
    for model in models
        pb = WithViscosity(CouetteFlow(A = 0.0, U = 2.0, H = 0.5), model)
        d = MAC2(8, 12)
        st, ws = ICFD.initial_state(d, pb), ICFD.workspace(d, pb, RK3CN())
        ICFD.apply_bc!(d, st, pb, 0.0)
        S = (zero(st.U), zero(st.V))
        ICFD.stress_divergence!(S, d, ws, st, pb, 0.0)
        @test all(≈(model(0, 0, 0, 4.0)), ws.visc.νc[2:end-1, 2:end-1]) && all(≈(model(0, 0, 0, 4.0)), ws.visc.νn)
        @test maximum(abs, S[1]) < 1e-12 && maximum(abs, S[2]) < 1e-12
        for ts in (RK3CN(), RK3())
            s = simulate(pb, d, ts; tend = 0.5, dt = ts isa RK3 ? 1e-4 : 1e-2)
            @test ICFD.velocity_error(d, s.state, pb, s.t) < 1e-13
        end
    end
end

@testset "a MAC2 or DGSEM step with a variable viscosity allocates nothing" begin
    function step_allocs(pb, d, ts)
        st, ws = ICFD.initial_state(d, pb), ICFD.workspace(d, pb, ts)
        tw = ICFD.TimeWorkspace(ICFD.velocity(st), ICFD.scalar_fields(st))
        ICFD.advance!(st, tw, ws, d, pb, ts, 1, 0.0, 1e-3)
        return @allocated ICFD.advance!(st, tw, ws, d, pb, ts, 2, 1e-3, 1e-3)
    end
    bingham = WithViscosity(LidDrivenCavity(), Bingham(viscosity = 0.01, yield_stress = 0.1, regularization = 300))
    outflow = manufactured_viscosity(PoiseuilleFlow(periodic = false))
    heated = WithViscosity(DifferentiallyHeatedCavity(Ra = 1e4), Carreau(zero_shear = 0.02, time = 1.0, index = 0.5))
    for pb in (bingham, outflow, heated), ts in (Euler(), AB2(), RK3(), RK3CN())
        @test step_allocs(pb, MAC2(8), ts) == 0
        @test step_allocs(pb, DGSEM(3, 2, 3), ts) == 0
    end
end

# The scheme with a variable viscosity has the same steady states: a constant ν reaches the
# Newtonian one, though RK3CN takes ν₀ = 1.2ν implicitly and the rest explicitly.
@testset "a constant viscosity model reaches the Newtonian steady state" begin
    cav = LidDrivenCavity(Re = 100.0)
    pb = WithViscosity(cav, PrescribedViscosity((x, y, t) -> 0.01; bounds = (0.01, 0.01)))
    for ts in (RK3CN(), AB2())
        a, b = simulate(cav, MAC2(16), ts; tol = 1e-9), simulate(pb, MAC2(16), ts; tol = 1e-9)
        @test maximum(abs, a.state.U .- b.state.U) < 1e-11 && maximum(abs, a.state.V .- b.state.V) < 1e-11
    end
end

# The exact velocity gradients of the manufactured flows of test_boundary_conditions.jl, which make
# their manufactured force with a variable viscosity cheaper than differences would.
function ICFD.velocity_gradient(f::StreamFlow, x, y, t, e)
    a = f.A * cos(t)
    X, X1, X2 = f.X(x / f.Lx)
    Y, Y1, Y2 = f.Y(y / f.Ly)
    return (a * X1 * Y1 / (f.Lx * f.Ly), a * X * Y2 / f.Ly^2, -a * X2 * Y / f.Lx^2, -a * X1 * Y1 / (f.Lx * f.Ly))
end
ICFD.velocity_gradient(w::WithBCs, x, y, t, e) = ICFD.velocity_gradient(w.pb, x, y, t, e)
ICFD.velocity_gradient(T::Transposed, x, y, t, e) = ((ux, uy, vx, vy) = ICFD.velocity_gradient(T.pb, y, x, t, e); (vy, vx, uy, ux))

@testset "the exact velocity gradients are the differences' ones" begin
    for pb in (StreamFlow(0.05, 1.0, 0.1, 0.5, 2.0, 1.0, outflow_end, periodic_mode, p_outflow, p_periodic),
               Transposed(StreamFlow(0.05, 0.5, 0.3, 0.5, 1.0, 0.5, periodic_mode, wall_mode, p_periodic, p_generic)),
               ManufacturedSolution(generic = true, transient = true, Lx = 2.0))
        Lx, Ly = ICFD.domain(pb)
        for (a, b, t) in ((0.13, 0.44, 0.0), (0.91, 0.07, 1.3))
            exact = ICFD.velocity_gradient(pb, a * Lx, b * Ly, t, 1e-3)
            fd = invoke(ICFD.velocity_gradient, Tuple{Problem, Any, Any, Any, Any}, pb, a * Lx, b * Ly, t, 1e-3)
            @test all(isapprox.(exact, fd; atol = 1e-7))
        end
    end
end

# Second order through every kind of side, with a prescribed ν(x, y) varying by ±50% and with a
# Carreau fluid whose viscosity varies tenfold. The pressure is checked too, but for Poiseuille's
# and Couette's: in the corners where an inflow meets another side it is first order, as with a
# constant viscosity, and Couette's, which changes in time, shows its order only with a step well
# below the default (studies/viscosity_mms.jl).
@testset "MAC2 is second order with a variable viscosity through each kind of side" begin
    carreau(pb) = (ν = ICFD.viscosity(pb); Carreau(zero_shear = 2ν, infinite_shear = 0.2ν,
                                                  time = minimum(ICFD.domain(pb)) / ICFD.velocity_scale(pb), index = 0.5))
    for (pb, cells, p) in ((ManufacturedSolution(generic = true), n -> (n, n), true),
                           (ManufacturedSolution(generic = true, Lx = 2.0), n -> (2n, n), true),
                           (PoiseuilleFlow(periodic = false), n -> (2n, n), false), (CouetteFlow(), n -> (n, n), false)),
        model in (nothing, carreau(pb))
        r = mms_convergence(n -> MAC2(cells(n)...), (16, 32, 64); pb = manufactured_viscosity(pb; viscosity = model), tend = 0.25)
        @test r.order_u[end] > 1.85                                   # 1.90 to 2.09 observed
        p && @test r.order_p[end] > 1.9                               # 2.01
    end
    # and the manufactured flows of test_boundary_conditions.jl, in both orientations: the
    # transposed runs repeat the errors to rounding
    in_out = StreamFlow(0.05, 1.0, 0.1, 0.5, 1.0, 1.0, outflow_end, periodic_mode, p_outflow, p_periodic)
    walls = StreamFlow(0.05, 0.5, 0.3, 0.5, 1.0, 1.0, periodic_mode, wall_mode, p_periodic, p_generic)
    for (pb, bcs) in ((in_out, sides(Periodic(), Outflow(), Periodic(), exact(in_out, :west))),
                      (walls, sides(NoSlip((x, t) -> ICFD.exact_solution(walls, x, 0.0, t)[1]), Periodic(), FreeSlip(), Periodic())))
        run(pb, bcs) = mms_convergence(n -> MAC2(n), (16, 32, 64); pb = manufactured_viscosity(WithBCs(pb, bcs); viscosity = carreau(pb)),
                                       tend = 0.5, dt = 5e-3)
        r, rt = run(pb, bcs), run(Transposed(pb), transposed(bcs))
        @test all(>(1.85), r.order_u) && r.order_u[end] > 1.95       # 1.88 to 2.23 observed
        @test r.order_p[end] > 1.9                                    # 1.96 and 2.02
        @test all(isapprox.(rt.eu, r.eu; rtol = 1e-8)) && all(isapprox.(rt.ep, r.ep; rtol = 1e-8))
    end
end

# RK3CN needs 32 cells to show its order: 2.30 on 16, 2.05 on 32.
@testset "time schemes keep their order with a variable viscosity" begin
    ms = ManufacturedSolution(transient = true)
    field = PrescribedViscosity((x, y, t) -> 0.01 * (1 + 0.5 * sin(2π * x + 0.3) * cos(2π * y + 0.7) * cos(2t)); bounds = (0.005, 0.015))
    pb = manufactured_viscosity(ms; viscosity = field)
    for (ts, p) in ((RK3(), 3), (RK3CN(), 2))
        r = mms_temporal_order(MAC2(ts isa RK3CN ? 32 : 8), ts; pb)
        @test abs(r.order[end] - p) < 0.15
        @test abs(r.order_p[end] - 2) < 0.15            # the pressure: 2.00 and 2.00 observed
    end
end

# The DGSEM's stress (src/dgsem/properties.jl). With a constant ν it is ν Lv u, the DGSEM's viscous
# term, on a shear u = (f(y), 0) with data uniform along the walls, whose ∇(∇·u) then vanishes, f
# being no polynomial; with ν varying by ±50% it is symmetric in the nodes' weights but next to a :neumann end, negative on every side, and
# its eigenvalues against those of RK3CN's implicit part, 1.2 νmax Lv, lie between 0 and 2, where
# RK3CN's split is stable (timestepping.jl): 0.30 to 1.63 observed.
@testset "the DGSEM's stress is its Laplacian where ν is constant, and RK3CN's split is stable" begin
    d, p, LA = DGSEM(3, 2, 3), 0.03, ICFD.LinearAlgebra
    function setup(bcs, model)
        pb = WithViscosity(WithBCs(LidDrivenCavity(), bcs), model)
        return pb, ICFD.initial_state(d, pb), ICFD.workspace(d, pb, RK3CN())
    end
    for bcs in (sides(NoSlip(), Periodic(), NoSlip((s, t) -> 2.0), Periodic()), sides(FreeSlip(), Periodic(), NoSlip(), Periodic()))
        pb, st, ws = setup(bcs, PrescribedViscosity((x, y, t) -> p; bounds = (p, p)))
        for I in CartesianIndices(st.U)
            st.U[I] = sin(3 * ICFD.nodexy(st.mesh, Tuple(I)...)[2]) + 1
        end
        S, L = (zero(st.U), zero(st.V)), (zero(st.U), zero(st.V))
        ICFD.stress_divergence!(S, d, ws, st, pb, 0.3)
        ICFD.laplacian!(L, d, ws, st, pb, 0.3)
        @test maximum(abs, S[1] .- p .* L[1]) < 1e-13 * maximum(abs, S[1]) && maximum(abs, S[2]) < 1e-13   # 1e-15 and 2e-15
    end
    field = PrescribedViscosity((x, y, t) -> 0.02 * (1 + 0.5 * sin(2π * x + 0.3) * cos(2π * y + 0.7)); bounds = (0.01, 0.03))
    still = Inflow((s, t) -> (0.0, 0.0))
    for (bcs, symmetric) in ((sides(NoSlip(), NoSlip(), NoSlip(), NoSlip()), true), (PERIODIC, true),
                             (sides(FreeSlip(), Outflow(), NoSlip(), still), false), (FREE, false))
        pb, st, ws = setup(bcs, field)
        n = length(st.U)
        A, B = zeros(2n, 2n), zeros(2n, 2n)
        S, L = (zero(st.U), zero(st.V)), (zero(st.U), zero(st.V))
        for k in 1:2n
            fill!(st.U, 0.0); fill!(st.V, 0.0)
            k <= n ? (st.U[k] = 1.0) : (st.V[k - n] = 1.0)
            ICFD.stress_divergence!(S, d, ws, st, pb, 0.0)
            ICFD.laplacian!(L, d, ws, st, pb, 0.0)
            A[:, k] .= vcat(vec(S[1]), vec(S[2]))
            B[:, k] .= vcat(vec(L[1]), vec(L[2]))
        end
        w = vec(st.mesh.x.ω * st.mesh.y.ω')
        WA, WB = vcat(w, w) .* A, -1.2 * 0.03 .* (vcat(w, w) .* B)
        symmetric && @test maximum(abs, WA - WA') < 1e-13 * maximum(abs, WA)
        @test maximum(LA.eigvals(LA.Symmetric((WA + WA') / 2))) < 1e-12 * maximum(abs, WA)
        shift = 1e-6 * maximum(abs, WB) * LA.Diagonal(vcat(w, w))         # Lv is singular between periodic sides
        μ = LA.eigvals(LA.Symmetric(-(WA + WA') / 2), LA.Symmetric((WB + WB') / 2 + shift))
        @test minimum(μ) > -1e-6 && maximum(μ) < 1.7
    end
end

# Order p + 1 in the velocity and about p + 1 in the pressure with a variable viscosity, as for MAC2
# above, at p = 3. Couette's flow, which changes in time, shows its order only with a step below the
# default (3.60 there from 8 to 16 elements). On the manufactured flows through each kind of side,
# the Carreau fluid, whose viscosity depends on the rate of strain alone, gives the transposed runs
# the errors of the others to rounding; the prescribed ν(x, y) does not, but reaches its order on
# the walls' flow from 4 elements on.
@testset "the DGSEM converges at p + 1 with a variable viscosity through each kind of side" begin
    carreau(pb) = (ν = ICFD.viscosity(pb); Carreau(zero_shear = 2ν, infinite_shear = 0.2ν,
                                                  time = minimum(ICFD.domain(pb)) / ICFD.velocity_scale(pb), index = 0.5))
    wide, poiseuille = ManufacturedSolution(generic = true, Lx = 2.0), PoiseuilleFlow(periodic = false)
    for (pb, cells, dt, p) in ((manufactured_viscosity(ManufacturedSolution(generic = true)), n -> (n, n), nothing, true),
                               (manufactured_viscosity(wide; viscosity = carreau(wide)), n -> (2n, n), nothing, true),
                               (manufactured_viscosity(poiseuille; viscosity = carreau(poiseuille)), n -> (2n, n), nothing, false),
                               (manufactured_viscosity(CouetteFlow()), n -> (n, n), 2.5e-3, false))
        r = mms_convergence(n -> DGSEM(cells(n)..., 3), (4, 8, 16); pb, tend = 0.25, dt)
        @test r.order_u[end] > 3.9                                    # 4.44, 4.41, 5.07 and 4.47 observed
        p && @test r.order_p[end] > 4                                 # 5.65 and 4.68
    end
    in_out = StreamFlow(0.05, 1.0, 0.1, 0.5, 1.0, 1.0, outflow_end, periodic_mode, p_outflow, p_periodic)
    walls = StreamFlow(0.05, 0.5, 0.3, 0.5, 1.0, 1.0, periodic_mode, wall_mode, p_periodic, p_generic)
    wall_bcs = sides(NoSlip((x, t) -> ICFD.exact_solution(walls, x, 0.0, t)[1]), Periodic(), FreeSlip(), Periodic())
    run(pb, bcs, ns, model) = mms_convergence(K -> DGSEM(K, 3), ns; tend = 0.5, dt = 1e-3,
                                              pb = manufactured_viscosity(WithBCs(pb, bcs); viscosity = model))
    for (pb, bcs, ns) in ((in_out, sides(Periodic(), Outflow(), Periodic(), exact(in_out, :west)), (4, 8)), (walls, wall_bcs, (4,)))
        r, rt = run(pb, bcs, ns, carreau(pb)), run(Transposed(pb), transposed(bcs), ns, carreau(pb))
        @test all(isapprox.(rt.eu, r.eu; rtol = 1e-8)) && all(isapprox.(rt.ep, r.ep; rtol = 1e-8))
        pb === in_out && @test r.order_u[1] > 3.7 && r.order_p[1] > 3.2   # 3.88 and 3.34
    end
    r = run(walls, wall_bcs, (4, 8), nothing)
    @test r.order_u[1] > 4.1 && r.order_p[1] > 4.2                   # 4.32 and 4.53
end

# The DGSEM's time schemes keep their orders with a variable viscosity, the pressure second order.
@testset "the DGSEM's time schemes keep their order with a variable viscosity" begin
    field = PrescribedViscosity((x, y, t) -> 0.01 * (1 + 0.5 * sin(2π * x + 0.3) * cos(2π * y + 0.7) * cos(2t));
                                bounds = (0.005, 0.015))
    pb = manufactured_viscosity(ManufacturedSolution(transient = true); viscosity = field)
    for (ts, p) in ((Euler(), 1), (AB2(), 2), (RK3(), 3), (RK3CN(), 2))
        r = mms_temporal_order(DGSEM(ts isa RK3CN ? 8 : 4, 3), ts; pb)
        @test abs(r.order[end] - p) < 0.15                            # 1.05, 2.00, 3.01 and 2.01 observed
        @test abs(r.order_p[end] - min(p, 2)) < 0.15                  # 1.05, 2.01, 2.00 and 2.00
    end
end
