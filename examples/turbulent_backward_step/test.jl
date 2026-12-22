# CI check of the turbulent backward-facing step, run by test/runtests.jl. To run it alone, set the
# test environment up as in the README's Tests section, then
# julia --project=test examples/turbulent_backward_step/test.jl. The full study is
# driver_seegmiller.jl.
using Test
include(joinpath(@__DIR__, "helpers.jl"))

@testset "measurements and helpers" begin
    data = measured_profiles()
    @test sort(collect(keys(data))) == collect(STATIONS)
    @test length(data[-4.0].y) == 17 && all(length(data[s].y) == 28 for s in STATIONS[2:end])
    @test all(issorted(data[s].y) for s in STATIONS)
    # U_ref is the velocity of the channel's core at x/H = −4; the flow is reversed near the lower
    # wall at x/H = 1 and 4 and forward at 10 (at 6, 0.26 short of the reattachment, the lowest
    # point, y/H = 0.1, already moves downstream)
    @test all(abs(u - 1) < 0.005 for (y, u) in zip(data[-4.0].y, data[-4.0].u) if 3 <= y <= 7.5)
    @test data[1.0].u[1] < 0 && data[4.0].u[1] < 0 && data[10.0].u[1] > 0
    cf = measured_cf()
    @test length(cf.x) == 20 && issorted(cf.x) && all(>(0), cf.err)
    k = findlast(<(0), cf.cf)                                      # the reattachment within the last sign change
    @test cf.x[k] < REATTACHMENT.x < cf.x[k+1]

    # The grids: the step's face and its top on grid lines, even cell counts, and a level halving
    # the cells of the one before; MAC2 takes those faces.
    pb = TurbulentBackwardStep()
    f0, f1 = step_faces(pb; level = 0), step_faces(pb; level = 1)
    for f in (f0, f1)
        @test pb.upstream in f.x && 1.0 in f.y && iseven(length(f.x) - 1) && iseven(length(f.y) - 1)
        @test f.x[1] == 0 && f.x[end] ≈ 150 && f.y[1] == 0 && f.y[end] ≈ 9 && issorted(f.x) && issorted(f.y)
    end
    @test length(f1.y) - 1 == 2(length(f0.y) - 1)
    @test minimum(diff(f1.y)) ≈ minimum(diff(f0.y)) / 2 rtol = 0.01
    @test minimum(diff(f1.x)) ≈ minimum(diff(f0.x)) / 2 rtol = 0.02
    g = ICFD.grid(step_discretization(pb), pb)
    @test cell_faces(g).x ≈ f0.x && cell_faces(g).y ≈ f0.y
    @test clustered(8.0, 20, 0.1)[2] ≈ 0.1 rtol = 1e-9
    @test step_faces(pb; level = 1, ylevel = 0) == (x = f1.x, y = f0.y)
    f = y_faces(20, 0.025, 0.05)                         # the cells at the walls and at y = 1 apart
    @test length(f) == 61 && f[21] == 1 && f[end] == 9 && issorted(f)
    @test all((f[2] - f[1], f[21] - f[20], f[22] - f[21], f[end] - f[end-1]) .≈ (0.025, 0.05, 0.05, 0.025))
    @test sum(widths(10.0, 0.1, 1.1, 1.0)) ≈ 10

    # The scores of a made-up flow: a uniform u = 1 has U_ref = 1 and no boundary layer
    st = ICFD.initial_state(step_discretization(pb), pb)
    st.U .= 1.0
    @test reference_velocity(st, pb) ≈ 1
    @test momentum_thickness(st, pb).θ ≈ 0 atol = 1e-12
    @test u_line(st, pb, -4.0).y[1] > 1 && u_line(st, pb, 1.0).y[1] < 1
    @test all(iszero, shear_stress_line(st, pb, 4.0).τ)                  # no shear, no stress
end

@testset "the step on the coarse grid" begin
    # level 0, 134 × 30 cells: the boundary layer ahead of the step as the experiment's, and the
    # reattachment short of the measured one, as k-ε's is (observed 4.88 against 6.26)
    pb = TurbulentBackwardStep()
    s = simulate(pb, step_discretization(pb), RK3(); dt = step_dt(0), tol = 1e-5, maxit = 40_000)
    st = s.state
    @test s.residual <= 1e-5 && s.divmax < 1e-10
    @test momentum_thickness(st, pb).Reθ ≈ 5000 rtol = 0.03                  # observed 4931
    @test reference_velocity(st, pb) / ICFD.viscosity(pb) ≈ 36_000 rtol = 0.005 # observed 36,010
    xr = reattachment(st, pb)
    @test 4.6 < xr < 5.2
    # the skin friction at every node of the floor ahead of the step and of the wall behind it, the
    # step's face left out: positive ahead (near the measured value at x/H = −4), reversed behind
    c = skin_friction(st, pb)
    @test length(c.x) == length(c.cf) == st.grid.Nx - 2 && issorted(c.x) && !any(iszero, c.x)
    @test all(>(0), c.cf[c.x .< 0]) && c.cf[findfirst(>(0), c.x)] < 0
    @test interp1(c.x, c.cf, -4.0) ≈ measured_cf().cf[1] rtol = 0.1                # observed 3.02e-3
    dev = profile_deviations(st, pb)
    @test dev[-4.0].dev < 0.05 && dev[10.0].dev < 0.1                             # observed 0.042, 0.060
    # the Reynolds shear stress across the shear layer peaks above the measured on these cells
    # (observed 10% to 18% above at x/H = 1 to 10)
    p = stress_peaks(st, pb)
    @test all(1 < p[s].τ / p[s].measured < 1.3 for s in STATIONS[2:end])
end
