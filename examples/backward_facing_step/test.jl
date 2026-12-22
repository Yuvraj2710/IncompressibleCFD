# CI check of the backward-facing step, run by test/runtests.jl. To run it alone, set the test
# environment up as in the README's Tests section, then
# julia --project=test examples/backward_facing_step/test.jl. The full study is gartling_re800.jl.
using Test, IncompressibleCFD
include(joinpath(@__DIR__, "helpers.jl"))

# Erturk's tables and the scoring helpers against known answers.
@testset "reference data and scoring helpers" begin
    for x in (3, 7, 15)
        yr, ur, vr = reference("erturk_re800_x$x.csv")
        @test length(yr) == length(ur) == length(vr) == 21
        @test yr[1] == 0.5 && yr[end] == -0.5           # Gartling's coordinates, top to bottom
    end
    # wall_flow: for a no-slip wall (u = 0 there), the second-order one-sided formula (9u₁ − u₂)/3
    # returns the wall shear ∝ ∂u/∂n times dy. On u = a y(H − y) (zero at both walls), the derivative
    # at y = 0 is aH and at y = H it is −aH. With Ny = 4 and dy = 1, faces at y = 0.5..3.5, H = 4.
    a, H = 0.3, 4.0
    U = [a * (j - 1.5) * (H - (j - 1.5)) for i in 1:5, j in 1:6]  # u = a·n·(H − n), n = j − 1.5
    @test all(isapprox(w, a * H, atol = 1e-14) for w in wall_flow(U, :south))
    @test all(isapprox(w, a * H, atol = 1e-14) for w in wall_flow(U, :north))
    # wall_zeros: a field with one sign change per wall
    U2 = [(i <= 3 ? -1.0 : 1.0) * (j == 0 || j == 5 ? 0.0 : 1.0) for i in 1:7, j in 0:5]
    zs = wall_zeros(U2, 1.0, :south)
    @test length(zs) == 1 && zs[1].kind === :reattachment && zs[1].x ≈ 2.5
    # bilinear interpolation reproduces a + bx + cy + dxy
    dx, dy = 0.5, 0.25
    f = [(1 + 2(i - 1) * dx + 3(j - 1) * dy + 0.5(i - 1) * dx * (j - 1) * dy) for i in 1:5, j in 1:9]
    @test bilinear(f, dx, dy, 0.7, 0.9) ≈ 1 + 2 * 0.7 + 3 * 0.9 + 0.5 * 0.7 * 0.9
    # richardson
    r = richardson(1.0, 0.3, 0.1)
    @test r.order ≈ log2(3.5) && r.extrapolated ≈ 0.1 - 0.2 / 3
end

# The step at Re = 800, N = 16 (480 × 16 cells): reaches the steady state without diverging (the
# outflow's stability test), the mass is conserved to rounding, the eddies' reattachment and
# separation sit where the coarsest grid puts them, and the ψ at the eddies' centres has the
# right sign and order of magnitude.
@testset "Re = 800, N = 16: steady and stable" begin
    s = simulate(BackwardFacingStep(), MAC2(480, 16), RK3CN(); tol = 1e-6)
    @test s.residual <= 1e-6                                 # converged
    @test s.divmax < 1e-10                                   # projection works
    # Mass: every column carries the inflow's flux, 1/2 + dy².
    dy = s.state.grid.dy
    fl = flux(s.state.U, dy)
    @test maximum(abs.(fl .- (0.5 + dy^2))) < 1e-14         # the correction is from the ghost cells

    r = analyse(s)
    # At N = 16 the grid is coarse, so the bounds are wide: 20% above the observed values, which are
    # 5.21, 3.59 and 8.99.
    @test 4.0 < r.x1 < 6.5                                  # observed 5.21; Gartling 6.10
    @test 2.5 < r.x2 < 4.5                                  # observed 3.59; Gartling 4.85
    @test 7.0 < r.x3 < 11.0                                 # observed 8.99; Gartling 10.48
    @test -0.05 < r.lower.ψ < -0.02                         # Gartling −0.0342
    @test  0.49 < r.upper.ψ <  0.55                         # Gartling  0.5064
end

# The DGSEM's scoring helpers against known answers, on 3 × 2 elements of degree 4 over 3 × 1:
# derivatives and integrals exact for polynomials of degree p (at the ends, inside an element, on a
# face), the zeros of a wall flow, and an eddy's centre where ψ is a known bowl.
@testset "DGSEM scoring helpers" begin
    st = ICFD.initial_state(DGSEM(3, 2, 4), BackwardFacingStep(L = 3.0))
    l, f = st.mesh.x, x -> x^4 - 2x
    for x in (0.0, 0.4, 1.0, 2.2, 3.0)
        @test dot(dg_weights(l, x, 1), f.(l.x)) ≈ 4x^3 - 2 atol = 1e-12
        @test dot(dg_weights(l, x, -1), f.(l.x)) ≈ x^5 / 5 - x^2 atol = 1e-12
    end
    # u = (x − 1.3) y, v = 0: the lower wall's flow x − 1.3 turns downstream at 1.3, the upper's
    # upstream; ψ = (x − 1.3) y²/2 and ω = 1.3 − x.
    st.U .= [(x - 1.3) * y for x in st.mesh.x.x, y in st.mesh.y.x]
    zl, zu = dg_wall_zeros(st, :south), dg_wall_zeros(st, :north)
    @test length(zl) == 1 && zl[1].kind === :reattachment && zl[1].x ≈ 1.3
    @test length(zu) == 1 && zu[1].kind === :separation && zu[1].x ≈ 1.3
    @test point(st, 2.0, 0.0).ψ ≈ 0.7 * 0.5^2 / 2 && point(st, 2.0, 0.0).ω ≈ -0.7
    # u = 2(y − 0.4) + (x − 1.7)²: ψ = y² − 0.8y + y(x − 1.7)², least (−0.16) at (1.7, 0.4).
    st.U .= [2 * (y - 0.4) + (x - 1.7)^2 for x in st.mesh.x.x, y in st.mesh.y.x]
    c = dg_eddy_centre(st, argmin)
    @test c.x ≈ 1.7 atol = 1e-6
    @test c.y ≈ 0.4 - YSHIFT atol = 1e-6
    @test c.ψ ≈ -0.16 atol = 1e-12
end

# The long runs, half a minute to a minute each but several minutes under coverage, only when
# THOROUGH is set, as CI's jobs without coverage do on pushes to master, weekly and on demand.
if get(ENV, "THOROUGH", "") == "1"
    # The step on the DGSEM, 30 × 4 elements of degree 4 (0.5 × 0.25) in a channel 15 long, which
    # changes the points from L = 30's by less than 1e-4 (the outflow's position): steady without
    # diverging, divergence-free, the mass through every face the inflow's to rounding, and the
    # points where these elements put them (degree 3 adds an eddy on the upper wall).
    @testset "Re = 800, DGSEM(30, 4, 4): steady and stable" begin
        s = simulate(BackwardFacingStep(L = 15.0), DGSEM(30, 4, 4), RK3CN(); tol = 1e-6)
        @test s.residual <= 1e-6
        @test s.divmax < 1e-12
        @test maximum(abs, face_fluxes(s.state) .- 0.5) < 1e-13
        r = analyse(s)
        @test 6.0 < r.x1 < 6.6                              # observed 6.32; Gartling 6.10
        @test 5.0 < r.x2 < 6.2                              # observed 5.63; Gartling 4.85
        @test 10.0 < r.x3 < 11.0                            # observed 10.56; Gartling 10.48
        @test -0.036 < r.lower.ψ < -0.032                   # observed −0.03426; Gartling −0.0342
        @test 0.50 < r.upper.ψ < 0.51                       # observed 0.50594; Gartling 0.5064
    end

    # At N = 32, the points are closer.
    @testset "Re = 800, N = 32: closer to Gartling" begin
        s = simulate(BackwardFacingStep(), MAC2(960, 32), RK3CN(); tol = 1e-6)
        @test s.residual <= 1e-6
        r = analyse(s)
        @test abs(r.x1 - GARTLING.x1) < 0.25                # observed 5.929; 0.17 off
        @test abs(r.x2 - GARTLING.x2) < 0.45                # observed 4.495; 0.36 off
        @test abs(r.x3 - GARTLING.x3) < 0.25                # observed 10.33; 0.15 off
        @test abs(r.lower.ψ - GARTLING.lower.ψ) < 0.002
        @test abs(r.upper.ψ - GARTLING.upper.ψ) < 0.01
    end

    # Erturk's configuration at N = 16 (640 × 16 cells, about 30 s): the parabola enters an inlet
    # channel 10 long whose floor is a solid block, RK3 as blocks take explicit schemes. Steady and
    # divergence-free, every column carrying the inflow's flux (ahead of the step through the
    # channel above the block, whose faces inside it are zero or ghosts), and the three eddy points
    # measured from the step about 0.16 shorter than without the inlet channel on the same cells
    # (5.21, 3.59 and 8.99), as Erturk's are shorter than Gartling's.
    @testset "Re = 800 with an inlet channel, N = 16" begin
        s = simulate(BackwardFacingStep(inlet = 10.0), MAC2(640, 16), RK3(); tol = 1e-6)
        st = s.state
        @test s.residual <= 1e-6 && s.divmax < 1e-10
        dy, i = st.grid.dy, 161                                 # the column of faces on the step
        @test maximum(abs.(flux(st.U[1:i, 9:end], dy) .- (0.5 + dy^2))) < 1e-13
        @test maximum(abs.(flux(st.U[i:end, :], dy) .- (0.5 + dy^2))) < 1e-13
        r = analyse(st.U[i:end, :], st.V[i:end, :], st.grid.dx, dy)
        @test 4.9 < r.x1 < 5.15                                 # observed 5.043; Erturk 5.917
        @test 3.3 < r.x2 < 3.55                                 # observed 3.438; Erturk 4.738
        @test 8.7 < r.x3 < 8.93                                 # observed 8.830; Erturk 10.2765
    end
end
