# CI check of the lid-driven cavity, run by test/runtests.jl. To run it alone, set the test
# environment up as in the README's Tests section, then
# julia --project=test examples/lid_driven_cavity/test.jl. The full studies are ghia_re100.jl and
# botella_re1000.jl.
using Test, IncompressibleCFD
include(joinpath(@__DIR__, "helpers.jl"))

# The reference tables and the scoring helpers against known answers, so that a fault in either
# cannot make the checks below vacuous.
@testset "reference data and scoring helpers" begin
    for (fu, fv) in (("ghia_re100_u.csv", "ghia_re100_v.csv"), ("botella_re1000_u.csv", "botella_re1000_v.csv"))
        (yr, ur), (xr, vr) = reference(fu), reference(fv)
        @test length(yr) == length(ur) == length(xr) == length(vr) == 17     # the full tables
        # Centrelines equal to the reference shifted by δ, sampled at its interior points in
        # ascending order as a solution's are, deviate from it by |δ|.
        inner(a) = reverse(a)[2:end-1]
        for δ in (0.01, -0.01), interp in (interp1, interp3)
            s = (yu = inner(yr), u_cl = inner(ur) .+ δ, xv = inner(xr), v_cl = inner(vr) .+ δ)
            e = centreline_errors(s, (yr, ur), (xr, vr); interp)
            @test e.u ≈ 0.01 && e.v ≈ 0.01
        end
    end
    # A DGSEM solution is scored by its polynomials, exact here for fields of degree p.
    d = DGSEM(3, 4)
    st = IncompressibleCFD.initial_state(d, LidDrivenCavity())
    for I in CartesianIndices(st.U)
        x, y = IncompressibleCFD.nodexy(st.mesh, Tuple(I)...)
        st.U[I], st.V[I] = y^2 - y, x^3
    end
    s = (discretization = d, state = st)
    (yr, _), (xr, _) = reference("botella_re1000_u.csv"), reference("botella_re1000_v.csv")
    e = dg_centreline_errors(s, (yr, yr .^ 2 .- yr .+ 0.01), (xr, xr .^ 3 .- 0.01))
    @test e.u ≈ 0.01 && e.v ≈ 0.01
    p = dg_profiles(s)
    @test p.us ≈ p.ys .^ 2 .- p.ys && p.vs ≈ p.xs .^ 3 && first(p.ys) == 0 && last(p.ys) == 1
    xs = range(0, 1, length = 11)                     # vertices between the samples
    @test all(extremum(xs, (xs .- 0.33) .^ 2 .- 0.5, argmin) .≈ (-0.5, 0.33))
    @test all(extremum(xs, 0.5 .- (xs .- 0.71) .^ 2, argmax) .≈ (0.5, 0.71))
    @test extremum(xs, 1 .- xs, argmax) == (1.0, 0.0) && extremum(xs, 1 .- xs, argmin) == (0.0, 1.0)
end

# Ghia et al.'s table is itself only accurate to about 5e-3 in u and 9e-3 in v (a converged
# solution differs from it by that much), so at Re = 100 this checks the setup, not the accuracy.
@testset "Re = 100 against Ghia, Ghia & Shin (1982)" begin
    ref = (reference("ghia_re100_u.csv"), reference("ghia_re100_v.csv"))
    for (d, ts, interp) in ((MAC2(32), AB2(), interp1), (MAC4(16), RK3CN(), interp3), (DGSEM(4, 6), RK3CN(), nothing))
        s = simulate(LidDrivenCavity(Re = 100.0), d, ts; tol = 1e-6)
        @test s.residual <= 1e-6                     # reached steady state
        @test s.divmax < 1e-8                        # projection works
        e = d isa DGSEM ? dg_centreline_errors(s, ref...) : centreline_errors(s, ref...; interp)
        @test e.u < 8e-3                             # 2.0e-3 (MAC2), 4.5e-3 (MAC4) and 4.7e-3 (DGSEM) observed
        @test e.v < 1.2e-2                           # 8.4e-3, 3.8e-3 and 8.9e-3
    end
end

# Botella & Peyret's spectral benchmark is accurate to ~7 digits, so it measures the discretization
# error. Observed with van Leer: Linf 0.0210 (u) and 0.0291 (v) at N = 64, convergence order 1.92
# (u) and 1.72 (v) from N = 32. The bounds sit about 20% above, so a 25% loss of accuracy (minmod's
# limiter in place of van Leer's, say: 0.0315 and 0.0395) fails.
@testset "Re = 1000 against Botella & Peyret (1998), MAC2" begin
    ref = (reference("botella_re1000_u.csv"), reference("botella_re1000_v.csv"))
    # The steady state does not depend on the time scheme; RK3CN just reaches it sooner.
    c = solve_cavity(N = 32, Re = 1000.0, scheme = VanLeer(), tscheme = RK3CN(), tol = 1e-4)
    f = solve_cavity(N = 64, Re = 1000.0, scheme = VanLeer(), tscheme = RK3CN(), tol = 1e-4)
    ec, ef = centreline_errors(c, ref...), centreline_errors(f, ref...)
    @test c.residual <= 1e-4                         # both reached steady state
    @test f.residual <= 1e-4
    @test f.divmax < 1e-8
    @test ef.u < 0.026
    @test ef.v < 0.035
    @test log2(ec.u / ef.u) > 1.5                    # well above first order
    @test log2(ec.v / ef.v) > 1.4
    @test abs(minimum(f.u_cl) - REF_UMIN[1]) < 0.03
    @test abs(maximum(f.v_cl) - REF_VMAX[1]) < 0.03
    @test abs(minimum(f.v_cl) - REF_VMIN[1]) < 0.04
    # The extrema's locations, within a cell (observed: 0.008, 0.004 and 0.002 off).
    @test abs(extremum(f.yu, f.u_cl, argmin)[2] - REF_UMIN[2]) < 1 / 64
    @test abs(extremum(f.xv, f.v_cl, argmax)[2] - REF_VMAX[2]) < 1 / 64
    @test abs(extremum(f.xv, f.v_cl, argmin)[2] - REF_VMIN[2]) < 1 / 64
    @test abs(sum(f.u_cl)) * f.grid.dy < 1e-10       # no net flux through x = 0.5 or y = 0.5
    @test abs(sum(f.v_cl)) * f.grid.dx < 1e-10
end

# MAC4 at N = 48: centreline errors 6.96e-3 (u) and 6.90e-3 (v), comparable to MAC2's at N = 128.
# Scored with linear interpolation instead of cubic, u's would be 8.4e-3.
@testset "Re = 1000 against Botella & Peyret (1998), MAC4" begin
    ref = (reference("botella_re1000_u.csv"), reference("botella_re1000_v.csv"))
    s = simulate(LidDrivenCavity(Re = 1000.0), MAC4(48), RK3CN(); tol = 1e-5)
    @test s.residual <= 1e-5
    e = centreline_errors(s, ref...; interp = interp3)
    @test e.u < 8e-3
    @test e.v < 8e-3
end

# The DGSEM on 8 × 8 elements of degree 6 (56 nodes a side), scored by its polynomials: errors
# 3.25e-3 (u) and 4.71e-3 (v), against MAC4's 6.96e-3 and 6.90e-3 on 48 × 48 cells, and extrema
# within 4.7e-3 of the reference and 9e-4 of their locations. The error bounds sit about 20% above.
@testset "Re = 1000 against Botella & Peyret (1998), DGSEM" begin
    ref = (reference("botella_re1000_u.csv"), reference("botella_re1000_v.csv"))
    s = simulate(LidDrivenCavity(Re = 1000.0), DGSEM(8, 6), RK3CN(); tol = 1e-5)
    @test s.residual <= 1e-5
    @test s.divmax < 1e-10
    e = dg_centreline_errors(s, ref...)
    @test e.u < 4e-3
    @test e.v < 5.6e-3
    c = dg_profiles(s)
    for (ex, r, bound) in ((extremum(c.ys, c.us, argmin), REF_UMIN, 3e-3),
                           (extremum(c.xs, c.vs, argmax), REF_VMAX, 3e-3),
                           (extremum(c.xs, c.vs, argmin), REF_VMIN, 6e-3))
        @test abs(ex[1] - r[1]) < bound            # 2.1e-3, 2.3e-3 and 4.7e-3 observed
        @test abs(ex[2] - r[2]) < 2e-3             # 9e-4, 6e-4 and 4e-4
    end
end
