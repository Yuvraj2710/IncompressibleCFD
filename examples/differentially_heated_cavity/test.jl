# CI check of the differentially heated cavity, run by test/runtests.jl. To run it alone, set the
# test environment up as in the README's Tests section, then
# julia --project=test examples/differentially_heated_cavity/test.jl. The full study is benchmark.jl.
using Test, IncompressibleCFD
include(joinpath(@__DIR__, "helpers.jl"))

@testset "heat flux and reference data" begin
    # Conduction, θ = 1/2 − x with no flow, carries one unit of heat through every column of faces.
    N, h = 8, 1 / 8
    C = [0.5 - (i - 1.5) * h for i in 1:N+2, j in 1:N+2]
    @test all(≈(1.0), heat_flux(zeros(N + 1, N + 2), C, h, h, 1e5))
    # Where the sources overlap, their Nu agree to 0.3% (de Vahl Davis's 8.800 at 10⁶ the furthest).
    for Ra in (1e3, 1e4, 1e5, 1e6, 1e7, 1e8)
        nus = [ref[Ra].nu for (_, ref) in REFERENCES if haskey(ref, Ra)]
        @test !isempty(nus) && maximum(nus) / minimum(nus) - 1 < 3e-3
    end
end

# Ra = 10³ to 10⁵ on 32 × 32 cells (under a second each): steady, divergence-free, the same heat
# through every column of faces, and de Vahl Davis's ψ_mid, u_max, v_max and Nu within 1%, 1.5% and
# 4%. The largest deviations observed are 0.8% (ψ_mid at 10³), 1.1% (Nu at 10⁴) and 3.5% (Nu at
# 10⁵); they fall at second order on finer grids (README).
@testset "Ra = 10³ to 10⁵ on 32 cells" begin
    for (Ra, tol) in ((1e3, 0.01), (1e4, 0.015), (1e5, 0.04))
        s = solve(Ra, 32)
        r, ref = analyse(s, Ra), DE_VAHL_DAVIS[Ra]
        @test s.residual <= 1e-7 && s.divmax < 1e-13
        @test r.spread < 1e-5                                   # observed 4.6e-8 to 2.9e-6
        @test all(abs(getfield(r, k) / getfield(ref, k) - 1) < tol for k in (:ψmid, :umax, :vmax, :nu))
    end
end

# The DGSEM's scoring helpers (../dgsem.jl) on known polynomials: the extremum of a parabola along
# a line, and that of ψ for u = 2(y − 0.4) + (x − 0.6)², ψ = y² − 0.8y + y(x − 0.6)², least (−0.16)
# at (0.6, 0.4); a pressure of degree p − 1 where it is needed; and conduction, θ = 1/2 − x, which
# carries one unit of heat in through the hot wall and out through the cold.
@testset "the DGSEM's scoring helpers" begin
    pb, d = DifferentiallyHeatedCavity(Ra = 1e3), DGSEM(4, 4)
    st = ICFD.initial_state(d, pb)
    m = st.mesh
    e = dg_extremum(x -> 2 - (x - 0.37)^2, 0.0, 1.0, argmax)
    @test e.x ≈ 0.37 atol = 1e-6
    @test e.value ≈ 2 atol = 1e-14
    st.U .= [2 * (y - 0.4) + (x - 0.6)^2 for x in m.x.x, y in m.y.x]
    c = dg_extremum2((xs, ys) -> ψ_grid(st, xs, ys), m, argmin)
    @test c.x ≈ 0.6 atol = 1e-6
    @test c.y ≈ 0.4 atol = 1e-6
    @test c.value ≈ -0.16 atol = 1e-12
    @test ψ_grid(st, [0.3], [0.7])[1] ≈ ψ_at(st, 0.3, 0.7) ≈ 0.49 - 0.56 + 0.7 * 0.09
    st.P .= [x^3 - 2x * y^2 + y for x in m.x.xp, y in m.y.xp]
    @test all(isapprox(pressure_at(st, x, y), x^3 - 2x * y^2 + y; atol = 1e-13) for x in (0.0, 0.25, 0.6, 1.0), y in (0.0, 0.5, 0.93))
    st.C.T .= [0.5 - x for x in m.x.x, y in m.y.x]
    ICFD.apply_scalar_bc!(d, ICFD.workspace(d, pb, RK3CN()), st, pb, 0.0)
    @test side_integral(m.y, wall_gradient(st, :T, :west)) ≈ 1 atol = 1e-12
    @test side_integral(m.y, wall_gradient(st, :T, :east)) ≈ -1 atol = 1e-12
end

# The DGSEM on 8 × 8 elements of degree 4 at Ra = 10³ to 10⁵ (a second or two each): steady,
# divergence-free, the heat the hot wall gives the heat the cold wall takes to rounding, and de
# Vahl Davis's ψ_mid, u_max, v_max and Nu within 0.2% (the largest deviation observed is 0.09%, ψ_mid
# at 10⁵). Degree 8 converges to the digits his values have (README).
@testset "Ra = 10³ to 10⁵ on the DGSEM, 8 × 8 elements of degree 4" begin
    for Ra in (1e3, 1e4, 1e5)
        s = solve(Ra, DGSEM(8, 4))
        r, ref = analyse(s, Ra), DE_VAHL_DAVIS[Ra]
        @test s.residual <= 1e-7 && s.divmax < 1e-13
        @test r.spread < 1e-12                                  # observed 1.6e-14 to 2.4e-14
        @test all(abs(getfield(r, k) / getfield(ref, k) - 1) < 2e-3 for k in (:ψmid, :umax, :vmax, :nu))
    end
end
