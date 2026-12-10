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
