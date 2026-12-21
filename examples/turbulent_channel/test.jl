# CI check of the turbulent channel, run by test/runtests.jl. To run it alone, set the test
# environment up as in the README's Tests section, then
# julia --project=test examples/turbulent_channel/test.jl. The full study is channel.jl.
using Test
include(joinpath(@__DIR__, "helpers.jl"))

@testset "reference data and helpers" begin
    for case in DNS
        r = reference(case.file)
        @test length(r.yd) == length(r.yp) == length(r.U) >= 20
        @test issorted(r.yp) && r.yd[end] > 0.99                   # from the wall to the centreline
        @test r.U[1] ≈ r.yp[1] rtol = 0.01                          # u⁺ = y⁺ in the viscous sublayer
        @test r.yp[end] ≈ case.Re_τ * r.yd[end] rtol = 1e-5
        @test dns_velocity(r, r.yp[5]) ≈ r.U[5]                     # through its points
    end
    # linear in ln y⁺: exact along a log law
    r = (yd = [0.1, 0.2, 0.4], yp = [10.0, 20.0, 40.0], U = log_law.([10.0, 20.0, 40.0]))
    @test dns_velocity(r, 15.0) ≈ log_law(15.0)
    @test log_law(1 / 9.8) == 0
    for Re_τ in (1000.0, 5000.0)                                    # Dean's C_f = 0.073 Re_m^(-1/4)
        U = dean_bulk(Re_τ)
        @test 2 / U^2 ≈ 0.073 * (2U * Re_τ)^(-0.25) rtol = 1e-12
    end
end

# Re_τ = 1000 on 4 × 20 cells, the centres next to the walls at y⁺ = 50 (a few seconds).
@testset "Re_τ = 1000, 4 × 20 cells: the log law and Lee & Moser's DNS" begin
    case = DNS[1]
    s = channel_run(case.Re_τ, 20)
    st, pb = s.state, TurbulentChannel(Re_τ = case.Re_τ)
    @test s.residual <= 1e-8
    @test s.divmax < 1e-12
    # the wall's shear stress balances the force, u_τ² = 1, on both walls
    for side in (:south, :north)
        @test all(τ -> isapprox(τ, 1, atol = 1e-6), wall_shear_stress(st, pb, side))
    end
    y, u = profile(st)
    @test u ≈ reverse(u) rtol = 1e-10                               # symmetric about the centreline
    ref = reference(case.file)
    Ub = bulk(st)
    @test 1.02 < Ub / case.Ub < 1.035                               # observed 1.0278 (20.546 against 19.990)
    @test 1.03 < Ub / dean_bulk(case.Re_τ) < 1.06                   # observed 1.0461
    lower = 1:10
    @test maximum(abs(u[j] / dns_velocity(ref, case.Re_τ * y[j]) - 1) for j in lower) < 0.032   # observed 0.0283
    @test u[1] ≈ log_law(case.Re_τ * y[1]) rtol = 0.01              # observed 15.198 against 15.108
    k1 = sum(st.T.k[2:end-1, 2]) / 4
    @test k1 ≈ 1 / sqrt(0.09) rtol = 0.02                           # equilibrium in the log layer; observed 3.287
    @test all(>(0), st.T.k) && all(>(0), st.T.ε)
end
