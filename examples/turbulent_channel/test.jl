# CI check of the turbulent channel, run by test/runtests.jl. To run it alone, set the test
# environment up as in the README's Tests section, then
# julia --project=test examples/turbulent_channel/test.jl. The full studies are channel.jl and
# low_re.jl.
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

@testset "the low-Re_τ reference data and helpers" begin
    for case in LOW_RE_DNS
        r = reference(case.file)
        @test length(r.yd) == length(r.yp) == length(r.U) == length(r.k) >= 20
        @test issorted(r.yp) && r.yp[1] < 1 && r.yd[end] > 0.99            # from the viscous sublayer to the centreline
        @test r.U[1] ≈ r.yp[1] rtol = 0.01                                  # u⁺ = y⁺ in the viscous sublayer,
        @test r.k[1] < 0.05                                                 # and k⁺ ~ y⁺² is small
        @test r.yp[end] ≈ case.Re_τ * r.yd[end] rtol = 1e-4
        kmax, j = findmax(r.k)
        @test 4 < kmax < 5 && 12 < r.yp[j] < 20                            # the peak of k⁺ in the buffer layer
        # their own points give the bulk velocity to within their spacing near the centreline
        Ub = sum((r.yd[i+1] - r.yd[i]) * (r.U[i+1] + r.U[i]) / 2 for i in 1:length(r.yd)-1) / r.yd[end]
        @test Ub ≈ case.Ub rtol = 0.01
    end
    # at_height: linear between the wall's zero and the cells; centreline: exact for an even parabola
    @test at_height([0.1, 0.3], [2.0, 4.0], 0.05) ≈ 1.0 && at_height([0.1, 0.3], [2.0, 4.0], 0.2) ≈ 3.0
    y = collect(range(0.05, 1.95, 20))
    @test centreline(y, 3 .- 2 .* (1 .- y) .^ 2) ≈ 3 rtol = 1e-14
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

# Re_τ = 178 with each low-Reynolds-number model on 4 × 64 cells clustered at the walls, whose first
# centres lie at y⁺ = 0.20 (a few seconds each).
@testset "Re_τ = 178, 4 × 64 cells: the low-Reynolds-number models against Moser, Kim & Mansour's DNS" begin
    case = LOW_RE_DNS[1]
    ref = reference(case.file)
    # observed: U_b⁺ 16.236 and 16.208 (+3.55% and +3.37%), the peak of k⁺ 3.950 and 2.879
    for (model, Ub_range, k_range) in ((ChienKEpsilon(), (1.03, 1.04), (3.85, 4.05)),
                                       (LaunderSharmaKEpsilon(), (1.025, 1.04), (2.8, 2.95)))
        s = low_re_run(model, case.Re_τ, 64)
        st, pb = s.state, TurbulentChannel(Re_τ = case.Re_τ, L = 4.0, model = model)
        @test s.residual <= 1e-8
        @test s.divmax < 1e-12
        for side in (:south, :north)                                    # u_τ² = 1 on both walls
            @test all(τ -> isapprox(τ, 1, atol = 1e-6), wall_shear_stress(st, pb, side))
        end
        y, u, k = profile(st)
        @test u ≈ reverse(u) rtol = 1e-10                               # symmetric about the centreline
        @test k ≈ reverse(k) rtol = 1e-8
        @test case.Re_τ * y[1] < 0.25
        @test u[1] ≈ case.Re_τ * y[1] rtol = 1e-6                       # in the viscous sublayer, u⁺ = y⁺ (to 3e-9)
        @test k[2] / k[1] ≈ (y[2] / y[1])^2 rtol = 0.05                 # k vanishes at the wall as y²: 9.77 and 9.92 for 10.03
        @test Ub_range[1] < bulk(st) / case.Ub < Ub_range[2]
        @test k_range[1] < maximum(k) < k_range[2]
        @test all(>(0), st.T.k[2:end-1, 2:end-1]) && all(>(0), st.T.ε[2:end-1, 2:end-1])
    end
end

# The same with the k-ω models and Spalart–Allmaras (a few seconds each).
@testset "Re_τ = 178, 4 × 64 cells: k-ω, SST and Spalart–Allmaras against Moser, Kim & Mansour's DNS" begin
    case = LOW_RE_DNS[1]
    ν = 1 / case.Re_τ
    # observed: U_b⁺ 15.383, 15.318 and 15.820 (−1.89%, −2.30% and +0.90%), the peak of k⁺ 2.298 and 2.290
    for (model, Ub_range) in ((KOmega(), (0.975, 0.99)), (KOmegaSST(), (0.97, 0.985)), (SpalartAllmaras(), (1.0, 1.02)))
        s = low_re_run(model, case.Re_τ, 64)
        st, pb = s.state, TurbulentChannel(Re_τ = case.Re_τ, L = 4.0, model = model)
        @test s.residual <= 1e-8
        @test s.divmax < 1e-12
        for side in (:south, :north)                                    # u_τ² = 1 on both walls
            @test all(τ -> isapprox(τ, 1, atol = 1e-6), wall_shear_stress(st, pb, side))
        end
        y, u, k = profile(st)
        @test u ≈ reverse(u) rtol = 1e-10                               # symmetric about the centreline
        @test u[1] ≈ case.Re_τ * y[1] rtol = 1e-6                       # in the viscous sublayer, u⁺ = y⁺ (to 9e-9)
        @test Ub_range[1] < bulk(st) / case.Ub < Ub_range[2]
        if model isa SpalartAllmaras
            ν̃ = [sum(@view st.T.ν̃[2:end-1, j]) / 4 for j in 2:65]
            @test ν̃ ≈ reverse(ν̃) rtol = 1e-8
            @test ν̃[2] / ν̃[1] ≈ y[2] / y[1] rtol = 0.01                 # ν̃ vanishes at the wall as y: 3.156 for 3.166
            @test all(>(0), st.T.ν̃[2:end-1, 2:end-1])
        else
            β = model isa KOmega ? 0.0708 : 0.075
            @test k ≈ reverse(k) rtol = 1e-8
            @test 2.25 < maximum(k) < 2.35
            # k vanishes at the wall faster than y² (as y^3.3 for these models): 28.3 and 26.9 for 10.0
            @test k[2] / k[1] > (y[2] / y[1])^2
            # ω takes its wall value, 6ν/(β y²), in the cells next to the walls
            @test st.T.ω[2:end-1, 2] ≈ fill(6ν / (β * y[1]^2), 4) rtol = 1e-12
            @test st.T.ω[2:end-1, end-1] ≈ st.T.ω[2:end-1, 2] rtol = 1e-12
            @test all(>(0), st.T.k[2:end-1, 2:end-1]) && all(>(0), st.T.ω[2:end-1, 2:end-1])
        end
    end
end
