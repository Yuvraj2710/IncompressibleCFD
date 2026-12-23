# CI check of the static drop, run by test/runtests.jl. To run it alone, set the test environment
# up as in the README's Tests section, then julia --project=test examples/static_drop/test.jl. The
# full study is static_drop.jl.
using Test, IncompressibleCFD
include(joinpath(@__DIR__, "helpers.jl"))

# The drop on 32 and 64 cells, ε = 2h and M = 0.01, from the flat-interface profile to a residual of
# 1e-10 (a few seconds each): at rest to rounding (observed max|u| 7.0e-13 and 3.7e-13), μ uniform to
# the tolerance (observed spreads 3.6e-10 and 1.9e-10), ∫ φ kept to rounding, the currents while the
# profile settles below 3e-3 (observed 2.6e-3 and 2.5e-3), and the pressure inside the drop above
# that outside by σ/R at its equilibrium radius R to 3% and 0.7% (observed 2.71% and 0.57%), the
# error falling by more than 4 (observed 4.74).
@testset "the drop on 32 and 64 cells" begin
    errors = map((32, 64)) do N
        pb, s, peak = run_drop(N)
        st = s.state
        φ0 = [pb.scalars.φ.initial(IncompressibleCFD.centre(st.grid, i, j)...) for i in 2:N+1, j in 2:N+1]
        μ = chemical_potential(st, pb, :φ)
        @test s.residual <= 1e-10 && s.divmax < 1e-12
        @test max_velocity(st) < 1e-11
        @test maximum(μ) - minimum(μ) < 1e-8
        @test abs(sum(interior(st.C.φ)) - sum(φ0)) < 1e-11
        @test peak < 3e-3
        R = drop_radius(st)
        abs(laplace_pressure(st) * R - 1)                 # σ = 1
    end
    @test errors[1] < 0.03 && errors[2] < 0.007
    @test errors[1] / errors[2] > 4
end

# The drop as a volume fraction, densities 1 and 0.1, on 32 and 64 cells to t = 2 (a few seconds
# each): at rest to rounding (observed max|u| 4.8e-15 and 1.9e-14) and the pressure inside the
# drop above that outside by σ/R to 0.8% and 0.2% (observed 0.782% and 0.189%), the error falling
# by more than 3.9 (observed 4.13).
@testset "the drop as a volume fraction on 32 and 64 cells" begin
    fluids = TwoFluids(densities = (1.0, 0.1), viscosities = (0.1, 0.01))
    errors = map((32, 64)) do N
        pb, s, peak = run_vof_drop(N; fluids)
        @test max_velocity(s.state) < 1e-13
        abs(laplace_pressure(s.state) * 0.25 - 1)
    end
    @test errors[1] < 0.008 && errors[2] < 0.002
    @test errors[1] / errors[2] > 3.9
end

# The drop as a conservative level set, densities 1 and 0.1, on 32 and 64 cells to t = 2 (a few
# seconds each): the pressure inside the drop above that outside by σ/R to 0.14% and 0.013%
# (observed 0.131% and 0.0123%), the error falling by more than 8 (observed 10.6), and the currents
# below 2.1e-3 and 5.1e-4 over the run (observed 2.0e-3 and 5.0e-4) and 2e-6 at its end on 64
# cells (observed 1.3e-6).
@testset "the drop as a level set on 32 and 64 cells" begin
    fluids = TwoFluids(densities = (1.0, 0.1), viscosities = (0.1, 0.01))
    (e1, p1), (e2, p2, u2) = map((32, 64)) do N
        pb, s, peak = run_vof_drop(N; fluids, level_set = true)
        (abs(laplace_pressure(s.state) * 0.25 - 1), peak, max_velocity(s.state))
    end
    @test e1 < 0.0014 && e2 < 0.00013
    @test e1 / e2 > 8
    @test p1 < 2.1e-3 && p2 < 5.1e-4 && u2 < 2e-6
end
