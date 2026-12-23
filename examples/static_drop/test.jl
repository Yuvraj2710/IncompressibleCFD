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
