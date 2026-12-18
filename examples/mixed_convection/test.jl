# CI check of the mixed convection in the lid-driven cavity, run by test/runtests.jl. To run it
# alone, set the test environment up as in the README's Tests section, then
# julia --project=test examples/mixed_convection/test.jl. The full study is iwatsu.jl.
using Test, IncompressibleCFD
include(joinpath(@__DIR__, "helpers.jl"))

@testset "the problem" begin
    T = mixed_cavity(400.0, 1e4).scalars.T
    @test T.buoyancy.expansion == 1e4 / 400^2 && T.diffusivity == 1 / (400 * PR)
    @test T.bcs.north.value(0.3, 0.0) == 0.5 && T.bcs.south.value(0.3, 0.0) == -0.5
end

# Re = 100 on 32 × 32 cells at Gr = 10², 10⁴ and 10⁶ (about a second each): steady, divergence-free,
# the lid giving the fluid the heat the floor takes, and the lid's Nusselt number falling as the
# stable stratification confines the stirring to a layer under the lid. At Gr = 10² it lies between
# Iwatsu et al.'s 1.94 and Abu-Nada & Chamkha's 2.09 (observed 2.0286), at 10⁴ within 5% of Iwatsu
# et al.'s 1.34 (1.3897), and at 10⁶, where the fluid below the layer is nearly still, the heat
# crosses mostly by conduction (1.0184).
@testset "Re = 100 on 32 cells" begin
    nus = map(GRS) do Gr
        s = solve(100.0, Gr, 32)
        n = nusselt(s)
        @test s.residual <= 1e-7 && s.divmax < 1e-13
        @test abs(n.lid / n.floor - 1) < 1e-5                    # observed 1.4e-6 to 4.4e-6
        n.lid
    end
    @test issorted(nus, rev = true)
    @test IWATSU[(100.0, 1e2)] < nus[1] < ABU_NADA_CHAMKHA[(100.0, 1e2)]
    @test abs(nus[2] / IWATSU[(100.0, 1e4)] - 1) < 0.05
    @test 1 < nus[3] < 1.05
end

# Re = 100 on the DGSEM, 8 × 8 elements of degree 4, at Gr = 10², 10⁴ and 10⁶ (a few seconds each):
# steady, divergence-free, the lid giving the heat the floor takes to the steady state's tolerance,
# as on MAC2 (observed 1.4e-6 to 4.4e-6), and the lid's Nusselt number within 0.1% of MAC2's
# extrapolation from 32, 64 and 128 cells (README; observed 0.056%, 0.060% and 0.004% below it).
@testset "Re = 100 on the DGSEM" begin
    for (Gr, extrapolated) in zip(GRS, (2.0399, 1.4002, 1.0204))
        s = solve(100.0, Gr, DGSEM(8, 4))
        n = nusselt(s)
        @test s.residual <= 1e-7 && s.divmax < 1e-13
        @test abs(n.lid / n.floor - 1) < 1e-5
        @test abs(n.lid / extrapolated - 1) < 1e-3
    end
end
