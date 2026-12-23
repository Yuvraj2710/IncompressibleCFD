# CI check of the capillary wave, run by test/runtests.jl. To run it alone, set the test environment
# up as in the README's Tests section, then julia --project=test examples/capillary_wave/test.jl.
# The full study is capillary_wave.jl.
using Test, IncompressibleCFD
include(joinpath(@__DIR__, "helpers.jl"))

# Prosperetti's amplitude in this case against the table of Basilisk's capillary wave test
# (basilisk.fr/src/test/prosperetti.h), which lists τ = ω0 t and |a|: near the wave's first trough
# and at the table's end.
@testset "Prosperetti's solution" begin
    pb = CapillaryWave()
    ω0 = IncompressibleCFD.capillary_frequency(pb)
    @test ω0 ≈ 11.1366559937 rtol = 1e-10
    @test prosperetti(0.0, pb) ≈ pb.a0 rtol = 1e-12
    for (τ, a) in ((3.42266, 7.2979e-3), (24.9753, 5.8946e-4))
        @test abs(prosperetti(τ / ω0, pb)) ≈ a rtol = 2e-4
    end
end

# The wave on 32 × 96 and 64 × 192 cells, ε = 2h and M = 1e-4, from rest to τ = 25 (a few seconds
# and about 15 seconds): the amplitude within 0.35 a0 and 0.2 a0 of Prosperetti's (observed 0.324
# and 0.172).
@testset "the wave on 32 and 64 cells" begin
    @test last(run_wave(32)) < 0.35
    @test last(run_wave(64)) < 0.2
end
