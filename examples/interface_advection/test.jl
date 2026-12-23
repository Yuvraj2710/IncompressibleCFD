# CI check of the interface advection, run by test/runtests.jl. To run it alone, set the test
# environment up as in the README's Tests section, then julia --project=test
# examples/interface_advection/test.jl. The full study is interface_advection.jl.
using Test, IncompressibleCFD
include(joinpath(@__DIR__, "helpers.jl"))

@testset "the shapes" begin
    @test slotted_disk(0.4, 0.75) > 0 && slotted_disk(0.5, 0.7) < 0 && slotted_disk(0.5, 0.88) > 0 && slotted_disk(0.5, 0.95) < 0
    # distances from the slotted disk's boundary: on the circle, on the slot's top and walls, and
    # from inside the slot and below its mouth
    @test slotted_distance(0.65, 0.75) < 1e-15 && slotted_distance(0.5, 0.85) < 1e-15 && slotted_distance(0.475, 0.7) < 1e-15
    @test slotted_distance(0.5, 0.75) ≈ 0.025
    @test slotted_distance(0.5, 0.55) ≈ hypot(0.025, 0.75 - sqrt(0.15^2 - 0.025^2) - 0.55)
    @test vortex_distance(0.5, 0.9) < 1e-15 && vortex_distance(0.5, 0.75) ≈ 0.15
end

# The single vortex on 64² and 128² cells: each fluid's volume kept to rounding error, c within
# [0, 1], and the interface back within 0.087 and 0.019 of the circle (observed 0.0869 and 0.0191),
# second order between them (observed 2.19). Zalesak's disk on 100² cells after one turn: within
# 0.0100 of its boundary (observed 0.0100, against 0.0038 at the start).
@testset "the single vortex and Zalesak's disk" begin
    errors = map((64, 128)) do N
        r = run_shape(:vortex, N)
        @test abs(r.volume) < 1e-14 && r.cmin == 0 && r.cmax == 1
        r.error
    end
    @test errors[1] < 0.09 && errors[2] < 0.02
    @test log2(errors[1] / errors[2]) > 2
    r = run_shape(:zalesak, 100)
    @test abs(r.volume) < 1e-14 && r.cmin == 0 && r.cmax == 1
    @test r.error0 < 0.004 && r.error < 0.0105
end

# The same as a conservative level set: the single vortex on 64² and 128² cells, each fluid's volume
# kept to rounding error, ψ within [0, 1], and the interface back within 0.15 and 0.047 of the
# circle (observed 0.147 and 0.0457), the error falling faster than at order 1.6 between them
# (observed 1.69); Zalesak's disk on 100² cells within 0.0026 of its boundary at the start and 0.027
# after one turn (observed 0.0025 and 0.0260).
@testset "the single vortex and Zalesak's disk as a level set" begin
    method = LevelSet()
    errors = map((64, 128)) do N
        r = run_shape(:vortex, N; method)
        @test abs(r.volume) < 1e-13 && 0 <= r.cmin && r.cmax <= 1
        r.error
    end
    @test errors[1] < 0.15 && errors[2] < 0.047
    @test log2(errors[1] / errors[2]) > 1.6
    r = run_shape(:zalesak, 100; method)
    @test abs(r.volume) < 1e-13 && 0 <= r.cmin && r.cmax <= 1
    @test r.error0 < 0.0026 && r.error < 0.027
end
