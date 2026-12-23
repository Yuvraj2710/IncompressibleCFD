# CI check of the dam break, run by test/runtests.jl. To run it alone, set the test environment up
# as in the README's Tests section, then julia --project=test examples/dam_break/test.jl. The full
# study is dam_break.jl.
using Test, IncompressibleCFD
include(joinpath(@__DIR__, "helpers.jl"))

@testset "the problem and the helpers" begin
    pb = DamBreak()
    c = pb.scalars.c
    fluids = c.volume_tracking.fluids
    @test IncompressibleCFD.domain(pb) == (5.0, 2.5) && IncompressibleCFD.forcing(pb, 0.3, 0.2, 0.0) == (0.0, -1.0)
    @test fluids.densities == (1.0, 1.204 / 998.2)
    @test fluids.viscosities[1] ≈ 1.002e-3 / (998.2 * sqrt(9.81 * 0.05715) * 0.05715)        # Re ≈ 42 600
    @test c.volume_tracking.tension ≈ 0.0728 / (998.2 * 9.81 * 0.05715^2)
    @test c.initial(0.5, 1.5) == 1 && c.initial(1.2, 0.5) == 0 && c.initial(0.5, 2.2) == 0
    @test interpolate([0.0, 1.0, 3.0], [0.0, 2.0, 3.0], 2.0) == 2.5
    @test reaching([0.0, 1.0, 2.0], [1.0, 1.5, 2.5], 2.0) == 1.5 && isnan(reaching([0.0, 1.0], [1.0, 1.5], 2.0))
end

# The collapse on 80 × 40 cells to t = 2.5 (a few seconds): the water's volume kept to rounding
# error (its initial fractions short of the column's area 2 by 2⁻¹⁷ of a cell: the cell at the
# column's corner, whose eighth halving counts the corner's box as half full); the residual column
# within 0.025 of Martin & Moyce's height at each of their times (observed within 0.019); the front
# ahead of theirs, reaching each of their positions from Z = 1.22 on earlier by 0.1 to 0.3 in T
# (observed 0.11 to 0.27).
@testset "the collapse on 80 × 40 cells" begin
    r = run_dam(40)
    volume(C) = sum(@view C[2:end-1, 2:end-1])
    C0 = IncompressibleCFD.initial_state(MAC2(80, 40), DamBreak()).C.c
    @test volume(C0) == 2 * 16^2 - 2.0^-17
    @test abs(volume(r.s.state.C.c) - volume(C0)) < 1e-12 * volume(C0)
    c = compare(r)
    @test maximum(abs, c.H .- COLUMN.H) < 0.025
    lead = (FRONT.T .- c.T)[2:end]
    @test all(d -> 0.1 < d < 0.3, lead)
end

# The same as a conservative level set (a few seconds): the water's volume kept to rounding error;
# the residual column within 0.025 of Martin & Moyce's height at each of their times (observed
# within 0.019); the front reaching each of their positions from Z = 1.22 on earlier by 0.1 to 0.3
# in T (observed 0.135 to 0.209).
@testset "the collapse as a level set on 80 × 40 cells" begin
    r = run_dam(40; level_set = true)
    volume(C) = sum(@view C[2:end-1, 2:end-1])
    ψ0 = IncompressibleCFD.initial_state(MAC2(80, 40), DamBreak(level_set = true)).C.ψ
    @test abs(volume(r.s.state.C.ψ) - volume(ψ0)) < 1e-12 * volume(ψ0)
    c = compare(r)
    @test maximum(abs, c.H .- COLUMN.H) < 0.025
    lead = (FRONT.T .- c.T)[2:end]
    @test all(d -> 0.1 < d < 0.3, lead)
end
