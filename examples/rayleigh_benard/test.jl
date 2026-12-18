# CI check of the layer and the box heated from below, run by test/runtests.jl. To run it alone,
# set the test environment up as in the README's Tests section, then
# julia --project=test examples/rayleigh_benard/test.jl. The full studies are onset.jl and
# ouertatani.jl.
using Test, IncompressibleCFD
include(joinpath(@__DIR__, "helpers.jl"))

# The onset on 16 and 32 cells across the layer (a few seconds): the critical mode decays below the
# discrete critical Rayleigh number and grows above it, which lies 33.7 and 8.7 under the linear
# theory's 1707.762, the error falling by 3.9 from one grid to the next (second order: 4).
@testset "onset of convection" begin
    @test growth_rate(1600.0, 16) < 0 < growth_rate(1800.0, 16)     # observed −0.0151 and 0.0235
    r16, r32 = critical_rayleigh(16), critical_rayleigh(32)
    @test abs(r16 - RA_C) < 40 && abs(r32 - RA_C) < 10
    @test 3.5 < (RA_C - r16) / (RA_C - r32) < 4.5
end

# The box at Ra = 10⁴ on 32 × 32 cells (a few seconds): steady, divergence-free, the same heat
# through the floor and the ceiling, and Ouertatani et al.'s Nu, u_max and v_max within 1%
# (observed 0.54%, 0.16% and 0.20%).
@testset "the box at Ra = 10⁴ on 32 cells" begin
    s = solve_box(1e4, 32)
    r, ref = analyse_box(s), OUERTATANI[1e4]
    @test s.residual <= 1e-7 && s.divmax < 1e-13
    @test abs(r.nu - r.nuc) < 1e-10
    @test all(abs(getfield(r, k) / getfield(ref, k) - 1) < 0.01 for k in (:nu, :umax, :vmax))
end

# The onset on the DGSEM, 2 × 1 elements of degree 6 (about a second): the critical mode decays at
# Ra = 1600 and grows at 1800, and the critical Ra is 1707.762 to 0.05 (observed 0.008 under it).
@testset "onset of convection on the DGSEM" begin
    d = DGSEM(2, 1, 6)
    @test growth_rate(1600.0, d) < 0 < growth_rate(1800.0, d)       # observed −0.0217 and 0.0170
    @test abs(critical_rayleigh(d) - RA_C) < 0.05
end

# The box at Ra = 10⁴ on the DGSEM, 8 × 8 elements of degree 4 (a few seconds): steady,
# divergence-free, the same heat through floor and ceiling to rounding, Nu, u_max and v_max within
# 0.5% of Ouertatani et al.'s (observed 0.001%, 0.33% and 0.10%), and within 0.01% of MAC2's
# extrapolation from 64, 128 and 256 cells, 2.1581, 0.25145 and 0.26344 (README): u_max's 0.33% is
# Ouertatani et al.'s.
@testset "the box at Ra = 10⁴ on the DGSEM" begin
    s = solve_box(1e4, DGSEM(8, 4))
    r, ref = analyse_box(s), OUERTATANI[1e4]
    @test s.residual <= 1e-7 && s.divmax < 1e-13
    @test abs(r.nu - r.nuc) < 1e-12                                 # observed 1.6e-14
    @test all(abs(getfield(r, k) / getfield(ref, k) - 1) < 5e-3 for k in (:nu, :umax, :vmax))
    @test all(abs(getfield(r, k) / x - 1) < 1e-4 for (k, x) in ((:nu, 2.1581), (:umax, 0.25145), (:vmax, 0.26344)))
end
