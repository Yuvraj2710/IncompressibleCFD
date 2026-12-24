# CI check of the dipole–wall collision: the helpers on known signals and on the dipole at the start,
# whose kinetic energy is 2 and whose enstrophy is 800, and the collision at Re = 625 on 128 × 128
# cells up to t = 0.5, past the first maximum of the enstrophy (about a second).
using Test
include(joinpath(@__DIR__, "helpers.jl"))

@testset "the helpers" begin
    t = collect(0:0.01:1)
    f = @. exp(-((t - 0.3712) / 0.05)^2) + 0.4exp(-((t - 0.6481) / 0.05)^2)
    p1, p2 = peak(t, f, 0.2, 0.5), peak(t, f, 0.5, 0.8)
    @test abs(p1.t - 0.3712) < 2e-3 && abs(p1.f - 1) < 2e-3
    @test abs(p2.t - 0.6481) < 2e-3 && abs(p2.f - 0.4) < 2e-3
    @test isnan(peak(t, t, 0.2, 0.5).t)                          # a rising signal has no maximum inside
    @test at_time(t, 3 .* t .+ 1, 0.257) ≈ 1.771 && at_time(t, t, 1.0) ≈ 1.0
    # the dipole at the start: E = 2 by ω_e's choice and ½∫ω² = 8/r₀² = 800, the enstrophy second order
    e = map((128, 256)) do N
        st = IncompressibleCFD.initial_state(MAC2(N), DipoleWallCollision())
        @test abs(kinetic_energy(st) - 2) < 1e-6
        enstrophy(st) - 800
    end
    @test -7 < e[1] < 0 && -2 < e[2] < 0
    @test 3.5 < e[1] / e[2] < 4.5
end

@testset "Re = 625 on 128 × 128 cells, to t = 0.5" begin
    r = run_dipole(625, 128; tend = 0.5)
    @test 0.36 < r.first.t < 0.38                               # Clercx & Bruneau's 0.3711
    @test 900 < r.first.f < 1050                                # and 933.6
    @test 0.9 < r.E[end] < 1.1                                  # the energy the collision dissipated
    @test all(diff(r.E) .< 0)                                   # with walls at rest the energy only decays
end
