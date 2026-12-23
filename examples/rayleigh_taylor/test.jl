# CI check of the Rayleigh–Taylor instability, run by test/runtests.jl. To run it alone, set the
# test environment up as in the README's Tests section, then
# julia --project=test examples/rayleigh_taylor/test.jl. The full study is rayleigh_taylor.jl.
using Test
include(joinpath(@__DIR__, "helpers.jl"))

@testset "the helpers" begin
    # Rayleigh's equation for ρ = e^{βy} between walls 4 apart: w = e^{-βy/2} sin(πy/4) and
    # n² = gβk²/(k² + β²/4 + (π/4)²), to second order in the step (observed 1.6e-9 for m = 2000)
    β, k = 0.5, 2π
    @test rayleigh_growth(y -> exp(β * y), y -> β * exp(β * y); m = 2000) ≈ sqrt(β * k^2 / (k^2 + β^2 / 4 + (π / 4)^2)) rtol = 1e-8
    # the diffuse profile's n below a sharp interface's √(Agk), by 6.7% for ε = 0.02 and nearing it as ε falls
    n = profile_growth.((0.02, 0.01, 0.005))
    @test n[1] < n[2] < n[3] < sharp_growth() && abs(n[1] / sharp_growth() - 0.9328) < 1e-3
    # the fit recovers n from 3 cosh(1.3 t)
    t = 0:0.02:2
    @test fit_growth(t, 3 .* cosh.(1.3 .* t)) ≈ 1.3 rtol = 1e-8
    # the fronts of a flat-profiled interface y = 2 + 0.05 cos(2πx) on 32 × 128 cells
    N = 32
    φ = [tanh(((j - 1.5) / N - 2 - 0.05cos(2π * (i - 1.5) / N)) / (sqrt(2) * 2 / N)) for i in 1:N+2, j in 1:4N+2]
    f = fronts(φ, N)
    @test abs(f.bubble - 0.05cos(π / N)) < 1e-3 && abs(f.spike + 0.05cos(π / N)) < 1e-3
end

# A small wave on 64 × 256 cells, the interface ε = 0.02 wide, from rest to t = 2 (a few seconds):
# its growth rate within 1.5% of the diffuse profile's linear theory (observed 0.72% above it).
@testset "a small wave on 64 cells" begin
    r = run_linear(64; width = 0.02)
    @test abs(fit_growth(r.t, r.a) / profile_growth(0.02) - 1) < 0.015
end
