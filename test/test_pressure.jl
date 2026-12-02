using Random

@testset "CG recovers a known pressure field" begin
    g = NSCavity.Grid(16)
    ws = NSCavity.PressureWS(g)
    rng = MersenneTwister(1)
    P0 = randn(rng, 16, 16)
    P0 .-= sum(P0) / length(P0)
    NSCavity.neglap!(ws.b, P0, g)
    P = zeros(16, 16)
    NSCavity.cg!(P, ws, g; tol = 1e-12, maxit = 10_000)
    @test maximum(abs, P .- P0) < 1e-8
end

@testset "FFT Poisson inverts the discrete operator exactly" begin
    g = NSCavity.Grid(16)
    fp = NSCavity.FFTPoisson(g)
    rng = MersenneTwister(2)
    P0 = randn(rng, 16, 16)
    P0 .-= sum(P0) / length(P0)
    b = similar(P0)
    NSCavity.neglap!(b, P0, g)                 # b = neglap(P0)
    Φ = zeros(16, 16)
    NSCavity.solve_fft!(Φ, b, fp)              # direct solve: should recover P0
    @test maximum(abs, Φ .- P0) < 1e-10        # exact up to round-off, no iteration
end

@testset "FFT solve is mean-free and ignores a non-compatible RHS mean" begin
    g = NSCavity.Grid(32)
    fp = NSCavity.FFTPoisson(g)
    b = randn(MersenneTwister(3), 32, 32)      # arbitrary mean (not compatibility-adjusted)
    Φ = zeros(32, 32)
    NSCavity.solve_fft!(Φ, b, fp)
    @test abs(sum(Φ)) < 1e-9                    # constant mode projected out
    r = similar(b)
    NSCavity.neglap!(r, Φ, g)
    bz = b .- sum(b) / length(b)               # the solvable (mean-free) part of b
    @test maximum(abs, r .- bz) < 1e-9          # neglap(Φ) matches b up to its mean
end