using Random

@testset "CG recovers a known pressure field" begin
    g = IncompressibleCFD.Grid(16)
    ws = IncompressibleCFD.PressureWS(g)
    rng = MersenneTwister(1)
    P0 = randn(rng, 16, 16)
    P0 .-= sum(P0) / length(P0)
    IncompressibleCFD.neglap!(ws.b, P0, g)
    P = zeros(16, 16)
    IncompressibleCFD.cg!(P, ws, g; tol = 1e-12, maxit = 10_000)
    @test maximum(abs, P .- P0) < 1e-8
end

# The direct solver solves lap(Φ) = b with lap = -neglap!, the operator of cg!.
@testset "FFT Poisson inverts the discrete operator exactly" begin
    g = IncompressibleCFD.Grid(16)
    fd = IncompressibleCFD.FFTSolver(g, walls()).fd
    rng = MersenneTwister(2)
    P0 = randn(rng, 16, 16)
    P0 .-= sum(P0) / length(P0)
    b = similar(P0)
    IncompressibleCFD.neglap!(b, P0, g)                 # b = neglap(P0)
    Φ = zeros(16, 16)
    IncompressibleCFD.solve_poisson!(Φ, -b, fd)         # direct solve: should recover P0
    @test maximum(abs, Φ .- P0) < 1e-10        # exact up to round-off, no iteration
end

@testset "FFT solve is mean-free and ignores a non-compatible RHS mean" begin
    g = IncompressibleCFD.Grid(32)
    fd = IncompressibleCFD.FFTSolver(g, walls()).fd
    b = randn(MersenneTwister(3), 32, 32)      # arbitrary mean (not compatibility-adjusted)
    Φ = zeros(32, 32)
    IncompressibleCFD.solve_poisson!(Φ, -b, fd)
    @test abs(sum(Φ)) < 1e-9                    # constant mode projected out
    r = similar(b)
    IncompressibleCFD.neglap!(r, Φ, g)
    bz = b .- sum(b) / length(b)               # the solvable (mean-free) part of b
    @test maximum(abs, r .- bz) < 1e-9          # neglap(Φ) matches b up to its mean
end