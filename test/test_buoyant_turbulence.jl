# Scalars in turbulent flows (src/scalars.jl, src/timestepping.jl, src/mac/scalar_transport.jl): a
# scalar's turbulent diffusivity κ + ν_t/σ_t.

@testset "a scalar's turbulent Prandtl number" begin
    sides = (south = Neumann(), east = Neumann(), north = Neumann(), west = Neumann())
    @test Scalar(diffusivity = 0.1, bcs = sides).turbulent_prandtl == 0.9
    @test Scalar(diffusivity = 0.1, bcs = sides, turbulent_prandtl = 0.85).turbulent_prandtl == 0.85
    for σ in (0.0, -1.0, Inf, NaN)
        @test_throws ArgumentError Scalar(diffusivity = 0.1, bcs = sides, turbulent_prandtl = σ)
    end
    pb = DifferentiallyHeatedCavity()
    @test !ICFD.variable_diffusion(pb) && ICFD.variable_diffusion(WithViscosity(pb, KOmegaSST()))
    @test !ICFD.variable_diffusion(WithViscosity(LidDrivenCavity(), KEpsilon()))       # no scalar
    @test !ICFD.variable_diffusion(WithViscosity(pb, PowerLaw(consistency = 0.01, index = 1.5)))   # no turbulence
end

@testset "MAC2's turbulent diffusion of a scalar" begin
    # With ν_t uniform the diffusion is (κ + ν_t/σ_t) times the Laplacian, on a stretched grid too,
    # and the largest diffusivity is that; with ν_t varying, a face takes the mean of its two cells.
    g = Grid(8, 6, 2.0, 1.0; x = ClusteredSpacing(1.5), y = ClusteredSpacing(1.0; toward = :south))
    C = [sin(1.3i) + cos(0.7j) for i in 1:10, j in 1:8]
    S, L = zeros(10, 8), zeros(10, 8)
    κ, σ = 0.02, 0.8
    @test ICFD.turbulent_diffusion!(S, C, fill(0.1, 10, 8), κ, σ, g) ≈ κ + 0.1 / σ
    ICFD.scalar_laplacian!(L, C, g)
    @test S[2:9, 2:7] ≈ (κ + 0.1 / σ) .* L[2:9, 2:7] rtol = 1e-13
    νt = [0.01 * i + 0.02 * j for i in 1:10, j in 1:8]
    ICFD.turbulent_diffusion!(S, C, νt, κ, σ, g)
    ax, ay = g.xaxis, g.yaxis
    D(a, b) = κ + (a + b) / 2σ
    i, j = 4, 3
    flux(c1, c2, h, Dface) = Dface * (c2 - c1) / h
    sx = (flux(C[i, j], C[i+1, j], ICFD.gap(ax, i), D(νt[i, j], νt[i+1, j])) -
          flux(C[i-1, j], C[i, j], ICFD.gap(ax, i - 1), D(νt[i-1, j], νt[i, j]))) / ICFD.width(ax, i)
    sy = (flux(C[i, j], C[i, j+1], ICFD.gap(ay, j), D(νt[i, j], νt[i, j+1])) -
          flux(C[i, j-1], C[i, j], ICFD.gap(ay, j - 1), D(νt[i, j-1], νt[i, j]))) / ICFD.width(ay, j)
    @test S[i, j] ≈ sx + sy rtol = 1e-13
end
