# CI check of the non-Newtonian cavity, run by test/runtests.jl. To run it alone, set the test
# environment up as in the README's Tests section, then
# julia --project=test examples/non_newtonian_cavity/test.jl. The full studies are
# syrakos_re1000.jl, syrakos_creeping.jl and power_law.jl.
using Test, IncompressibleCFD
include(joinpath(@__DIR__, "helpers.jl"))

# The reference tables and the helpers against known answers, so that a fault in either cannot
# make the checks below vacuous.
@testset "reference data and helpers" begin
    y, u, err256, err512, err1024 = reference("syrakos2014_re1000_bn10.csv")
    @test length(y) == 20 && issorted(y; rev = true) && (y[1], u[1], y[end], u[end]) == (1, 1, 0, 0)
    @test all(err256 .>= err512 .>= err1024)                     # their errors fall with the grid
    t = reference("syrakos2013_bn2.csv")
    @test length(t) == 6 && all(==(22), length.(t)) && issorted(t[1]; rev = true)
    @test all(c -> c[1] == 1 && c[end] == 0, t[2:end])           # the lid and the floor
    s = (yu = [0.25, 0.75], u_cl = [0.1, 0.7])
    @test centreline_u(s, [0.0, 0.125, 0.5, 0.875, 1.0]) ≈ [0.0, 0.05, 0.4, 0.85, 1.0]
    # a uniform shear u = y on 4 × 4 cells: γ̇ = 1, so τ/τy = 1/Bn + 1 − e^(−M), and |u|₁ = 1/2
    U = [(j - 1.5) / 4 for i in 1:5, j in 1:6]
    s = (state = (U = U, V = zeros(6, 5), grid = (Nx = 4, Ny = 4, dx = 0.25, dy = 0.25)),)
    @test all(≈(1), strain_rate(s)) && all(≈(1.5), stress_over_yield(s, 0, 2))
    @test l1_norms(s).u ≈ 0.5 && l1_norms(s).v == 0
    # ψ = −sin(πx) sin(πy), whose minimum is −1 at the centre
    N = 32
    U = [-π * sinpi((i - 1) / N) * cospi((j - 1.5) / N) for i in 1:N+1, j in 1:N+2]
    v = primary_vortex((state = (U = U, V = zeros(N + 2, N + 1), grid = (Nx = N, Ny = N, dx = 1 / N, dy = 1 / N)),))
    @test abs(v.ψ + 1) < 1e-3 && abs(v.x - 0.5) < 1e-12 && abs(v.y - 0.5) < 1e-12
end

# Syrakos et al.'s 2048 × 2048 solution is finer than their 1024 × 1024 one, whose errors are below
# 0.1% of u at most heights, so it measures the discretization error of a coarse grid. On 32 × 32
# cells the largest deviation is at y = 0.99, where linear interpolation in the lid's layer adds
# its own.
@testset "Bingham plastic, Re = 1000, Bn = 10, against Syrakos et al. (2014)" begin
    y, uref = reference("syrakos2014_re1000_bn10.csv")
    s = solve(bingham_cavity(1000, 10), 32)
    @test s.residual <= 1e-7 && s.divmax < 1e-12
    k = findall(yi -> 0 < yi < 1, y)
    dev = abs.(centreline_u(s, y[k]) .- uref[k])
    @test maximum(dev) < 0.025                                    # 0.021 observed
    @test maximum(dev[y[k] .<= 0.96]) < 0.017                     # 0.014
    # unyielded at the floor, where the plastic barely moves, and yielded under the lid
    r = stress_over_yield(s, 1000, 10)
    @test r[16, 2] < 1 && r[16, 32] > 1                           # 0.57 and 2.96
    @test maximum(abs, centreline_u(s, [0.1, 0.2])) < 6e-4        # 4.7e-4; theirs 4.2e-4
end

@testset "Bingham plastic, creeping, Bn = 2, against Syrakos et al. (2013)" begin
    y, u64, u128, u256 = reference("syrakos2013_bn2.csv")
    s = solve(bingham_cavity(0, 2), 32)
    @test s.residual <= 1e-7 && s.divmax < 1e-12
    k = findall(yi -> 0 < yi < 1, y)
    @test maximum(abs.(centreline_u(s, y[k]) .- u256[k])) < 0.01    # 8.1e-3 against their 256 × 256
end

# The shear-thinning fluid's vortex sits nearer the lid's downstream corner, and needs a finer
# grid than the Newtonian one: its centre's distance from Li et al.'s falls from 0.019 on 32 × 32
# cells to 0.0073 on 64 × 64. The shear-thickening one is converged on 32 × 32 to within 0.001 of
# finer grids, and its ψ is Bell & Surana's (Li et al.'s: −0.1152).
@testset "power-law fluids, Re = 100, against Neofytou (2005) and Li et al. (2014)" begin
    dist(v, ref) = hypot(v.x - ref.x, v.y - ref.y)
    thin = [primary_vortex(solve(power_law_cavity(100, 0.5), N)) for N in (32, 64)]
    ref = LI[(100, 0.5)]
    @test dist(thin[2], ref) < 0.009 && dist(thin[1], ref) / dist(thin[2], ref) > 2      # 0.0073; 2.6
    @test abs(thin[2].ψ / ref.ψ - 1) < 0.03                                              # 2.1%
    @test dist(thin[2], NEOFYTOU[(100, 0.5)]) < 0.012                                     # 0.0093
    thick = primary_vortex(solve(power_law_cavity(100, 1.5), 32))
    @test dist(thick, LI[(100, 1.5)]) < 0.003 && dist(thick, NEOFYTOU[(100, 1.5)]) < 0.007  # 0.0013; 0.0055
    @test abs(thick.ψ + 0.117) < 1e-3                                                     # 1.5e-4
end
