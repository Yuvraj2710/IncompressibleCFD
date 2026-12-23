# CI check of the rising bubbles, run by test/runtests.jl. To run it alone, set the test environment
# up as in the README's Tests section, then julia --project=test examples/rising_bubble/test.jl. The
# full study is rising_bubble.jl, which downloads the benchmark's data; this check needs none.
using Test
include(joinpath(@__DIR__, "helpers.jl"))

@testset "the helpers" begin
    files = data_files()
    @test length(files) == 6 && allunique(f.file for f in files) && allunique(f.url for f in files)
    @test any(f -> endswith(f.url, "/c2g1l8.txt"), files) && !has_data(mktempdir())
    # numbers only, five to a line
    path = joinpath(mktempdir(), "c1g1l7.txt")
    write(path, "# time area circularity yc vc\n0.0 0.19 1.0 0.5 0.0\n0.5 0.19 0.95 0.6 0.2\nnan nan\n1.0 0.19 0.9 0.7 0.25\n" *
                "2.0 0.19 0.92 0.9 0.2\n3.0 0.19 0.93 1.1 0.21\n")
    s = read_series(path)
    @test s.t == [0.0, 0.5, 1.0, 2.0, 3.0] && s.vc == [0.0, 0.2, 0.25, 0.2, 0.21]
    b = benchmark(s; second_peak = true)
    @test (b.c_min, b.t_c, b.v1, b.t_v1, b.v2, b.t_v2, b.yc) == (0.9, 1.0, 0.25, 1.0, 0.21, 3.0, 1.1)
    # a circle of radius 0.25, the profile across it ε = 2h wide, on 32 × 64 cells
    N, h = 32, 1 / 32
    φ = [-tanh((0.25 - hypot((i - 1.5)h - 0.5, (j - 1.5)h - 0.5)) / (sqrt(2) * 2h)) for i in 1:N+2, j in 1:2N+2]
    P, A = contour(φ, N)
    @test P ≈ 2π * 0.25 rtol = 2e-3
    @test A ≈ π * 0.25^2 rtol = 5e-3
    # the same circle as a volume fraction, at rest, and one moved off the grid's nodes, whose
    # perimeter the PLIC segments give within 0.3%: centred at a node, the circle runs nearly along
    # a cell's side in the 8 cells next to the ends of its axes, where they fall short (helpers.jl)
    pb = RisingBubble(case = 1, vof = true)
    st = IncompressibleCFD.initial_state(MAC2(N, 2N), pb)
    q = vof_quantities(st, pb, N)
    @test q.yc ≈ 0.5 && q.vc == 0 && 1.02 < q.circ < 1.035
    IncompressibleCFD.initial_fractions!(st.C.c, st.grid, IncompressibleCFD.Disk(0.5 + 0.3h, 0.5 + 0.7h, 0.25, false))
    q = vof_quantities(st, pb, N)
    @test isapprox(q.yc, 0.5 + 0.7h; rtol = 1e-4)
    @test q.circ ≈ 1 rtol = 3e-3
    # the same circle as a level set, whose volume ∫ (1 - ψ) exceeds the circle's area by the
    # profile's π³ε²/3, 5.1% here, raising the circularity to 1.026 (the 0.5-contour's segments fall
    # short of the circle's perimeter by 0.1%)
    pb = RisingBubble(case = 1, level_set = true)
    st = IncompressibleCFD.initial_state(MAC2(N, 2N), pb)
    q = vof_quantities(st, pb, N, :ψ)
    @test isapprox(q.yc, 0.5; atol = 1e-5) && q.vc == 0 && 1.025 < q.circ < 1.028
end

# Both cases on 64 × 128 cells from rest to t = 3 (a few seconds each), against TP2D's finest
# mesh (rising_bubble.jl's table): case 1 has its peak rise velocity within 15% of 0.2417 (observed
# 11% below), its centre of mass at t = 3 within 7% of 1.0813 (5.3% below) and its least
# circularity within 5% of 0.9012 (3.7% above); case 2, densities 1000:1, its first peak within 5% of
# 0.2524 (2.8% below) and its centre of mass within 6% of 1.1380 (4.3% below).
@testset "the bubbles on 64 × 128 cells" begin
    b1 = benchmark(run_bubble(1, 64).series)
    @test abs(b1.v1 / 0.2417 - 1) < 0.15
    @test abs(b1.yc / 1.0813 - 1) < 0.07
    @test abs(b1.c_min / 0.9012 - 1) < 0.05
    b2 = benchmark(run_bubble(2, 64).series)
    @test abs(b2.v1 / 0.2524 - 1) < 0.05
    @test abs(b2.yc / 1.1380 - 1) < 0.06
end

# The same with a volume fraction (about ten seconds each), nearer TP2D's: case 1 has its peak rise
# velocity within 1% of 0.2417 (observed 0.33% above), its centre of mass at t = 3 within 0.5% of
# 1.0813 (0.23% above) and its least circularity within 0.5% of 0.9012 (0.20% below); case 2 its
# first peak within 2% of 0.2524 (0.95% below) and its centre of mass within 1% of 1.1380 (0.30%
# above).
@testset "the bubbles as a volume fraction on 64 × 128 cells" begin
    b1 = benchmark(run_bubble(1, 64; vof = true).series)
    @test abs(b1.v1 / 0.2417 - 1) < 0.01
    @test abs(b1.yc / 1.0813 - 1) < 0.005
    @test abs(b1.c_min / 0.9012 - 1) < 0.005
    b2 = benchmark(run_bubble(2, 64; vof = true).series)
    @test abs(b2.v1 / 0.2524 - 1) < 0.02
    @test abs(b2.yc / 1.1380 - 1) < 0.01
end

# The same with a conservative level set (about ten seconds each): case 1 has its peak rise velocity
# within 3% of 0.2417 (observed 2.2% below), its centre of mass at t = 3 within 1.5% of 1.0813
# (0.89% below) and its least circularity within 1.5% of 0.9012 (1.0% below); case 2 its first peak
# within 8% of 0.2524 (6.8% below) and its centre of mass within 9% of 1.1380 (8.1% below).
@testset "the bubbles as a level set on 64 × 128 cells" begin
    b1 = benchmark(run_bubble(1, 64; level_set = true).series)
    @test abs(b1.v1 / 0.2417 - 1) < 0.03
    @test abs(b1.yc / 1.0813 - 1) < 0.015
    @test abs(b1.c_min / 0.9012 - 1) < 0.015
    b2 = benchmark(run_bubble(2, 64; level_set = true).series)
    @test abs(b2.v1 / 0.2524 - 1) < 0.08
    @test abs(b2.yc / 1.1380 - 1) < 0.09
end
