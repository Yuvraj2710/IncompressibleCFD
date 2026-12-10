# CI check of the 8:1 cavity, run by test/runtests.jl. To run it alone, set the test environment up
# as in the README's Tests section, then julia --project=test examples/tall_cavity/test.jl. The
# full study is christon.jl.
using Test, IncompressibleCFD
include(joinpath(@__DIR__, "helpers.jl"))

@testset "the oscillation helper" begin
    t = collect(0:0.01:100)
    f = 0.3 .+ 0.1 .* sin.(2π .* t ./ 3.4)
    o = oscillation(t, f, eachindex(t))
    @test isapprox(o.period, 3.4, rtol = 1e-5) && isapprox(o.mean, 0.3, atol = 1e-5)
    @test isapprox(o.amplitude, 0.2, rtol = 1e-4) && o.periods >= 28
    # a history that does not oscillate has no period
    @test isnan(oscillation(t, t, eachindex(t)).period)
    # an oscillation decaying as exp(−0.01 t), and one that neither grows nor decays
    damped = 0.3 .+ 0.1 .* exp.(-0.01 .* t) .* sin.(2π .* t ./ 3.4)
    @test isapprox(growth(t, damped, eachindex(t)).rate, -0.01, rtol = 1e-2)
    @test abs(growth(t, f, eachindex(t)).rate) < 1e-6
end

# The largest |u| + |v| at the cell centres.
speed(st) = maximum(abs(st.U[i, j+1] + st.U[i+1, j+1]) + abs(st.V[i+1, j] + st.V[i+1, j+1])
                    for i in 1:st.grid.Nx, j in 1:st.grid.Ny) / 2

# The first 20 time units on 16 × 128 cells (a few seconds), from rest as the layers on the walls
# start: the flow stays within its velocity scale (|u| + |v| peaks at 1.31, the scale being 1.4),
# keeps its centro-symmetry, and carries no net flow through any column (ψ vanishes on the ceiling
# as on the floor).
@testset "16 × 128 cells to t = 20" begin
    peak = Ref(0.0)
    s = simulate(tall_cavity(), MAC2(16, 128), RK3CN(); tend = 20.0,
                 callback = (st, t, it) -> (peak[] = max(peak[], speed(st))))
    st, g = s.state, s.state.grid
    p = probe(st)
    @test s.divmax < 1e-12
    @test peak[] < 1.1 * IncompressibleCFD.velocity_scale(tall_cavity())
    @test abs(p.ε12) < 1e-12
    @test maximum(abs(ψ_vertex(st.U, g.dy, i, g.Ny + 1)) for i in 1:g.Nx+1) < 1e-12
    @test p.u1 > 0 && p.θ1 > 0 && p.ψ1 < 0 && p.nu > 1
end
