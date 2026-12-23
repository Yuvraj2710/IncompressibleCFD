# CI check of the cylinder in a channel, run by test/runtests.jl. To run it alone, set the test
# environment up as in the README's Tests section, then
# julia --project=test examples/cylinder_channel/test.jl. The full study is cylinder_channel.jl.
using Test, IncompressibleCFD
include(joinpath(@__DIR__, "helpers.jl"))

# The helpers against known answers: the fluid's cells, the surface pressure on a quadratic field,
# and the cycle of a known periodic series.
@testset "the helpers" begin
    pb = CylinderInChannel()
    st = IncompressibleCFD.initial_state(MAC2(cells(20)...), pb)
    g, fluid = st.grid, fluid_cells(st)
    # the cells inside the forcing points' fence are not the fluid's: all with their centres in the
    # cylinder, none further than a cell's diagonal out of it
    r(i, j) = hypot((i - 0.5) * g.dx - 0.2, (j - 0.5) * g.dy - 0.2)
    @test all(!fluid[i, j] for i in 1:g.Nx, j in 1:g.Ny if r(i, j) < 0.05)
    @test all(fluid[i, j] for i in 1:g.Nx, j in 1:g.Ny if r(i, j) > 0.05 + hypot(g.dx, g.dy))
    @test count(!, fluid) > count(r(i, j) < 0.05 for i in 1:g.Nx, j in 1:g.Ny)
    # a pressure quadratic in x and linear in y is extrapolated exactly
    p(x, y) = 1 + 2x - 3x^2 + 0.5y
    st.P .= [p((i - 0.5) * g.dx, (j - 0.5) * g.dy) for i in 1:g.Nx, j in 1:g.Ny]
    @test surface_pressure(st, fluid, 0.15, 0.2, -1) ≈ p(0.15, 0.2) rtol = 1e-12
    @test pressure_difference(st, fluid) ≈ p(0.15, 0.2) - p(0.25, 0.2) rtol = 1e-10
    @test_throws ArgumentError surface_pressure(st, fluid, 0.15, 0.2 + g.dy / 2, -1)
    # the cycle of a sine of period 1/3, sampled every 1/1000 with an offset
    t = collect(0:1e-3:2.0)
    cl, cd = 0.3 .+ sin.(6π .* t .+ 1), 3.0 .+ 0.1 .* cos.(12π .* t .+ 0.5)
    c = last_cycle(t, cd, cl)
    @test c.t1 - c.t0 ≈ 1 / 3 rtol = 1e-5
    @test c.St ≈ 0.3 rtol = 1e-5
    @test isapprox(c.cl_max, 1.3, rtol = 1e-6) && isapprox(c.cl_min, -0.7, rtol = 1e-6)
    @test isapprox(c.cd_max, 3.1, rtol = 1e-7) && isapprox(c.cd_min, 2.9, rtol = 1e-7)
    @test sin(6π * c.t1 + 1) ≈ -1 atol = 1e-9
    m = maxima(t, cd, cl)
    @test isapprox(m.cl_max, 1.3, rtol = 1e-6) && isapprox(m.cd_max, 3.1, rtol = 1e-7)
    @test sin(6π * m.t_cl + 1) ≈ 1 atol = 1e-9
    @test cos(12π * m.t_cd + 0.5) ≈ 1 atol = 1e-9
    @test vertex(t, cd, 1) == (t = 0.0, f = cd[1])
end

# Case 1 on D/h = 20 (440 × 82 cells): steady, divergence-free, and C_D, C_L and Δp where this grid
# puts them, 1.4%, 21% and 0.6% above the reference.
@testset "case 1, D/h = 20" begin
    r = run_cylinder(1, 20)
    @test r.s.residual <= 1e-8 && r.s.divmax < 1e-12
    @test 0.010 < r.cd / CASE1.cd - 1 < 0.018                   # observed +1.389%
    @test 0.15 < r.cl / CASE1.cl - 1 < 0.26                     # observed +20.5%
    @test 0.003 < r.dp / CASE1.dp - 1 < 0.010                   # observed +0.63%
end
