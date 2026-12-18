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

# The DGSEM's probe on known fields, exact for polynomials of its degrees: u = xy and v = −y²/2,
# divergence-free, with ψ = xy²/2 and ω = −x; θ = 1/2 − x, whose skewness is zero and whose
# Nusselt number is 1; and the pressure x − y², of degree p − 1, ΔP₁₄ being x₁ − x₄. Over the
# cavity, ∫ u·u dA = 8³/9 + 8⁵/20 and ∫ ω² dA = 8/3.
@testset "the DGSEM's probe on known fields" begin
    pb, d = tall_cavity(), DGSEM(2, 16, 4)
    st = ICFD.initial_state(d, pb)
    m = st.mesh
    st.U .= [x * y for x in m.x.x, y in m.y.x]
    st.V .= [-y^2 / 2 for x in m.x.x, y in m.y.x]
    st.C.T .= [0.5 - x for x in m.x.x, y in m.y.x]
    st.P .= [x - y^2 for x in m.x.xp, y in m.y.xp]
    ICFD.apply_scalar_bc!(d, ICFD.workspace(d, pb, RK3CN()), st, pb, 0.0)
    q = probe(st)
    (x1, y1), x4 = POINTS[1], POINTS[4][1]
    exact = (u1 = x1 * y1, v1 = -y1^2 / 2, θ1 = 0.5 - x1, ψ1 = x1 * y1^2 / 2, ω1 = -x1, ε12 = 0.0, ΔP14 = x1 - x4, nu = 1.0,
             û = sqrt((8^3 / 9 + 8^5 / 20) / 16), ω̂ = sqrt(8 / 3 / 16))
    @test all(isapprox(getfield(q, k), getfield(exact, k); atol = 1e-12) for k in keys(exact))
end

# The largest |u| + |v| at the DGSEM's nodes, and the flux of the mean velocity through each face
# between elements, across the cavity: u through the vertical ones, v through the horizontal ones.
dg_speed(st) = maximum(abs.(st.U) .+ abs.(st.V))
function dg_face_fluxes(st)
    m = st.mesh
    Fu, Fv = st.U * m.y.ω, st.V' * m.x.ω
    return [[(Fu[e * m.x.n] + Fu[e * m.x.n + 1]) / 2 for e in 1:m.x.K-1]; [(Fv[e * m.y.n] + Fv[e * m.y.n + 1]) / 2 for e in 1:m.y.K-1]]
end

# The same first 20 time units on the DGSEM, 2 × 16 elements of degree 4 (a second or two): the
# flow within its velocity scale, centro-symmetric to rounding, no net flow through any face
# between elements (the cavity is closed), and the probe's signs.
@testset "the DGSEM, 2 × 16 elements of degree 4, to t = 20" begin
    peak = Ref(0.0)
    s = simulate(tall_cavity(), DGSEM(2, 16, 4), RK3CN(); tend = 20.0,
                 callback = (st, t, it) -> (peak[] = max(peak[], dg_speed(st))))
    p = probe(s.state)
    @test s.divmax < 1e-12
    @test peak[] < 1.1 * IncompressibleCFD.velocity_scale(tall_cavity())
    @test abs(p.ε12) < 1e-12
    @test maximum(abs, dg_face_fluxes(s.state)) < 1e-12
    @test p.u1 > 0 && p.θ1 > 0 && p.ψ1 < 0 && p.nu > 1
end
