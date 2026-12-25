# CI check of the large-eddy simulations of the channel, run by test/runtests.jl. To run it alone,
# set the test environment up as in the README's Tests section, then
# julia --project=test examples/les_channel/test.jl. The full study is les_channel.jl.
using Test
include(joinpath(@__DIR__, "helpers.jl"))

@testset "the DNS data" begin
    ref = dns_profiles()
    @test length(ref.yd) == length(ref.yp) == length(ref.U) == length(ref.k) == 24
    @test issorted(ref.yp) && ref.yd[end] == 1
    @test ref.yp[end] ≈ DNS_RE_TAU rtol = 1e-5
    @test ref.U[1] ≈ ref.yp[1] rtol = 0.01                                   # u⁺ = y⁺ in the viscous sublayer
    @test dns_at(ref, ref.U, ref.yp[7]) ≈ ref.U[7]
end

@testset "the statistics" begin
    pb = channel(nothing)
    d = grid(8, 16, 6)
    st = ICFD.initial_state(d, pb)
    g, ν = st.grid, ICFD.viscosity(pb)
    y = heights(g)
    @test all(j -> y[j] + y[17-j] ≈ 2, 1:16)                                # symmetric about the centreline
    @test 0.55 < heights(ICFD.grid3(grid(32, 48, 32), pb))[1] * DNS_RE_TAU < 0.65  # the study's first centres at y⁺ = 0.6
    # the laminar profile u = y(2 - y)/(2ν), whose wall stress is 1, from its first centre's value
    # (2 - y₁)/2 exactly as it is quadratic; and a uniform u, whose bulk velocity is itself
    st.U .= [(η = ICFD.cell_at(g.yaxis, j); η * (2 - η) / 2ν) for i in 1:g.Nx+1, j in 1:g.Ny+2, k in 1:g.Nz+2]
    @test bulk_and_wall_stress(st, ν)[2] ≈ 1 - y[1] / 2 rtol = 1e-12
    st.U .= 3.0
    @test bulk_and_wall_stress(st, ν)[1] ≈ 3 rtol = 1e-12
    # u = U0(y) + a sin(βz) and w = b cos(αx): the means and fluctuations of each plane, folded
    α, β, a, b = 2π / g.Lx, 4π / g.Lz, 0.7, 0.4
    U0(y) = 5 + y * (2 - y)
    st.U .= [U0(ICFD.cell_at(g.yaxis, j)) + a * sin(β * ICFD.cell_at(g.zaxis, k)) for i in 1:g.Nx+1, j in 1:g.Ny+2, k in 1:g.Nz+2]
    st.V .= 0
    st.W .= [b * cos(α * ICFD.cell_at(g.xaxis, i)) for i in 1:g.Nx+2, j in 1:g.Ny+2, k in 1:g.Nz+1]
    s = sample!(sample!(Statistics(16), st), st)
    p = profiles(s, y)
    @test s.n == 2 && p.y == y[1:8]
    @test maximum(abs, p.U .- U0.(y[1:8])) < 1e-12
    @test all(≈(a / sqrt(2)), p.up) && all(≈(b / sqrt(2)), p.wp) && all(==(0), p.vp)
    @test all(≈((a^2 + b^2) / 4), p.k) && maximum(abs, p.uv) < 1e-12
    @test centreline([0.5, 0.8, 0.9], [0.0, 3.0, 6.0]) ≈ 7                 # 7 - 100(1 - y)²
end

@testset "short runs" begin
    for model in (WALE(), DynamicSmagorinsky(average = (:x, :z)))
        pb = channel(model)
        s = Statistics(24)
        r = simulate(pb, grid(16, 24, 8), RK3CN(); tend = 0.2, dt = 0.005, callback = gatherer(s, ICFD.viscosity(pb), 0.0975, 5))
        p = profiles(s, heights(r.state.grid))
        @test length(s.series) == 8 && s.n == 5 && r.divmax < 1e-10
        @test all(isfinite, p.U) && all(>(0), p.U) && all(isfinite, p.k)
        @test all(((t, ub, τ),) -> 15 < ub < 16 && 0 < τ < 5, s.series)
    end
end
