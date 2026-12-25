# CI check of the cubic cavity at Re = 12 000, run by test/runtests.jl. To run it alone, set the
# test environment up as in the README's Tests section, then
# julia --project=test examples/cubic_cavity/test.jl. The full study is cubic_cavity.jl.
using Test
include(joinpath(@__DIR__, "helpers.jl"))

@testset "the energies" begin
    @test all(r -> 0 < r.κ < r.K, REFERENCE)
    # u = (a sin πx sin πy sin πz, 0, 0), whose energy is (1/2)(a²/8) on the unit cube, eight times
    # that in h³: at second order at least on clustered cells
    a = 0.6
    err = map((16, 32)) do N
        st = ICFD.initial_state(cells(N, 1.2), cavity(WALE()))
        g = st.grid
        st.U .= [a * sinpi(ICFD.face_at(g.xaxis, i)) * sinpi(ICFD.cell_at(g.yaxis, j)) * sinpi(ICFD.cell_at(g.zaxis, k))
                 for i in 1:N+1, j in 1:N+2, k in 1:N+2]
        abs(kinetic_energy(st.U, st.V, st.W, g) - a^2 / 2)
    end
    @test err[2] < 1e-6 * a^2 && err[1] / err[2] > 3.5
    # the time averages over whole blocks: a velocity of two magnitudes, in turn
    st = ICFD.initial_state(cells(8, 1.2), cavity(WALE()))
    g = st.grid
    shape = [sinpi(ICFD.face_at(g.xaxis, i)) * sinpi(ICFD.cell_at(g.yaxis, j)) for i in 1:9, j in 1:10, k in 1:10]
    e = Energies(1.0)
    cb = gatherer(e, 1)
    for (n, t) in enumerate(0.05:0.1:1.95)                                     # 10 samples a block of h/U₀
        st.U .= (t < 1 ? 1.0 : isodd(n) ? 2.0 : 4.0) .* shape
        cb(st, t * H, n)
    end
    E1 = kinetic_energy(shape, st.V, st.W, g)
    @test e.n == [10, 10] && length(e.series) == 20 && e.series[end][1] ≈ 1.95
    late = averages(e, g, 1.0)
    @test late.K ≈ 10 * E1 && late.Kmean ≈ 9 * E1 && late.κ ≈ E1 && late.samples == 10   # u = 3 ± 1 times the shape
    all_ = averages(e, g, 0.0)
    @test all_.K ≈ 5.5 * E1 && all_.Kmean ≈ 4 * E1 && all_.samples == 20                 # u = 3 ± 1, or 1
    @test_throws ArgumentError averages(e, g, 0.5)
end

@testset "a short run" begin
    e = Energies(0.05)
    r = simulate(cavity(DynamicSmagorinsky()), cells(12, 2.0), RK3CN(); tend = 0.1, dt = 0.008, callback = gatherer(e, 2))
    @test r.divmax < 1e-10 && length(e.series) == 6
    K = last.(e.series)
    @test all(isfinite, K) && issorted(K) && K[1] > 0                         # the lid drags the fluid along
    a = averages(e, r.state.grid, 0.1)
    @test 0 < a.Kmean <= a.K && a.κ >= 0
end
