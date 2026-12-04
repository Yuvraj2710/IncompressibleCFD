@testset "lid-driven cavity, Re = 100, N = 32" begin
    s = solve_cavity(N = 32, Re = 100.0, tol = 1e-6)
    @test s.residual <= 1e-6                  # reached steady state
    @test s.divmax < 1e-6                     # projection works
    @test 0.7 < s.u_cl[end] < 1.0             # near-lid velocity
    @test -0.3 < minimum(s.u_cl) < -0.15      # return flow; loose bounds, tighten after Ghia check
end

@testset "a lid moving the other way gives the mirror-image flow" begin
    N = 16
    p = solve_cavity(N = N, Re = 100.0, ulid = 1.0, tol = 1e-8)
    m = solve_cavity(N = N, Re = 100.0, ulid = -1.0, tol = 1e-8)
    @test m.dt == p.dt > 0
    # x -> 1 - x maps u-face i to N + 2 - i and v-cell i to N + 3 - i; u changes sign, v does not.
    @test maximum(abs, m.fields.U[2:N, 2:N+1] .+ reverse(p.fields.U[2:N, 2:N+1], dims = 1)) < 1e-10
    @test maximum(abs, m.fields.V[2:N+1, 2:N] .- reverse(p.fields.V[2:N+1, 2:N], dims = 1)) < 1e-10
end

@testset "FFT and CG pressure solvers agree on the cavity" begin
    a = solve_cavity(N = 32, Re = 100.0, tol = 1e-7, psolver = :fft)
    b = solve_cavity(N = 32, Re = 100.0, tol = 1e-7, psolver = :cg)
    @test maximum(abs, a.u_cl .- b.u_cl) < 1e-5   # same steady state, independent solvers
    @test maximum(abs, a.v_cl .- b.v_cl) < 1e-5
    @test a.divmax < 1e-8                         # direct projection drives divergence to round-off
end