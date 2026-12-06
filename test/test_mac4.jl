# MAC4 (src/mac/mac4.jl): fourth-order staggered finite differences with one-sided wall closures.
using Random

@testset "Fornberg weights reproduce the classical stencils" begin
    fd = IncompressibleCFD.fd_weights
    @test fd(0, [-2, -1, 0, 1, 2], 2)[:, 3] .* 12 ≈ [-1, 16, -30, 16, -1]
    @test fd(0, [-1.5, -0.5, 0.5, 1.5], 1)[:, 2] .* 24 ≈ [1, -27, 27, -1]
    @test fd(0, [-1.5, -0.5, 0.5, 1.5], 0)[:, 1] .* 16 ≈ [-1, 9, 9, -1]
    @test fd(1, 0:4, 2)[:, 3] .* 12 ≈ [11, -20, 6, 4, -1]
    @test fd(0.5, 0:3, 1)[:, 2] .* 24 ≈ [-23, 21, 3, -1]
end

# Exact for cubics up to the walls; the second derivatives and the divergence for quartics (its
# five-node closure keeps the pressure fourth order, see mac4.jl).
@testset "MAC4 1D operators are exact for polynomials up to the walls" begin
    N = 12
    F, Cw, C, Fi = collect(0.0:N), [0.0; 0.5:1:N-0.5; N], collect(0.5:1:N-0.5), collect(1.0:N-1)
    o = IncompressibleCFD.mac4_ops()
    for (op, xin, xout, der, deg) in ((o.lapF, F, Fi, 2, 4), (o.lapC, Cw, C, 2, 4), (o.dFC, F, C, 1, 4),
                                      (o.gCF, C, Fi, 1, 3), (o.iFC, F, C, 0, 3), (o.iCF, Cw, Fi, 0, 3),
                                      (o.dCF, Cw, Fi, 1, 3))
        for p in 0:deg
            out = [IncompressibleCFD.apply_at(op, m -> xin[m]^p, k, length(xout), length(xin)) for k in eachindex(xout)]
            exact = [der > p ? 0.0 : prod(p-der+1:p; init = 1) * x^(p - der) for x in xout]
            @test maximum(abs, out .- exact) < 1e-9 * N^p
        end
    end
end

# A velocity with u = 0 on x = 0, 1 and v = 0 on y = 0, 1, with nonzero tangential wall values,
# and a pressure, all of low degree: D, G and the Laplacian must be exact on them.
@testset "MAC4 2D operators are exact for low-degree fields" begin
    d = MAC4(10)
    N, h = d.grid.N, d.grid.h
    uf(x, y) = x * (1 - x) * (1 + 2y - 3y^2 + y^3)
    vf(x, y) = y * (1 - y) * (2 - x + x^2 - x^3)
    pf(x, y) = 1 + x - 2y + x * y - x^3 + 2y^3
    ycw(J) = J == 1 ? 0.0 : J == N + 2 ? 1.0 : (J - 1.5) * h            # wall, cell centres, wall
    U = [uf((i - 1) * h, ycw(J)) for i in 1:N+1, J in 1:N+2]
    V = [vf(ycw(I), (j - 1) * h) for I in 1:N+2, j in 1:N+1]
    P = [pf((i - 0.5) * h, (j - 0.5) * h) for i in 1:N, j in 1:N]
    D = zeros(N, N)
    IncompressibleCFD.divergence4!(D, U, V, d)
    divex(x, y) = (1 - 2x) * (1 + 2y - 3y^2 + y^3) + (1 - 2y) * (2 - x + x^2 - x^3)
    @test maximum(abs, D .- [divex((i - 0.5) * h, (j - 0.5) * h) for i in 1:N, j in 1:N]) < 1e-11
    Lu, Lv = zero(U), zero(V)
    IncompressibleCFD.lap4_u!(Lu, U, d)
    IncompressibleCFD.lap4_v!(Lv, V, d)
    lapu(x, y) = -2 * (1 + 2y - 3y^2 + y^3) + x * (1 - x) * (-6 + 6y)
    lapv(x, y) = y * (1 - y) * (2 - 6x) - 2 * (2 - x + x^2 - x^3)
    @test maximum(abs(Lu[i, j] - lapu(IncompressibleCFD.uface(d.grid, i, j)...)) for i in 2:N, j in 2:N+1) < 1e-9
    @test maximum(abs(Lv[i, j] - lapv(IncompressibleCFD.vface(d.grid, i, j)...)) for i in 2:N+1, j in 2:N) < 1e-9
    Gu, Gv = zero(U), zero(V)
    IncompressibleCFD.add_gradient4!(Gu, Gv, P, d, 1.0)
    @test maximum(abs(Gu[i, j] - (1 + IncompressibleCFD.uface(d.grid, i, j)[2] - 3IncompressibleCFD.uface(d.grid, i, j)[1]^2))
                  for i in 2:N, j in 2:N+1) < 1e-11
    @test maximum(abs(Gv[i, j] - (-2 + IncompressibleCFD.vface(d.grid, i, j)[1] + 6IncompressibleCFD.vface(d.grid, i, j)[2]^2))
                  for i in 2:N+1, j in 2:N) < 1e-11
end

@testset "MAC4 solves invert the operators exactly; the projection is divergence-free" begin
    pb = ManufacturedSolution()
    for N in (16, 64)
        d = MAC4(N)
        ws = IncompressibleCFD.workspace(d, pb, RK3CN())
        rng = Random.MersenneTwister(1)
        for D1 in (ws.pd, ws.fd, ws.cd)               # nearly normal 1D operators
            @test IncompressibleCFD.LinearAlgebra.cond(D1.S) < 2
        end
        # pressure: Φ = (D G)⁻¹ D G φ recovers φ up to its mean
        φ = randn(rng, N, N)
        GU, GV = zeros(N + 1, N + 2), zeros(N + 2, N + 1)
        IncompressibleCFD.add_gradient4!(GU, GV, φ, d, 1.0)
        b = zeros(N, N)
        IncompressibleCFD.divergence4!(b, GU, GV, d)
        Φ = IncompressibleCFD.solve_pressure!(zeros(N, N), b, 1.0, ws)
        @test maximum(abs, Φ .- (φ .- sum(φ) / N^2)) < 1e-10
        # viscous: (I - c L₀)⁻¹ (I - c L₀) δ = δ for both components
        c = 0.37 * d.grid.h^2
        for (δ, lap!, A, B, Λ, T1, T2, I) in
                ((zeros(N + 1, N + 2), IncompressibleCFD.lap4_u!, ws.fd, ws.cd, ws.Λu, ws.Tu1, ws.Tu2, (2:N, 2:N+1)),
                 (zeros(N + 2, N + 1), IncompressibleCFD.lap4_v!, ws.cd, ws.fd, ws.Λv, ws.Tv1, ws.Tv2, (2:N+1, 2:N)))
            δ[I...] .= randn(rng, length.(I)...)
            L = zero(δ)
            lap!(L, δ, d)
            r = δ .- c .* L
            X = zero(δ)
            IncompressibleCFD.add_viscous_solve!(view(X, I...), r[I...], A, B, Λ, c, T1, T2)
            @test maximum(abs, X .- δ) < 1e-11
        end
        # projection of a random velocity
        st = IncompressibleCFD.initial_state(d, pb)
        st.U .= randn(rng, size(st.U)); st.V .= randn(rng, size(st.V))
        IncompressibleCFD.apply_bc!(d, st, pb, 0.0)
        IncompressibleCFD.divergence4!(b, st.U, st.V, d)
        k = argmin(abs.(ws.pd.λ))                     # the discrete divergence theorem: weights w₁ ⊗ w₁
        w1 = ws.pd.Si[k, :] .* sign(sum(ws.pd.Si[k, :]))
        @test abs(w1' * b * w1) < 1e-12 * sum(abs, b) * maximum(w1)^2
        @test all(>(0), w1) && maximum(abs, w1[6:N-5] ./ w1[N÷2] .- 1) < 1e-3   # positive, uniform inside
        div0 = maximum(abs, b)
        IncompressibleCFD.project!(d, ws, st, 1e-3, pb, 0.0)
        @test IncompressibleCFD.max_divergence(d, ws, st) < 1e-12 * div0
    end
end

@testset "MAC4 implicit viscous step honours the wall values" begin
    N = 16
    d = MAC4(N)
    pb = LidDrivenCavity(Re = 100.0, ulid = 0.7)
    ws = IncompressibleCFD.workspace(d, pb, RK3CN())
    st = IncompressibleCFD.initial_state(d, pb)
    rng = Random.MersenneTwister(2)
    st.U[2:N, 2:N+1] .= randn(rng, N - 1, N); st.V[2:N+1, 2:N] .= randn(rng, N, N - 1)
    r = deepcopy(st)
    c = 0.3 * d.grid.h^2
    IncompressibleCFD.implicit_viscous!(d, ws, st, c, pb, 0.0)
    Lu, Lv = zero(st.U), zero(st.V)                   # (I - c L) u = r, L with the lid at 0.7
    IncompressibleCFD.lap4_u!(Lu, st.U, d)
    IncompressibleCFD.lap4_v!(Lv, st.V, d)
    @test maximum(abs, (st.U .- c .* Lu .- r.U)[2:N, 2:N+1]) < 1e-12
    @test maximum(abs, (st.V .- c .* Lv .- r.V)[2:N+1, 2:N]) < 1e-12
    @test all(==(0.7), st.U[2:N, N+2])
end

@testset "MAC4 is fourth order against the manufactured solution" begin
    pb = ManufacturedSolution(Re = 10.0, generic = true)            # no symmetry about the walls
    r = mms_convergence(n -> MAC4(n), (16, 32); pb)
    @test r.order_u[1] > 3.7
    @test r.order_p[1] > 3.7
    @test r.eu[end] < 1e-3
end

# RK3 covers the explicit pressure update and RK3CN the implicit viscous solve; AB2 and Euler share
# RK3's path through MAC4 (validation/mms.jl measures all four). With the lid ramped up, boundary
# data taken at the wrong substep time would drop the order to 1.
@testset "time schemes keep their order on MAC4" begin
    for (ts, p) in ((RK3(), 3), (RK3CN(), 2))
        r = mms_temporal_order(MAC4(16), ts)
        @test abs(r.order[end] - p) < 0.15
    end
    pb = LidDrivenCavity(Re = 100.0, tramp = 0.2)
    run(ts, n) = simulate(pb, MAC4(16), ts; dt = 0.4 / n, tend = 0.4).state.U
    for (ts, p) in ((RK3(), 3), (RK3CN(), 2))     # 3.03 and 2.02 observed
        ref = run(ts, 1600)
        @test abs(log2(maximum(abs, run(ts, 100) .- ref) / maximum(abs, run(ts, 200) .- ref)) - p) < 0.2
    end
end

@testset "MAC4 default steps and pressure update" begin
    pb = LidDrivenCavity(Re = 100.0)
    for ts in (AB2(), RK3(), RK3CN())                 # MAC2's central steps times 0.6 (mac4.jl)
        @test IncompressibleCFD.stable_dt(MAC4(32), pb, ts) ≈ 0.6 * IncompressibleCFD.stable_dt(MAC2(32), pb, ts)
    end
    d = MAC4(8)
    ws = IncompressibleCFD.workspace(d, pb, RK3CN())
    st = IncompressibleCFD.initial_state(d, pb)
    rng = Random.MersenneTwister(3)
    ws.Φ .= randn(rng, 8, 8); ws.div .= randn(rng, 8, 8); st.P .= randn(rng, 8, 8)
    P0 = copy(st.P)
    IncompressibleCFD.update_pressure!(d, ws, st, 0.02)        # p += φ - (ν/2) div(u*), the mean of div removed
    @test st.P ≈ P0 .+ ws.Φ .- 0.01 .* (ws.div .- sum(ws.div) / 64)
end

@testset "MAC4 cavity: steady state, mirror image for a reversed lid" begin
    N = 32
    a = simulate(LidDrivenCavity(Re = 100.0), MAC4(N), RK3CN(); tol = 1e-8)
    @test a.residual <= 1e-8 && a.divmax < 1e-10
    b = simulate(LidDrivenCavity(Re = 100.0, ulid = -1.0), MAC4(N), RK3CN(); tol = 1e-8)
    @test maximum(abs, b.state.U[2:N, 2:N+1] .+ reverse(a.state.U[2:N, 2:N+1], dims = 1)) < 1e-10
    @test maximum(abs, b.state.V[2:N+1, 2:N] .- reverse(a.state.V[2:N+1, 2:N], dims = 1)) < 1e-10
end

# Against Botella & Peyret at Re = 1000 (validation/botella_peyret.jl runs N = 32-128): at N = 48
# MAC4's centreline errors are 7.0e-3 (u) and 6.9e-3 (v), comparable to MAC2's at N = 128.
@testset "MAC4 cavity at Re = 1000 against Botella & Peyret" begin
    function reference(name)
        rows = [parse.(Float64, split(l, ',')) for l in readlines(joinpath(@__DIR__, "..", "validation", "data", name))[2:end]]
        return first.(rows), last.(rows)
    end
    function interp3(xs, ys, x)                       # cubic through the four nearest samples
        k = clamp(searchsortedlast(xs, x) - 1, 1, length(xs) - 3)
        return sum(ys[i] * prod((x - xs[j]) / (xs[i] - xs[j]) for j in k:k+3 if j != i) for i in k:k+3)
    end
    (yb, ub), (xb, vb) = reference("botella_re1000_u.csv"), reference("botella_re1000_v.csv")
    s = simulate(LidDrivenCavity(Re = 1000.0), MAC4(48), RK3CN(); tol = 1e-5)
    @test s.residual <= 1e-5
    @test maximum(abs(interp3([0.0; s.yu; 1.0], [0.0; s.u_cl; 1.0], y) - u) for (y, u) in zip(yb, ub)) < 9e-3
    @test maximum(abs(interp3([0.0; s.xv; 1.0], [0.0; s.v_cl; 0.0], x) - v) for (x, v) in zip(xb, vb)) < 9e-3
end
