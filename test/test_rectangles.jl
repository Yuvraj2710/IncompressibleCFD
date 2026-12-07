# MAC2 on rectangles: a problem on [0, Lx] x [0, Ly] (domain(pb)) with Nx x Ny cells of Δx by Δy.
using Random

# Random interior velocity on the grid g, with the wall conditions of apply_bc! (walls at rest).
function random_velocity(g::Grid, rng)
    U = zeros(g.Nx + 1, g.Ny + 2); V = zeros(g.Nx + 2, g.Ny + 1)
    U[2:g.Nx, 2:g.Ny+1] .= randn(rng, g.Nx - 1, g.Ny)
    V[2:g.Nx+1, 2:g.Ny] .= randn(rng, g.Nx, g.Ny - 1)
    IncompressibleCFD.apply_bc!(U, V, g, walls(), 0.0)
    return U, V
end

const RECTANGLES = ((12, 8, 1.0, 1.0), (10, 6, 2.0, 0.7), (6, 14, 0.5, 1.5))   # (Nx, Ny, Lx, Ly), Δx ≠ Δy

@testset "the grid of a MAC2 run comes from the problem's domain" begin
    pb = ManufacturedSolution(Lx = 2.0, Ly = 0.6, generic = true)
    d = MAC2(10, 6)
    st = IncompressibleCFD.initial_state(d, pb)
    g = st.grid
    @test g == IncompressibleCFD.grid(d, pb) == Grid(10, 6, 2.0, 0.6)
    @test g.dx ≈ 0.2 && g.dy ≈ 0.1
    @test size(st.U) == (11, 8) && size(st.V) == (12, 7) && size(st.P) == (10, 6)
    @test MAC2(8).Nx == MAC2(8).Ny == 8
    k = MAC2(16; scheme = VanLeer(), psolver = :cg)                 # the README's form
    @test (k.Nx, k.Ny, k.scheme, k.psolver) == (16, 16, VanLeer(), :cg)
    for (Nx, Ny) in ((10, 7), (7, 10), (0, 4), (4, -2))              # even counts (centrelines), positive
        @test_throws ArgumentError MAC2(Nx, Ny)
    end
    for (Lx, Ly) in ((0.0, 1.0), (1.0, 0.0), (-1.0, 1.0), (Inf, 1.0), (1.0, NaN))
        @test_throws ArgumentError Grid(8, 8, Lx, Ly)
    end
    # Re of the cavity is based on the unit of length, whatever the cavity's size
    @test IncompressibleCFD.viscosity(LidDrivenCavity(Re = 100.0, ulid = 2.0, Lx = 3.0, Ly = 0.5)) == 0.02
end

# Halving both lengths halves the cells, so the convective limit of the default step halves and the
# viscous one is quartered; a step computed on the unit square would not change.
@testset "the default step comes from the problem's domain" begin
    d = MAC2(16)
    dt(pb, ts) = IncompressibleCFD.stable_dt(d, pb, ts)
    @test dt(LidDrivenCavity(Lx = 0.5, Ly = 0.5), RK3CN()) ≈ dt(LidDrivenCavity(), RK3CN()) / 2
    @test dt(LidDrivenCavity(Re = 10.0, Lx = 0.5, Ly = 0.5), AB2()) ≈ dt(LidDrivenCavity(Re = 10.0), AB2()) / 4
end

# Each loop over faces must cover the interior exactly: the exact initial state has zero error only
# if every interior face was set, and the forcing must reach every interior face and nothing else.
@testset "MAC2 plumbing on rectangles: state, forcing, errors, centrelines" begin
    pb = ManufacturedSolution(Lx = 2.0, Ly = 0.6, generic = true)
    d = MAC2(10, 6)
    st = IncompressibleCFD.initial_state(d, pb)
    g = st.grid
    @test IncompressibleCFD.velocity_error(d, st, pb, 0.0) == 0
    st.P .= [IncompressibleCFD.exact_solution(pb, (i - 0.5) * g.dx, (j - 0.5) * g.dy, 0.0)[3] for i in 1:10, j in 1:6] .+ 3
    @test IncompressibleCFD.pressure_error(d, st, pb, 0.0) < 1e-14     # the mean is irrelevant
    F = map(zero, IncompressibleCFD.velocity(st))
    IncompressibleCFD.add_forcing!(F, d, nothing, pb, 0.2)
    @test count(!iszero, F[1]) == count(!iszero, F[1][2:10, 2:7]) == 9 * 6
    @test count(!iszero, F[2]) == count(!iszero, F[2][2:11, 2:6]) == 10 * 5
    @test F[1][3, 4] == IncompressibleCFD.forcing(pb, 2 * g.dx, 2.5 * g.dy, 0.2)[1]
    c = IncompressibleCFD.centerlines(d, st)                           # u along x = 1, v along y = 0.3
    @test c.yu ≈ ((1:6) .- 0.5) .* g.dy && c.xv ≈ ((1:10) .- 0.5) .* g.dx
    @test c.u_cl ≈ [IncompressibleCFD.exact_solution(pb, 1.0, y, 0.0)[1] for y in c.yu]
    @test c.v_cl ≈ [IncompressibleCFD.exact_solution(pb, x, 0.3, 0.0)[2] for x in c.xv]
end

# The diagnostics must read every interior face and cell, on the state's own grid: an error put on
# any one face or cell has to show in full.
@testset "MAC2 diagnostics on rectangles see every face and cell" begin
    pb = ManufacturedSolution(Lx = 2.0, Ly = 0.6, generic = true)
    d = MAC2(10, 6)
    st = IncompressibleCFD.initial_state(d, pb)
    g = st.grid
    faces = ((st.U, CartesianIndices((2:10, 2:7)), g.dx), (st.V, CartesianIndices((2:11, 2:6)), g.dy))
    errs = Float64[]
    for (A, idx, _) in faces, I in idx
        a = A[I]; A[I] = a + 0.25
        push!(errs, IncompressibleCFD.velocity_error(d, st, pb, 0.0))
        A[I] = a
    end
    @test length(errs) == 9 * 6 + 10 * 5 && all(≈(0.25), errs)
    st.P .= [IncompressibleCFD.exact_solution(pb, (i - 0.5) * g.dx, (j - 0.5) * g.dy, 0.0)[3] for i in 1:10, j in 1:6]
    perrs = Float64[]
    for I in CartesianIndices(st.P)                                  # the mean moves by 0.5 / 60
        p = st.P[I]; st.P[I] = p + 0.5
        push!(perrs, IncompressibleCFD.pressure_error(d, st, pb, 0.0))
        st.P[I] = p
    end
    @test all(≈(0.5 * (1 - 1 / 60)), perrs)
    st.U .= 0; st.V .= 0                                             # one face of 0.5: |div| = 0.5 / Δ
    ws = IncompressibleCFD.workspace(d, pb, AB2())
    divs = Float64[]
    for (A, idx, h) in faces, I in idx
        A[I] = 0.5
        push!(divs, IncompressibleCFD.max_divergence(d, ws, st) * h / 0.5)
        A[I] = 0.0
    end
    @test all(≈(1), divs)
    # a state on another domain is refused rather than compared at the wrong points
    @test_throws ErrorException IncompressibleCFD.velocity_error(d, IncompressibleCFD.initial_state(d, ManufacturedSolution()), pb, 0.0)
end

# velocity_scale sets the default step: it must be the largest velocity, which on a rectangle lies
# across the shorter side.
@testset "the manufactured solution's velocity scale is its largest velocity" begin
    for generic in (false, true), (Lx, Ly) in ((1.0, 1.0), (2.0, 0.5), (0.7, 1.3))
        pb = ManufacturedSolution(Lx = Lx, Ly = Ly, A = -1.7, generic = generic)
        umax = maximum(maximum(abs, IncompressibleCFD.exact_solution(pb, x, y, 0.0)[1:2])
                       for x in range(0, Lx, length = 201), y in range(0, Ly, length = 201))
        @test umax <= (1 + 1e-12) * IncompressibleCFD.velocity_scale(pb) <= 1.001 * umax
    end
end

@testset "the direct solvers invert their operators on rectangles" begin
    for (Nx, Ny, Lx, Ly) in RECTANGLES
        g = Grid(Nx, Ny, Lx, Ly)
        rng = MersenneTwister(Nx + Ny)
        P0 = randn(rng, Nx, Ny)
        P0 .-= sum(P0) / length(P0)
        b = similar(P0)
        IncompressibleCFD.neglap!(b, P0, g)
        Φ = zeros(Nx, Ny)
        IncompressibleCFD.solve_poisson!(Φ, -b, IncompressibleCFD.FFTSolver(g, walls()).fd)   # lap = -neglap
        @test maximum(abs, Φ .- P0) < 1e-12
        ws = IncompressibleCFD.PressureWS(g)
        ws.b .= b
        P = zeros(Nx, Ny)
        IncompressibleCFD.cg!(P, ws, g; tol = 1e-13, maxit = 10_000)
        @test maximum(abs, P .- P0) < 1e-9
        for (c, ulid) in ((0.013, 1.0), (5.0, -0.4))                    # moderate and very stiff c
            U, V = random_velocity(g, rng)
            IncompressibleCFD.apply_bc!(U, V, g, walls(ulid), 0.0)
            Lu, Lv = zero(U), zero(V)
            IncompressibleCFD.laplacian!(Lu, Lv, U, V, g)
            W, X = U .- c .* Lu, V .- c .* Lv                            # (I - cL)u, lid ghost included
            IncompressibleCFD.helmholtz!(W, X, IncompressibleCFD.Helmholtz(g, walls()), g, c, walls(ulid), 0.0)
            @test maximum(abs, W[2:Nx, 2:Ny+1] .- U[2:Nx, 2:Ny+1]) < 1e-12
            @test maximum(abs, X[2:Nx+1, 2:Ny] .- V[2:Nx+1, 2:Ny]) < 1e-12
        end
    end
end

# Exchanging x and y maps U and V on the Nx x Ny grid of Lx x Ly to Vᵀ and Uᵀ on the Ny x Nx grid
# of Ly x Lx, ghost layers included, and P to Pᵀ. Every operator must commute with the exchange, so a
# Δx where a Δy belongs, or an Nx where an Ny belongs, breaks it. Walls at rest: the lid is not
# exchanged with anything.
@testset "MAC2 operators commute with exchanging x and y" begin
    T = permutedims
    same(A, B) = isapprox(A, B; rtol = 1e-12)
    for (Nx, Ny, Lx, Ly) in RECTANGLES
        g, gt = Grid(Nx, Ny, Lx, Ly), Grid(Ny, Nx, Ly, Lx)
        rng = MersenneTwister(Nx * Ny)
        U, V = random_velocity(g, rng)
        Ut, Vt = T(V), T(U)
        W, X = copy(Ut), copy(Vt)
        IncompressibleCFD.apply_bc!(W, X, gt, walls(), 0.0)
        @test W == Ut && X == Vt                                     # the exchanged state meets its walls
        for s in (Central(), Blend(0.5), VanLeer(), Koren(), Minmod(), Superbee(), MC())
            Cu, Cv, Cut, Cvt = zero(U), zero(V), zero(Ut), zero(Vt)
            IncompressibleCFD.convection!(Cu, Cv, U, V, g, s)
            IncompressibleCFD.convection!(Cut, Cvt, Ut, Vt, gt, s)
            @test same(Cut, T(Cv)) && same(Cvt, T(Cu))
        end
        Lu, Lv, Lut, Lvt = zero(U), zero(V), zero(Ut), zero(Vt)
        IncompressibleCFD.laplacian!(Lu, Lv, U, V, g)
        IncompressibleCFD.laplacian!(Lut, Lvt, Ut, Vt, gt)
        @test same(Lut, T(Lv)) && same(Lvt, T(Lu))
        D, Dt = zeros(Nx, Ny), zeros(Ny, Nx)
        IncompressibleCFD.divergence!(D, U, V, g)
        IncompressibleCFD.divergence!(Dt, Ut, Vt, gt)
        @test same(Dt, T(D))
        P = randn(rng, Nx, Ny)
        Gu, Gv, Gut, Gvt = zero(U), zero(V), zero(Ut), zero(Vt)
        IncompressibleCFD.add_pressure_gradient!(Gu, Gv, P, g, 1.0)
        IncompressibleCFD.add_pressure_gradient!(Gut, Gvt, T(P), gt, 1.0)
        @test same(Gut, T(Gv)) && same(Gvt, T(Gu))
        A, At = zeros(Nx, Ny), zeros(Ny, Nx)
        IncompressibleCFD.neglap!(A, P, g)
        IncompressibleCFD.neglap!(At, T(P), gt)
        @test same(At, T(A))
        Φ, Φt = zeros(Nx, Ny), zeros(Ny, Nx)
        IncompressibleCFD.solve_poisson!(Φ, P, IncompressibleCFD.FFTSolver(g, walls()).fd)
        IncompressibleCFD.solve_poisson!(Φt, T(P), IncompressibleCFD.FFTSolver(gt, walls()).fd)
        @test same(Φt, T(Φ))
        W, X, Wt, Xt = copy(U), copy(V), copy(Ut), copy(Vt)
        IncompressibleCFD.helmholtz!(W, X, IncompressibleCFD.Helmholtz(g, walls()), g, 0.07, walls(), 0.0)
        IncompressibleCFD.helmholtz!(Wt, Xt, IncompressibleCFD.Helmholtz(gt, walls()), gt, 0.07, walls(), 0.0)
        @test same(Wt, T(X)) && same(Xt, T(W))
    end
end

# The same through simulate: initial state, forcing, default step, boundary conditions and both
# pressure solvers. Exchanging x and y maps the manufactured solution on (Lx, Ly) with amplitude A
# to the one on (Ly, Lx) with -A (problems.jl).
@testset "a run on Lx x Ly is the transpose of the run on Ly x Lx" begin
    T = permutedims
    mms(Lx, Ly, A) = ManufacturedSolution(Re = 50.0, Lx = Lx, Ly = Ly, A = A, P0 = 0.7, generic = true)
    for (cells, ts, kw) in (((16, 8), RK3CN(), (;)), ((8, 8), AB2(), (scheme = VanLeer(),)),
                            ((12, 6), RK3(), (psolver = :cg,)))
        a = simulate(mms(2.0, 1.0, 1.0), MAC2(cells...; kw...), ts; tol = 0.0, maxit = 30)
        b = simulate(mms(1.0, 2.0, -1.0), MAC2(reverse(cells)...; kw...), ts; tol = 0.0, maxit = 30)
        @test a.dt == b.dt
        @test maximum(abs, b.state.U .- T(a.state.V)) < 1e-12           # ~1e-14 observed, |u| ~ 7
        @test maximum(abs, b.state.V .- T(a.state.U)) < 1e-12
        @test maximum(abs, b.state.P .- T(a.state.P)) < 1e-10           # ~1e-13
    end
end

# Re = 10: on a 2:1 rectangle the steady manufactured flows lose linear stability at Re ≈ 40
# (default) and Re ≈ 17 (generic; ≈ 19 on 1 x 2), and above that a steady run can settle on another
# steady state without any warning (studies/mms_stability.jl).
@testset "MAC2 is second order on 2:1 rectangles in both orientations" begin
    for (Lx, Ly) in ((2.0, 1.0), (1.0, 2.0)), generic in (false, true)
        pb = ManufacturedSolution(Re = 10.0, Lx = Lx, Ly = Ly, generic = generic)
        square = mms_convergence(n -> MAC2(round(Int, Lx * n), round(Int, Ly * n)), (16, 32); pb)
        long = mms_convergence(n -> MAC2(n, n), (16, 32); pb)              # cells of aspect ratio 2
        for r in (square, long)
            @test r.order_u[1] > 1.9 && r.order_p[1] > 1.9               # 1.94-2.06 observed
        end
    end
end
