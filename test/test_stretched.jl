# Stretched grids (src/mac/grid.jl): the spacings and the axes they build, the dense lines of the
# solver layer against MAC2's kernels on them, kinetic energy conservation, flows a stretched grid
# cannot disturb, and manufactured solutions through every kind of side; and the DGSEM's elements
# spaced alike (src/dgsem/line.jl, whose operators test_dgsem.jl checks on unequal elements).

const BOTH = ClusteredSpacing(1.5)

@testset "spacings place the faces" begin
    g = Grid(8, 6, 2.0, 1.0; x = BOTH, y = ClusteredSpacing(2.0; toward = :south))
    ax, ay = g.xaxis, g.yaxis
    @test ax.f[1] == 0 && ax.f[9] == 2 && ax.f[5] == 1                    # the middle face in the middle
    @test ax.f .+ reverse(ax.f) ≈ fill(2.0, 9) && issorted(ax.f) && allunique(ax.f)
    @test ax.w[2:9] ≈ diff(ax.f) && ax.w[2] < ax.w[5] && ax.w[1] == ax.w[2] && ax.w[10] == ax.w[9]
    @test issorted(ay.w[2:7]) && ay.w[7] / ay.w[2] ≈ tanh(1 / 3) / (tanh(2) - tanh(5 / 3))   # finer toward the south
    @test ay.c[2:7] ≈ (ay.f[1:6] .+ ay.f[2:7]) ./ 2 && ay.c[1] ≈ -ay.c[2] && ay.c[8] ≈ 2 - ay.c[7]
    @test all(i -> ay.d[i] == (ay.w[i] + ay.w[i+1]) / 2, 1:7)
    @test cell_centres(g).y == ay.c[2:7] && cell_faces(g).x == ax.f && isnan(g.dx) && isnan(g.dy)
    @test issorted(Grid(4, 6; y = ClusteredSpacing(1.0; toward = :north)).yaxis.w[2:7]; rev = true)
    @test issorted(Grid(6, 4; x = ClusteredSpacing(1.0; toward = :west)).xaxis.w[2:7])
    # across a wrapped side the ghosts are a period away; a uniform direction stays uniform
    w = Grid(8, 4, 1.0, 1.0, (west = ICFD.Wrapped(), east = ICFD.Wrapped(), south = ICFD.Closed(), north = ICFD.Open());
             x = ClusteredSpacing(1.0; toward = :east))
    @test w.xaxis.w[1] == w.xaxis.w[9] && w.xaxis.w[10] == w.xaxis.w[2] && w.xaxis.d[1] == w.xaxis.d[9]
    @test w.yaxis isa ICFD.UniformAxis && w.dy == 0.25 && cell_centres(w).y == [0.125, 0.375, 0.625, 0.875]
    s = MappedSpacing(ξ -> ξ^2)
    @test Grid(4, 4; x = s).xaxis.f == [0, 1 / 16, 1 / 4, 9 / 16, 1]
    # what the spacings refuse
    for β in (0, -1, Inf, NaN)
        @test_throws ArgumentError ClusteredSpacing(β)
    end
    @test_throws ArgumentError ClusteredSpacing(1.0; toward = :up)
    @test occursin("toward :south, :north or :both", errmsg(() -> MAC2(8; y = ClusteredSpacing(1.0; toward = :west))))
    @test occursin("toward :west, :east or :both", errmsg(() -> MAC2(8; x = ClusteredSpacing(1.0; toward = :north))))
    @test occursin("onto itself", errmsg(() -> MAC2(8; x = MappedSpacing(ξ -> 2ξ))))
    @test occursin("must increase", errmsg(() -> MAC2(8; y = MappedSpacing(ξ -> ξ + 0.2 * sinpi(2ξ)))))
    @test occursin("uniform cells only", errmsg(() -> MAC2(8; y = BOTH, psolver = :cg)))
    d = MAC2(8; y = BOTH)
    @test (@inferred ICFD.grid(d, PoiseuilleFlow(periodic = false))) isa Grid{<:Any, ICFD.UniformAxis, ICFD.StretchedAxis}
end

# A stretched line's second difference is similar to a symmetric matrix; its dense eigenvectors
# diagonalize it, and on uniform cells its eigenvalues are the fast transforms'.
@testset "the dense lines of a stretched axis" begin
    ends = ((:neumann, :neumann), (:dirichlet, :dirichlet), (:neumann, :dirichlet), (:dirichlet, :neumann), (:periodic, :periodic))
    for at in (:cell, :face), (left, right) in ends
        uniform = Grid(10, 2, 2.0, 1.0; x = MappedSpacing(identity)).xaxis
        l = ICFD.solver_line(uniform, 10, at, left, right)
        @test sort(l.λ) ≈ sort(ICFD.FFTLine(10, 0.2, at, left, right).λ) atol = 1e-10
        @test (l.null > 0) == (left === right !== :dirichlet)
        wrapped = left === :periodic ? ICFD.Wrapped() : ICFD.Closed()
        a = ICFD.axis(MappedSpacing(ξ -> ξ^2 * (3 - 2ξ) * 0.6 + 0.4ξ), 10, 2.0, wrapped, wrapped, (:west, :east))
        A, ω = ICFD.line_operator(a, 10, at, left, right)
        l = ICFD.DenseLine(A, ω)
        @test l.S * LA.Diagonal(l.λ) * l.Si ≈ A && l.Si * l.S ≈ LA.I && ω .* A ≈ (ω .* A)'
    end
    @test_throws ArgumentError ICFD.DenseLine([1.0 2.0; 0.0 1.0], [1.0, 1.0])
end

# The projection, the implicit viscous step and a scalar's implicit diffusion invert MAC2's own
# operators on stretched grids under every combination of sides: the divergence left is the net
# inflow, spread uniformly, and the solves' residuals are rounding errors.
@testset "MAC2's solvers invert its operators on a stretched grid" begin
    mapped = MappedSpacing(ξ -> ξ^2 * (3 - 2ξ) * 0.6 + 0.4ξ)
    for (k, bcs) in enumerate(MIXED), (sx, sy) in ((BOTH, ClusteredSpacing(2.0; toward = :south)), (mapped, UniformSpacing()))
        rng = MersenneTwister(k)
        g = Grid(12, 8, 1.5, 1.0, ICFD.grid_ends(bcs); x = sx, y = sy)
        Nx, Ny, t, c = g.Nx, g.Ny, 0.3, 0.05
        U, V = random_state(Nx, Ny, rng)
        ICFD.apply_bc!(U, V, g, bcs, t)
        D0, D = zeros(Nx, Ny), zeros(Nx, Ny)
        ICFD.divergence!(D0, U, V, g)
        ICFD.project!(U, V, zeros(Nx, Ny), ICFD.FFTSolver(g), g, 0.1, bcs, t)
        ICFD.divergence!(D, U, V, g)
        @test maximum(abs, D .- D[1]) < 1e-12 * maximum(abs, D0)
        U, V = random_state(Nx, Ny, rng)
        R = (copy(U), copy(V))
        ICFD.helmholtz!(U, V, ICFD.Helmholtz(g, bcs), g, c, bcs, t)
        ICFD.apply_bc!(U, V, g, bcs, t)
        Lu, Lv = zero(U), zero(V)
        ICFD.laplacian!(Lu, Lv, U, V, g)
        @test maximum(abs(U[i, j] - c * Lu[i, j] - R[1][i, j]) for i in ICFD.u_unknowns(g), j in 2:Ny+1) < 1e-11
        @test maximum(abs(V[i, j] - c * Lv[i, j] - R[2][i, j]) for i in 2:Nx+1, j in ICFD.v_unknowns(g)) < 1e-11
        sbcs = map(bc -> bc isa Periodic ? Periodic() : rand(rng, Bool) ? Dirichlet((s, t) -> 1 + s * t) : Neumann((s, t) -> s - t), bcs)
        C = randn(rng, Nx + 2, Ny + 2)
        Rc = copy(C)
        ICFD.scalar_implicit!(C, ICFD.scalar_fastdiag(g, sbcs), zeros(Nx, Ny), g, sbcs, c, t)
        ICFD.scalar_bc!(C, g, sbcs, t)
        L = zero(C)
        ICFD.scalar_laplacian!(L, C, g)
        @test maximum(abs(C[i, j] - c * L[i, j] - Rc[i, j]) for i in 2:Nx+1, j in 2:Ny+1) < 1e-11
    end
end

# Cells of equal width laid out by a map repeat the uniform grid's runs to rounding, through the
# stretched kernels and the dense lines: with scalars, a variable viscosity and density, an outflow
# and periodic sides, for every scheme (at steps within the explicit schemes' limits).
@testset "an identity map repeats the uniform grid" begin
    idm = MappedSpacing(identity)
    ms = ManufacturedSolution(generic = true, transient = true)
    poiseuille = PoiseuilleFlow(periodic = false)
    for (pb, n) in ((ms, (16, 8)), (TaylorGreenVortex(periodic = true), (8, 8)),
                    (WithScalars(poiseuille, (; c = manufactured_scalar(poiseuille))), (16, 8)),
                    (manufactured_density(manufactured_viscosity(ManufacturedSolution(generic = true)); transient = true), (8, 8)))
        for ts in (Euler(), AB2(), RK3(), RK3CN())
            a = simulate(pb, MAC2(n...), ts; dt = 1e-3, tend = 0.05).state
            b = simulate(pb, MAC2(n...; x = idm, y = idm), ts; dt = 1e-3, tend = 0.05).state
            @test maximum(abs, a.U .- b.U) < 1e-10 && maximum(abs, a.V .- b.V) < 1e-10 && maximum(abs, a.P .- b.P) < 1e-9
            @test all(k -> maximum(abs, a.C[k] .- b.C[k]) < 1e-10, keys(a.C))
        end
    end
end

# The control volume of a face takes the flux through its sides from the cells' widths, so it
# balances mass when its two cells do: central convection then conserves kinetic energy on a
# stretched grid, the energy rate Σ Ω u·C(u) vanishing for a divergence-free velocity, in a box
# whose walls are at rest or under periodic sides.
@testset "central convection conserves kinetic energy on a stretched grid" begin
    for (bcs, periodic) in ((sides(NoSlip(), NoSlip(), NoSlip(), NoSlip()), false), (PERIODIC, true))
        g = Grid(12, 10, 1.3, 1.0, ICFD.grid_ends(bcs); x = ClusteredSpacing(2.0; toward = :east), y = BOTH)
        Nx, Ny, ax, ay = g.Nx, g.Ny, g.xaxis, g.yaxis
        ψ = randn(MersenneTwister(3), Nx + 1, Ny + 1)               # a stream function at the nodes
        if periodic
            ψ[Nx+1, :] .= ψ[1, :]; ψ[:, Ny+1] .= ψ[:, 1]
        else
            ψ[[1, Nx + 1], :] .= 0; ψ[:, [1, Ny + 1]] .= 0
        end
        U, V = zeros(Nx + 1, Ny + 2), zeros(Nx + 2, Ny + 1)
        for j in 2:Ny+1, i in 1:Nx+1
            U[i, j] = (ψ[i, j] - ψ[i, j-1]) / ICFD.width(ay, j)
        end
        for j in 1:Ny+1, i in 2:Nx+1
            V[i, j] = -(ψ[i, j] - ψ[i-1, j]) / ICFD.width(ax, i)
        end
        ICFD.apply_bc!(U, V, g, bcs, 0.0)
        D = zeros(Nx, Ny)
        ICFD.divergence!(D, U, V, g)
        @test maximum(abs, D) < 1e-11
        Cu, Cv = zero(U), zero(V)
        ICFD.convection!(Cu, Cv, U, V, g, Central())
        Eu = [U[i, j] * Cu[i, j] * ICFD.gap(ax, i) * ICFD.width(ay, j) for i in ICFD.u_unknowns(g), j in 2:Ny+1]
        Ev = [V[i, j] * Cv[i, j] * ICFD.width(ax, i) * ICFD.gap(ay, j) for i in 2:Nx+1, j in ICFD.v_unknowns(g)]
        @test abs(sum(Eu) + sum(Ev)) < 1e-13 * sum(abs, Eu)
    end
end

# A simple shear has no second derivative and needs no pressure, so a stretched grid repeats it to
# rounding with every scheme; a fluid stratified in height stays at rest, its pressure balancing its
# weight at every face.
@testset "flows a stretched grid cannot disturb" begin
    pb = CouetteFlow(A = 0.0, U = 2.0, H = 0.5)
    d = MAC2(8, 12; x = BOTH, y = ClusteredSpacing(2.0; toward = :north))
    for ts in (Euler(), AB2(), RK3(), RK3CN())
        s = simulate(pb, d, ts; tend = 0.5)
        @test ICFD.velocity_error(d, s.state, pb, s.t) < 1e-13 && maximum(abs, s.state.P) < 1e-13
    end
    ρ(y) = 2 - tanh((y - 0.5) / 0.1)
    still = WithDensity(StillBox(), PrescribedDensity((x, y, t) -> ρ(y); bounds = (1, 3)))
    for ts in (Euler(), AB2(), RK3(), RK3CN())
        s = simulate(still, MAC2(12, 16; x = BOTH, y = ClusteredSpacing(1.5; toward = :south)), ts; tend = 0.5, dt = 0.01)
        g, P = s.state.grid, s.state.P
        @test maximum(abs, s.state.U) < 1e-14 && maximum(abs, s.state.V) < 1e-14
        yc = cell_centres(g).y
        @test maximum(abs((P[i, j+1] - P[i, j]) / ICFD.gap(g.yaxis, j + 1) + (ρ(yc[j]) + ρ(yc[j+1])) / 2)
                      for i in 1:g.Nx, j in 1:g.Ny-1) < 1e-12
    end
end

@testset "a MAC2 step on a stretched grid allocates nothing" begin
    function step_allocs(pb, d, ts)
        st, ws = ICFD.initial_state(d, pb), ICFD.workspace(d, pb, ts)
        tw = ICFD.TimeWorkspace(ICFD.velocity(st), ICFD.scalar_fields(st),
                                ICFD.has_variable_density(pb) ? ICFD.pressure(st) : nothing)
        ICFD.advance!(st, tw, ws, d, pb, ts, 1, 0.0, 1e-3)
        ICFD.advance!(st, tw, ws, d, pb, ts, 2, 1e-3, 1e-3)
        first = @allocated ICFD.advance!(st, tw, ws, d, pb, ts, 1, 2e-3, 1e-3)
        return first + @allocated ICFD.advance!(st, tw, ws, d, pb, ts, 2, 3e-3, 1e-3)
    end
    poiseuille = PoiseuilleFlow(periodic = false)
    pbs = (WithScalars(poiseuille, (; c = manufactured_scalar(poiseuille))), TaylorGreenVortex(periodic = true),
           manufactured_density(manufactured_viscosity(ManufacturedSolution(generic = true))))
    for pb in pbs, ts in (Euler(), AB2(), RK3(), RK3CN())
        @test step_allocs(pb, MAC2(8; x = BOTH, y = ClusteredSpacing(2.0; toward = :south), scheme = VanLeer()), ts) == 0
    end
end

# Second order through every kind of side on grids clustered toward both sides or one, or laid out
# by a map of one's own: walls, an inflow with an outflow, inflow on every side, periodic and
# free-slip sides, with a transported scalar under Dirichlet and Neumann sides diffused implicitly
# through the dense lines, and with a variable viscosity and density (studies/stretched_mms.jl).
@testset "MAC2 is second order on stretched grids through each kind of side" begin
    ms = ManufacturedSolution(generic = true)
    sc = WithScalars(ms, (; c = manufactured_scalar(ms; sides = (south = :neumann, east = :dirichlet, north = :neumann, west = :dirichlet))))
    ν, U = ICFD.viscosity(ms), ICFD.velocity_scale(ms)
    carreau = Carreau(zero_shear = 2ν, infinite_shear = 0.2ν, time = 1 / U, index = 0.5)
    mapped = MappedSpacing(ξ -> ξ^2 * (3 - 2ξ) * 0.6 + 0.4ξ)
    one_sided = (x = ClusteredSpacing(2.0; toward = :west), y = ClusteredSpacing(2.0; toward = :north))
    for (pb, cells, sp) in ((sc, n -> (n, n), (x = BOTH, y = BOTH)),
                            (ms, n -> (n, n), one_sided),
                            (manufactured_density(manufactured_viscosity(ms; viscosity = carreau); transient = true), n -> (n, n), (x = mapped, y = BOTH)),
                            (PoiseuilleFlow(periodic = false), n -> (2n, n), (x = UniformSpacing(), y = ClusteredSpacing(2.0))),
                            (KovasznayFlow(), n -> (n, 2n), (x = BOTH, y = BOTH)),
                            (TaylorGreenVortex(periodic = true), n -> (n, n), (x = BOTH, y = BOTH)),
                            (TaylorGreenVortex(), n -> (n, n), one_sided))
        r = mms_convergence(n -> MAC2(cells(n)...; sp...), (16, 32, 64); pb, tend = 0.25)
        @test r.order_u[end] > 1.9 && r.order_p[end] > 1.85                # 1.93 to 2.05 and 1.95 to 2.07 observed
        ICFD.has_scalars(pb) && @test r.order_c.c[end] > 1.9
    end
end

# Cells clustered toward a thin layer resolve it with fewer cells: Stokes' second problem, whose
# layer next to the oscillating wall is √(2ν/ω) = 0.18 deep, with the cells clustered toward that
# wall, is about fourteen times as accurate as on uniform cells, and still second order.
@testset "clustered cells resolve a thin layer" begin
    pb = StokesSecondProblem()
    run(sp) = mms_convergence(n -> MAC2(n, 2n; y = sp), (16, 32, 64); pb, tend = 0.25, dt = 0.25 / 500)
    u, c = run(UniformSpacing()), run(ClusteredSpacing(2.0; toward = :south))
    @test all(>(1.95), c.order_u) && all(c.eu .< u.eu ./ 10)              # 13.6 to 14.8 times observed
end

# The DGSEM's elements take the faces MAC2's cells would; uniform spacing is the default bit for
# bit, and the spacings refuse what they refuse on MAC2.
@testset "the DGSEM's elements follow the spacings" begin
    pb = PoiseuilleFlow(periodic = false)
    d = DGSEM(8, 6, 3; x = BOTH, y = ClusteredSpacing(2.0; toward = :south))
    m, g = ICFD.mesh(d, pb), Grid(8, 6, ICFD.domain(pb)...; x = BOTH, y = ClusteredSpacing(2.0; toward = :south))
    @test m.x.f == g.xaxis.f && m.y.f == g.yaxis.f && m.xt.f == m.x.f && m.yt.f == m.y.f
    @test m.x.h ≈ diff(m.x.f) && issorted(m.y.h) && m.x.h[1] < m.x.h[4]
    @test all(l -> l.f == m.y.f, (ICFD.scalar_lines(d, WithScalars(pb, (; c = manufactured_scalar(pb))), m)[1].y,))
    @test occursin("toward :south, :north or :both", errmsg(() -> DGSEM(8, 3; y = ClusteredSpacing(1.0; toward = :west))))
    @test occursin("toward :west, :east or :both", errmsg(() -> DGSEM(8, 3; x = ClusteredSpacing(1.0; toward = :north))))
    @test occursin("onto itself", errmsg(() -> DGSEM(8, 3; x = MappedSpacing(ξ -> 2ξ))))
    ms = manufactured_density(manufactured_viscosity(ManufacturedSolution(generic = true)); transient = true)
    for (pb, ts) in ((ms, RK3CN()), (WithScalars(pb, (; c = manufactured_scalar(pb))), AB2()))
        a = simulate(pb, DGSEM(4, 3, 3), ts; maxit = 5).state
        b = simulate(pb, DGSEM(4, 3, 3; x = UniformSpacing(), y = UniformSpacing()), ts; maxit = 5).state
        c = simulate(pb, DGSEM(4, 3, 3; x = MappedSpacing(identity), y = MappedSpacing(identity)), ts; maxit = 5).state
        @test a.U == b.U && a.V == b.V && a.P == b.P && a.C == b.C
        @test maximum(abs, a.U .- c.U) < 1e-10 && maximum(abs, a.P .- c.P) < 1e-9
    end
end

@testset "a DGSEM step on unequal elements allocates nothing" begin
    function step_allocs(pb, d, ts)
        st, ws = ICFD.initial_state(d, pb), ICFD.workspace(d, pb, ts)
        tw = ICFD.TimeWorkspace(ICFD.velocity(st), ICFD.scalar_fields(st),
                                ICFD.has_variable_density(pb) ? ICFD.pressure(st) : nothing)
        ICFD.advance!(st, tw, ws, d, pb, ts, 1, 0.0, 1e-3)
        ICFD.advance!(st, tw, ws, d, pb, ts, 2, 1e-3, 1e-3)
        first = @allocated ICFD.advance!(st, tw, ws, d, pb, ts, 1, 2e-3, 1e-3)
        return first + @allocated ICFD.advance!(st, tw, ws, d, pb, ts, 2, 3e-3, 1e-3)
    end
    poiseuille = PoiseuilleFlow(periodic = false)
    for pb in (WithScalars(poiseuille, (; c = manufactured_scalar(poiseuille))),
               manufactured_density(manufactured_viscosity(ManufacturedSolution(generic = true)))), ts in (AB2(), RK3CN())
        @test step_allocs(pb, DGSEM(3, 2, 3; x = BOTH, y = ClusteredSpacing(2.0; toward = :south)), ts) == 0
    end
end

# Order p + 1 at p = 3 on elements clustered toward both sides or laid out by a map of one's own:
# walls with a transported scalar under Dirichlet and Neumann sides, a variable viscosity and
# density, an inflow with an outflow (Poiseuille's flow, to rounding) and inflow on every side
# (studies/stretched_mms.jl). Elements clustered strongly toward one side take more of them to
# show their order: β = 2 toward the west and north gives 2.98 from 8 to 16 elements on the
# Taylor–Green vortex between free-slip walls, and 4.01 from 16 to 32 (uniform: 4.10).
@testset "the DGSEM converges at p + 1 on unequal elements" begin
    ms = ManufacturedSolution(generic = true)
    sc = WithScalars(ms, (; c = manufactured_scalar(ms; sides = (south = :neumann, east = :dirichlet, north = :neumann, west = :dirichlet))))
    ν, U = ICFD.viscosity(ms), ICFD.velocity_scale(ms)
    carreau = Carreau(zero_shear = 2ν, infinite_shear = 0.2ν, time = 1 / U, index = 0.5)
    mapped = MappedSpacing(ξ -> ξ^2 * (3 - 2ξ) * 0.6 + 0.4ξ)
    r = mms_convergence(n -> DGSEM(n, 3; x = BOTH, y = BOTH), (4, 8, 16); pb = sc, tend = 0.25)
    @test r.order_u[end] > 4 && r.order_p[end] > 4.5 && r.order_c.c[end] > 4.2      # 4.14, 4.79 and 4.44 observed
    pb = manufactured_density(manufactured_viscosity(ms; viscosity = carreau); transient = true)
    r = mms_convergence(n -> DGSEM(n, 3; x = mapped, y = BOTH), (4, 8, 16); pb, tend = 0.25)
    @test r.order_u[end] > 3.8 && r.order_p[end] > 3.3                               # 4.02 and 3.57
    r = mms_convergence(n -> DGSEM(n, 2n, 3; x = BOTH, y = BOTH), (4, 8, 16); pb = KovasznayFlow(), tend = 0.25)
    @test r.order_u[end] > 4.2 && r.order_p[end] > 2.9                               # 4.39 and 3.14
    r = mms_convergence(n -> DGSEM(2n, n, 3; y = ClusteredSpacing(2.0)), (2, 4); pb = PoiseuilleFlow(periodic = false), tend = 0.25)
    @test all(<(1e-13), r.eu)                                                         # 3e-15 at most
end

# Elements clustered toward a thin layer resolve it with fewer of them, as MAC2's cells do: Stokes'
# second problem, its layer √(2ν/ω) = 0.18 deep, with the elements clustered toward the oscillating
# wall, is about five times as accurate as on equal elements, and still of order p + 1.
@testset "clustered elements resolve a thin layer" begin
    pb = StokesSecondProblem()
    run(sp) = mms_convergence(n -> DGSEM(n, 2n, 3; y = sp), (2, 4, 8); pb, tend = 0.25, dt = 0.25 / 500)
    u, c = run(UniformSpacing()), run(ClusteredSpacing(2.0; toward = :south))
    @test all(>(4.3), c.order_u) && all(c.eu .< u.eu ./ 4)                           # 4.41 and 4.86, 4.5 to 5.1 times
end
