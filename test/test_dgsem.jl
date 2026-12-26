# The DGSEM (src/dgsem/): basis, 1D operators, the 2D operators' properties, and its orders against
# the manufactured solution, on the unit square and on rectangles. Its boundary conditions other
# than the cavity's walls are tested in test_boundary_conditions.jl, whose WithBCs this file uses.
const ICFD = IncompressibleCFD
const LA = IncompressibleCFD.LinearAlgebra

@testset "LGL and Gauss bases: quadrature, differentiation, interpolation" begin
    for p in (1, 2, 3, 5, 8)
        ξ, w = ICFD.lgl_nodes_weights(p)
        @test ξ[1] == -1 && ξ[end] == 1 && issorted(ξ) && ξ ≈ -reverse(ξ)
        for k in 0:2p-1                                   # exact for polynomials of degree 2p - 1
            @test sum(w .* ξ .^ k) ≈ (iseven(k) ? 2 / (k + 1) : 0.0) atol = 1e-13
        end
        g, wg = ICFD.gauss_nodes_weights(p)
        @test length(g) == p && issorted(g) && -1 < g[1] && g[end] < 1
        for k in 0:2p-1                                   # p Gauss nodes: also exact to degree 2p - 1
            @test sum(wg .* g .^ k) ≈ (iseven(k) ? 2 / (k + 1) : 0.0) atol = 1e-13
        end
        D = ICFD.derivative_matrix(ξ)
        for k in 0:p                                      # exact derivative up to degree p
            @test maximum(abs, D * ξ .^ k .- (k == 0 ? zeros(p + 1) : k .* ξ .^ (k - 1))) < 1e-12
        end
        s = [-0.93, -0.2, 0.0, 0.41, 1.0]
        @test ICFD.interpolation_matrix(ξ, s) * ξ .^ p ≈ s .^ p
        @test ICFD.interpolation_matrix(g, s) * g .^ (p - 1) ≈ s .^ (p - 1)
    end
end

# Lx x Ly = 2 x 0.6 with 5 x 2 elements of 0.4 x 0.3: neither the domain nor the elements square.
const DG_RECT = ManufacturedSolution(Lx = 2.0, Ly = 0.6, generic = true)

@testset "DGSEM plumbing: state, forcing, errors, centrelines" begin
    # centreline on a face, on a node, interpolated; then a rectangle, u along x = 1 interpolated
    # through element centres and v along y = 0.3 on a face
    for (pb, d, tol) in ((ManufacturedSolution(), DGSEM(2, 3), 5e-3), (ManufacturedSolution(), DGSEM(3, 4), 5e-3),
                         (ManufacturedSolution(), DGSEM(5, 3), 5e-3), (DG_RECT, DGSEM(5, 2, 3), 0.01))
        (Lx, Ly), p = ICFD.domain(pb), d.p
        st = ICFD.initial_state(d, pb)
        m = st.mesh
        @test size(st.U) == (d.Kx * (p + 1), d.Ky * (p + 1)) && size(st.P) == (d.Kx * p, d.Ky * p)
        @test (m.x.L, m.y.L) == (Lx, Ly) && all(extrema(m.x.x) .≈ (0, Lx)) && all(extrema(m.y.x) .≈ (0, Ly))
        @test ICFD.velocity_error(d, st, pb, 0.0) == 0                 # exact at the nodes
        st.P .= [ICFD.exact_solution(pb, ICFD.pressure_nodexy(m, Tuple(I)...)..., 0.0)[3]
                 for I in CartesianIndices(st.P)] .+ 5                 # the mean is irrelevant
        @test ICFD.pressure_error(d, st, pb, 0.0) < 1e-13
        c = ICFD.centerlines(d, st)
        for (pts, vals, exact, L) in ((c.yu, c.u_cl, y -> ICFD.exact_solution(pb, Lx / 2, y, 0.0)[1], Ly),
                                      (c.xv, c.v_cl, x -> ICFD.exact_solution(pb, x, Ly / 2, 0.0)[2], Lx))
            @test issorted(pts) && allunique(pts) && 0 < first(pts) && last(pts) < L
            @test maximum(abs, vals .- exact.(pts)) < tol      # interpolated: 0.002, and 0.007 on DG_RECT
        end
        F = map(zero, ICFD.velocity(st))
        ICFD.add_forcing!(F, d, ICFD.workspace(d, pb, RK3()), pb, 0.3)
        Nx, Ny = size(F[2])
        @test F[1][2, 3] == ICFD.forcing(pb, ICFD.nodexy(m, 2, 3)..., 0.3)[1]
        @test F[2][Nx, Ny - 1] == ICFD.forcing(pb, ICFD.nodexy(m, Nx, Ny - 1)..., 0.3)[2]
        @test 0 < ICFD.stable_dt(d, pb, RK3CN())
    end
    # The mesh is the problem's: a state on another domain is refused rather than compared at the
    # wrong points, and lengths that are not positive and finite are refused.
    d = DGSEM(5, 2, 3)
    sq = ICFD.initial_state(d, ManufacturedSolution())
    @test occursin("the state covers 1.0 × 1.0, but the problem's domain is 2.0 × 0.6",
                   errmsg(() -> ICFD.velocity_error(d, sq, DG_RECT, 0.0)))
    @test_throws ErrorException ICFD.pressure_error(d, sq, DG_RECT, 0.0)
    for L in (0.0, -1.0, Inf, NaN)
        @test_throws ArgumentError ICFD.initial_state(d, ManufacturedSolution(Ly = L))
    end
    @test (DGSEM(4, 3).Kx, DGSEM(4, 3).Ky) == (4, 4)
    for (Kx, Ky, p) in ((0, 2, 3), (2, 0, 3), (2, 2, 0))
        @test_throws ArgumentError DGSEM(Kx, Ky, p)
    end
    # point_value: exact on polynomials of degree p in each element, wherever the point (walls,
    # faces, corners), and the mean of the two traces on a face between elements.
    for (pb, d, pts, face) in ((ManufacturedSolution(), DGSEM(3, 4), ((0.0, 0.0), (1.0, 1.0), (0.123, 0.987),
                                (1 / 3, 0.5), (2 / 3, 1 / 3), (0.999, 0.001)), 1 / 3),
                               (DG_RECT, DGSEM(5, 2, 4), ((0.0, 0.0), (2.0, 0.6), (0.123, 0.587), (0.4, 0.3),
                                (1.2, 0.1), (1.999, 0.001)), 0.4))
        (Lx, Ly), st = ICFD.domain(pb), ICFD.initial_state(d, pb)
        f(x, y) = x^4 - 2x^2 * y^3 + y^4 + 0.3x * y
        A = [f(ICFD.nodexy(st.mesh, I, J)...) for I in axes(st.U, 1), J in axes(st.U, 2)]
        for (x, y) in pts
            @test ICFD.point_value(st, A, x, y) ≈ f(x, y) atol = 1e-13
        end
        A[1:d.p+1, :] .+= 1                                # a jump of 1 across the face x = face
        @test ICFD.point_value(st, A, face, 0.4Ly) ≈ f(face, 0.4Ly) + 0.5
        @test ICFD.point_value(st, A, 0.6face, 0.4Ly) ≈ f(0.6face, 0.4Ly) + 1
        @test_throws ArgumentError ICFD.point_value(st, A, 1.01Lx, 0.5Ly)
        @test_throws ArgumentError ICFD.point_value(st, A, 0.5Lx, -0.01Ly)
    end
end

# The 1D operators on a line of K elements of degree p across [0, L], ending as ends says.
dg_line(K, p, L = 1.0, ends = (:dirichlet, :dirichlet)) = (d = DGSEM(K, p); ICFD.DGLine(K, L, d.ξ, d.w, d.D, ends))
const DG_ENDS = ((:dirichlet, :dirichlet), (:dirichlet, :neumann), (:neumann, :dirichlet), (:neumann, :neumann),
                 (:periodic, :periodic))

@testset "DGSEM 1D operators" begin
    for (K, p, L) in ((1, 1, 1.0), (3, 2, 1.0), (4, 5, 1.0), (3, 3, 2.5), (2, 4, 0.3))
        l = dg_line(K, p, L)
        @test l.R * l.Π ≈ LA.I                                # LGL integrates two pressures exactly
        @test l.ωp .* l.Dv ≈ -(l.ω .* l.G)'                # the divergence is the gradient's adjoint
        @test maximum(abs, l.G * ones(l.Np)) < 1e-14 * l.ρv * L    # constants have no gradient
        A = -(l.ω .* l.Lv)                                 # SIPG: symmetric positive definite
        @test A ≈ A' && LA.isposdef(LA.Symmetric((A + A') / 2))
        x = l.x
        @test maximum(abs, l.Lv * (2 .+ 3x) .+ 2 .* l.lo .+ (2 + 3L) .* l.hi) < 1e-9 * l.ρv     # exact on lines,
        p >= 2 && @test maximum(abs, l.Lv * x .^ 2 .+ L^2 .* l.hi .- 2) < 1e-9 * l.ρv        # and on parabolas
    end
    # Whatever the ends: the divergence stays the gradient's adjoint, SIPG symmetric, its data
    # where the line ends in a value (lo, hi) and nowhere else, and the projection's operator
    # singular, with the constants as its null space, unless an end is :neumann (an outflow, whose
    # pressure is zero). SIPG is definite unless no end is :dirichlet, and then has the constants
    # as its null space.
    for ends in DG_ENDS, (K, p, L) in ((1, 1, 1.0), (1, 3, 1.0), (3, 2, 1.0), (4, 5, 1.0), (3, 3, 2.5), (2, 4, 0.3))
        l = dg_line(K, p, L, ends)
        open, valued = :neumann in ends, :dirichlet in ends
        @test l.ends == ends
        @test l.ωp .* l.Dv ≈ -(l.ω .* l.G)'
        A = -(l.ω .* l.Lv)
        @test A ≈ A'
        λ = LA.eigvals(LA.Symmetric((A + A') / 2))
        @test minimum(λ) > (valued ? 1e-3 : -1e-12 * maximum(λ))
        valued || @test maximum(abs, l.Lv * ones(l.N)) < 1e-12 * l.ρv
        @test iszero(l.lo) == (ends[1] !== :dirichlet) && iszero(l.hi) == (ends[2] !== :dirichlet)
        M = l.ωp .* (l.Dv * l.G)
        μ = LA.eigvals(LA.Symmetric((M + M') / 2))
        @test maximum(μ) < (open ? -1e-3 : 1e-12 * maximum(abs, μ) + 1e-14)
        open || @test maximum(abs, l.G * ones(l.Np)) < 1e-14 * l.ρv * L
    end
    # Exact on the polynomials of degree p that meet the ends: the Laplacian on those that vanish
    # where the line ends in a value and have no slope where it ends in :neumann, the gradient on
    # pressures of degree p - 1 that vanish where it ends in :neumann.
    for (K, p, L) in ((3, 3, 1.0), (2, 4, 2.5), (4, 5, 0.3))
        x, xp = dg_line(K, p, L).x, dg_line(K, p, L).xp
        for (ends, u, lap, P, dP) in (((:dirichlet, :neumann), x .* (2L .- x), -2.0, L .- xp, -1.0),
                                      ((:neumann, :dirichlet), L^2 .- x .^ 2, -2.0, xp, 1.0),
                                      ((:neumann, :neumann), x .^ 2 .* (3L .- 2x), 6L .- 12x, xp .* (L .- xp), L .- 2x))
            l = dg_line(K, p, L, ends)
            @test maximum(abs, l.Lv * u .- lap) < 1e-12 * l.ρv            # 2e-12 at most, ρv up to 3e5
            @test maximum(abs, l.G * P .- dP) < 1e-12 * l.ρv * L          # 2e-14 at most
        end
    end
    # The smallest eigenvalues of -d²/dx² under each pair of ends: (π/L)² with two values given,
    # (π/2L)² with one, 0 and (π/L)² with none, and 0 and (2π/L)² twice on a periodic line.
    for L in (1.0, 2.0), (ends, first) in zip(DG_ENDS, ([1.0], [0.25], [0.25], [0.0, 1.0], [0.0, 4.0, 4.0]))
        l = dg_line(4, 4, L, ends)
        λ = sort(LA.eigvals(LA.Symmetric(-(sqrt.(l.ω) .* l.Lv ./ sqrt.(l.ω)'))))
        @test all(isapprox.(λ[1:length(first)], first .* (π / L)^2; rtol = 1e-4, atol = 1e-9))
    end
    # The length scales the operators as it scales x (line.jl).
    a, b = dg_line(3, 3), dg_line(3, 3, 2.5)
    @test b.x ≈ 2.5a.x && b.ω ≈ 2.5a.ω && b.xp ≈ 2.5a.xp && b.ωp ≈ 2.5a.ωp && b.h ≈ 2.5a.h
    @test b.Π == a.Π && b.R ≈ a.R && b.G ≈ a.G / 2.5 && b.Dv ≈ a.Dv / 2.5 && b.ρc ≈ a.ρc / 2.5
    @test b.Lv ≈ a.Lv / 2.5^2 && b.lo ≈ a.lo / 2.5^2 && b.hi ≈ a.hi / 2.5^2 && b.ρv ≈ a.ρv / 2.5^2
    for L in (1.0, 2.0)                                    # smallest eigenvalue of -d²/dx², (π/L)²
        l = dg_line(4, 4, L)
        @test minimum(LA.eigvals(LA.Symmetric(-(sqrt.(l.ω) .* l.Lv ./ sqrt.(l.ω)')))) ≈ (π / L)^2 rtol = 1e-4
    end
    d = DGSEM(2, 2)
    for (K, L) in ((0, 1.0), (2, 0.0), (2, -1.0), (2, Inf), (2, NaN))
        @test_throws ArgumentError ICFD.DGLine(K, L, d.ξ, d.w, d.D)
    end
    for ends in ((:periodic, :dirichlet), (:neumann, :periodic), (:wall, :dirichlet))
        @test_throws ArgumentError ICFD.DGLine(2, 1.0, d.ξ, d.w, d.D, ends)
    end
end

# The same on elements of unequal sizes, the largest 10 times the smallest, under every pair of
# ends: R Π = I, the divergence the gradient's adjoint, SIPG symmetric and definite as on equal
# elements, the strong-form derivative and the operators exact on the polynomials of degree p, and
# the polynomials evaluated exactly between nodes and on the faces (line_weights).
dg_line(f::AbstractVector, p, ends = (:dirichlet, :dirichlet)) =
    (d = DGSEM(length(f) - 1, p); ICFD.DGLine(length(f) - 1, f[end], d.ξ, d.w, d.D, ends; f))
@testset "DGSEM 1D operators on elements of unequal sizes" begin
    for L in (1.0, 2.5), p in (1, 3, 5), ends in DG_ENDS
        f = L .* [0.0, 0.05, 0.3, 0.45, 0.95, 1.0]
        l = dg_line(f, p, ends)
        valued, open = :dirichlet in ends, :neumann in ends
        @test l.h ≈ diff(f) && l.x[1] == 0 && l.x[end] ≈ L && all(0 .< l.xp .< L)
        @test sum(l.ω) ≈ L && sum(l.ωp) ≈ L
        @test l.R * l.Π ≈ LA.I
        @test l.ωp .* l.Dv ≈ -(l.ω .* l.G)'
        A = -(l.ω .* l.Lv)
        @test maximum(abs, A - A') < 1e-12 * maximum(abs, A)
        λ = LA.eigvals(LA.Symmetric((A + A') / 2))
        @test minimum(λ) > (valued ? 1e-3 : -1e-12 * maximum(λ))
        x = l.x
        ends[1] === :periodic || @test maximum(abs, l.Dc * x .^ p .- p .* x .^ (p - 1)) < 1e-12 * l.ρc * L^p
        if ends == (:dirichlet, :dirichlet)
            @test maximum(abs, l.Lv * (2 .+ 3x) .+ 2 .* l.lo .+ (2 + 3L) .* l.hi) < 1e-9 * l.ρv
            p >= 2 && @test maximum(abs, l.Lv * x .^ 2 .+ L^2 .* l.hi .- 2) < 1e-9 * l.ρv
        end
        open || @test maximum(abs, l.G * ones(l.Np)) < 1e-14 * l.ρv * L
        for y in (0.0, 0.2L, f[3], 0.7L, L)
            @test LA.dot(ICFD.line_weights(l, y), x .^ p) ≈ y^p atol = 1e-13 * L^p
        end
    end
    # Exact on the polynomials that meet the ends, as on equal elements.
    for p in (3, 4), L in (1.0, 2.5)
        f = L .* [0.0, 0.1, 0.25, 0.6, 1.0]
        x, xp = dg_line(f, p).x, dg_line(f, p).xp
        for (ends, u, lap, P, dP) in (((:dirichlet, :neumann), x .* (2L .- x), -2.0, L .- xp, -1.0),
                                      ((:neumann, :dirichlet), L^2 .- x .^ 2, -2.0, xp, 1.0),
                                      ((:neumann, :neumann), x .^ 2 .* (3L .- 2x), 6L .- 12x, xp .* (L .- xp), L .- 2x))
            l = dg_line(f, p, ends)
            @test maximum(abs, l.Lv * u .- lap) < 1e-12 * l.ρv
            @test maximum(abs, l.G * P .- dP) < 1e-12 * l.ρv * L
        end
    end
    # The faces of equal elements give the line of equal elements, to rounding.
    d = DGSEM(4, 3)
    a, b = dg_line(4, 3), dg_line(collect(0:4) ./ 4, 3)
    @test a.x ≈ b.x && a.ω ≈ b.ω && a.G ≈ b.G && a.Dv ≈ b.Dv && a.Lv ≈ b.Lv && a.τ ≈ b.τ
    for f in ([0.0, 0.5], [0.0, 0.6, 0.5, 1.0], [0.1, 0.5, 1.0], [0.0, 0.5, 0.9])
        @test_throws ArgumentError ICFD.DGLine(2, 1.0, d.ξ, d.w, d.D; f)
    end
end

# The manufactured velocity (A = 1, steady) and its exact terms at the nodes of the mesh m.
function mms_terms(m, pb)
    terms = map(CartesianIndices((m.x.N, m.y.N))) do I
        x, y = ICFD.nodexy(m, Tuple(I)...)
        Sx, Sx1, Sx2, Sx3 = ICFD.mms_S(pb, x, pb.Lx)
        Sy, Sy1, Sy2, Sy3 = ICFD.mms_S(pb, y, pb.Ly)
        u, v = Sx * Sy1, -Sx1 * Sy
        (; u, v, cu = u * Sx1 * Sy1 + v * Sx * Sy2, cv = -u * Sx2 * Sy - v * Sx1 * Sy1,
           lu = Sx2 * Sy1 + Sx * Sy3, lv = -(Sx3 * Sy + Sx1 * Sy2))
    end
    return map(k -> getfield.(terms, k), (u = :u, v = :v, cu = :cu, cv = :cv, lu = :lu, lv = :lv))
end

# The orders below are checked on the unit square and on 2 x 1 with K x K elements of aspect ratio 2.
const DG_SQUARE, DG_WIDE = ManufacturedSolution(generic = true), ManufacturedSolution(generic = true, Lx = 2.0)

@testset "DGSEM convection" begin
    # Skew-symmetric: with no jumps across element faces and the walls at rest (no Lax–Friedrichs
    # dissipation), it neither creates nor destroys kinetic energy, whatever the divergence.
    for (pb, d) in ((DG_SQUARE, DGSEM(3, 2)), (DG_SQUARE, DGSEM(2, 5)), (DG_RECT, DGSEM(4, 3, 3)))
        st, ws = ICFD.initial_state(d, pb), ICFD.workspace(d, pb, RK3())
        m, p = st.mesh, d.p
        uniq(K) = [(e - 1) * p + i for e in 1:K for i in 1:p+1]     # the node of the global grid
        for _ in 1:3
            a, b = randn(d.Kx * p + 1, d.Ky * p + 1), randn(d.Kx * p + 1, d.Ky * p + 1)
            for A in (a, b)
                A[[1, end], :] .= 0; A[:, [1, end]] .= 0
            end
            st.U .= a[uniq(d.Kx), uniq(d.Ky)]; st.V .= b[uniq(d.Kx), uniq(d.Ky)]
            C = (similar(st.U), similar(st.V))
            ICFD.convection!(C, d, ws, st, pb, 0.0)
            ke = LA.dot(m.x.ω, st.U .* C[1] .+ st.V .* C[2], m.y.ω)
            @test abs(ke) < 1e-12 * LA.dot(m.x.ω, abs.(st.U .* C[1]) .+ abs.(st.V .* C[2]), m.y.ω)
        end
    end
    # Its truncation error is of order p, as the derivative of the interpolant is.
    for pb in (DG_SQUARE, DG_WIDE)
        e = map((8, 16)) do K
            d = DGSEM(K, 3)
            st, ws = ICFD.initial_state(d, pb), ICFD.workspace(d, pb, RK3())
            ex = mms_terms(st.mesh, pb)
            C = (similar(st.U), similar(st.V))
            ICFD.convection!(C, d, ws, st, pb, 0.0)
            max(maximum(abs, C[1] .- ex.cu), maximum(abs, C[2] .- ex.cv))
        end
        @test log2(e[1] / e[2]) > 2.7
    end
end

# The default step takes the convection's spectral radius at most U (ρc along x + ρc along y), with
# an inflow too: its exterior state is the data (exterior_coefficients, operators.jl). Here the
# uniform flow (1, 0) enters through the west side and leaves through the east, periodic along y;
# the Jacobian of the convection, quadratic, is exact by central differences.
@testset "with an inflow the convection's spectral radius stays within the default step's" begin
    pb = WithBCs(LidDrivenCavity(), (south = Periodic(), east = Outflow(), north = Periodic(), west = Inflow((s, t) -> (1.0, 0.0))))
    for p in (2, 4, 6), K in (2, 4)
        d = DGSEM(K, 1, p)
        st, ws = ICFD.initial_state(d, pb), ICFD.workspace(d, pb, RK3())
        n = length(st.U)
        J, C = zeros(2n, 2n), (similar(st.U), similar(st.V))
        for k in 1:2n, s in (1, -1)
            st.U .= 1.0
            st.V .= 0.0
            k <= n ? (st.U[k] += s) : (st.V[k-n] += s)
            ICFD.convection!(C, d, ws, st, pb, 0.0)
            J[:, k] .+= s .* vcat(vec(C[1]), vec(C[2])) ./ 2
        end
        x, y = st.mesh.x, st.mesh.y
        @test maximum(abs, LA.eigvals(J)) < 1.1 * x.ρc < x.ρc + y.ρc     # 0.68-1.06 ρc observed, 2.9-4.1 mirrored
    end
end

@testset "DGSEM viscous terms and projection" begin
    # The implicit viscous solve converges at p + 1 and inverts I - c L exactly, L being laplacian!,
    # here with the lid's velocity on the north wall.
    for pb in (DG_SQUARE, DG_WIDE)
        e = map((4, 8)) do K
            d, c = DGSEM(K, 3), 0.01
            st, ws = ICFD.initial_state(d, pb), ICFD.workspace(d, pb, RK3CN())
            ex = mms_terms(st.mesh, pb)
            st.U .= ex.u .- c .* ex.lu
            st.V .= ex.v .- c .* ex.lv
            ICFD.implicit_viscous!(d, ws, st, c, pb, 0.0)
            max(maximum(abs, st.U .- ex.u), maximum(abs, st.V .- ex.v))
        end
        @test log2(e[1] / e[2]) > 3.6
    end
    for (lid, d) in ((LidDrivenCavity(Re = 100.0), DGSEM(3, 4)), (LidDrivenCavity(Re = 100.0, Lx = 0.5, Ly = 1.5), DGSEM(2, 5, 3)))
        c = 0.02
        st, ws = ICFD.initial_state(d, lid), ICFD.workspace(d, lid, RK3CN())
        r = (randn(size(st.U)), randn(size(st.V)))
        st.U .= r[1]; st.V .= r[2]
        ICFD.implicit_viscous!(d, ws, st, c, lid, 0.0)
        L = (similar(st.U), similar(st.V))
        ICFD.laplacian!(L, d, ws, st, lid, 0.0)
        res = max(maximum(abs, st.U .- c .* L[1] .- r[1]), maximum(abs, st.V .- c .* L[2] .- r[2]))
        @test res < 1e-10 * c * max(maximum(abs, L[1]), maximum(abs, L[2]))    # 5e-12 at most in 500 draws
        # The projection leaves no divergence, is idempotent, and does not add kinetic energy.
        st.U .= randn(size(st.U)); st.V .= randn(size(st.V))
        ωx, ωy = st.mesh.x.ω, st.mesh.y.ω
        ke0 = LA.dot(ωx, st.U .^ 2 .+ st.V .^ 2, ωy)
        ICFD.project!(d, ws, st, 0.1, lid, 0.0)
        @test ICFD.max_divergence(d, ws, st) < 1e-10
        @test LA.dot(ωx, st.U .^ 2 .+ st.V .^ 2, ωy) <= ke0
        U1, V1 = copy(st.U), copy(st.V)
        ICFD.project!(d, ws, st, 0.1, lid, 0.0)
        @test maximum(abs, st.U .- U1) < 1e-12 && maximum(abs, st.V .- V1) < 1e-12
    end
end

@testset "DGSEM time loop" begin
    for (pb, d) in ((ManufacturedSolution(), DGSEM(3, 3)), (LidDrivenCavity(Re = 1000.0, tramp = 1.0), DGSEM(3, 3)),
                    (DG_RECT, DGSEM(4, 2, 3)), (LidDrivenCavity(Re = 1000.0, tramp = 1.0, Ly = 2.0), DGSEM(2, 4, 3))),
        ts in (Euler(), AB2(), RK3(), RK3CN())
        st, ws = ICFD.initial_state(d, pb), ICFD.workspace(d, pb, ts)
        tw = ICFD.TimeWorkspace(ICFD.velocity(st))
        @test allocs(ICFD.advance!, st, tw, ws, d, pb, ts, 2, 0.0, ICFD.stable_dt(d, pb, ts)) == 0
    end
    # Exchanging x and y maps the manufactured solution on Lx x Ly with A to the one on Ly x Lx with
    # -A: the runs are each other's transposes, to rounding, on the unit square and on 2 x 1 (the
    # velocities to 2e-14, the pressures to 5e-12 after AB2's 596 steps).
    mms(Lx, Ly, A) = ManufacturedSolution(A = A, generic = true, Lx = Lx, Ly = Ly)
    for ((Lx, Ly), (Kx, Ky)) in (((1.0, 1.0), (3, 3)), ((2.0, 1.0), (4, 2))), ts in (Euler(), AB2(), RK3(), RK3CN())
        a = simulate(mms(Lx, Ly, 1.0), DGSEM(Kx, Ky, 3), ts; tend = 0.05)
        b = simulate(mms(Ly, Lx, -1.0), DGSEM(Ky, Kx, 3), ts; tend = 0.05)
        @test a.dt == b.dt
        @test maximum(abs, a.state.U .- b.state.V') < 1e-12 && maximum(abs, a.state.V .- b.state.U') < 1e-12
        @test maximum(abs, a.state.P .- b.state.P') < 1e-10
    end
end

# Halving both lengths halves the elements, so the convective limit of the default step halves and
# the viscous one is quartered.
@testset "the DGSEM's default step comes from the problem's domain" begin
    d = DGSEM(4, 3)
    dt(pb, ts) = ICFD.stable_dt(d, pb, ts)
    @test dt(LidDrivenCavity(Lx = 0.5, Ly = 0.5), RK3CN()) ≈ dt(LidDrivenCavity(), RK3CN()) / 2
    @test dt(LidDrivenCavity(Re = 10.0, Lx = 0.5, Ly = 0.5), AB2()) ≈ dt(LidDrivenCavity(Re = 10.0), AB2()) / 4
end

@testset "DGSEM against the manufactured solution" begin
    p = 3
    r = mms_convergence(K -> DGSEM(K, p), (2, 4, 8))
    @test r.order_u[end] > p + 0.5                        # about p + 1 expected
    # On 2:1 rectangles in both orientations, with square elements and with elements of aspect
    # ratio 2. Re = 10, as for MAC2 (test_rectangles.jl): the generic flow on a 2:1 rectangle loses
    # its stability at Re ≈ 17.
    for (Lx, Ly) in ((2.0, 1.0), (1.0, 2.0))
        pb = ManufacturedSolution(Re = 10.0, Lx = Lx, Ly = Ly, generic = true)
        for make in (K -> DGSEM(round(Int, Lx * K), round(Int, Ly * K), p), K -> DGSEM(K, K, p))
            r = mms_convergence(make, (4, 8); pb)
            @test r.order_u[1] > p + 0.5 && r.order_p[1] > p        # 4.19-4.50 and 4.91-6.68 observed
        end
    end
    # RK3CN shows its second order on 8 elements (2.00): on 4, at steps twice as large, the
    # third-order part of its error still outweighs the second-order one (2.3-2.4), as on MAC2.
    for (ts, q) in ((Euler(), 1), (AB2(), 2), (RK3(), 3), (RK3CN(), 2))
        r = mms_temporal_order(DGSEM(ts isa RK3CN ? 8 : 4, p), ts)
        @test abs(r.order[end] - q) < 0.15
        @test abs(r.order_p[end] - min(q, 2)) < 0.15     # the pressure: 1.05, 2.01, 2.00 and 2.00 observed
    end
end
