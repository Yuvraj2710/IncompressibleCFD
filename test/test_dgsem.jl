# The DGSEM (src/dgsem/): basis, 1D operators, the 2D operators' properties, and its orders against
# the manufactured solution.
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

@testset "DGSEM plumbing: state, forcing, errors, centrelines" begin
    pb = ManufacturedSolution()
    for (K, p) in ((2, 3), (3, 4), (5, 3))               # centreline on a face, on a node, interpolated
        d = DGSEM(K, p)
        st = ICFD.initial_state(d, pb)
        @test size(st.U) == (K * (p + 1), K * (p + 1)) && size(st.P) == (K * p, K * p)
        @test ICFD.velocity_error(d, st, pb, 0.0) == 0                 # exact at the nodes
        st.P .= [ICFD.exact_solution(pb, ICFD.pressure_nodexy(d, Tuple(I)...)..., 0.0)[3]
                 for I in CartesianIndices(st.P)] .+ 5                 # the mean is irrelevant
        @test ICFD.pressure_error(d, st, pb, 0.0) < 1e-13
        c = ICFD.centerlines(d, st)
        for (pts, vals, exact) in ((c.yu, c.u_cl, y -> ICFD.exact_solution(pb, 0.5, y, 0.0)[1]),
                                   (c.xv, c.v_cl, x -> ICFD.exact_solution(pb, x, 0.5, 0.0)[2]))
            @test issorted(pts) && allunique(pts) && 0 < first(pts) && last(pts) < 1
            @test maximum(abs, vals .- exact.(pts)) < 5e-3                 # 0.002 when interpolated
        end
        F = map(zero, ICFD.velocity(st))
        ICFD.add_forcing!(F, d, ICFD.workspace(d, pb, RK3()), pb, 0.3)
        @test F[1][2, 3] == ICFD.forcing(pb, ICFD.nodexy(d, 2, 3)..., 0.3)[1]
        @test 0 < ICFD.stable_dt(d, pb, RK3CN())
    end
    # point_value: exact on polynomials of degree p in each element, wherever the point (walls,
    # faces, corners), and the mean of the two traces on a face between elements.
    d = DGSEM(3, 4)
    f(x, y) = x^4 - 2x^2 * y^3 + y^4 + 0.3x * y
    A = [f(ICFD.nodexy(d, I, J)...) for I in 1:d.line.N, J in 1:d.line.N]
    for (x, y) in ((0.0, 0.0), (1.0, 1.0), (0.123, 0.987), (1 / 3, 0.5), (2 / 3, 1 / 3), (0.999, 0.001))
        @test ICFD.point_value(d, A, x, y) ≈ f(x, y) atol = 1e-14
    end
    A[1:d.p+1, :] .+= 1                                    # a jump of 1 across the face x = 1/3
    @test ICFD.point_value(d, A, 1 / 3, 0.4) ≈ f(1 / 3, 0.4) + 0.5
    @test ICFD.point_value(d, A, 0.2, 0.4) ≈ f(0.2, 0.4) + 1
    @test_throws ArgumentError ICFD.point_value(d, A, 1.01, 0.5)
end

@testset "DGSEM 1D operators" begin
    for (K, p) in ((1, 1), (3, 2), (4, 5))
        l = DGSEM(K, p).line
        @test l.R * l.Π ≈ LA.I                                # LGL integrates two pressures exactly
        @test l.ωp .* l.Dv ≈ -(l.ω .* l.G)'                # the divergence is the gradient's adjoint
        @test maximum(abs, l.G * ones(l.Np)) < 1e-12       # constants have no gradient
        A = -(l.ω .* l.Lv)                                 # SIPG: symmetric positive definite
        @test A ≈ A' && LA.isposdef(LA.Symmetric((A + A') / 2))
        x = l.x
        @test maximum(abs, l.Lv * (2 .+ 3x) .+ 2 .* l.lo .+ 5 .* l.hi) < 1e-9 * l.ρv     # exact on lines,
        p >= 2 && @test maximum(abs, l.Lv * x .^ 2 .+ l.hi .- 2) < 1e-9 * l.ρv        # and on parabolas
    end
    l = DGSEM(4, 4).line                                   # smallest eigenvalue of -d²/dx², π²
    @test minimum(LA.eigvals(LA.Symmetric(-(sqrt.(l.ω) .* l.Lv ./ sqrt.(l.ω)')))) ≈ π^2 rtol = 1e-4
end

# The manufactured velocity and its exact terms at the nodes.
function mms_terms(d, pb)
    terms = map(CartesianIndices((d.line.N, d.line.N))) do I
        x, y = ICFD.nodexy(d, Tuple(I)...)
        Sx, Sx1, Sx2, Sx3 = ICFD.mms_S(pb, x, 1.0)
        Sy, Sy1, Sy2, Sy3 = ICFD.mms_S(pb, y, 1.0)
        u, v = Sx * Sy1, -Sx1 * Sy
        (; u, v, cu = u * Sx1 * Sy1 + v * Sx * Sy2, cv = -u * Sx2 * Sy - v * Sx1 * Sy1,
           lu = Sx2 * Sy1 + Sx * Sy3, lv = -(Sx3 * Sy + Sx1 * Sy2))
    end
    return map(k -> getfield.(terms, k), (u = :u, v = :v, cu = :cu, cv = :cv, lu = :lu, lv = :lv))
end

@testset "DGSEM convection" begin
    pb = ManufacturedSolution(generic = true)
    # Skew-symmetric: with no jumps across element faces and the walls at rest (no Lax–Friedrichs
    # dissipation), it neither creates nor destroys kinetic energy, whatever the divergence.
    for (K, p) in ((3, 2), (2, 5))
        d = DGSEM(K, p)
        st, ws, ω = ICFD.initial_state(d, pb), ICFD.workspace(d, pb, RK3()), d.line.ω
        uniq = [(e - 1) * p + i for e in 1:K for i in 1:p+1]     # the node of the global grid
        for _ in 1:3
            a, b = randn(K * p + 1, K * p + 1), randn(K * p + 1, K * p + 1)
            for A in (a, b)
                A[[1, end], :] .= 0; A[:, [1, end]] .= 0
            end
            st.U .= a[uniq, uniq]; st.V .= b[uniq, uniq]
            C = (similar(st.U), similar(st.V))
            ICFD.convection!(C, d, ws, st, pb, 0.0)
            ke = LA.dot(ω, st.U .* C[1] .+ st.V .* C[2], ω)
            @test abs(ke) < 1e-12 * LA.dot(ω, abs.(st.U .* C[1]) .+ abs.(st.V .* C[2]), ω)
        end
    end
    # Its truncation error is of order p, as the derivative of the interpolant is.
    e = map((8, 16)) do K
        d = DGSEM(K, 3)
        st, ws, ex = ICFD.initial_state(d, pb), ICFD.workspace(d, pb, RK3()), mms_terms(d, pb)
        C = (similar(st.U), similar(st.V))
        ICFD.convection!(C, d, ws, st, pb, 0.0)
        max(maximum(abs, C[1] .- ex.cu), maximum(abs, C[2] .- ex.cv))
    end
    @test log2(e[1] / e[2]) > 2.7
end

@testset "DGSEM viscous terms and projection" begin
    pb = ManufacturedSolution(generic = true)
    # The implicit viscous solve converges at p + 1 and inverts I - c L exactly, L being laplacian!,
    # here with the lid's velocity on the north wall.
    e = map((4, 8)) do K
        d, c = DGSEM(K, 3), 0.01
        st, ws, ex = ICFD.initial_state(d, pb), ICFD.workspace(d, pb, RK3CN()), mms_terms(d, pb)
        st.U .= ex.u .- c .* ex.lu
        st.V .= ex.v .- c .* ex.lv
        ICFD.implicit_viscous!(d, ws, st, c, pb, 0.0)
        max(maximum(abs, st.U .- ex.u), maximum(abs, st.V .- ex.v))
    end
    @test log2(e[1] / e[2]) > 3.6
    lid = LidDrivenCavity(Re = 100.0)
    d, c = DGSEM(3, 4), 0.02
    st, ws = ICFD.initial_state(d, lid), ICFD.workspace(d, lid, RK3CN())
    r = (randn(size(st.U)), randn(size(st.V)))
    st.U .= r[1]; st.V .= r[2]
    ICFD.implicit_viscous!(d, ws, st, c, lid, 0.0)
    L = (similar(st.U), similar(st.V))
    ICFD.laplacian!(L, d, ws, st, lid, 0.0)
    @test maximum(abs, st.U .- c .* L[1] .- r[1]) < 1e-11 && maximum(abs, st.V .- c .* L[2] .- r[2]) < 1e-11
    # The projection leaves no divergence, is idempotent, and does not add kinetic energy.
    st.U .= randn(size(st.U)); st.V .= randn(size(st.V))
    ω = d.line.ω
    ke0 = LA.dot(ω, st.U .^ 2 .+ st.V .^ 2, ω)
    ICFD.project!(d, ws, st, 0.1, lid, 0.0)
    @test ICFD.max_divergence(d, ws, st) < 1e-10
    @test LA.dot(ω, st.U .^ 2 .+ st.V .^ 2, ω) <= ke0
    U1, V1 = copy(st.U), copy(st.V)
    ICFD.project!(d, ws, st, 0.1, lid, 0.0)
    @test maximum(abs, st.U .- U1) < 1e-12 && maximum(abs, st.V .- V1) < 1e-12
end

@testset "DGSEM time loop" begin
    for pb in (ManufacturedSolution(), LidDrivenCavity(Re = 1000.0, tramp = 1.0)), ts in (Euler(), AB2(), RK3(), RK3CN())
        d = DGSEM(3, 3)
        st, ws = ICFD.initial_state(d, pb), ICFD.workspace(d, pb, ts)
        tw = ICFD.TimeWorkspace(ICFD.velocity(st))
        @test allocs(ICFD.advance!, st, tw, ws, d, pb, ts, 2, 0.0, ICFD.stable_dt(d, pb, ts)) == 0
    end
    # Exchanging x and y maps the manufactured solution with A to the one with -A: the runs are
    # each other's transposes, to rounding.
    for ts in (RK3(), RK3CN())
        a, b = (simulate(ManufacturedSolution(A = A, generic = true), DGSEM(3, 3), ts; tend = 0.05).state for A in (1.0, -1.0))
        @test maximum(abs, a.U .- b.V') < 1e-12 && maximum(abs, a.V .- b.U') < 1e-12
        @test maximum(abs, a.P .- b.P') < 1e-11
    end
end

@testset "DGSEM against the manufactured solution" begin
    p = 3
    r = mms_convergence(K -> DGSEM(K, p), (2, 4, 8))
    @test r.order_u[end] > p + 0.5                        # about p + 1 expected
    # RK3CN shows its second order on 8 elements (2.00): on 4, at steps twice as large, the
    # third-order part of its error still outweighs the second-order one (2.3-2.4), as on MAC2.
    for (ts, q) in ((Euler(), 1), (AB2(), 2), (RK3(), 3), (RK3CN(), 2))
        @test abs(mms_temporal_order(DGSEM(ts isa RK3CN ? 8 : 4, p), ts).order[end] - q) < 0.15
    end
end
