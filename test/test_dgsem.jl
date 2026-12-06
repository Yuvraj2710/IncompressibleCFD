# DGSEM skeleton (src/dgsem/): the basis and the problem-data plumbing are tested now; the
# manufactured-solution checks switch on by themselves once no operator in operators.jl throws.

@testset "LGL basis: quadrature, differentiation, interpolation" begin
    for p in (1, 2, 3, 5, 8)
        ξ, w = IncompressibleCFD.lgl_nodes_weights(p)
        @test ξ[1] == -1 && ξ[end] == 1 && issorted(ξ) && ξ ≈ -reverse(ξ)
        for k in 0:2p-1                                   # exact for polynomials of degree 2p - 1
            @test sum(w .* ξ .^ k) ≈ (iseven(k) ? 2 / (k + 1) : 0.0) atol = 1e-13
        end
        D = IncompressibleCFD.derivative_matrix(ξ)
        for k in 0:p                                      # exact derivative up to degree p
            @test maximum(abs, D * ξ .^ k .- (k == 0 ? zeros(p + 1) : k .* ξ .^ (k - 1))) < 1e-12
        end
        s = [-0.93, -0.2, 0.0, 0.41, 1.0]
        @test IncompressibleCFD.interpolation_matrix(ξ, s) * ξ .^ p ≈ s .^ p
    end
end

@testset "DGSEM plumbing: state, forcing, errors, centrelines" begin
    pb = ManufacturedSolution()
    for (K, p) in ((2, 3), (3, 4), (5, 3))               # centreline on a face, on a node, interpolated
        d = DGSEM(K, p)
        st = IncompressibleCFD.initial_state(d, pb)
        @test size(st.U) == (p + 1, p + 1, K, K)
        @test IncompressibleCFD.velocity_error(d, st, pb, 0.0) == 0                 # exact at the nodes
        st.P .= [IncompressibleCFD.exact_solution(pb, IncompressibleCFD.nodexy(d, Tuple(I)...)..., 0.0)[3]
                 for I in CartesianIndices(st.P)] .+ 5                     # the mean is irrelevant
        @test IncompressibleCFD.pressure_error(d, st, pb, 0.0) < 1e-13
        c = IncompressibleCFD.centerlines(d, st)
        for (pts, vals, exact) in ((c.yu, c.u_cl, y -> IncompressibleCFD.exact_solution(pb, 0.5, y, 0.0)[1]),
                                   (c.xv, c.v_cl, x -> IncompressibleCFD.exact_solution(pb, x, 0.5, 0.0)[2]))
            @test issorted(pts) && allunique(pts) && 0 < first(pts) && last(pts) < 1
            @test maximum(abs, vals .- exact.(pts)) < 5e-3                 # 0.002 when interpolated
        end
        F = map(zero, IncompressibleCFD.velocity(st))
        IncompressibleCFD.add_forcing!(F, d, IncompressibleCFD.workspace(d, pb, RK3()), pb, 0.3)
        @test F[1][2, 2, 1, 1] == IncompressibleCFD.forcing(pb, IncompressibleCFD.nodexy(d, 2, 2, 1, 1)..., 0.3)[1]
        @test 0 < IncompressibleCFD.stable_dt(d, pb, RK3CN())
    end
end

@testset "DGSEM against the manufactured solution (runs once operators.jl is written)" begin
    todo = try
        simulate(ManufacturedSolution(), DGSEM(2, 2), RK3(); maxit = 1)
        nothing
    catch e
        e isa IncompressibleCFD.DGSEMTodo ? e.method : rethrow()
    end
    if todo === nothing
        p = 3
        r = mms_convergence(K -> DGSEM(K, p), (2, 4, 8))
        @test r.order_u[end] > p + 0.5                    # about p + 1 expected
        for (ts, q) in ((AB2(), 2), (RK3(), 3), (RK3CN(), 2))
            @test abs(mms_temporal_order(DGSEM(4, p), ts).order[end] - q) < 0.2
        end
    else
        @info "DGSEM manufactured-solution checks skipped: `$todo` is not implemented yet (src/dgsem/operators.jl)"
        @test_skip todo === nothing
    end
end
