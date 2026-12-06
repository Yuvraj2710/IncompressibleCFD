using IncompressibleCFD, LinearAlgebra
import Printf: @printf

# Slowest decay rate of the discrete Stokes operator u -> P(lap u) with no-slip walls, a check
# independent of the manufactured solution: on the unit square it is 52.3447 (the first buckling
# eigenvalue of a clamped square plate). The operator is assembled column by column through the
# interface (laplacian!, then project! with dt = 1) and its eigenvalues are computed densely.
function stokes_rate(d)
    pb = LidDrivenCavity(Re = 1.0, ulid = 0.0)                     # every wall at rest
    N = d.grid.N
    ws = IncompressibleCFD.workspace(d, pb, RK3())
    st = IncompressibleCFD.initial_state(d, pb)
    U, V = IncompressibleCFD.velocity(st)
    L = map(zero, (U, V))
    iu = [CartesianIndex(i, j) for j in 2:N+1 for i in 2:N]       # interior faces
    iv = [CartesianIndex(i, j) for j in 2:N for i in 2:N+1]
    unknowns = [[(U, I) for I in iu]; [(V, I) for I in iv]]
    J = zeros(length(unknowns), length(unknowns))
    for (k, (A, I)) in enumerate(unknowns)
        U .= 0; V .= 0; A[I] = 1.0
        IncompressibleCFD.apply_bc!(d, st, pb, 0.0)
        IncompressibleCFD.laplacian!(L, d, ws, st, pb, 0.0)
        U .= L[1]; V .= L[2]
        IncompressibleCFD.apply_bc!(d, st, pb, 0.0)
        IncompressibleCFD.project!(d, ws, st, 1.0, pb, 0.0)
        J[:, k] = [U[iu]; V[iv]]
    end
    λ = eigvals(J)
    return -maximum(real, filter(l -> abs(l) > 1e-8 * maximum(abs, λ), λ))   # gradient modes give 0
end

const EXACT = 52.344691168
println("N     MAC2 rate   error      MAC4 rate   error")
for N in (8, 16, 32)
    r2, r4 = stokes_rate(MAC2(N)), stokes_rate(MAC4(N))
    @printf("%-5d %-11.6f %-10.2e %-11.6f %.2e\n", N, r2, EXACT - r2, r4, EXACT - r4)
end
