using IncompressibleCFD, LinearAlgebra
import Printf: @printf, @sprintf
const ICFD = IncompressibleCFD

# Linear stability of the steady manufactured flow (src/problems.jl) on MAC2, which bounds the Re at
# which steady manufactured-solution runs mean anything: above the critical Re a run can settle on
# another steady state, with its residual below tol and no warning. The Jacobian of
# u -> -C(u) + ν L(u) at the manufactured velocity (projected to be discretely divergence-free) is
# taken on the divergence-free fields, an orthonormal basis Q of the null space of the divergence (on
# the uniform MAC grid the projection is orthogonal). The base flow does not depend on Re, so the
# Jacobian is Jc + Jl / Re, and the critical Re, where its leading eigenvalue crosses zero, follows
# by bisection.
function stability_matrices(Nx, Ny, Lx, Ly; generic = false)
    pb = ManufacturedSolution(Re = 1.0, Lx = Lx, Ly = Ly, generic = generic)
    st = ICFD.initial_state(MAC2(Nx, Ny), pb)
    g, U, V = st.grid, st.U, st.V
    bcs = ICFD.boundary_conditions(pb)
    ICFD.apply_bc!(U, V, g, bcs, 0.0)
    ICFD.project!(U, V, zeros(Nx, Ny), ICFD.FFTSolver(g, bcs), g, 1.0, bcs, 0.0)
    iu = [CartesianIndex(i, j) for j in 2:Ny+1 for i in 2:Nx]       # interior faces
    iv = [CartesianIndex(i, j) for j in 2:Ny for i in 2:Nx+1]
    unknowns = [[(U, I) for I in iu]; [(V, I) for I in iv]]
    n = length(unknowns)
    pack(A, B) = [A[iu]; B[iv]]
    Cu, Cv, Lu, Lv, D = zero(U), zero(V), zero(U), zero(V), zeros(Nx, Ny)
    Jc, Jl, Dm = zeros(n, n), zeros(n, n), zeros(Nx * Ny, n)
    U0, V0 = copy(U), copy(V)
    for (k, (A, I)) in enumerate(unknowns)
        # central convection is quadratic in u, so the central difference is exact up to rounding
        F = map((1e-3, -1e-3)) do ε
            U .= U0; V .= V0
            A[I] += ε
            ICFD.apply_bc!(U, V, g, bcs, 0.0)
            ICFD.convection!(Cu, Cv, U, V, g, Central())
            -pack(Cu, Cv)
        end
        Jc[:, k] = (F[1] - F[2]) / 2e-3
        U .= 0; V .= 0; A[I] = 1.0
        ICFD.apply_bc!(U, V, g, bcs, 0.0)
        ICFD.laplacian!(Lu, Lv, U, V, g)
        Jl[:, k] = pack(Lu, Lv)
        ICFD.divergence!(D, U, V, g)
        Dm[:, k] = vec(D)
    end
    Q = nullspace(Dm)
    return Q' * Jc * Q, Q' * Jl * Q
end

leading(Ac, Al, Re) = maximum(real, eigvals(Ac + Al / Re))

function critical_re(Ac, Al; lo = 5.0, hi = 400.0)
    leading(Ac, Al, hi) < 0 && return Inf                # stable up to hi
    leading(Ac, Al, lo) > 0 && return 0.0
    while hi / lo > 1 + 1e-4
        mid = sqrt(lo * hi)
        leading(Ac, Al, mid) > 0 ? (hi = mid) : (lo = mid)
    end
    return sqrt(lo * hi)
end

println("Critical Re of the steady manufactured flow (MAC2, central convection)")
for (Lx, Ly, grids) in ((1.0, 1.0, ((16, 16), (32, 32))), (2.0, 1.0, ((24, 12), (32, 16), (48, 24))),
                        (1.0, 2.0, ((12, 24), (16, 32)))), generic in (false, true)
    for (Nx, Ny) in grids
        Rc = critical_re(stability_matrices(Nx, Ny, Lx, Ly; generic)...)
        @printf("%-8s %g x %g  %2d x %-2d  %s\n", generic ? "generic" : "default", Lx, Ly, Nx, Ny,
                isinf(Rc) ? "stable up to Re = 400" : @sprintf("Re_c = %.2f", Rc))
        flush(stdout)
    end
end
