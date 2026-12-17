using IncompressibleCFD, LinearAlgebra
import Printf: @printf, @sprintf

# Slowest decay rate of the discrete Stokes operator u -> P(lap u) with no-slip walls, a check
# independent of the manufactured solution: on the unit square it is 52.3447 (the first buckling
# eigenvalue of a clamped square plate). The operator is assembled column by column through the
# interface (laplacian!, then project! with dt = 1) and its eigenvalues are computed densely.
function stokes_rate(d, pb = LidDrivenCavity(Re = 1.0, ulid = 0.0))     # every wall at rest
    ws = IncompressibleCFD.workspace(d, pb, RK3())
    st = IncompressibleCFD.initial_state(d, pb)
    Nx, Ny = st.grid.Nx, st.grid.Ny
    U, V = IncompressibleCFD.velocity(st)
    L = map(zero, (U, V))
    iu = [CartesianIndex(i, j) for j in 2:Ny+1 for i in 2:Nx]       # interior faces
    iv = [CartesianIndex(i, j) for j in 2:Ny for i in 2:Nx+1]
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

# The same for the DGSEM, every velocity node an unknown (its walls are weak).
function stokes_rate(d::DGSEM, pb = LidDrivenCavity(Re = 1.0, ulid = 0.0))
    ws = IncompressibleCFD.workspace(d, pb, RK3())
    st = IncompressibleCFD.initial_state(d, pb)
    U, V = IncompressibleCFD.velocity(st)
    L = map(zero, (U, V))
    n = length(U)
    J = zeros(2n, 2n)
    for k in 1:2n
        U .= 0; V .= 0
        k <= n ? (U[k] = 1.0) : (V[k-n] = 1.0)
        IncompressibleCFD.laplacian!(L, d, ws, st, pb, 0.0)
        U .= L[1]; V .= L[2]
        IncompressibleCFD.project!(d, ws, st, 1.0, pb, 0.0)
        J[:, k] = [vec(U); vec(V)]
    end
    λ = eigvals(J)
    return -maximum(real, filter(l -> abs(l) > 1e-8 * maximum(abs, λ), λ))
end

# The reference rate on [0, Lx] x [0, Ly] by the Rayleigh–Ritz method: the slowest Stokes mode is the
# lowest buckling mode of the clamped plate, Δ²ψ = -λ Δψ with ψ = ∂ψ/∂n = 0. On [-1, 1]² the tensor
# basis (1 - ξ²)² P_m(ξ) (1 - η²)² P_n(η), m, n < M (Legendre P_m), meets the clamped conditions, and
# Gauss–Legendre quadrature integrates its products exactly. With M = 28 the rate is converged to
# nine digits and the unit square's comes out as 52.344691169.
function gauss_legendre(q)
    E = eigen(SymTridiagonal(zeros(q), [k / sqrt(4k^2 - 1) for k in 1:q-1]))
    return E.values, 2 .* E.vectors[1, :] .^ 2
end

function plate_basis(M, ξ)                     # (1 - ξ²)² P_m(ξ) and two derivatives, m = 0..M-1
    P, dP, d2P = zeros(length(ξ), M + 1), zeros(length(ξ), M + 1), zeros(length(ξ), M + 1)
    P[:, 1] .= 1; P[:, 2] .= ξ; dP[:, 2] .= 1
    for m in 1:M-1                             # Bonnet's recursion and its derivatives
        @. P[:, m+2] = ((2m + 1) * ξ * P[:, m+1] - m * P[:, m]) / (m + 1)
        @. dP[:, m+2] = dP[:, m] + (2m + 1) * P[:, m+1]
        @. d2P[:, m+2] = d2P[:, m] + (2m + 1) * dP[:, m+1]
    end
    w, w1, w2 = (1 .- ξ .^ 2) .^ 2, -4 .* ξ .* (1 .- ξ .^ 2), -4 .+ 12 .* ξ .^ 2
    P, dP, d2P = P[:, 1:M], dP[:, 1:M], d2P[:, 1:M]
    return w .* P, w1 .* P .+ w .* dP, w2 .* P .+ 2 .* w1 .* dP .+ w .* d2P
end

function ritz_rate(Lx, Ly; M = 28)
    ξ, wq = gauss_legendre(M + 6)
    φ, φ1, φ2 = plate_basis(M, ξ)
    W = Diagonal(wq)
    A0, A1, A2 = φ' * W * φ, φ1' * W * φ1, φ2' * W * φ2
    ax, ay = (2 / Lx)^2, (2 / Ly)^2            # d²/dx² = ax d²/dξ² on [0, Lx]
    K = ax^2 * kron(A0, A2) + ay^2 * kron(A2, A0) + 2ax * ay * kron(A1, A1)     # ∫ (Δψ)²
    G = ax * kron(A0, A1) + ay * kron(A1, A0)                                   # ∫ |∇ψ|²
    return minimum(eigvals(Symmetric(K), Symmetric(G)))
end

const EXACT = 52.344691168
println("N     MAC2 rate   error      MAC4 rate   error")
for N in (8, 16, 32)
    r2, r4 = stokes_rate(MAC2(N)), stokes_rate(MAC4(N))
    @printf("%-5d %-11.6f %-10.2e %-11.6f %.2e\n", N, r2, EXACT - r2, r4, EXACT - r4)
end

# MAC2 on the 2:1 rectangle, with square cells and with cells of aspect ratio 2.
ref = ritz_rate(2.0, 1.0)
@printf("\n2 x 1 rectangle, Rayleigh–Ritz rate %.6f (unit square %.9f)\n", ref, ritz_rate(1.0, 1.0))
println("cells     MAC2 rate   error      order")
for cells in (((16, 8), (32, 16), (48, 24)), ((16, 16), (32, 32)))
    errs = Float64[]
    for (k, (Nx, Ny)) in enumerate(cells)
        r = stokes_rate(MAC2(Nx, Ny), LidDrivenCavity(Re = 1.0, ulid = 0.0, Lx = 2.0))
        push!(errs, ref - r)
        order = k == 1 ? NaN : log(errs[k-1] / errs[k]) / log(Ny / cells[k-1][2])
        @printf("%-9s %-11.6f %-10.2e %.2f\n", "$Nx x $Ny", r, ref - r, order)
    end
end

# The DGSEM by p, on the unit square and on 2 x 1 and 1 x 2 with square elements and with elements
# of aspect ratio 2.
println("\nDGSEM, error of the rate by p = 2:7")
for (Lx, Ly, Kx, Ky) in ((1.0, 1.0, 2, 2), (2.0, 1.0, 4, 2), (2.0, 1.0, 2, 2), (1.0, 2.0, 2, 4), (1.0, 2.0, 2, 2))
    r = ritz_rate(Lx, Ly)
    errs = [r - stokes_rate(DGSEM(Kx, Ky, p), LidDrivenCavity(Re = 1.0, ulid = 0.0, Lx = Lx, Ly = Ly)) for p in 2:7]
    @printf("%g x %g, %d x %d elements: %s\n", Lx, Ly, Kx, Ky, join((@sprintf("%.2e", e) for e in errs), " "))
end
