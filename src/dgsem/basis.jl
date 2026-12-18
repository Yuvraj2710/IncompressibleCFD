# One-dimensional nodal basis on the reference element [-1, 1] for the DGSEM: Legendre–Gauss–Lobatto
# (LGL) nodes and quadrature weights (the velocity's), Gauss–Legendre ones (the pressure's), the
# differentiation matrix of the Lagrange basis, and barycentric interpolation (Kopriva 2009, ch. 3;
# Hesthaven & Warburton 2008, app. A).

# The p + 1 LGL nodes (ascending, including ±1) and weights for polynomial degree p >= 1: Newton
# iteration on (1 - x²) P_p'(x) = 0 through the Legendre recurrence, from Chebyshev–Lobatto nodes.
function lgl_nodes_weights(p::Int)
    p >= 1 || throw(ArgumentError("polynomial degree must be at least 1"))
    n = p + 1
    x = [-cospi(k / p) for k in 0:p]
    P = zeros(n, n)
    for _ in 1:100
        P[:, 1] .= 1
        P[:, 2] .= x
        for k in 2:p
            @. P[:, k+1] = ((2k - 1) * x * P[:, k] - (k - 1) * P[:, k-1]) / k
        end
        dx = @. (x * P[:, n] - P[:, n-1]) / (n * P[:, n])
        x .-= dx
        maximum(abs, dx) <= 4eps() && break
    end
    w = @. 2 / (p * n * P[:, n]^2)
    return x, w
end

# The Legendre polynomial P_k at x, by the recurrence.
function legendre(k::Int, x)
    k == 0 && return one(x)
    p0, p1 = one(x), x
    for j in 2:k
        p0, p1 = p1, ((2j - 1) * x * p1 - (j - 1) * p0) / j
    end
    return p1
end

# The p Gauss–Legendre nodes (ascending) and weights for p >= 1, the eigenvalues of the Jacobi
# matrix of the Legendre polynomials and the squared first components of its eigenvectors (Golub &
# Welsch 1969); exact for polynomials of degree 2p - 1.
function gauss_nodes_weights(p::Int)
    p >= 1 || throw(ArgumentError("need at least one Gauss node"))
    E = eigen(SymTridiagonal(zeros(p), [k / sqrt(4k^2 - 1) for k in 1:p-1]))
    return E.values, 2 .* E.vectors[1, :] .^ 2
end

barycentric_weights(x) = [1 / prod((x[j] - x[k] for k in eachindex(x) if k != j); init = 1.0) for j in eachindex(x)]

# D[i, j] = l_j'(x_i) for the Lagrange basis l_j on the nodes x (diagonal from the row sums, so D
# differentiates constants exactly).
function derivative_matrix(x)
    λ = barycentric_weights(x)
    n = length(x)
    D = zeros(n, n)
    for j in 1:n, i in 1:n
        i == j || (D[i, j] = (λ[j] / λ[i]) / (x[i] - x[j]))
    end
    for i in 1:n
        D[i, i] = -sum(D[i, j] for j in 1:n if j != i)
    end
    return D
end

# M[r, j] = l_j(s_r): values of the Lagrange basis on the nodes x at the points s.
function interpolation_matrix(x, s)
    λ = barycentric_weights(x)
    M = zeros(length(s), length(x))
    for (r, sr) in enumerate(s)
        k = findfirst(xj -> sr == xj, x)
        if k === nothing
            t = λ ./ (sr .- x)
            M[r, :] .= t ./ sum(t)
        else
            M[r, k] = 1.0
        end
    end
    return M
end
