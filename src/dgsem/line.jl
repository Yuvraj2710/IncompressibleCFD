# The one-dimensional operators of the DGSEM, on a line of K elements across [0, L]. The velocity
# has degree p, at the p + 1 LGL nodes of each element, numbered element by element, N = K(p + 1)
# in all: every face between two elements holds two velocity nodes, the traces either side. The
# pressure has degree p - 1, at the p Gauss nodes of each element, Np = Kp in all. Equal degrees
# would not be stable: solved directly, the Stokes problem with a degree-p pressure and central
# fluxes does not converge at p = 1 and loses its order with refinement at p = 3, while this pair
# converges at p + 1 in the velocity for p = 1 to 4.
#
# On the Cartesian mesh each linear operator of the DGSEM is one of these along x combined with one
# along y (operators.jl): a face's integral is the LGL quadrature along the face, whose weights the
# 2D mass matrix divides out again, so the face terms act along the line across the face alone.
# The line ends at 0 and at L as a velocity component does on the sides there (as MAC2's lines do,
# mac/boundary.jl): its value given (:dirichlet: no-slip walls and inflow, and the normal velocity
# of a free-slip wall), its normal derivative zero (:neumann: an outflow, and the tangential
# velocity of a free-slip wall), or the line closing on itself (:periodic, at both ends), the face
# at L = 0 then joining its last element to its first as any face between elements. With the
# quadrature weights ω of the velocity nodes and ωp of the pressure nodes (the mass matrices,
# diagonal):
#   Π   interpolates the pressure to the velocity nodes, and R = Ωp⁻¹ Πᵀ Ω projects back: R Π = I,
#       as p + 1 LGL nodes integrate products of two pressures (degree 2p - 2) exactly;
#   G   the pressure's gradient at the velocity nodes in strong form, with the central flux {p} on
#       the faces between elements; at a :neumann end, an outflow, the pressure there is zero;
#   Dv  the divergence of the velocity component along the line, at the pressure nodes: R times the
#       strong form with the central flux {u}; at a :dirichlet end it takes the velocity given
#       there, whose part in u is here (zero on walls, the data's part in operators.jl), at a
#       :neumann end the velocity inside. Both read the line's ends as the normal velocity's;
#       ωp Dv = -(ω G)ᵀ whatever the ends, so the projection's operator Dv G is symmetric in ωp and
#       negative semidefinite, with the constants as its null space unless an end is :neumann;
#   Dc  the derivative of a field at the velocity nodes in strong form, with the central flux on
#       the faces between elements and none at the ends: G and Dv before their ends' terms, from
#       which the variable viscosity's stress is built (dgsem/properties.jl);
#   Lv  the velocity's Laplacian by the symmetric interior penalty method (Arnold, Brezzi, Cockburn
#       & Marini 2002), the values of :dirichlet ends imposed weakly by Nitsche's terms: Lv u +
#       g₀ lo + g₁ hi for the values g₀ at 0 and g₁ at L (lo or hi is zero at an end of another
#       kind). With the penalty (p + 1)²/h, ω Lv is symmetric and negative semidefinite up to p = 10
#       at least (0.8 times that penalty is not definite, from p = 10 on), definite unless both
#       ends are :neumann or :periodic.
# The length L scales them as it scales x: ω and ωp by L, G, Dv and ρc by 1/L, Lv, lo, hi and ρv by
# 1/L², while Π and R do not change.
struct DGLine
    K::Int                      # elements
    L::Float64                  # length, the line being [0, L]
    h::Float64                  # element size, L / K
    n::Int                      # velocity nodes per element, p + 1
    N::Int                      # velocity nodes on the line, K(p + 1)
    Np::Int                     # pressure nodes on the line, Kp
    jac::Float64                # the elements' Jacobian, h/2
    ends::Tuple{Symbol, Symbol} # how the line ends at 0 and at L: :dirichlet, :neumann or :periodic
    ξ::Vector{Float64}          # LGL nodes on the reference element [-1, 1]
    Dj::Matrix{Float64}         # derivative within an element, D/jac
    x::Vector{Float64}          # velocity node coordinates
    ω::Vector{Float64}          # and weights, jac w_i (LGL)
    xp::Vector{Float64}         # pressure node coordinates
    ωp::Vector{Float64}         # and weights (Gauss)
    Π::Matrix{Float64}          # N x Np
    R::Matrix{Float64}          # Np x N
    G::Matrix{Float64}          # N x Np
    Dv::Matrix{Float64}         # Np x N
    Dc::Matrix{Float64}         # N x N
    Lv::Matrix{Float64}         # N x N
    lo::Vector{Float64}         # response of the Laplacian to the value 1 at x = 0 (a :dirichlet end)
    hi::Vector{Float64}         # and at x = L
    ρv::Float64                 # spectral radius of Lv
    ρc::Float64                 # of the convection operator at unit speed (upwind_advection)
end

element(e, n) = (e - 1) * n + 1:e * n           # the nodes of element e

function DGLine(K::Int, L::Real, ξ, w, D, ends::Tuple{Symbol, Symbol} = (:dirichlet, :dirichlet))
    K >= 1 || throw(ArgumentError("need at least one element, not $K"))
    0 < L < Inf || throw(ArgumentError("the length must be positive and finite, not $L"))
    all(in(LINE_ENDS), ends) || throw(ArgumentError("a line ends in :neumann, :dirichlet or :periodic; got $ends"))
    (ends[1] === :periodic) == (ends[2] === :periodic) ||
        throw(ArgumentError("a periodic line is periodic at both ends; got $ends"))
    n = length(ξ)
    p, N, h = n - 1, K * n, Float64(L) / K
    jac = h / 2
    ξg, wg = gauss_nodes_weights(p)
    x = [(e - 1) * h + (ξ[i] + 1) * jac for e in 1:K for i in 1:n]
    ω = repeat(jac .* w, K)
    xp = [(e - 1) * h + (ξg[k] + 1) * jac for e in 1:K for k in 1:p]
    ωp = repeat(jac .* wg, K)
    Dj = D ./ jac
    # gradient and divergence of degree-p fields at the velocity nodes
    Gv = zeros(N, N)
    for e in 1:K
        Gv[element(e, n), element(e, n)] .= Dj
    end
    for (a, b) in faces(K, n, ends)     # central flux: the correction ({p} - p) n / ω at each trace
        Gv[a, a] -= 0.5 / ω[a];  Gv[a, b] += 0.5 / ω[a]
        Gv[b, b] += 0.5 / ω[b];  Gv[b, a] -= 0.5 / ω[b]
    end
    Dc = copy(Gv)
    Dvv = copy(Gv)                      # at a :dirichlet end (0 - u) n / ω, at a :neumann one (0 - p) n / ω
    ends[1] === :dirichlet && (Dvv[1, 1] += 1 / ω[1])
    ends[2] === :dirichlet && (Dvv[N, N] -= 1 / ω[N])
    ends[1] === :neumann && (Gv[1, 1] += 1 / ω[1])
    ends[2] === :neumann && (Gv[N, N] -= 1 / ω[N])
    Π = zeros(N, K * p)
    Πe = interpolation_matrix(ξg, ξ)
    for e in 1:K
        Π[element(e, n), element(e, p)] .= Πe
    end
    R = (Π' .* ω') ./ ωp
    τ = n^2 / h
    lap(u, g0, g1) = sipg(u, g0, g1, D, w, jac, K, τ, ends)
    E = Matrix(1.0I, N, N)
    Lv = reduce(hcat, (lap(E[:, k], 0.0, 0.0) for k in 1:N))
    r = sqrt.(ω)
    ρv = maximum(abs, eigvals(Symmetric(r .* Lv ./ r')))
    ρc = maximum(abs, eigvals(upwind_advection(Dj, ω, n, K)))
    return DGLine(K, L, h, n, N, K * p, jac, ends, collect(Float64, ξ), Dj, x, ω, xp, ωp, Π, R, Gv * Π, R * Dvv, Dc, Lv,
                  lap(zeros(N), 1.0, 0.0), lap(zeros(N), 0.0, 1.0), ρv, ρc)
end

# The faces between elements, each as the traces (a, b) either side of it, a behind: on a periodic
# line also the face at L = 0, between the last node and the first.
faces(K, n, ends) = ((e * n, mod(e * n, K * n) + 1) for e in 1:(ends[1] === :periodic ? K : K - 1))

# The SIPG Laplacian of u with the values g₀ and g₁ at the :dirichlet ends: -a(u, v)/ω for each
# nodal basis function v, with
#   a(u, v) = Σ_e ∫ u'v' - Σ_faces ({u'}[v] + [u]{v'} - τ[u][v])
#             - Σ_:dirichlet ends (∂ₙu v + (u - g) ∂ₙv - τ (u - g) v),
# [u] = u⁻ - u⁺ across a face (- on the left), ∂ₙ the derivative along the end's outward normal. A
# :neumann end adds nothing (∂ₙu = 0 there), and a periodic line's face at L = 0 is one of the faces.
# The volume integral is exact with the LGL quadrature (u'v' has degree 2p - 2).
function sipg(u, g0, g1, D, w, jac, K, τ, ends)
    n = length(w)
    N = n * K
    r, du = zeros(N), zeros(N)
    for e in 1:K
        b = element(e, n)
        du[b] .= (D * u[b]) ./ jac
        r[b] .-= D' * (w .* du[b])                  # -∫ u'v' = -Σ_k jac w_k u'_k v'_k
    end
    for (a, b) in faces(K, n, ends)
        jump, avg = u[a] - u[b], (du[a] + du[b]) / 2
        r[a] += avg - τ * jump
        r[b] -= avg - τ * jump
        r[element(cld(a, n), n)] .+= (jump / 2 / jac) .* D[n, :]
        r[element(cld(b, n), n)] .+= (jump / 2 / jac) .* D[1, :]
    end
    if ends[2] === :dirichlet
        j1 = u[N] - g1                              # x = L, outward normal +1
        r[N] += du[N] - τ * j1
        r[element(K, n)] .+= (j1 / jac) .* D[n, :]
    end
    if ends[1] === :dirichlet
        j0 = u[1] - g0                              # x = 0, outward normal -1
        r[1] += -du[1] - τ * j0
        r[element(1, n)] .-= (j0 / jac) .* D[1, :]
    end
    return r ./ (jac .* repeat(w, K))
end

# The convection operator's linear part at the velocity 1 on a periodic line: d/dx with the upwind
# flux, which the Lax–Friedrichs flux of operators.jl is at unit speed. Its spectral radius sets
# the default step's convective limit.
function upwind_advection(Dj, ω, n, K)
    N = n * K
    A = zeros(N, N)
    for e in 1:K
        A[element(e, n), element(e, n)] .= Dj
    end
    for e in 1:K                        # into the first node b of the next element: (u_a - u_b) / ω
        a, b = e * n, mod(e * n, N) + 1
        A[b, a] -= 1 / ω[b]
        A[b, b] += 1 / ω[b]
    end
    return A
end
