# Nodal discontinuous Galerkin spectral element method (DGSEM) on a uniform K x K mesh of square
# elements with LGL nodes of degree p: types, mesh, state, and the problem-data side of the
# Discretization interface (interface.jl). The numerical operators are in operators.jl.
struct DGSEM <: Discretization
    K::Int                      # elements per side
    p::Int                      # polynomial degree of velocity and pressure
    h::Float64                  # element size, 1 / K
    ξ::Vector{Float64}          # LGL nodes on [-1, 1]
    w::Vector{Float64}          # LGL quadrature weights
    D::Matrix{Float64}          # D[i, j] = l_j'(ξ_i) on the reference element
end

function DGSEM(K::Int, p::Int)
    K >= 1 || throw(ArgumentError("need at least one element per side"))
    ξ, w = lgl_nodes_weights(p)
    return DGSEM(K, p, 1 / K, ξ, w, derivative_matrix(ξ))
end

# A field holds one value per node and element: A[i, j, ex, ey] at node (ξ_i, ξ_j) of element
# (ex, ey), which covers [(ex-1)h, ex h] x [(ey-1)h, ey h]. With LGL collocation the mass matrix is
# diagonal, (h/2)² w_i w_j. Velocity and pressure share the nodes; a lower-degree pressure space
# would change P's size and update_pressure!.
struct DGState
    U::Array{Float64, 4}
    V::Array{Float64, 4}
    P::Array{Float64, 4}
end
velocity(s::DGState) = (s.U, s.V)
pressure(s::DGState) = s.P

struct DGWorkspace
    Φ::Array{Float64, 4}        # pressure increment, written by project!
    div::Array{Float64, 4}      # divergence of u*, written by project!, read by update_pressure!
    # Add the operators and solvers here: SIPG Poisson and Helmholtz operators, preconditioners
    # (one per Helmholtz coefficient c for RK3CN), scratch arrays.
end

field(d::DGSEM) = zeros(d.p + 1, d.p + 1, d.K, d.K)
node_x(d::DGSEM, i, e) = (e - 1 + (d.ξ[i] + 1) / 2) * d.h           # coordinate of node i in element e
nodexy(d::DGSEM, i, j, ex, ey) = (node_x(d, i, ex), node_x(d, j, ey))

# The mesh covers the unit square only (the default of supports_domain): the methods here that take
# the problem refuse any other domain, as simulate does, and the operators rely on that check. The
# operators impose the cavity's walls only (the default of supports_boundary_conditions), which
# workspace checks.
function workspace(d::DGSEM, pb, ts)
    check_domain(d, pb)
    check_boundary_conditions(d, pb)
    return DGWorkspace(field(d), field(d))
end

function initial_state(d::DGSEM, pb)
    check_domain(d, pb)
    st = DGState(field(d), field(d), field(d))
    if has_initial_velocity(pb)
        for I in CartesianIndices(st.U)
            st.U[I], st.V[I] = initial_velocity(pb, nodexy(d, Tuple(I)...)...)
        end
    end
    return st
end

function add_forcing!(F, d::DGSEM, ws, pb, t)
    check_domain(d, pb)
    for I in CartesianIndices(F[1])
        fu, fv = forcing(pb, nodexy(d, Tuple(I)...)..., t)
        F[1][I] += fu
        F[2][I] += fv
    end
    return nothing
end

# Rough estimates with the usual DG scalings, h / (p + 1)² for convection and h² / (p + 1)⁴ for
# explicit viscosity; tune the factors with a stability sweep like studies/rk3_stability.jl.
function stable_dt(d::DGSEM, pb, ts)
    check_domain(d, pb)
    U, nu = velocity_scale(pb), viscosity(pb)
    dt = 0.5 * d.h / ((d.p + 1)^2 * U)
    uses_implicit_viscous(ts) || (dt = min(dt, 0.1 * d.h^2 / ((d.p + 1)^4 * nu)))
    return dt
end

# Pointwise, because velocity and pressure share the nodes.
function update_pressure!(d::DGSEM, ws::DGWorkspace, st::DGState, nu_cn)
    @. st.P += ws.Φ - 0.5 * nu_cn * ws.div
    return nothing
end

# Values on the line through the cavity centre: dim = 1 gives A along x = 0.5 as a function of y,
# dim = 2 along y = 0.5 as a function of x. The line is an element interface when K is even (the
# two traces are averaged) and runs through element centres when K is odd (interpolated); along
# it, the duplicate nodes on interfaces are averaged and the wall nodes dropped.
function line_profile(d::DGSEM, A, dim)
    B = dim == 1 ? A : permutedims(A, (2, 1, 4, 3))       # put the fixed coordinate first
    K, p = d.K, d.p
    if iseven(K)
        L = (B[p+1, :, K ÷ 2, :] .+ B[1, :, K ÷ 2 + 1, :]) ./ 2
    else
        r = interpolation_matrix(d.ξ, [0.0])
        L = sum(r[1, i] .* B[i, :, (K + 1) ÷ 2, :] for i in 1:p+1)
    end
    pts, vals = Float64[], Float64[]
    for e in 1:K
        for j in 2:p
            push!(pts, node_x(d, j, e)); push!(vals, L[j, e])
        end
        e < K && (push!(pts, e * d.h); push!(vals, (L[p+1, e] + L[1, e+1]) / 2))
    end
    return pts, vals
end

function centerlines(d::DGSEM, st::DGState)
    yu, u_cl = line_profile(d, st.U, 1)
    xv, v_cl = line_profile(d, st.V, 2)
    return (; yu, u_cl, xv, v_cl)
end

function velocity_error(d::DGSEM, st::DGState, pb, t)
    check_exact(pb)
    check_domain(d, pb)
    e = 0.0
    for I in CartesianIndices(st.U)
        u, v, _ = exact_solution(pb, nodexy(d, Tuple(I)...)..., t)
        e = max(e, abs(st.U[I] - u), abs(st.V[I] - v))
    end
    return e
end

# Mean over the unit cavity by LGL quadrature (the nodes are not uniformly spaced).
function domain_mean(d::DGSEM, A)
    s = 0.0
    for I in CartesianIndices(A)
        i, j = Tuple(I)
        s += d.w[i] * d.w[j] * A[I]
    end
    return s * (d.h / 2)^2
end

function pressure_error(d::DGSEM, st::DGState, pb, t)
    check_exact(pb)
    check_domain(d, pb)
    pex = similar(st.P)
    for I in CartesianIndices(pex)
        pex[I] = exact_solution(pb, nodexy(d, Tuple(I)...)..., t)[3]
    end
    return maximum(abs, (st.P .- domain_mean(d, st.P)) .- (pex .- domain_mean(d, pex)))
end
