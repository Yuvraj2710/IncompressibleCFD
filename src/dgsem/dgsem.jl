# Nodal discontinuous Galerkin spectral element method (DGSEM) on a uniform K x K mesh of square
# elements, the velocity of degree p at LGL nodes and the pressure of degree p - 1 at Gauss nodes
# (line.jl): types, mesh, state, and the problem-data side of the
# Discretization interface (interface.jl). The 1D operators are in line.jl, the 2D ones in
# operators.jl.
struct DGSEM <: Discretization
    K::Int                      # elements per side
    p::Int                      # polynomial degree of the velocity (the pressure's is p - 1)
    h::Float64                  # element size, 1 / K
    ξ::Vector{Float64}          # LGL nodes on [-1, 1]
    w::Vector{Float64}          # LGL quadrature weights
    D::Matrix{Float64}          # D[i, j] = l_j'(ξ_i) on the reference element
    line::DGLine                # the 1D operators, the same along x and along y (line.jl)
end

function DGSEM(K::Int, p::Int)
    K >= 1 || throw(ArgumentError("need at least one element per side"))
    ξ, w = lgl_nodes_weights(p)
    D = derivative_matrix(ξ)
    return DGSEM(K, p, 1 / K, ξ, w, D, DGLine(K, ξ, w, D))
end

# A velocity component holds one value per node: A[I, J] at the node (x[I], x[J]) of d.line,
# I = (ex - 1)(p + 1) + i for the LGL node i of the ex-th element along x, and J likewise along y.
# Each element is a (p + 1) x (p + 1) block, and the nodes on a face between two elements appear
# twice, once in each. The pressure, of degree p - 1, is laid out alike on the Gauss nodes
# (xp[I], xp[J]), p x p to an element. The mass matrices are diagonal, ω_I ω_J and ωp_I ωp_J.
# The state also carries a buffer for the products that take the pressure to the velocity nodes
# and back: add_pressure_gradient! receives the state but no workspace.
struct DGState
    U::Matrix{Float64}
    V::Matrix{Float64}
    P::Matrix{Float64}
    T::Matrix{Float64}          # Np x N
end
DGState(d::DGSEM) = DGState(field(d), field(d), pressure_field(d), zeros(d.line.Np, d.line.N))
velocity(s::DGState) = (s.U, s.V)
pressure(s::DGState) = s.P

# Solvers and buffers of a run. The projection's operator Dv G along x plus along y and the
# Laplacian Lv along x plus along y are inverted by fast diagonalization (solvers.jl): each is
# symmetric in the weights of its line, so DenseLine(A, ω) diagonalizes it with real eigenvalues.
struct DGWorkspace{F, W}
    Φ::Matrix{Float64}          # pressure increment, written by project!
    div::Matrix{Float64}        # divergence of u*, written by project!, read by update_pressure!
    b::Matrix{Float64}          # right-hand side of the pressure solve
    R::Matrix{Float64}          # of the viscous solves
    p::F                        # the projection's solver
    v::F                        # the viscous solver, (I - c Lv ⊕ Lv)⁻¹ for any c
    ut::W                       # each wall's tangential velocity at the nodes along it (wall_velocity!)
    zero::Vector{Float64}       # the walls' normal velocity
end

field(d::DGSEM) = zeros(d.line.N, d.line.N)
pressure_field(d::DGSEM) = zeros(d.line.Np, d.line.Np)
nodexy(d::DGSEM, I, J) = (d.line.x[I], d.line.x[J])
pressure_nodexy(d::DGSEM, I, J) = (d.line.xp[I], d.line.xp[J])

# The mesh covers the unit square only (the default of supports_domain): the methods here that take
# the problem refuse any other domain, as simulate does, and the operators rely on that check. The
# operators impose the cavity's walls only (the default of supports_boundary_conditions), which
# workspace checks.
function workspace(d::DGSEM, pb, ts)
    check_domain(d, pb)
    check_boundary_conditions(d, pb)
    l = d.line
    p = DenseLine(l.Dv * l.G, l.ωp; singular = true)
    v = DenseLine(l.Lv, l.ω)
    ut = (south = zeros(l.N), east = zeros(l.N), north = zeros(l.N), west = zeros(l.N))
    return DGWorkspace(pressure_field(d), pressure_field(d), pressure_field(d), field(d), FastDiag(p, p),
                       FastDiag(v, v), ut, zeros(l.N))
end

function initial_state(d::DGSEM, pb)
    check_domain(d, pb)
    st = DGState(d)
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

# Default steps from the spectral radii of the 1D operators (line.jl): convection's is at most
# (|u| + |v|) ρc <= 2U ρc, U the velocity scale, and the Laplacian's ν ρv along x plus along y.
# RK3 is stable to √3 on the imaginary axis and 2.51 on the negative real one; Euler and AB2 need
# ν/U² terms against convection, as MAC2's do (stepsize.jl). The safety factors were measured on
# the cavity (impulsive start, K = 4-16, p = 3-7, Re = 100 and 1000; studies/dgsem_stability.jl
# reruns the worst cases) and keep a margin of at least 1.4. Where viscosity limits the explicit
# schemes' steps (Re = 100), they stay stable to 0.7 of the step above at p = 3 and to 1.0 at p = 5
# and 7, where convection limits them (Re = 1000), to 1.4 at least; RK3CN stays stable to 2.5
# times its step at Re = 100 and 2.0 at Re = 1000.
function stable_dt(d::DGSEM, pb, ts)
    check_domain(d, pb)
    U, nu = velocity_scale(pb), viscosity(pb)
    λc, λv = 2U * d.line.ρc, 2nu * d.line.ρv
    return dg_safety(ts) * dg_dt(ts, λc, λv, nu / U^2)
end
dg_dt(::Euler, λc, λv, νU) = min(1 / λc, 2 / λv, 2νU)
dg_dt(::AB2, λc, λv, νU) = min(1 / λc, 1 / λv, νU)
dg_dt(::RK3, λc, λv, νU) = min(sqrt(3) / λc, 2.51 / λv)
dg_dt(::RK3CN, λc, λv, νU) = sqrt(3) / λc
dg_safety(::TimeScheme) = 0.5
dg_safety(::RK3CN) = 1.4

# Pointwise at the pressure nodes, where project! leaves both φ and ∇·u*.
function update_pressure!(d::DGSEM, ws::DGWorkspace, st::DGState, nu_cn)
    @. st.P += ws.Φ - 0.5 * nu_cn * ws.div
    return nothing
end

# Values on the line through the cavity centre: dim = 1 gives A along x = 0.5 as a function of y,
# dim = 2 along y = 0.5 as a function of x. The line is a face between elements when K is even (the
# two traces are averaged) and runs through element centres when K is odd (interpolated); along
# it, the two nodes on each face between elements are averaged and the wall nodes dropped.
function line_profile(d::DGSEM, A, dim)
    B = dim == 1 ? A : permutedims(A)              # put the fixed coordinate first
    K, p, n, x = d.K, d.p, d.p + 1, d.line.x
    if iseven(K)
        a = (K ÷ 2) * n
        L = (B[a, :] .+ B[a + 1, :]) ./ 2
    else
        L = vec(interpolation_matrix(d.ξ, [0.0]) * B[element((K + 1) ÷ 2, n), :])
    end
    pts, vals = Float64[], Float64[]
    for e in 1:K
        o = (e - 1) * n
        for j in 2:p
            push!(pts, x[o + j]); push!(vals, L[o + j])
        end
        e < K && (push!(pts, e * d.h); push!(vals, (L[o + n] + L[o + n + 1]) / 2))
    end
    return pts, vals
end

function centerlines(d::DGSEM, st::DGState)
    yu, u_cl = line_profile(d, st.U, 1)
    xv, v_cl = line_profile(d, st.V, 2)
    return (; yu, u_cl, xv, v_cl)
end

# A velocity component's polynomial at (x, y) in the unit square. Interpolating between the nodes
# instead would add an error of its own. A point on a face between two elements gets the mean of
# their traces, as in line_profile.
point_value(d::DGSEM, A, x, y) = dot(line_weights(d, x), A, line_weights(d, y))

# The weights over a line's N nodes that evaluate the polynomial at x: the Lagrange basis of the
# element holding x, or the mean of both elements' at a face between two.
function line_weights(d::DGSEM, x)
    0 <= x <= 1 || throw(ArgumentError("x = $x is outside the unit square"))
    K, n, t = d.K, d.p + 1, x * d.K
    r = round(Int, t)
    es = isapprox(t, r; atol = 1e-12) && 0 < r < K ? (r, r + 1) : (min(floor(Int, t) + 1, K),)
    w = zeros(d.line.N)
    for e in es
        w[element(e, n)] .+= vec(interpolation_matrix(d.ξ, [2 * (t - e + 1) - 1])) ./ length(es)
    end
    return w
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

# Mean of a pressure over the unit cavity, by Gauss quadrature.
pressure_mean(d::DGSEM, P) = dot(d.line.ωp, P, d.line.ωp)

# At the pressure nodes.
function pressure_error(d::DGSEM, st::DGState, pb, t)
    check_exact(pb)
    check_domain(d, pb)
    pex = similar(st.P)
    for I in CartesianIndices(pex)
        pex[I] = exact_solution(pb, pressure_nodexy(d, Tuple(I)...)..., t)[3]
    end
    return maximum(abs, (st.P .- pressure_mean(d, st.P)) .- (pex .- pressure_mean(d, pex)))
end
