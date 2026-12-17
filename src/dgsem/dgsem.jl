# Nodal discontinuous Galerkin spectral element method (DGSEM) on a uniform Kx x Ky mesh of the
# problem's domain [0, Lx] x [0, Ly] (domain(pb)), the elements Lx/Kx by Ly/Ky, the velocity of
# degree p at LGL nodes and the pressure of degree p - 1 at Gauss nodes (line.jl): types, mesh,
# state, and the problem-data side of the Discretization interface (interface.jl). The 1D operators
# are in line.jl, the 2D ones in operators.jl.
struct DGSEM <: Discretization
    Kx::Int                     # elements along x
    Ky::Int                     # and along y
    p::Int                      # polynomial degree of the velocity (the pressure's is p - 1)
    ξ::Vector{Float64}          # LGL nodes on [-1, 1]
    w::Vector{Float64}          # LGL quadrature weights
    D::Matrix{Float64}          # D[i, j] = l_j'(ξ_i) on the reference element
end

function DGSEM(Kx::Int, Ky::Int, p::Int)
    Kx >= 1 && Ky >= 1 || throw(ArgumentError("need at least one element along each side"))
    ξ, w = lgl_nodes_weights(p)
    return DGSEM(Kx, Ky, p, ξ, w, derivative_matrix(ξ))
end
DGSEM(K::Int, p::Int) = DGSEM(K, K, p)
supports_domain(::DGSEM, Lx, Ly) = true

# The boundary conditions are imposed on every side (boundary_conditions.jl), weakly: in the
# operators' fluxes and Nitsche's terms (operators.jl).
supports_boundary_conditions(::DGSEM, pb) = true

# The mesh of a run: Kx elements across [0, Lx] and Ky across [0, Ly], whose lines (line.jl) end as
# the boundary conditions say: u is the velocity normal to the west and east sides and tangential to
# the south and north ones, v the other way round. The lines with the same elements and ends are
# one: on the cavity, a single line serves all four, or one along x and one along y.
struct DGMesh
    x::DGLine                   # along x, ending as u does on the west and east sides: u's Laplacian
                                # along x, and the pressure's operators
    y::DGLine                   # along y, ending as v does on the south and north sides: v's Laplacian
                                # along y, and the pressure's operators
    xt::DGLine                  # along x, ending as v does on the west and east sides: v's Laplacian
    yt::DGLine                  # along y, ending as u does on the south and north sides: u's Laplacian
end

function mesh(d::DGSEM, pb)
    (Lx, Ly), bcs = domain(pb), boundary_conditions(pb)
    lines = DGLine[]
    function line(K, L, ends)
        i = findfirst(l -> (l.K, l.L, l.ends) == (K, L, ends), lines)
        i === nothing || return lines[i]
        push!(lines, DGLine(K, L, d.ξ, d.w, d.D, ends))
        return lines[end]
    end
    normal(lo, hi) = (normal_end(grid_end(lo)), normal_end(grid_end(hi)))      # as MAC2 (mac/boundary.jl)
    tangential(lo, hi) = (tangential_end(lo), tangential_end(hi))
    return DGMesh(line(d.Kx, Lx, normal(bcs.west, bcs.east)), line(d.Ky, Ly, normal(bcs.south, bcs.north)),
                  line(d.Kx, Lx, tangential(bcs.west, bcs.east)), line(d.Ky, Ly, tangential(bcs.south, bcs.north)))
end

# A velocity component holds one value per node: A[I, J] at the node (x.x[I], y.x[J]) of the mesh's
# lines x and y, I = (ex - 1)(p + 1) + i for the LGL node i of the ex-th element along x, and J
# likewise along y. Each element is a (p + 1) x (p + 1) block, and the nodes on a face between two
# elements appear twice, once in each. The pressure, of degree p - 1, is laid out alike on the Gauss
# nodes (x.xp[I], y.xp[J]), p x p to an element. The mass matrices are diagonal, x.ω_I y.ω_J and
# x.ωp_I y.ωp_J. The state carries its mesh, for the methods that take no problem, and a buffer for
# the products that take the pressure to the velocity nodes and back: add_pressure_gradient!
# receives the state but no workspace.
struct DGState
    U::Matrix{Float64}
    V::Matrix{Float64}
    P::Matrix{Float64}
    T::Matrix{Float64}          # x.Np x y.N
    mesh::DGMesh
end
DGState(m::DGMesh) = DGState(field(m), field(m), pressure_field(m), zeros(m.x.Np, m.y.N), m)
velocity(s::DGState) = (s.U, s.V)
pressure(s::DGState) = s.P

# Solvers and buffers of a run. The projection's operator Dv G along x plus along y and the
# Laplacian of each velocity component, Lv along x plus along y with the component's ends, are
# inverted by fast diagonalization (solvers.jl): each is symmetric in the weights of its line, so
# DenseLine(A, ω) diagonalizes it with real eigenvalues.
struct DGWorkspace{F, S}
    mesh::DGMesh                # the run's mesh, for the methods that take no state
    Φ::Matrix{Float64}          # pressure increment, written by project!
    div::Matrix{Float64}        # divergence of u*, written by project!, read by update_pressure!
    b::Matrix{Float64}          # right-hand side of the pressure solve
    R::Matrix{Float64}          # of the viscous solves
    p::F                        # the projection's solver
    vu::F                       # the viscous solvers, (I - c Lv ⊕ Lv)⁻¹ for any c, of u
    vv::F                       # and of v (the same one when their lines are)
    sides::S                    # each side's boundary data (side_data!, operators.jl)
end

# A side's velocity data at the nodes along it (x on the south and north sides, y on the west and
# east ones), set by side_data! at the time each operator is taken: n, the velocity normal to the
# side, and t, the tangential one, where the side gives them (else zero); f buffers R n, n at the
# pressure nodes along the side. The convection's exterior state on the side is s Q + c g for each
# component Q with the side's data g, (sn, cn) for the normal one and (st, ct) for the tangential
# one (exterior_coefficients, operators.jl).
struct DGSide
    n::Vector{Float64}
    t::Vector{Float64}
    f::Vector{Float64}
    sn::Float64
    cn::Float64
    st::Float64
    ct::Float64
end
DGSide(l::DGLine, bc) = DGSide(zeros(l.N), zeros(l.N), zeros(l.Np), exterior_coefficients(bc)...)

field(m::DGMesh) = zeros(m.x.N, m.y.N)
pressure_field(m::DGMesh) = zeros(m.x.Np, m.y.Np)
nodexy(m::DGMesh, I, J) = (m.x.x[I], m.y.x[J])
pressure_nodexy(m::DGMesh, I, J) = (m.x.xp[I], m.y.xp[J])

# One line solver per line and kind, so the cavity's u and v share their solver as their lines do.
function workspace(d::DGSEM, pb, ts)
    check_boundary_conditions(d, pb)
    m = mesh(d, pb)
    x, y, xt, yt = m.x, m.y, m.xt, m.yt
    memo(f) = (c = IdDict{DGLine, DenseLine}(); l -> get!(() -> f(l), c, l))
    projection = memo(l -> DenseLine(l.Dv * l.G, l.ωp; singular = !(:neumann in l.ends)))
    viscous = memo(l -> DenseLine(l.Lv, l.ω))
    vu = FastDiag(viscous(x), viscous(yt))
    vv = xt === x && yt === y ? vu : FastDiag(viscous(xt), viscous(y))
    bcs = boundary_conditions(pb)
    sides = (south = DGSide(x, bcs.south), east = DGSide(y, bcs.east), north = DGSide(x, bcs.north),
             west = DGSide(y, bcs.west))
    ws = DGWorkspace(m, pressure_field(m), pressure_field(m), pressure_field(m), field(m),
                     FastDiag(projection(x), projection(y)), vu, vv, sides)
    side_data!(ws, pb, 0.0)
    return ws
end

function initial_state(d::DGSEM, pb)
    st = DGState(mesh(d, pb))
    if has_initial_velocity(pb)
        for I in CartesianIndices(st.U)
            st.U[I], st.V[I] = initial_velocity(pb, nodexy(st.mesh, Tuple(I)...)...)
        end
    end
    return st
end

function add_forcing!(F, d::DGSEM, ws, pb, t)
    for I in CartesianIndices(F[1])
        fu, fv = forcing(pb, nodexy(ws.mesh, Tuple(I)...)..., t)
        F[1][I] += fu
        F[2][I] += fv
    end
    return nothing
end

# Default steps from the spectral radii of the 1D operators (line.jl): convection's is at most
# |u| ρc of the line along x plus |v| ρc of the line along y, so U (ρcx + ρcy) with U the velocity
# scale, and the Laplacian's ν (ρvx + ρvy), the larger of u's and v's. RK3 is stable to √3 on the
# imaginary axis and 2.51 on the negative real one; Euler and AB2 need ν/U² terms against
# convection, as MAC2's do (stepsize.jl). The safety factors were measured on the cavity (impulsive
# start, K = 4-16, p = 3-7, Re = 100 and 1000; studies/dgsem_stability.jl reruns the worst cases)
# and keep a margin of at least 1.4. Where viscosity limits the explicit schemes' steps (Re = 100),
# they stay stable to 0.7 of the step above at p = 3 and to 1.0 at p = 5 and 7, where convection
# limits them (Re = 1000), to 1.4 at least; RK3CN stays stable to 2.5 times its step at Re = 100
# and 2.0 at Re = 1000.
function stable_dt(d::DGSEM, pb, ts)
    m = mesh(d, pb)
    U, nu = velocity_scale(pb), viscosity(pb)
    λc, λv = U * (m.x.ρc + m.y.ρc), nu * max(m.x.ρv + m.yt.ρv, m.xt.ρv + m.y.ρv)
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

# u along x = Lx/2 as a function of y, and v along y = Ly/2 as a function of x.
function centerlines(d::DGSEM, st::DGState)
    m = st.mesh
    yu, u_cl = line_profile(m.x, m.y, st.U)
    xv, v_cl = line_profile(m.y, m.x, permutedims(st.V))
    return (; yu, u_cl, xv, v_cl)
end

# B's values along the middle of the line a, B's first dimension, at the nodes of the line b, its
# second. The middle is a face between elements when a has an even number of them (the two traces
# are averaged) and runs through element centres when odd (interpolated); along it, the two nodes on
# each face between elements are averaged and the wall nodes dropped.
function line_profile(a::DGLine, b::DGLine, B)
    if iseven(a.K)
        k = (a.K ÷ 2) * a.n
        L = (B[k, :] .+ B[k + 1, :]) ./ 2
    else
        L = vec(interpolation_matrix(a.ξ, [0.0]) * B[element((a.K + 1) ÷ 2, a.n), :])
    end
    n, pts, vals = b.n, Float64[], Float64[]
    for e in 1:b.K
        o = (e - 1) * n
        for j in 2:n-1
            push!(pts, b.x[o + j]); push!(vals, L[o + j])
        end
        e < b.K && (push!(pts, e * b.h); push!(vals, (L[o + n] + L[o + n + 1]) / 2))
    end
    return pts, vals
end

# A velocity component's polynomial at (x, y) in the state's domain. Interpolating between the
# nodes instead would add an error of its own. A point on a face between two elements gets the mean
# of their traces, as in line_profile.
point_value(st::DGState, A, x, y) = dot(line_weights(st.mesh.x, x), A, line_weights(st.mesh.y, y))

# The weights over the line's N nodes that evaluate the polynomial at x: the Lagrange basis of the
# element holding x, or the mean of both elements' at a face between two.
function line_weights(l::DGLine, x)
    0 <= x <= l.L || throw(ArgumentError("$x is outside the line [0, $(l.L)]"))
    K, n, t = l.K, l.n, x * l.K / l.L
    r = round(Int, t)
    es = isapprox(t, r; atol = 1e-12) && 0 < r < K ? (r, r + 1) : (min(floor(Int, t) + 1, K),)
    w = zeros(l.N)
    for e in es
        w[element(e, n)] .+= vec(interpolation_matrix(l.ξ, [2 * (t - e + 1) - 1])) ./ length(es)
    end
    return w
end

# The state's mesh must cover the problem's domain for the errors to mean anything.
function check_state_domain(st::DGState, pb)
    (Lx, Ly), m = domain(pb), st.mesh
    (m.x.L, m.y.L) == (Lx, Ly) ||
        error("the state covers $(m.x.L) × $(m.y.L), but the problem's domain is $Lx × $Ly")
    return nothing
end

function velocity_error(d::DGSEM, st::DGState, pb, t)
    check_exact(pb)
    check_state_domain(st, pb)
    e = 0.0
    for I in CartesianIndices(st.U)
        u, v, _ = exact_solution(pb, nodexy(st.mesh, Tuple(I)...)..., t)
        e = max(e, abs(st.U[I] - u), abs(st.V[I] - v))
    end
    return e
end

# Mean of a pressure over the domain, by Gauss quadrature.
pressure_mean(m::DGMesh, P) = dot(m.x.ωp, P, m.y.ωp) / (m.x.L * m.y.L)

# At the pressure nodes.
function pressure_error(d::DGSEM, st::DGState, pb, t)
    check_exact(pb)
    check_state_domain(st, pb)
    m = st.mesh
    pex = similar(st.P)
    for I in CartesianIndices(pex)
        pex[I] = exact_solution(pb, pressure_nodexy(m, Tuple(I)...)..., t)[3]
    end
    return maximum(abs, (st.P .- pressure_mean(m, st.P)) .- (pex .- pressure_mean(m, pex)))
end
