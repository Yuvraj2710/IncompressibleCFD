# Nodal discontinuous Galerkin spectral element method (DGSEM) on a Kx x Ky mesh of the problem's
# domain [0, Lx] x [0, Ly] (domain(pb)), the elements Lx/Kx by Ly/Ky, or spaced along x and y as
# MAC2's cells are (a Spacing, mac/grid.jl: the faces between elements at L s((e-1)/K)), the velocity of
# degree p at LGL nodes and the pressure of degree p - 1 at Gauss nodes (line.jl): types, mesh,
# state, and the problem-data side of the Discretization interface (interface.jl). The 1D operators
# are in line.jl, the 2D ones in operators.jl, and the transported scalars' in scalars.jl.
struct DGSEM <: Discretization
    Kx::Int                     # elements along x
    Ky::Int                     # and along y
    p::Int                      # polynomial degree of the velocity (the pressure's is p - 1)
    ξ::Vector{Float64}          # LGL nodes on [-1, 1]
    w::Vector{Float64}          # LGL quadrature weights
    D::Matrix{Float64}          # D[i, j] = l_j'(ξ_i) on the reference element
    x::Spacing                  # spacing of the elements along x
    y::Spacing                  # and along y
end

function DGSEM(Kx::Int, Ky::Int, p::Int; x::Spacing = UniformSpacing(), y::Spacing = UniformSpacing())
    Kx >= 1 && Ky >= 1 || throw(ArgumentError("need at least one element along each side"))
    element_faces(x, Kx, 1.0, :west, :east)             # checks the spacings
    element_faces(y, Ky, 1.0, :south, :north)
    ξ, w = lgl_nodes_weights(p)
    return DGSEM(Kx, Ky, p, ξ, w, derivative_matrix(ξ), x, y)
end
DGSEM(K::Int, p::Int; kw...) = DGSEM(K, K, p; kw...)

# The faces of K elements across [0, L] spaced as s, along the direction from the side lo to hi:
# nothing for equal sizes (DGLine's default), else those of MAC2's cells (mac/grid.jl).
element_faces(::UniformSpacing, K, L, lo, hi) = nothing
function element_faces(s::Spacing, K, L, lo, hi)
    a = axis(s, K, L, Closed(), Closed(), (lo, hi))
    return a.f
end
supports_domain(::DGSEM, Lx, Ly) = true

# The boundary conditions are imposed on every side (boundary_conditions.jl), weakly: in the
# operators' fluxes and Nitsche's terms (operators.jl).
supports_boundary_conditions(::DGSEM, pb) = true

# Transported scalars live at the velocity nodes, and push the flow there (scalars.jl).
supports_scalars(::DGSEM, pb) = true
supports_buoyancy(::DGSEM, pb) = true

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
    fx, fy = element_faces(d.x, d.Kx, Lx, :west, :east), element_faces(d.y, d.Ky, Ly, :south, :north)
    line(K, L, ends, f) = find_line!(lines, d, K, L, ends, f)
    normal(lo, hi) = (normal_end(grid_end(lo)), normal_end(grid_end(hi)))      # as MAC2 (mac/boundary.jl)
    tangential(lo, hi) = (tangential_end(lo), tangential_end(hi))
    return DGMesh(line(d.Kx, Lx, normal(bcs.west, bcs.east), fx), line(d.Ky, Ly, normal(bcs.south, bcs.north), fy),
                  line(d.Kx, Lx, tangential(bcs.west, bcs.east), fx), line(d.Ky, Ly, tangential(bcs.south, bcs.north), fy))
end

# The line of K elements across [0, L] ending as ends, with the faces f (nothing: of equal sizes):
# one of lines if one is, else a new one, added to them.
function find_line!(lines, d::DGSEM, K, L, ends, f)
    i = findfirst(l -> (l.K, l.L, l.ends) == (K, L, ends) && (f === nothing ? all(==(l.h[1]), l.h) : l.f == f), lines)
    i === nothing || return lines[i]
    push!(lines, DGLine(K, L, d.ξ, d.w, d.D, ends; f))
    return lines[end]
end

# A transported scalar's lines and data on the sides (scalars.jl). It has one value per velocity
# node, laid out as a velocity component, and its lines end as its conditions say (scalar_end:
# :dirichlet, :neumann or :periodic), so its Laplacian is Lv along x plus along y, as a velocity
# component's. The data along each side, at the nodes there, are those of the time the last scalar
# operator took them (scalar_side_data!, scalars.jl): the values on a Dirichlet side, the outward
# derivatives on a Neumann one, nothing on a periodic one.
struct DGScalar
    x::DGLine                   # along x, ending as the scalar's conditions on the west and east sides
    y::DGLine                   # along y, ending as those on the south and north sides
    south::Vector{Float64}      # data at the nodes x.x along the south side
    east::Vector{Float64}       # and y.x along the east side
    north::Vector{Float64}
    west::Vector{Float64}
end

# Each scalar's DGScalar, its lines the mesh m's where they end alike, as the scalars' own do.
function scalar_lines(d::DGSEM, pb, m::DGMesh)
    (Lx, Ly), lines = domain(pb), DGLine[m.x, m.y, m.xt, m.yt]
    return map(scalars(pb)) do s
        b = s.bcs
        x = find_line!(lines, d, d.Kx, Lx, (scalar_end(b.west), scalar_end(b.east)), element_faces(d.x, d.Kx, Lx, :west, :east))
        y = find_line!(lines, d, d.Ky, Ly, (scalar_end(b.south), scalar_end(b.north)), element_faces(d.y, d.Ky, Ly, :south, :north))
        DGScalar(x, y, zeros(x.N), zeros(y.N), zeros(x.N), zeros(y.N))
    end
end

# A velocity component holds one value per node: A[I, J] at the node (x.x[I], y.x[J]) of the mesh's
# lines x and y, I = (ex - 1)(p + 1) + i for the LGL node i of the ex-th element along x, and J
# likewise along y. Each element is a (p + 1) x (p + 1) block, and the nodes on a face between two
# elements appear twice, once in each. The pressure, of degree p - 1, is laid out alike on the Gauss
# nodes (x.xp[I], y.xp[J]), p x p to an element. The mass matrices are diagonal, x.ω_I y.ω_J and
# x.ωp_I y.ωp_J. The state carries its mesh, for the methods that take no problem, and a buffer for
# the products that take the pressure to the velocity nodes and back: add_pressure_gradient!
# receives the state but no workspace. The transported scalars are laid out as a velocity
# component, each with its DGScalar: its lines, and its data on the sides, which wall_gradient reads.
struct DGState{C<:NamedTuple, S<:NamedTuple}
    U::Matrix{Float64}
    V::Matrix{Float64}
    P::Matrix{Float64}
    T::Matrix{Float64}          # x.Np x y.N
    mesh::DGMesh
    C::C                        # the scalars, named as scalars(pb)
    cs::S                       # and their lines and side data, named alike
end
DGState(m::DGMesh, cs::NamedTuple = (;)) =
    DGState(field(m), field(m), pressure_field(m), zeros(m.x.Np, m.y.N), m, map(_ -> field(m), cs), cs)
velocity(s::DGState) = (s.U, s.V)
pressure(s::DGState) = s.P
scalar_fields(s::DGState) = s.C

# Solvers and buffers of a run. The projection's operator Dv G along x plus along y and the
# Laplacian of each velocity component, Lv along x plus along y with the component's ends, are
# inverted by fast diagonalization (solvers.jl): each is symmetric in the weights of its line, so
# DenseLine(A, ω) diagonalizes it with real eigenvalues. So is each scalar's Laplacian.
struct DGWorkspace{F, S, SC, SF, VF, DF}
    mesh::DGMesh                # the run's mesh, for the methods that take no state
    Φ::Matrix{Float64}          # pressure increment, written by project!
    div::Matrix{Float64}        # divergence of u*, written by project!, read by update_pressure!
    b::Matrix{Float64}          # right-hand side of the pressure solve
    R::Matrix{Float64}          # of the viscous solves, and the scalars' implicit diffusion
    p::F                        # the projection's solver
    vu::F                       # the viscous solvers, (I - c Lv ⊕ Lv)⁻¹ for any c, of u
    vv::F                       # and of v (the same one when their lines are)
    sides::S                    # each side's boundary data (side_data!, operators.jl)
    scalars::SC                 # the problem's scalars
    sd::SF                      # each scalar's diffusion solver, (I - c Lv ⊕ Lv)⁻¹ along its lines
    ur::Matrix{Float64}         # the velocity that carries the scalars (convecting_velocity!,
    vr::Matrix{Float64}         # scalars.jl), with them, else empty
    tu::Matrix{Float64}         # x.N x y.Np, and
    tv::Matrix{Float64}         # x.Np x y.N: buffers of its projections
    legendre::NTuple{2, Vector{Float64}}    # L_{p-1} and L_p at the LGL nodes
    visc::VF                    # with a viscosity model its fields (DGViscosity, properties.jl), else nothing
    dens::DF                    # with a density model its fields (DGDensity), else nothing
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

# One line solver per line and kind, so the cavity's u and v share their solver as their lines do,
# and a scalar shares theirs where its lines are theirs.
function workspace(d::DGSEM, pb, ts)
    check_boundary_conditions(d, pb)
    check_scalars(d, pb)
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
    sd = map(c -> FastDiag(viscous(c.x), viscous(c.y)), scalar_lines(d, pb, m))
    sized(a, b) = has_scalars(pb) ? zeros(a, b) : zeros(0, 0)
    ws = DGWorkspace(m, pressure_field(m), pressure_field(m), pressure_field(m), field(m),
                     FastDiag(projection(x), projection(y)), vu, vv, sides, scalars(pb), sd,
                     sized(x.N, y.N), sized(x.N, y.N), sized(x.N, y.Np), sized(x.Np, y.N),
                     (legendre.(d.p - 1, d.ξ), legendre.(d.p, d.ξ)),
                     has_variable_viscosity(pb) ? DGViscosity(m) : nothing, has_variable_density(pb) ? DGDensity(m) : nothing)
    side_data!(ws, pb, 0.0)
    return ws
end

function initial_state(d::DGSEM, pb)
    m = mesh(d, pb)
    st = DGState(m, scalar_lines(d, pb, m))
    if has_initial_velocity(pb)
        for I in CartesianIndices(st.U)
            st.U[I], st.V[I] = initial_velocity(pb, nodexy(m, Tuple(I)...)...)
        end
    end
    for (C, s) in zip(st.C, scalars(pb))
        s.initial === nothing && continue
        for I in CartesianIndices(C)
            C[I] = s.initial(nodexy(m, Tuple(I)...)...)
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
# and 2.0 at Re = 1000. Each scalar's step is the velocity's with its diffusivity κ for ν and the
# radii of its own lines (its upwind convection's limit is the velocity's), and the smallest step
# is taken: so with Euler and AB2 a small κ binds as a large one does, and κ = 0 leaves no stable
# step, as on MAC2 with central convection. With a viscosity model the Laplacian's radius takes
# twice its largest viscosity, the stress 2ν S(u) being 2ν∇²u on a gradient, and the ν/U² terms its
# least; with a variable density, those of ν/ρ.
function stable_dt(d::DGSEM, pb, ts)
    m = mesh(d, pb)
    U, (νlo, νhi) = velocity_scale(pb), viscosity_bounds(pb)
    has_variable_viscosity(pb) && (νhi *= 2)
    if has_variable_density(pb)
        ρlo, ρhi = density_bounds(pb)
        νlo, νhi = νlo / ρhi, νhi / ρlo
    end
    λc, λv = U * (m.x.ρc + m.y.ρc), νhi * max(m.x.ρv + m.yt.ρv, m.xt.ρv + m.y.ρv)
    dt = dg_dt(ts, λc, λv, νlo / U^2)
    for (s, c) in zip(scalars(pb), scalar_lines(d, pb, m))
        κ = s.diffusivity
        dt = min(dt, dg_dt(ts, λc, κ * (c.x.ρv + c.y.ρv), κ / U^2))
    end
    return dg_safety(ts) * dt
end
dg_dt(::Euler, λc, λv, νU) = min(1 / λc, 2 / λv, 2νU)
dg_dt(::AB2, λc, λv, νU) = min(1 / λc, 1 / λv, νU)
dg_dt(::RK3, λc, λv, νU) = min(sqrt(3) / λc, 2.51 / λv)
dg_dt(::RK3CN, λc, λv, νU) = sqrt(3) / λc
dg_safety(::TimeScheme) = 0.5
dg_safety(::RK3CN) = 1.4

# Pointwise at the pressure nodes, where project! leaves both φ and ∇·u*; with a variable density
# the increment is ρ0 times that (interface.jl).
function update_pressure!(d::DGSEM, ws::DGWorkspace, st::DGState, nu_cn)
    ρ0 = ws.dens === nothing ? 1.0 : ws.dens.ρ0[]
    @. st.P += ρ0 * (ws.Φ - 0.5 * nu_cn * ws.div)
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
# second, the polynomials there (line_weights: on a face between elements the mean of the two
# traces); along it, the two nodes on each face between elements are averaged and the wall nodes
# dropped.
function line_profile(a::DGLine, b::DGLine, B)
    L = vec(line_weights(a, a.L / 2)' * B)
    n, pts, vals = b.n, Float64[], Float64[]
    for e in 1:b.K
        o = (e - 1) * n
        for j in 2:n-1
            push!(pts, b.x[o + j]); push!(vals, L[o + j])
        end
        e < b.K && (push!(pts, b.f[e + 1]); push!(vals, (L[o + n] + L[o + n + 1]) / 2))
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
    es, ξ = holding(l, x)
    w = zeros(l.N)
    for e in es
        w[element(e, l.n)] .+= vec(interpolation_matrix(l.ξ, [ξ(e)])) ./ length(es)
    end
    return w
end

# The elements of the line l that hold x, the one it lies in or both on a face between two (to
# 1e-12 of the elements' size), and x's position on the reference element [-1, 1] of element e.
function holding(l::DGLine, x)
    0 <= x <= l.L || throw(ArgumentError("$x is outside the line [0, $(l.L)]"))
    K = l.K
    if all(==(l.h[1]), l.h)                             # equal elements, in units of their size
        t = x * K / l.L
        r = round(Int, t)
        es = isapprox(t, r; atol = 1e-12) && 0 < r < K ? (r, r + 1) : (min(floor(Int, t) + 1, K),)
        return es, e -> 2 * (t - e + 1) - 1
    end
    e = clamp(searchsortedlast(l.f, x), 1, K)
    if e < K && isapprox(x, l.f[e + 1]; atol = 1e-12 * l.h[e])
        es = (e, e + 1)
    elseif e > 1 && isapprox(x, l.f[e]; atol = 1e-12 * l.h[e])
        es = (e - 1, e)
    else
        es = (e,)
    end
    return es, e -> 2 * (x - l.f[e]) / l.h[e] - 1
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
