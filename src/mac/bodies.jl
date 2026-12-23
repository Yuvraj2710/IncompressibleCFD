# Immersed bodies (bodies.jl) on the MAC2 grid. The grid's lines need not follow a body's surface:
# the fluid fills the whole rectangle, the body's inside too, and forces at the velocity points next
# to the surface hold the flow there to the body's velocity, as a sharp-interface immersed boundary
# method does (Fadlun, Verzicco, Orlandi & Mohd-Yusof 2000; Balaras 2004).
#   - A velocity point outside every body (its signed distance positive) with one of its four
#     neighbours of the same component inside one is a forcing point. Its velocity is tied to the
#     surface's by linear interpolation along the normal through it: with x_b the nearest point of
#     the surface, at the distance d from it, and the image point x_i = x_b + (d + δ)n one diagonal
#     δ = √(Δx² + Δy²) further out, u = a u(x_i) + (1 - a) u_b, a = d/(d + δ), u(x_i) by bilinear
#     interpolation between the four points of the component around x_i (outside the bodies, as
#     δ keeps them; some may be forcing points), u_b the surface's velocity at x_b. Second order.
#   - The forces are Lagrange multipliers of these constraints, as the pressure is of the
#     divergence's, and are found with it: project! takes u = u* - dt ∇φ - H f with div u = 0 and
#     B u = g, B the constraints' rows and H f the velocity f_k at the forcing point k. With
#     u0 = u* - dt ∇φ0 the plain projection, B P H f = B u0 - g, P the projection, a K × K system
#     (the capacitance matrix of the K forcing points) built once from K of the pressure's fast
#     solves, then u = u0 - P H f, one more fast solve (Taira & Colonius 2007 find a body's forces
#     with the pressure likewise, at points spread by a smoothed delta function).
#   - Where a body's forcing points close a fence around the cells inside it, as around the
#     cylinders of the tests and the benchmark, centred on grid nodes, a jump of the pressure across
#     the fence, balanced by forces at its points, leaves the velocity alone, so B P H has a null
#     vector; and a solenoidal velocity carries no net flux through the fence, which the
#     constraints, tied to the velocity outside, do not know: they are one too many. Where the
#     forcing points leave a gap at a corner of their staircase, as they do for some sizes and
#     placements, neither holds. The projection meets the constraints in the least-squares sense,
#     with the pseudo-inverse of B P H, which takes both: the velocity is solenoidal to rounding, a
#     second projection changes nothing, and what the constraints miss is far below the
#     discretization's error in a smooth flow (2.2e-6 at most on a 32-cell grid around a turning
#     cylinder, 7.4e-9 on 128). Inside a body, and in the cells next to its surface behind its
#     forcing points, the pressure is the body's own; the fluid's is in the cells further out.
#   - The forces enter the momentum as the pressure does, incrementally: the predictor carries
#     each forcing point's force per unit mass F_k (add_pressure_gradient!), and the projection finds
#     its increment -f_k/dt (update_pressure!). At a steady state the increments vanish, so the
#     state solves the steady equations, whatever the step and the time scheme, RK3-CN's implicit
#     viscosity over the whole rectangle included.
#   - The force of the fluid on a body is minus the sum of its forcing points' F_k times their
#     control volumes (body_force): the momentum the fluid loses to it, which balances the fluxes
#     into the region of its forcing points and its inside.
# The velocity inside a body is the fluid's there, which the constraints leave free: it settles to
# a slow flow driven by the forcing points' small velocities, which the forces keep from reaching
# the fluid outside but through the pressure. Uniform grids only; the bodies keep three cells away
# from the domain's sides, and no solid blocks, scalars, variable viscosity or density, or
# turbulence model go with them.

# The forces per unit mass at the forcing points, carried with the state (Fields.B): U's points
# first, then V's.
struct BodyForces
    F::Vector{Float64}          # each forcing point's force on the fluid, per unit mass
    pts::Vector{CartesianIndex{2}}  # the forcing points, U's 1:nu, then V's
    body::Vector{Int}           # the body it holds, an index into bodies(pb)
    x::Vector{Float64}          # its position
    y::Vector{Float64}
    area::Vector{Float64}       # its control volume
    nu::Int                     # U's forcing points are 1:nu, V's nu+1:end
end

struct BodyArrays
    pts::Vector{CartesianIndex{2}}              # the forcing points, U's 1:nu, then V's
    nu::Int
    stencil::Vector{NTuple{4, CartesianIndex{2}}}   # the four points around each image point
    w::Vector{NTuple{4, Float64}}               # their weights times a, the constraint's row
    xb::Vector{NTuple{2, Float64}}              # the surface's nearest point
    a::Vector{Float64}                          # a = d/(d + δ)
    g::Vector{Float64}                          # (1 - a) u_b, the constraint's right-hand side
    body::Vector{Int}
    C::Matrix{Float64}                          # the capacitance matrix B P H's pseudo-inverse
    r::Vector{Float64}                          # the constraints' residuals
    f::Vector{Float64}                          # and the velocities f that meet them
    q::Matrix{Float64}                          # Nx × Ny: div(H f)
    Ψ::Matrix{Float64}                          # and its pressure
    δF::Vector{Float64}                         # the last projection's force increments
end

supports_bodies(d::MAC2, pb) = true

function check_body_options(d::MAC2, pb, ts)
    g = grid(d, pb)
    g isa UniformGrid || throw(ArgumentError("MAC2 immerses bodies in uniform grids only"))
    d.psolver === :fft || throw(ArgumentError("MAC2 immerses bodies with the direct pressure solver only (psolver = :fft)"))
    has_solids(pb) && throw(ArgumentError("MAC2 does not immerse bodies in a domain with solid blocks"))
    isempty(scalars(pb)) || throw(ArgumentError("MAC2 does not immerse bodies in a flow with scalars"))
    (has_variable_viscosity(pb) || has_variable_density(pb)) &&
        throw(ArgumentError("MAC2 immerses bodies in a fluid of constant viscosity and density only, without a turbulence model"))
    return nothing
end

inside_body(bs, x, y) = any(b -> signed_distance(b, x, y) <= 0, bs)

# Bilinear interpolation at (x, y) on a component's lattice: point (i, j) at (x0 + (i - 1)Δx,
# y0 + (j - 1)Δy). Returns the four points and their weights.
function bilinear(x, y, x0, y0, dx, dy)
    fi, fj = (x - x0) / dx + 1, (y - y0) / dy + 1
    i, j = floor(Int, fi), floor(Int, fj)
    tx, ty = fi - i, fj - j
    pts = (CartesianIndex(i, j), CartesianIndex(i + 1, j), CartesianIndex(i, j + 1), CartesianIndex(i + 1, j + 1))
    return pts, ((1 - tx) * (1 - ty), tx * (1 - ty), (1 - tx) * ty, tx * ty)
end

# The forcing points of one component, whose unknowns are is × js at the positions pos(i, j) on a
# lattice starting at (x0, y0).
function forcing_points!(A, bs, comp, is, js, pos, x0, y0, dx, dy)
    δ = hypot(dx, dy)
    for j in js, i in is
        x, y = pos(i, j)
        inside_body(bs, x, y) && continue
        any(((i - 1, j), (i + 1, j), (i, j - 1), (i, j + 1))) do (p, q)
            inside_body(bs, pos(p, q)...)
        end || continue
        n = argmin(k -> signed_distance(bs[k], x, y), eachindex(bs))
        d = signed_distance(bs[n], x, y)
        xb, yb, nx, ny = closest_point(bs[n], x, y)
        pts, w = bilinear(xb + (d + δ) * nx, yb + (d + δ) * ny, x0, y0, dx, dy)
        for p in pts
            p[1] in is && p[2] in js ||
                throw(ArgumentError("an immersed body must keep at least three cells away from the domain's sides"))
            inside_body(bs, pos(p[1], p[2])...) &&
                throw(ArgumentError("immersed bodies are too close together, or a body's surface too curved, for the grid"))
        end
        a = d / (d + δ)
        push!(A.pts, CartesianIndex(i, j)); push!(A.stencil, pts); push!(A.w, a .* w)
        push!(A.xb, (xb, yb)); push!(A.a, a); push!(A.body, n)
        push!(A.g, (1 - a) * surface_velocity(bs[n], xb, yb, 0.0)[comp])
    end
    return A
end

# The forcing points of U, then of V, with their constraints, and how many are U's.
function forcing_points(g::Grid, bs)
    dx, dy, Nx, Ny = g.dx, g.dy, g.Nx, g.Ny
    A = (pts = CartesianIndex{2}[], stencil = NTuple{4, CartesianIndex{2}}[], w = NTuple{4, Float64}[],
         xb = NTuple{2, Float64}[], a = Float64[], g = Float64[], body = Int[])
    forcing_points!(A, bs, 1, u_unknowns(g), 2:Ny+1, (i, j) -> uface(g, i, j), 0.0, -dy / 2, dx, dy)
    nu = length(A.pts)
    forcing_points!(A, bs, 2, 2:Nx+1, v_unknowns(g), (i, j) -> vface(g, i, j), -dx / 2, 0.0, dx, dy)
    isempty(A.pts) && throw(ArgumentError("an immersed body must cover at least one velocity point of the grid"))
    return A, nu
end

function body_arrays(g::Grid, bs, fd)
    Nx, Ny = g.Nx, g.Ny
    A, nu = forcing_points(g, bs)
    K = length(A.pts)
    # The capacitance matrix, column m from P H e_m = e_m - ∇L⁻¹ div e_m.
    C = zeros(K, K)
    U, V, q = zeros(Nx + 1, Ny + 2), zeros(Nx + 2, Ny + 1), zeros(Nx, Ny)
    for m in 1:K
        fill!(U, 0.0); fill!(V, 0.0); fill!(q, 0.0)
        X = m <= nu ? U : V
        X[A.pts[m]] = 1.0
        add_divergence!(q, A.pts[m], m <= nu, 1.0, g)
        solve_poisson!(q, q, fd)
        add_pressure_gradient!(U, V, q, g, -1.0)
        for k in 1:K
            C[k, m] = constraint(k <= nu ? U : V, A.pts[k], A.stencil[k], A.w[k])
        end
    end
    return BodyArrays(A.pts, nu, A.stencil, A.w, A.xb, A.a, A.g, A.body, pseudo_inverse(C), zeros(K), zeros(K),
                      zeros(Nx, Ny), zeros(Nx, Ny), zeros(K))
end

# The capacitance matrix is singular where a body's forcing points close a fence (see the top):
# P H f = 0 for f the gradient at them of a pressure jump across it. The pseudo-inverse drops the
# singular values below SINGULAR_RTOL of the largest, one per closed fence: below 4e-16 of it,
# against at least 5.7e-3 for the next, around a cylinder on 64 × 64 cells, the benchmark's on
# D/h = 20 and two cylinders on 48 × 48, one of whose fences has a gap.
const SINGULAR_RTOL = 1e-10
function pseudo_inverse(C)
    F = svd(C)
    s = map(σ -> σ > SINGULAR_RTOL * F.S[1] ? 1 / σ : 0.0, F.S)
    return F.V * (s .* F.U')
end

# B_k X for the constraint at the point p with the stencil s and weights w.
@inline constraint(X, p, s, w) = @inbounds X[p] - (w[1] * X[s[1]] + w[2] * X[s[2]] + w[3] * X[s[3]] + w[4] * X[s[4]])

# q += c div(e) for the unit velocity e at the face p of U (isu) or V.
@inline function add_divergence!(q, p, isu, c, g::UniformGrid)
    i, j = p[1], p[2]
    Nx, Ny = g.Nx, g.Ny
    if isu                                          # U[i, j]: the east face of cell i - 1, the west face of cell i
        1 <= i - 1 <= Nx && (q[i-1, j-1] += c / g.dx)
        i <= Nx && (q[i, j-1] -= c / g.dx)
    else                                            # V[i, j]: the north face of cell j - 1, the south face of cell j
        r = g.dx / g.dy
        1 <= j - 1 <= Ny && (q[i-1, j-1] += c * r / g.dx)
        j <= Ny && (q[i-1, j] -= c * r / g.dx)
    end
    return nothing
end

function body_forces(g::Grid, bs)
    A, nu = forcing_points(g, bs)
    xy = [k <= nu ? uface(g, A.pts[k][1], A.pts[k][2]) : vface(g, A.pts[k][1], A.pts[k][2]) for k in eachindex(A.pts)]
    return BodyForces(zeros(length(A.pts)), A.pts, A.body, first.(xy), last.(xy), fill(g.dx * g.dy, length(A.pts)), nu)
end

# The projection with the bodies' constraints (see the top): returns 1. The surfaces' velocities do
# not change in time (bodies at rest or turning steadily), so the constraints' right-hand sides are
# the arrays' own.
function project_bodies!(U, V, Φ, s::FFTSolver, A::BodyArrays, g::Grid, dt, bcs, t)
    divergence!(s.D, U, V, g)
    @. s.b = s.D / dt
    solve_pressure!(Φ, s.b, s.fd, s.cap)
    add_pressure_gradient!(U, V, Φ, g, -dt)
    r, f, nu = A.r, A.f, A.nu
    @inbounds for k in eachindex(r)
        X = k <= nu ? U : V
        r[k] = constraint(X, A.pts[k], A.stencil[k], A.w[k]) - A.g[k]
    end
    mul!(f, A.C, r)
    fill!(A.q, 0.0)
    @inbounds for k in eachindex(f)
        add_divergence!(A.q, A.pts[k], k <= nu, f[k], g)
        X = k <= nu ? U : V
        X[A.pts[k]] -= f[k]
        A.δF[k] = -f[k] / dt
    end
    solve_poisson!(A.Ψ, A.q, s.fd)
    add_pressure_gradient!(U, V, A.Ψ, g, 1.0)
    @. Φ -= A.Ψ / dt
    apply_bc!(U, V, g, bcs, t)
    return 1
end

# U, V += c F at the forcing points: the predictor's force over a (sub)step of length c.
add_body_forces!(U, V, ::Nothing, c) = nothing
function add_body_forces!(U, V, B::BodyForces, c)
    @inbounds for k in eachindex(B.F)
        X = k <= B.nu ? U : V
        X[B.pts[k]] += c * B.F[k]
    end
    return nothing
end

# The force of the fluid on the n-th body of the problem, (; x, y), per unit density: minus the
# forces its forcing points exert on the fluid, times their control volumes.
function body_force(st::Fields, pb::Problem, n::Integer = 1)
    B = st.B
    B === nothing && throw(ArgumentError("the state has no immersed bodies"))
    1 <= n <= length(bodies(pb)) || throw(ArgumentError("the problem has $(length(bodies(pb))) bodies; got n = $n"))
    fx = fy = 0.0
    for k in eachindex(B.F)
        B.body[k] == n || continue
        k <= B.nu ? (fx -= B.F[k] * B.area[k]) : (fy -= B.F[k] * B.area[k])
    end
    return (; x = fx, y = fy)
end
