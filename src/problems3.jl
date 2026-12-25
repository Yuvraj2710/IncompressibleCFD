# Problems in 3D, on the box [0, Lx] x [0, Ly] x [0, Lz] with (Lx, Ly, Lz) = domain(pb), the unit
# cube unless the problem says otherwise. A problem in 3D subtypes Problem3D (or says is3d(pb) =
# true, as WithViscosity of one does), declares six sides with boundary_conditions(pb)
# (boundary_conditions.jl), by default the walls of a cubic cavity whose lid at y = Ly slides along
# x at lid_speed(pb, t), and takes the positions as (x, y, z): forcing(pb, x, y, z, t) and
# initial_velocity(pb, x, y, z) give (u, v, w), exact_solution(pb, x, y, z, t) gives (u, v, w, p).
# MAC2 is the discretization that runs them (mac/mac2_3d.jl).
abstract type Problem3D <: Problem end
is3d(::Problem) = false
is3d(::Problem3D) = true

domain(::Problem3D) = (1.0, 1.0, 1.0)
forcing(::Problem3D, x, y, z, t) = (0.0, 0.0, 0.0)
initial_velocity(::Problem3D, x, y, z) = (0.0, 0.0, 0.0)
exact_solution(::Problem3D, x, y, z, t) = nothing
boundary_conditions(pb::Problem3D) = cube_walls(pb)
has_cavity_walls(::Problem3D) = false

# The north wall of a cubic cavity slides along x at lid_speed(pb, t) times lid_profile(pb, x, z).
struct CubeLid{P}
    pb::P
end
(l::CubeLid)(s1, s2, t) = (lid_speed(l.pb, t) * lid_profile(l.pb, s1, s2), 0.0)
lid_profile(pb, x, z) = 1.0
cube_walls(pb) = (west = NoSlip(), east = NoSlip(), south = NoSlip(), north = NoSlip(CubeLid(pb)), back = NoSlip(), front = NoSlip())

# The lid-driven cavity in 3D, the unit cube by default: the lid y = Ly slides along x at ulid,
# ramped up smoothly over tramp if tramp > 0, the other five walls at rest. Re = |ulid| L / ν with
# lengths in units of L. A regularized lid slides at ulid (1 - ξ¹⁸)² (1 - ζ¹⁸)² instead, ξ = 2x/Lx - 1
# and ζ = 2z/Lz - 1, which vanishes with its first derivatives along the lid's edges: the lid of
# Bouffanais, Deville & Leriche (2007), whose large-eddy simulations at Re = 12 000 (on twice the
# half side h and the lid's largest speed) repeat the direct simulation of Leriche & Gavrilakis
# (2000).
struct LidDrivenCavity3D <: Problem3D
    Re::Float64
    ulid::Float64
    tramp::Float64
    Lx::Float64
    Ly::Float64
    Lz::Float64
    regularized::Bool
end
LidDrivenCavity3D(; Re = 100.0, ulid = 1.0, tramp = 0.0, Lx = 1.0, Ly = 1.0, Lz = 1.0, regularized::Bool = false) =
    LidDrivenCavity3D(Float64(Re), Float64(ulid), Float64(tramp), Float64(Lx), Float64(Ly), Float64(Lz), regularized)
domain(pb::LidDrivenCavity3D) = (pb.Lx, pb.Ly, pb.Lz)
viscosity(pb::LidDrivenCavity3D) = abs(pb.ulid) / pb.Re
velocity_scale(pb::LidDrivenCavity3D) = abs(pb.ulid)
lid_speed(pb::LidDrivenCavity3D, t) = pb.tramp > 0 ? pb.ulid * sin(0.5π * min(t / pb.tramp, 1.0))^2 : pb.ulid
ramp_time(pb::LidDrivenCavity3D) = pb.tramp
# The ghost cells beyond the lid's edges see its edges' speed, zero.
regularized_lid(s) = (1 - clamp(s, -1.0, 1.0)^18)^2
lid_profile(pb::LidDrivenCavity3D, x, z) = pb.regularized ? regularized_lid(2x / pb.Lx - 1) * regularized_lid(2z / pb.Lz - 1) : 1.0

# The Arnold–Beltrami–Childress flow in the periodic box [0, L]³, k = 2π/L:
#   u = (A sin kz + C cos ky) e,  v = (B sin kx + A cos kz) e,  w = (C sin ky + B cos kx) e,
# e = exp(-νk²t). It is a Beltrami field, ∇ x u = k u, so its convective term is the gradient of
# |u|²/2, which the pressure p = -|u|²/2 balances, and it solves Navier–Stokes without forcing, every
# component varying along every direction. Re = 1/(kν).
struct BeltramiFlow <: Problem3D
    Re::Float64
    A::Float64
    B::Float64
    C::Float64
    L::Float64
end
BeltramiFlow(; Re = 100.0, A = 1.0, B = 0.8, C = 0.6, L = 2π) = BeltramiFlow(Float64(Re), Float64(A), Float64(B), Float64(C), Float64(L))
domain(pb::BeltramiFlow) = (pb.L, pb.L, pb.L)
viscosity(pb::BeltramiFlow) = pb.L / (2π * pb.Re)
velocity_scale(pb::BeltramiFlow) = max(abs(pb.A) + abs(pb.C), abs(pb.B) + abs(pb.A), abs(pb.C) + abs(pb.B))
boundary_conditions(::BeltramiFlow) = all_faces(Periodic())
has_initial_velocity(::BeltramiFlow) = true
has_exact_solution(::BeltramiFlow) = true
initial_velocity(pb::BeltramiFlow, x, y, z) = exact_solution(pb, x, y, z, 0.0)[1:3]
function exact_solution(pb::BeltramiFlow, x, y, z, t)
    k = 2π / pb.L
    e = exp(-viscosity(pb) * k^2 * t)
    u = (pb.A * sin(k * z) + pb.C * cos(k * y)) * e
    v = (pb.B * sin(k * x) + pb.A * cos(k * z)) * e
    w = (pb.C * sin(k * y) + pb.B * cos(k * x)) * e
    return (u, v, w, -(u^2 + v^2 + w^2) / 2)
end

# A manufactured solution in the box [0, Lx] x [0, Ly] x [0, Lz] with no-slip walls at rest all
# round: u = ∇ x (a Φ), the curl of the vector potential a Φ for the constant vector a = (a1, a2, a3)
# and Φ = A g(t) X(x) Y(y) Z(z), each factor S(s) = (1 + s) sin²(πs) of the scaled coordinate, which
# vanishes on its walls with its derivative, so u vanishes on every wall; and p = P0 g(t)
# cos(π(ξ - η + ζ)), ξ, η, ζ being the scaled coordinates. g = 1, or cos t when transient. Neither
# is symmetric about any wall, and the body force makes them a solution of Navier–Stokes.
struct ManufacturedSolution3D <: Problem3D
    Re::Float64
    A::Float64
    P0::Float64
    a::NTuple{3, Float64}
    transient::Bool
    Lx::Float64
    Ly::Float64
    Lz::Float64
end
ManufacturedSolution3D(; Re = 100.0, A = 1.0, P0 = 1.0, a = (1.0, -0.7, 0.4), transient = false, Lx = 1.0, Ly = 1.0, Lz = 1.0) =
    ManufacturedSolution3D(Float64(Re), Float64(A), Float64(P0), Float64.(a), transient, Float64(Lx), Float64(Ly), Float64(Lz))
domain(pb::ManufacturedSolution3D) = (pb.Lx, pb.Ly, pb.Lz)
viscosity(pb::ManufacturedSolution3D) = 1 / pb.Re
boundary_conditions(::ManufacturedSolution3D) = all_faces(NoSlip())
has_forcing(::ManufacturedSolution3D) = true
has_initial_velocity(::ManufacturedSolution3D) = true
has_exact_solution(::ManufacturedSolution3D) = true
initial_velocity(pb::ManufacturedSolution3D, x, y, z) = exact_solution(pb, x, y, z, 0.0)[1:3]
mms_g(pb::ManufacturedSolution3D, t) = pb.transient ? cos(t) : 1.0
mms_dg(pb::ManufacturedSolution3D, t) = pb.transient ? -sin(t) : 0.0
# A bound on max |u|: each component sums two terms, a_m times a product of two factors S and the
# derivative of the third, each at most max|S|² max|S'| (11.7) over the shortest length.
const MMS3_SMAX = maximum(s -> (1 + s) * sinpi(s)^2, range(0, 1, length = 100_001))
velocity_scale(pb::ManufacturedSolution3D) = (a = abs.(pb.a);
    abs(pb.A) * MMS3_SMAX * MMS_GENERIC_UMAX * max(a[2] + a[3], a[1] + a[3], a[1] + a[2]) / min(pb.Lx, pb.Ly, pb.Lz))

# S(x / L) = (1 + x/L) sin²(πx/L) and its first three derivatives with respect to x.
function mms3_S(x, L)
    s = x / L
    q, q1, q2, q3 = sinpi(s)^2, π * sinpi(2s), 2π^2 * cospi(2s), -4π^3 * sinpi(2s)
    w = 1 + s
    return (w * q, (q + w * q1) / L, (2q1 + w * q2) / L^2, (3q2 + w * q3) / L^3)
end

# The velocity, its gradient (G[m][n] = ∂u_m/∂x_n) and its Laplacian at (x, y, z), A g(t) = s.
function mms3_fields(pb::ManufacturedSolution3D, x, y, z, s)
    X, X1, X2, X3 = mms3_S(x, pb.Lx)
    Y, Y1, Y2, Y3 = mms3_S(y, pb.Ly)
    Z, Z1, Z2, Z3 = mms3_S(z, pb.Lz)
    a1, a2, a3 = pb.a
    u = s * (a3 * X * Y1 * Z - a2 * X * Y * Z1)
    v = s * (a1 * X * Y * Z1 - a3 * X1 * Y * Z)
    w = s * (a2 * X1 * Y * Z - a1 * X * Y1 * Z)
    G = map(r -> s .* r, ((a3 * X1 * Y1 * Z - a2 * X1 * Y * Z1, a3 * X * Y2 * Z - a2 * X * Y1 * Z1, a3 * X * Y1 * Z1 - a2 * X * Y * Z2),
                          (a1 * X1 * Y * Z1 - a3 * X2 * Y * Z, a1 * X * Y1 * Z1 - a3 * X1 * Y1 * Z, a1 * X * Y * Z2 - a3 * X1 * Y * Z1),
                          (a2 * X2 * Y * Z - a1 * X1 * Y1 * Z, a2 * X1 * Y1 * Z - a1 * X * Y2 * Z, a2 * X1 * Y * Z1 - a1 * X * Y1 * Z1)))
    lap = s .* (a3 * (X2 * Y1 * Z + X * Y3 * Z + X * Y1 * Z2) - a2 * (X2 * Y * Z1 + X * Y2 * Z1 + X * Y * Z3),
                a1 * (X2 * Y * Z1 + X * Y2 * Z1 + X * Y * Z3) - a3 * (X3 * Y * Z + X1 * Y2 * Z + X1 * Y * Z2),
                a2 * (X3 * Y * Z + X1 * Y2 * Z + X1 * Y * Z2) - a1 * (X2 * Y1 * Z + X * Y3 * Z + X * Y1 * Z2))
    return (u, v, w), G, lap
end

function exact_solution(pb::ManufacturedSolution3D, x, y, z, t)
    (u, v, w), _, _ = mms3_fields(pb, x, y, z, pb.A * mms_g(pb, t))
    return (u, v, w, pb.P0 * mms_g(pb, t) * cospi(x / pb.Lx - y / pb.Ly + z / pb.Lz))
end

# f = u_t + (u·∇)u + ∇p - ν∇²u, from the exact derivatives.
function forcing(pb::ManufacturedSolution3D, x, y, z, t)
    g, dg, ν = mms_g(pb, t), mms_dg(pb, t), viscosity(pb)
    U, G, lap = mms3_fields(pb, x, y, z, pb.A * g)
    Ut, _, _ = mms3_fields(pb, x, y, z, pb.A * dg)
    sp = -π * pb.P0 * g * sinpi(x / pb.Lx - y / pb.Ly + z / pb.Lz)
    ∇p = (sp / pb.Lx, -sp / pb.Ly, sp / pb.Lz)
    return ntuple(m -> Ut[m] + U[1] * G[m][1] + U[2] * G[m][2] + U[3] * G[m][3] + ∇p[m] - ν * lap[m], 3)
end

# Fully developed turbulent flow between two parallel walls in 3D, the channel: walls at y = 0 and
# y = 2 (half height δ = 1), periodic along x over Lx and along z over Lz, driven by the body force
# f = (1, 0, 0) for the mean pressure gradient, so that the walls' mean shear stress is u_τ² = 1 once
# the flow is statistically steady: lengths are in δ, velocities in the friction velocity u_τ, times
# in δ/u_τ, and ν = 1/Re_τ. A model of the small eddies comes with WithViscosity, as in
# WithViscosity(TurbulentChannel3D(), WALE()). The flow starts as TurbulentChannel's does, from the
# 1/7 power law at the bulk velocity of the log law U_b, to which a perturbation adds eddies that
# set off the turbulence: the curl of f(y) (P(x, z), 0, Q(x, z)) with f = (y(2 - y))², which vanishes
# at the walls with its derivative, so the perturbation u' = f'Q, v' = f(∂P/∂z - ∂Q/∂x), w' = -f'P
# vanishes there too, and has no divergence. P and Q are each the amplitude times the sum of three
# waves sin(kαx + lβz + θ) with α = 2π/Lx and β = 2π/Lz, CHANNEL_WAVES giving k, l and θ: the first
# wave of Q, along z only, makes streaks of u near the walls, the others streamwise and oblique
# vortices. In the default box the default amplitude makes the perturbation's largest speed about
# 3.6, a quarter of U_b at Re_τ = 180.
struct TurbulentChannel3D <: Problem3D
    Re_τ::Float64
    Lx::Float64
    Lz::Float64
    amplitude::Float64
end
function TurbulentChannel3D(; Re_τ::Real = 180.0, Lx::Real = 2π, Lz::Real = π, amplitude::Real = 0.25)
    all(c -> isfinite(c) && c > 0, (Re_τ, Lx, Lz)) && isfinite(amplitude) && amplitude >= 0 ||
        throw(ArgumentError("Re_τ and the lengths Lx and Lz must be positive and finite, and the amplitude finite " *
                            "and at least 0; got $Re_τ, $Lx, $Lz and $amplitude"))
    return TurbulentChannel3D(Float64(Re_τ), Float64(Lx), Float64(Lz), Float64(amplitude))
end
const CHANNEL_WAVES = (P = ((1, 2, 0.0), (2, 1, 1.3), (1, -3, 2.1)), Q = ((0, 3, 0.4), (1, 1, 2.7), (3, 2, 4.2)))
domain(pb::TurbulentChannel3D) = (pb.Lx, 2.0, pb.Lz)
viscosity(pb::TurbulentChannel3D) = 1 / pb.Re_τ
# The turbulent flow's largest speeds exceed its bulk velocity by a quarter or so; 1.5 U_b bounds
# them with a margin.
velocity_scale(pb::TurbulentChannel3D) = 1.5 * channel_bulk(pb.Re_τ)
boundary_conditions(::TurbulentChannel3D) = (west = Periodic(), east = Periodic(), south = NoSlip(), north = NoSlip(),
                                             back = Periodic(), front = Periodic())
has_forcing(::TurbulentChannel3D) = true
forcing(::TurbulentChannel3D, x, y, z, t) = (1.0, 0.0, 0.0)
has_initial_velocity(::TurbulentChannel3D) = true

# A sum of waves sin(kαx + lβz + θ) and its derivatives along x and z.
function channel_waves(waves, α, β, x, z)
    s, sx, sz = 0.0, 0.0, 0.0
    for (k, l, θ) in waves
        a, c = sincos(k * α * x + l * β * z + θ)
        s, sx, sz = s + a, sx + k * α * c, sz + l * β * c
    end
    return s, sx, sz
end

function initial_velocity(pb::TurbulentChannel3D, x, y, z)
    α, β, A = 2π / pb.Lx, 2π / pb.Lz, pb.amplitude
    P, _, Pz = channel_waves(CHANNEL_WAVES.P, α, β, x, z)
    Q, Qx, _ = channel_waves(CHANNEL_WAVES.Q, α, β, x, z)
    f, f1 = (y * (2 - y))^2, 4y * (2 - y) * (1 - y)
    u = 8 / 7 * channel_bulk(pb.Re_τ) * max(1 - abs(1 - y), 0.0)^(1 / 7)
    return (u + A * f1 * Q, A * f * (Pz - Qx), -A * f1 * P)
end

# A problem in 2D extruded along z over the length Lz, periodic along it: its sides, its viscosity,
# its forcing, initial velocity and exact solution, with w = 0. A 2D flow solves the equations in 3D
# so, and MAC2 in 3D then repeats MAC2 in 2D (but for rounding), each z-plane a copy. A wall's
# velocity along its side becomes the first of its two directions in 3D (x on south and north, y on
# west and east). Sides with an inflow or an outflow are not offered in 3D.
struct Extruded{P<:Problem} <: Problem3D
    pb::P
    Lz::Float64
end
Extruded(pb::Problem; Lz::Real = 1.0) = Extruded(pb, Float64(Lz))

struct ExtrudedWall{F}
    f::F
end
(e::ExtrudedWall)(s1, s2, t) = (e.f(s1, t), 0.0)
extruded(bc::NoSlip) = NoSlip(ExtrudedWall(bc.wall_velocity))
extruded(bc::BoundaryCondition) = bc

domain(e::Extruded) = (domain(e.pb)..., e.Lz)
for f in (:viscosity, :velocity_scale, :has_forcing, :has_initial_velocity, :has_exact_solution, :ramp_time)
    @eval $f(e::Extruded) = $f(e.pb)
end
lid_speed(e::Extruded, t) = lid_speed(e.pb, t)
function boundary_conditions(e::Extruded)
    b = boundary_conditions(e.pb)
    return (west = extruded(b.west), east = extruded(b.east), south = extruded(b.south), north = extruded(b.north),
            back = Periodic(), front = Periodic())
end
forcing(e::Extruded, x, y, z, t) = (forcing(e.pb, x, y, t)..., 0.0)
initial_velocity(e::Extruded, x, y, z) = (initial_velocity(e.pb, x, y)..., 0.0)
function exact_solution(e::Extruded, x, y, z, t)
    u, v, p = exact_solution(e.pb, x, y, t)
    return (u, v, 0.0, p)
end

# A viscosity model given to a problem in 3D keeps it in 3D.
is3d(w::WithViscosity) = is3d(w.pb)
forcing(w::WithViscosity, x, y, z, t) = forcing(w.pb, x, y, z, t)
initial_velocity(w::WithViscosity, x, y, z) = initial_velocity(w.pb, x, y, z)
exact_solution(w::WithViscosity, x, y, z, t) = exact_solution(w.pb, x, y, z, t)
