# Problems: what is solved, independently of the discretization. The domain is the rectangle
# [0, Lx] x [0, Ly] with (Lx, Ly) = domain(pb), the unit square unless the problem says otherwise.
# By default its sides are the cavity's walls, at rest except the lid at y = Ly, which slides
# tangentially at lid_speed(pb, t); a problem may set other conditions with boundary_conditions(pb)
# (boundary_conditions.jl). A problem must define viscosity(pb), velocity_scale(pb) (for the
# default time step) and, with the cavity's walls, lid_speed(pb, t); it may add a domain, boundary
# conditions, a body force, an initial velocity and an exact solution.
domain(::Problem) = (1.0, 1.0)
has_forcing(::Problem) = false
forcing(::Problem, x, y, t) = (0.0, 0.0)
has_initial_velocity(::Problem) = false
initial_velocity(::Problem, x, y) = (0.0, 0.0)
has_exact_solution(::Problem) = false
exact_solution(::Problem, x, y, t) = nothing
check_exact(pb) = has_exact_solution(pb) || error("$(nameof(typeof(pb))) has no exact solution")
ramp_time(::Problem) = 0.0                      # a steady run does not stop before this time

# Lid-driven cavity [0, Lx] x [0, Ly], the unit square by default: the lid moves at ulid, ramped up
# smoothly over tramp if tramp > 0. Lengths are in units of the L in Re = |ulid| L / ν, so with
# Lx = 1 Re is based on the lid length (Ly is then the depth-to-width ratio).
struct LidDrivenCavity <: Problem
    Re::Float64
    ulid::Float64
    tramp::Float64
    Lx::Float64
    Ly::Float64
end
LidDrivenCavity(; Re = 100.0, ulid = 1.0, tramp = 0.0, Lx = 1.0, Ly = 1.0) = LidDrivenCavity(Re, ulid, tramp, Lx, Ly)
LidDrivenCavity(Re, ulid, tramp) = LidDrivenCavity(Re, ulid, tramp, 1.0, 1.0)
domain(pb::LidDrivenCavity) = (pb.Lx, pb.Ly)
viscosity(pb::LidDrivenCavity) = abs(pb.ulid) / pb.Re            # Re = |ulid| L / ν, L = 1
velocity_scale(pb::LidDrivenCavity) = abs(pb.ulid)
lid_speed(pb::LidDrivenCavity, t) = pb.tramp > 0 ? pb.ulid * sin(0.5π * min(t / pb.tramp, 1.0))^2 : pb.ulid
ramp_time(pb::LidDrivenCavity) = pb.tramp

# Taylor–Green vortex on [0, L]² (L = π by default) with free-slip walls: the decaying cellular flow
#   u = a sin(kx) cos(ky),  v = -a cos(kx) sin(ky),  p = (a²/4)(cos 2kx + cos 2ky),
# with k = π/L and a = U0 exp(-2νk²t). Its convective term is a gradient, balanced by the pressure,
# so it solves Navier–Stokes without forcing. On every wall the normal velocity and the shear of the
# tangential one vanish, so it is exact under free-slip walls as in a periodic box. Re = U0 / (k ν).
struct TaylorGreenVortex <: Problem
    Re::Float64
    U0::Float64
    L::Float64
end
TaylorGreenVortex(; Re = 100.0, U0 = 1.0, L = π) = TaylorGreenVortex(Re, U0, L)
domain(pb::TaylorGreenVortex) = (pb.L, pb.L)
viscosity(pb::TaylorGreenVortex) = abs(pb.U0) * pb.L / (π * pb.Re)
velocity_scale(pb::TaylorGreenVortex) = abs(pb.U0)
boundary_conditions(::TaylorGreenVortex) = (south = FreeSlip(), east = FreeSlip(), north = FreeSlip(), west = FreeSlip())
has_initial_velocity(::TaylorGreenVortex) = true
has_exact_solution(::TaylorGreenVortex) = true
initial_velocity(pb::TaylorGreenVortex, x, y) = exact_solution(pb, x, y, 0.0)[1:2]

function exact_solution(pb::TaylorGreenVortex, x, y, t)
    ξ, η = x / pb.L, y / pb.L
    a = pb.U0 * exp(-2 * viscosity(pb) * (π / pb.L)^2 * t)
    return (a * sinpi(ξ) * cospi(η), -a * cospi(ξ) * sinpi(η), a^2 / 4 * (cospi(2ξ) + cospi(2η)))
end

# Manufactured solution on [0, Lx] x [0, Ly] (the unit square by default) with no-slip on all four
# walls (lid at rest). In the scaled coordinates ξ = x / Lx and η = y / Ly, the stream function
# ψ = A g(t) S(ξ) S(η) with S(s) = sin²(πs) gives u = ψ_y and v = -ψ_x, which vanish on every wall,
# and p = P0 g(t) cos(πξ) cos(πη) has zero mean and zero normal derivative on the walls; g = 1, or
# g = cos(t) when transient. The body force makes this an exact Navier–Stokes solution, so the
# error against it measures a discretization's order of accuracy.
# This default solution is even or odd about every wall, which can hide wall errors (a reflection
# ghost, say, is exact for it). With generic = true, S(s) = (1 + s) sin²(πs) and
# p = P0 g(t) cos(π(ξ - η)) have no symmetry about any wall and p has nonzero normal derivatives.
# Exchanging x and y maps the solution with (Lx, Ly, A) to the one with (Ly, Lx, -A).
struct ManufacturedSolution <: Problem
    Re::Float64
    A::Float64
    P0::Float64
    transient::Bool
    generic::Bool
    Lx::Float64
    Ly::Float64
end
ManufacturedSolution(; Re = 100.0, A = 1.0, P0 = 1.0, transient = false, generic = false, Lx = 1.0, Ly = 1.0) =
    ManufacturedSolution(Re, A, P0, transient, generic, Lx, Ly)
ManufacturedSolution(Re, A, P0, transient, generic = false) = ManufacturedSolution(Re, A, P0, transient, generic, 1.0, 1.0)
domain(pb::ManufacturedSolution) = (pb.Lx, pb.Ly)
viscosity(pb::ManufacturedSolution) = 1 / pb.Re
# max |u|, |v| = |A| max |S| max |S'| / min(Lx, Ly)
velocity_scale(pb::ManufacturedSolution) = abs(pb.A) * (pb.generic ? MMS_GENERIC_UMAX : π) / min(pb.Lx, pb.Ly)
lid_speed(::ManufacturedSolution, t) = 0.0
has_forcing(::ManufacturedSolution) = true
has_initial_velocity(::ManufacturedSolution) = true
has_exact_solution(::ManufacturedSolution) = true
initial_velocity(pb::ManufacturedSolution, x, y) = exact_solution(pb, x, y, 0.0)[1:2]
mms_g(pb::ManufacturedSolution, t) = pb.transient ? cos(t) : 1.0
mms_dg(pb::ManufacturedSolution, t) = pb.transient ? -sin(t) : 0.0

# S and its first three derivatives.
function mms_S(pb::ManufacturedSolution, s)
    q, q1, q2, q3 = sinpi(s)^2, π * sinpi(2s), 2π^2 * cospi(2s), -4π^3 * sinpi(2s)
    pb.generic || return (q, q1, q2, q3)
    w = 1 + s
    return (w * q, q + w * q1, 2q1 + w * q2, 3q2 + w * q3)
end

# S(x / L) and its first three derivatives with respect to x. On the unit square L = 1.0, and the
# divisions by it leave every bit unchanged.
function mms_S(pb::ManufacturedSolution, x, L)
    q, q1, q2, q3 = mms_S(pb, x / L)
    return (q, q1 / L, q2 / L^2, q3 / L^3)
end

# max |S| max |S'| for the generic S, sampled finely (7.72).
const MMS_GENERIC_UMAX = let s = range(0, 1, length = 100_001)
    maximum(s -> (1 + s) * sinpi(s)^2, s) * maximum(s -> abs(sinpi(s)^2 + (1 + s) * π * sinpi(2s)), s)
end

function mms_p(pb::ManufacturedSolution, x, y)                       # p / (P0 g), p_x, p_y
    ξ, η = x / pb.Lx, y / pb.Ly
    if pb.generic
        s = sinpi(ξ - η)
        return (cospi(ξ - η), -π * s / pb.Lx, π * s / pb.Ly)
    end
    return (cospi(ξ) * cospi(η), -π * sinpi(ξ) * cospi(η) / pb.Lx, -π * cospi(ξ) * sinpi(η) / pb.Ly)
end

function exact_solution(pb::ManufacturedSolution, x, y, t)
    g = mms_g(pb, t)
    Sx, Sx1 = mms_S(pb, x, pb.Lx)
    Sy, Sy1 = mms_S(pb, y, pb.Ly)
    return (pb.A * g * Sx * Sy1, -pb.A * g * Sx1 * Sy, pb.P0 * g * mms_p(pb, x, y)[1])
end

# f = u_t + (u . grad) u + grad p - ν lap u, from the exact derivatives.
function forcing(pb::ManufacturedSolution, x, y, t)
    A, ν = pb.A, viscosity(pb)
    g, dg = mms_g(pb, t), mms_dg(pb, t)
    Sx, Sx1, Sx2, Sx3 = mms_S(pb, x, pb.Lx)
    Sy, Sy1, Sy2, Sy3 = mms_S(pb, y, pb.Ly)
    _, px, py = pb.P0 * g .* mms_p(pb, x, y)
    u, v = A * g * Sx * Sy1, -A * g * Sx1 * Sy
    ux, uy = A * g * Sx1 * Sy1, A * g * Sx * Sy2
    vx, vy = -A * g * Sx2 * Sy, -A * g * Sx1 * Sy1
    lapu = A * g * (Sx2 * Sy1 + Sx * Sy3)
    lapv = -A * g * (Sx3 * Sy + Sx1 * Sy2)
    fu =  A * dg * Sx * Sy1 + u * ux + v * uy + px - ν * lapu
    fv = -A * dg * Sx1 * Sy + u * vx + v * vy + py - ν * lapv
    return (fu, fv)
end
