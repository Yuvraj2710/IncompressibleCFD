# Problems: what is solved, independently of the discretization. The walls are at rest except the
# lid at y = 1, which slides tangentially at lid_speed(pb, t). A problem must define viscosity(pb),
# velocity_scale(pb) (for the default time step) and lid_speed(pb, t); it may add a body force, an
# initial velocity and an exact solution.
has_forcing(::Problem) = false
forcing(::Problem, x, y, t) = (0.0, 0.0)
has_initial_velocity(::Problem) = false
initial_velocity(::Problem, x, y) = (0.0, 0.0)
has_exact_solution(::Problem) = false
exact_solution(::Problem, x, y, t) = nothing
check_exact(pb) = has_exact_solution(pb) || error("$(nameof(typeof(pb))) has no exact solution")
ramp_time(::Problem) = 0.0                      # a steady run does not stop before this time

# Lid-driven cavity of unit size: the lid moves at ulid, ramped up smoothly over tramp if tramp > 0.
struct LidDrivenCavity <: Problem
    Re::Float64
    ulid::Float64
    tramp::Float64
end
LidDrivenCavity(; Re = 100.0, ulid = 1.0, tramp = 0.0) = LidDrivenCavity(Re, ulid, tramp)
viscosity(pb::LidDrivenCavity) = abs(pb.ulid) / pb.Re            # Re = |ulid| L / ν
velocity_scale(pb::LidDrivenCavity) = abs(pb.ulid)
lid_speed(pb::LidDrivenCavity, t) = pb.tramp > 0 ? pb.ulid * sin(0.5π * min(t / pb.tramp, 1.0))^2 : pb.ulid
ramp_time(pb::LidDrivenCavity) = pb.tramp

# Manufactured solution with no-slip on all four walls (lid at rest). The stream function
# ψ = A g(t) S(x) S(y) with S(s) = sin²(πs) gives u = ψ_y and v = -ψ_x, which vanish on every wall,
# and p = P0 g(t) cos(πx) cos(πy) has zero mean and zero normal derivative on the walls; g = 1, or
# g = cos(t) when transient. The body force makes this an exact Navier–Stokes solution, so the
# error against it measures a discretization's order of accuracy.
# This default solution is even or odd about every wall, which can hide wall errors (a reflection
# ghost, say, is exact for it). With generic = true, S(s) = (1 + s) sin²(πs) and
# p = P0 g(t) cos(π(x - y)) have no symmetry about any wall and p has nonzero normal derivatives.
struct ManufacturedSolution <: Problem
    Re::Float64
    A::Float64
    P0::Float64
    transient::Bool
    generic::Bool
end
ManufacturedSolution(; Re = 100.0, A = 1.0, P0 = 1.0, transient = false, generic = false) =
    ManufacturedSolution(Re, A, P0, transient, generic)
ManufacturedSolution(Re, A, P0, transient) = ManufacturedSolution(Re, A, P0, transient, false)
viscosity(pb::ManufacturedSolution) = 1 / pb.Re
velocity_scale(pb::ManufacturedSolution) = pb.A * (pb.generic ? MMS_GENERIC_UMAX : π)    # max |u|, |v|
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

# max |S| max |S'| for the generic S, sampled finely (7.72).
const MMS_GENERIC_UMAX = let s = range(0, 1, length = 100_001)
    maximum(s -> (1 + s) * sinpi(s)^2, s) * maximum(s -> abs(sinpi(s)^2 + (1 + s) * π * sinpi(2s)), s)
end

function mms_p(pb::ManufacturedSolution, x, y)                       # p / (P0 g), p_x, p_y
    if pb.generic
        s = sinpi(x - y)
        return (cospi(x - y), -π * s, π * s)
    end
    return (cospi(x) * cospi(y), -π * sinpi(x) * cospi(y), -π * cospi(x) * sinpi(y))
end

function exact_solution(pb::ManufacturedSolution, x, y, t)
    g = mms_g(pb, t)
    Sx, Sx1 = mms_S(pb, x)
    Sy, Sy1 = mms_S(pb, y)
    return (pb.A * g * Sx * Sy1, -pb.A * g * Sx1 * Sy, pb.P0 * g * mms_p(pb, x, y)[1])
end

# f = u_t + (u . grad) u + grad p - ν lap u, from the exact derivatives.
function forcing(pb::ManufacturedSolution, x, y, t)
    A, ν = pb.A, viscosity(pb)
    g, dg = mms_g(pb, t), mms_dg(pb, t)
    Sx, Sx1, Sx2, Sx3 = mms_S(pb, x)
    Sy, Sy1, Sy2, Sy3 = mms_S(pb, y)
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
