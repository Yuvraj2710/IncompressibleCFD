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
# ψ = A g(t) sin²(πx) sin²(πy) gives u = ψ_y and v = -ψ_x, which vanish on every wall, and
# p = P0 g(t) cos(πx) cos(πy) has zero mean and zero normal derivative on the walls; g = 1, or
# g = cos(t) when transient. The body force makes this an exact Navier–Stokes solution, so the
# error against it measures a discretization's order of accuracy.
struct ManufacturedSolution <: Problem
    Re::Float64
    A::Float64
    P0::Float64
    transient::Bool
end
ManufacturedSolution(; Re = 100.0, A = 1.0, P0 = 1.0, transient = false) = ManufacturedSolution(Re, A, P0, transient)
viscosity(pb::ManufacturedSolution) = 1 / pb.Re
velocity_scale(pb::ManufacturedSolution) = π * pb.A           # max |u|
lid_speed(::ManufacturedSolution, t) = 0.0
has_forcing(::ManufacturedSolution) = true
has_initial_velocity(::ManufacturedSolution) = true
has_exact_solution(::ManufacturedSolution) = true
initial_velocity(pb::ManufacturedSolution, x, y) = exact_solution(pb, x, y, 0.0)[1:2]
mms_g(pb::ManufacturedSolution, t) = pb.transient ? cos(t) : 1.0
mms_dg(pb::ManufacturedSolution, t) = pb.transient ? -sin(t) : 0.0

function exact_solution(pb::ManufacturedSolution, x, y, t)
    g = mms_g(pb, t)
    u =  pb.A * g * π * sinpi(x)^2 * sinpi(2y)
    v = -pb.A * g * π * sinpi(2x) * sinpi(y)^2
    p = pb.P0 * g * cospi(x) * cospi(y)
    return (u, v, p)
end

# f = u_t + (u . grad) u + grad p - ν lap u, from the exact derivatives.
function forcing(pb::ManufacturedSolution, x, y, t)
    A, P0, ν = pb.A, pb.P0, viscosity(pb)
    g, dg = mms_g(pb, t), mms_dg(pb, t)
    sx, cx, sy, cy = sinpi(x), cospi(x), sinpi(y), cospi(y)
    s2x, c2x, s2y, c2y = sinpi(2x), cospi(2x), sinpi(2y), cospi(2y)
    u  =  A * g * π * sx^2 * s2y
    v  = -A * g * π * s2x * sy^2
    ux =  A * g * π^2 * s2x * s2y
    uy =  2A * g * π^2 * sx^2 * c2y
    vx = -2A * g * π^2 * c2x * sy^2
    vy = -A * g * π^2 * s2x * s2y
    lapu = 2A * g * π^3 * s2y * (2c2x - 1)
    lapv = 2A * g * π^3 * s2x * (1 - 2c2y)
    px = -P0 * g * π * sx * cy
    py = -P0 * g * π * cx * sy
    fu =  A * dg * π * sx^2 * s2y + u * ux + v * uy + px - ν * lapu
    fv = -A * dg * π * s2x * sy^2 + u * vx + v * vy + py - ν * lapv
    return (fu, fv)
end
