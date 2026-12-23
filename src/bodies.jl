# Immersed bodies: solids of any shape that the grid's lines need not follow, such as the cylinder
# of Schäfer & Turek's channel. A problem lists them with bodies(pb), none by default; WithBodies(pb,
# bodies...) gives any problem bodies. A body is an ImmersedBody, which gives its signed distance
# (negative inside), the nearest point of its surface with the outward normal there, and its
# surface's velocity: a body at rest or turning about a fixed axis, whose surface the fluid sticks
# to. A discretization that supports them (MAC2, mac/bodies.jl) holds the flow at the surface by
# forces near it, which body_force reports.
abstract type ImmersedBody end

# A circular cylinder (a disk in the plane) of the given centre and radius, its surface turning
# counterclockwise at the angular velocity `rotation` about its centre (0 by default: at rest).
struct Cylinder <: ImmersedBody
    center::NTuple{2, Float64}
    radius::Float64
    rotation::Float64
    function Cylinder(center, radius; rotation = 0.0)
        length(center) == 2 || throw(ArgumentError("a cylinder's centre is (x, y); got $center"))
        x, y, r, ω = Float64(center[1]), Float64(center[2]), Float64(radius), Float64(rotation)
        all(isfinite, (x, y, r, ω)) && r > 0 ||
            throw(ArgumentError("a cylinder has a finite centre and rotation and a positive, finite radius; got " *
                                "centre $center, radius $radius and rotation $rotation"))
        return new((x, y), r, ω)
    end
end

signed_distance(b::Cylinder, x, y) = hypot(x - b.center[1], y - b.center[2]) - b.radius
# The point of the surface nearest (x, y), not the centre, and the outward normal there.
function closest_point(b::Cylinder, x, y)
    dx, dy = x - b.center[1], y - b.center[2]
    r = hypot(dx, dy)
    r > 0 || throw(ArgumentError("the centre of a cylinder has no nearest point on its surface"))
    nx, ny = dx / r, dy / r
    return (b.center[1] + b.radius * nx, b.center[2] + b.radius * ny, nx, ny)
end
surface_velocity(b::Cylinder, x, y, t) = (-b.rotation * (y - b.center[2]), b.rotation * (x - b.center[1]))

bodies(::Problem) = ()
has_bodies(pb) = !isempty(bodies(pb))

# The problem pb with the bodies it has and those given.
struct WithBodies{P<:Problem, B<:Tuple} <: Problem
    pb::P
    bodies::B
end
function WithBodies(pb::Problem, bs::ImmersedBody...)
    isempty(bs) && throw(ArgumentError("WithBodies needs at least one ImmersedBody"))
    return WithBodies(pb, (bodies(pb)..., bs...))
end
bodies(w::WithBodies) = w.bodies
for f in (:domain, :viscosity, :velocity_scale, :boundary_conditions, :has_forcing, :has_initial_velocity,
          :has_exact_solution, :ramp_time, :has_cavity_walls, :scalars, :viscosity_model, :density_model,
          :wall_distance, :solids)
    @eval $f(w::WithBodies) = $f(w.pb)
end
lid_speed(w::WithBodies, t) = lid_speed(w.pb, t)
forcing(w::WithBodies, x, y, t) = forcing(w.pb, x, y, t)
initial_velocity(w::WithBodies, x, y) = initial_velocity(w.pb, x, y)
exact_solution(w::WithBodies, x, y, t) = exact_solution(w.pb, x, y, t)

# Schäfer & Turek's (1996) flow around a cylinder in a channel, as FEATFLOW's benchmark pages set it
# up: the channel [0, 2.2] × [0, 0.41] between walls at rest, a cylinder of diameter D = 0.1 at
# (0.2, 0.2), a little below the centreline, and a fluid of kinematic viscosity 10⁻³ (density 1)
# entering through x = 0 with the parabola u = 4U y(0.41 - y)/0.41², v = 0, and leaving through an
# outflow at x = 2.2. Re = ŪD/ν, Ū = 2U/3 being the mean inflow velocity. Case 1 (their 2D-1):
# U = 0.3, Re = 20, a steady flow. Case 2 (2D-2): U = 1.5, Re = 100, vortices shed periodically.
# Case 3 (2D-3): U = 1.5 sin(πt/8) over 0 ≤ t ≤ 8, Re rising to 100 at t = 4 and back to 0. The flow
# starts at rest.
struct CylinderInChannel <: Problem
    case::Int
    U::Float64
    bodies::Tuple{Cylinder}
end
function CylinderInChannel(; case::Integer = 1)
    case in (1, 2, 3) || throw(ArgumentError("Schäfer and Turek's cylinder in a channel has the cases 1, 2 and 3; got $case"))
    return CylinderInChannel(case, case == 1 ? 0.3 : 1.5, (Cylinder((0.2, 0.2), 0.05),))
end
domain(::CylinderInChannel) = (2.2, 0.41)
viscosity(::CylinderInChannel) = 1e-3
velocity_scale(pb::CylinderInChannel) = 1.5 * pb.U
struct CylinderInflow
    U::Float64
    unsteady::Bool
end
(f::CylinderInflow)(y, t) = (4 * f.U * y * (0.41 - y) / 0.41^2 * (f.unsteady ? sin(π * t / 8) : 1.0), 0.0)
boundary_conditions(pb::CylinderInChannel) =
    (south = NoSlip(), east = Outflow(), north = NoSlip(), west = Inflow(CylinderInflow(pb.U, pb.case == 3)))
bodies(pb::CylinderInChannel) = pb.bodies
