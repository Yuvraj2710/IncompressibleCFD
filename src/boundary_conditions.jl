# Boundary conditions on the sides of the rectangle [0, Lx] x [0, Ly]: south (y = 0), east (x = Lx),
# north (y = Ly) and west (x = 0). A problem declares one per side with boundary_conditions(pb), by
# default the cavity's walls (at the end of this file); a discretization builds its solvers for them
# in its workspace and imposes them in apply_bc! (MAC2: mac/boundary.jl), every step: their type
# should follow from the problem's type, or the time loop allocates. The data of a condition are
# functions of (s, t), s being the coordinate along the side: x on south and north, y on west and
# east.

abstract type BoundaryCondition end

# Wall: no normal velocity, and the tangential velocity of the wall, wall_velocity(s, t).
struct NoSlip{F} <: BoundaryCondition
    wall_velocity::F
end
at_rest(s, t) = 0.0
NoSlip() = NoSlip(at_rest)
NoSlip(u::Real) = NoSlip(let u_ = Float64(u); (s, t) -> u_; end)

# Free-slip wall: no normal velocity and no shear, ∂u_t/∂n = 0.
struct FreeSlip <: BoundaryCondition end

# Periodic: the flow leaving through this side comes back through the opposite one, which must be
# periodic too.
struct Periodic <: BoundaryCondition end

# Inflow: the velocity on the side, velocity(s, t) = (u, v), both components (the normal one may
# point out of the domain: this is any Dirichlet condition on the velocity).
struct Inflow{F} <: BoundaryCondition
    velocity::F
end

# Outflow: no normal derivative of either velocity component, ∂u/∂n = 0, and p = 0, which fixes
# the pressure's otherwise free constant.
struct Outflow <: BoundaryCondition end

const SIDES = (:south, :east, :north, :west)
all_sides(bc) = (south = bc, east = bc, north = bc, west = bc)

# A box in 3D has six sides: west (x = 0), east (x = Lx), south (y = 0), north (y = Ly), back
# (z = 0) and front (z = Lz). Each is NoSlip, FreeSlip or Periodic. A wall's data are then functions
# of (s1, s2, t), s1 and s2 the coordinates along the side in the order x, y, z (y and z on west and
# east, x and z on south and north, x and y on back and front), and give its velocity along both,
# (a, b): NoSlip((s1, s2, t) -> (1.0, 0.0)) on the north side slides along x. NoSlip() is at rest.
const FACES = (:west, :east, :south, :north, :back, :front)
all_faces(bc) = (west = bc, east = bc, south = bc, north = bc, back = bc, front = bc)
at_rest(s1, s2, t) = (0.0, 0.0)

function validate_bcs(bcs)
    bcs isa NamedTuple && length(bcs) == 6 && all(s -> haskey(bcs, s), FACES) && return validate_bcs3(bcs)
    bcs isa NamedTuple && length(bcs) == 4 && all(s -> haskey(bcs, s), SIDES) ||
        error("boundary_conditions must return a NamedTuple of the sides south, east, north and west; got $bcs")
    for s in SIDES
        bcs[s] isa BoundaryCondition ||
            error("boundary_conditions must return BoundaryCondition values; $s is $(typeof(bcs[s]))")
    end
    (bcs.west isa Periodic) == (bcs.east isa Periodic) ||
        error("periodic boundary conditions must be set on both west and east, or neither")
    (bcs.south isa Periodic) == (bcs.north isa Periodic) ||
        error("periodic boundary conditions must be set on both south and north, or neither")
    return bcs
end

function validate_bcs3(bcs)
    for s in FACES
        b = bcs[s]
        b isa Union{NoSlip, FreeSlip, Periodic} ||
            error("in 3D each side is NoSlip, FreeSlip or Periodic; $s is $(typeof(b))")
        b isa NoSlip && !applicable(b.wall_velocity, 0.0, 0.0, 0.0) &&
            error("in 3D a wall moves along both directions of its side: its velocity is a function (s1, s2, t) -> (a, b) ",
                  "(NoSlip() is at rest); the wall on $s takes other arguments")
    end
    for (lo, hi) in ((:west, :east), (:south, :north), (:back, :front))
        (bcs[lo] isa Periodic) == (bcs[hi] isa Periodic) ||
            error("periodic boundary conditions must be set on both $lo and $hi, or neither")
    end
    return bcs
end

# The north wall of a cavity slides at lid_speed(pb, t), the same all along it.
struct LidSpeed{P}
    pb::P
end
(l::LidSpeed)(s, t) = lid_speed(l.pb, t)

# The cavity's walls: no-slip, at rest except the north one, which slides at lid_speed(pb, t). They
# are every problem's default and the only conditions a discretization imposes unless it extends
# supports_boundary_conditions (interface.jl).
cavity_walls(pb) = (south = NoSlip(), east = NoSlip(), north = NoSlip(LidSpeed(pb)), west = NoSlip())
boundary_conditions(pb::Problem) = cavity_walls(pb)
has_cavity_walls(pb) = (b = boundary_conditions(pb); c = cavity_walls(pb); all(s -> b[s] == c[s], SIDES))
