# Boundary conditions on each side of the rectangle [0, Lx] x [0, Ly]. A problem declares them
# with boundary_conditions(pb), and the discretization reads them in its workspace (to build the
# right solvers) and in apply_bc! (to impose the right ghost-cell or face values at each step).
#
# The sides are south (y = 0), east (x = Lx), north (y = Ly), west (x = 0). Each side's BC
# determines, for the velocity component normal to it and the one tangential, whether the solver
# line at that end is Dirichlet, Neumann or periodic, and what apply_bc! sets there.

abstract type BoundaryCondition end

# No-slip wall: zero normal velocity, prescribed tangential velocity on the wall. The function
# wall_velocity(s, t) gives the tangential velocity at coordinate s along the wall at time t, where
# s is x on south/north and y on west/east. A stationary wall has wall_velocity = (s, t) -> 0.0.
struct NoSlip{F} <: BoundaryCondition
    wall_velocity::F
end
NoSlip() = NoSlip((s, t) -> 0.0)
NoSlip(u::Real) = NoSlip(let u_ = Float64(u); (s, t) -> u_; end)

# Free-slip wall: zero normal velocity, zero tangential stress (∂u_tang/∂n = 0).
struct FreeSlip <: BoundaryCondition end

# Periodic: the domain wraps in this direction. Must be set on both opposite sides; validate_bcs
# checks. The ghost on one side copies the interior from the other.
struct Periodic <: BoundaryCondition end

# Inflow: prescribed velocity profile. velocity(s, t) returns (u, v) at coordinate s along the
# boundary at time t, where s is x on south/north and y on west/east. The normal component is
# set on the face; the tangential one enters through the ghost cell.
struct Inflow{F} <: BoundaryCondition
    velocity::F
end

# Outflow: zero normal gradient for both velocity components (∂u/∂n = 0), Dirichlet pressure
# (p = 0, removing the null space of the pressure equation).
struct Outflow <: BoundaryCondition end

# Solver-layer line closures: each BC type maps to Dirichlet, Neumann or periodic for the normal
# velocity (faces), the tangential velocity (cell centres with ghosts), and the pressure (cells).
normal_end(::NoSlip) = :dirichlet
normal_end(::FreeSlip) = :dirichlet
normal_end(::Inflow) = :dirichlet
normal_end(::Outflow) = :neumann
normal_end(::Periodic) = :periodic

tangential_end(::NoSlip) = :dirichlet
tangential_end(::FreeSlip) = :neumann
tangential_end(::Inflow) = :dirichlet
tangential_end(::Outflow) = :neumann
tangential_end(::Periodic) = :periodic

pressure_end(::NoSlip) = :neumann
pressure_end(::FreeSlip) = :neumann
pressure_end(::Inflow) = :neumann
pressure_end(::Outflow) = :dirichlet
pressure_end(::Periodic) = :periodic

function validate_bcs(bcs)
    ns = (bcs.south, bcs.east, bcs.north, bcs.west)
    names = ("south", "east", "north", "west")
    for (bc, name) in zip(ns, names)
        bc isa BoundaryCondition || error("boundary_conditions must return BoundaryCondition values; $name is $(typeof(bc))")
    end
    if (bcs.west isa Periodic) != (bcs.east isa Periodic)
        error("periodic boundary conditions must be set on both west and east, or neither")
    end
    if (bcs.south isa Periodic) != (bcs.north isa Periodic)
        error("periodic boundary conditions must be set on both south and north, or neither")
    end
    return bcs
end

# Default: no-slip walls at rest on all four sides. The lid-driven cavity and the manufactured
# solution override this.
boundary_conditions(::Problem) = (south = NoSlip(), east = NoSlip(), north = NoSlip(), west = NoSlip())
