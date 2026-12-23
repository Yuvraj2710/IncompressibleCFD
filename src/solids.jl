# Solid blocks: rectangles of the domain that the fluid does not enter, such as the corner below the
# inlet channel of a backward-facing step. A problem lists them with solids(pb), none by default,
# each a SolidBlock((x0, x1), (y0, y1)) in the domain's coordinates. Their sides are no-slip walls
# at rest, with the wall functions of a k-ε model that has them. WithSolids(pb, blocks...) gives any
# problem blocks. A discretization that supports them (MAC2, mac/solids.jl) needs their edges on
# grid lines.
struct SolidBlock
    x::NTuple{2, Float64}
    y::NTuple{2, Float64}
    function SolidBlock(x, y)
        length(x) == 2 && length(y) == 2 ||
            throw(ArgumentError("a solid block is SolidBlock((x0, x1), (y0, y1)); got x = $x and y = $y"))
        x0, x1, y0, y1 = Float64(x[1]), Float64(x[2]), Float64(y[1]), Float64(y[2])
        all(isfinite, (x0, x1, y0, y1)) && x0 < x1 && y0 < y1 ||
            throw(ArgumentError("a solid block spans x0 < x1 and y0 < y1, all finite; got x = $x and y = $y"))
        return new((x0, x1), (y0, y1))
    end
end

solids(::Problem) = ()
has_solids(pb) = !isempty(solids(pb))

# The problem pb with the solid blocks it has and those given.
struct WithSolids{P<:Problem, S<:Tuple} <: Problem
    pb::P
    solids::S
end
function WithSolids(pb::Problem, blocks::SolidBlock...)
    isempty(blocks) && throw(ArgumentError("WithSolids needs at least one SolidBlock"))
    return WithSolids(pb, (solids(pb)..., blocks...))
end
solids(w::WithSolids) = w.solids
for f in (:domain, :viscosity, :velocity_scale, :boundary_conditions, :has_forcing, :has_initial_velocity,
          :has_exact_solution, :ramp_time, :has_cavity_walls, :scalars, :viscosity_model, :density_model,
          :wall_distance, :bodies)
    @eval $f(w::WithSolids) = $f(w.pb)
end
lid_speed(w::WithSolids, t) = lid_speed(w.pb, t)
forcing(w::WithSolids, x, y, t) = forcing(w.pb, x, y, t)
initial_velocity(w::WithSolids, x, y) = initial_velocity(w.pb, x, y)
exact_solution(w::WithSolids, x, y, t) = exact_solution(w.pb, x, y, t)
