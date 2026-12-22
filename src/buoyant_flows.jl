# Flows driven by buoyancy in closed boxes, in the free-fall units of Christon, Gresho & Sutton
# (2002): a length L of the box is the unit of length, the free-fall velocity U = √(gβΔT L) that of
# velocity and L/U that of time, and the temperature is θ = (T − T_m)/ΔT, T_m being the mean of the
# hot and cold walls' temperatures, which are then at θ = ±1/2. With Ra = gβΔT L³/(νκ), Pr = ν/κ,
#   ∂u/∂t + u·∇u = −∇p + √(Pr/Ra) ∇²u + θ ĵ,    ∂θ/∂t + u·∇θ = ∇²θ / √(Ra Pr),
# so the viscosity is √(Pr/Ra), and θ is the scalar T, of diffusivity 1/√(Ra Pr), whose buoyancy is
# Buoyancy() (β = 1, gravity along −y). Velocities in the units κ/L of de Vahl Davis (1983) are
# these times √(Ra Pr), and times in L²/κ are these divided by it. The velocity scales below, for
# the default time step, bound |u| + |v| over a run from rest as the cavity's lid speed does (1.1
# times the scale at most). Measured at Ra = 10³–10⁶: up to 0.38 in the square cavity heated from
# the side, peaking as the flow starts; up to 1.43 in one 8 times as tall, the layers on its walls
# accelerating over its height, about as H^(2/3); and 1.0 in the box heated from below, whose roll
# overshoots as it grows.

function check_buoyant(Ra, Pr, L)
    all(x -> isfinite(x) && x > 0, (Ra, Pr, L)) ||
        throw(ArgumentError("Ra, Pr and the box's size must be positive and finite; got $Ra, $Pr and $L"))
    return nothing
end

temperature(Ra, Pr, bcs; initial = nothing) =
    Scalar(; diffusivity = 1 / sqrt(Ra * Pr), bcs, initial, buoyancy = Buoyancy())

# The box [0, 1] × [0, H] heated from the side: the west wall at θ = +1/2, the east one at −1/2, the
# south and north walls insulated, every wall no-slip and at rest. Its width is the unit of length,
# so Ra is based on the width. H = 1 is de Vahl Davis's (1983) square cavity, H = 8 the tall cavity
# of Christon, Gresho & Sutton (2002). It starts at rest at θ = 0, as they prescribe. With
# ends = :conducting the floor and ceiling conduct heat perfectly instead, at θ = 1/2 - x, linear
# between the side walls, as nearly as Betts & Bokhari's (2000) partially conducting ones are.
struct DifferentiallyHeatedCavity{S<:NamedTuple} <: Problem
    Ra::Float64
    Pr::Float64
    H::Float64
    scalars::S
end
conducting_end(s, t) = 0.5 - s
function DifferentiallyHeatedCavity(; Ra::Real = 1e5, Pr::Real = 0.71, H::Real = 1.0, ends::Symbol = :insulated)
    check_buoyant(Ra, Pr, H)
    ends in (:insulated, :conducting) || throw(ArgumentError("ends must be :insulated or :conducting; got :$ends"))
    e = ends === :insulated ? Neumann() : Dirichlet(conducting_end)
    T = temperature(Ra, Pr, (south = e, east = Dirichlet(-0.5), north = e, west = Dirichlet(0.5)))
    return DifferentiallyHeatedCavity(Float64(Ra), Float64(Pr), Float64(H), (; T))
end
domain(pb::DifferentiallyHeatedCavity) = (1.0, pb.H)
viscosity(pb::DifferentiallyHeatedCavity) = sqrt(pb.Pr / pb.Ra)
velocity_scale(pb::DifferentiallyHeatedCavity) = 0.35 * max(pb.H, 1.0)^(2 / 3)
lid_speed(::DifferentiallyHeatedCavity, t) = 0.0
scalars(pb::DifferentiallyHeatedCavity) = pb.scalars

# The layer [0, L] × [0, 1] heated from below: the south wall at θ = +1/2, the north one at −1/2,
# both no-slip and at rest; the height is the unit of length. With periodic = true the sides x = 0
# and x = L are periodic, otherwise they are insulated no-slip walls: a box. It starts at rest from
# the conduction profile θ = 1/2 − y, plus a perturbation of amplitude `perturbation`:
# cos(2πx/L) sin(πy) in the periodic layer, a pair of rolls a wavelength L long, and cos(πx/L) sin(πy)
# in the box, one roll rising along the west wall.
struct RayleighBenard{P, S<:NamedTuple} <: Problem
    Ra::Float64
    Pr::Float64
    L::Float64
    perturbation::Float64
    scalars::S
end
struct BenardStart
    L::Float64
    a::Float64
    periodic::Bool
end
(f::BenardStart)(x, y) = 0.5 - y + f.a * cos((f.periodic ? 2π : π) * x / f.L) * sin(π * y)

function RayleighBenard(; Ra::Real = 1e4, Pr::Real = 0.71, L::Real = 1.0, periodic::Bool = false,
                        perturbation::Real = 0.01)
    check_buoyant(Ra, Pr, L)
    isfinite(perturbation) || throw(ArgumentError("the perturbation must be finite; got $perturbation"))
    side = periodic ? Periodic() : Neumann()
    T = temperature(Ra, Pr, (south = Dirichlet(0.5), east = side, north = Dirichlet(-0.5), west = side);
                    initial = BenardStart(L, perturbation, periodic))
    sc = (; T)
    return RayleighBenard{periodic, typeof(sc)}(Float64(Ra), Float64(Pr), Float64(L), Float64(perturbation), sc)
end
is_periodic(::RayleighBenard{P}) where {P} = P
domain(pb::RayleighBenard) = (pb.L, 1.0)
viscosity(pb::RayleighBenard) = sqrt(pb.Pr / pb.Ra)
velocity_scale(::RayleighBenard) = 1.0             # the free-fall velocity itself
lid_speed(::RayleighBenard, t) = 0.0
boundary_conditions(::RayleighBenard{true}) = (south = NoSlip(), east = Periodic(), north = NoSlip(), west = Periodic())
scalars(pb::RayleighBenard) = pb.scalars
