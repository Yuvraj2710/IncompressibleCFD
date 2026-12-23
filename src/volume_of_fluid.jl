# Two immiscible fluids told apart by a volume fraction c, the fraction of each cell that fluid 1
# fills, which the flow carries without diffusion:
#   ∂c/∂t + ∇·(u c) = 0.
# Unlike a phase field's (phase_field.jl), the interface stays sharp: MAC2 reconstructs it in each
# cell that it crosses as a straight segment (PLIC, mac/plic.jl) and moves the fluids across the
# faces geometrically, one direction after the other, with Weymouth & Yue's (2010) correction, which
# keeps c within [0, 1] and conserves each fluid's volume to rounding error
# (mac/volume_of_fluid.jl). The surface tension σ pushes the flow with the force σκ∇c, κ being the
# interface's curvature from height functions (Popinet 2009), taken at the faces where the pressure
# gradient acts, so that the pressure can balance it exactly (balanced force, Francois et al. 2006):
# at rest with a uniform curvature, p = σκc. The fluids have the problem's density 1 and viscosity,
# or with fluids = TwoFluids(; densities, viscosities) their own, fluid 1's first, and the momentum
# equation is a variable density's and viscosity's, the capillary force divided by the density as
# the pressure gradient is (two_fluids.jl):
#   ∂u/∂t + u·∇u = (1/ρ)(-∇p + ∇·[2μ S(u)] + σκ∇c) + f.
# Across the interface the density varies linearly in c, smoothed by default over the 3 × 3 cells
# around each cell (MAC2 weighs them 4 at the centre, 2 at the sides and 1 at the corners, as
# Basilisk's FILTERED option does), and the viscosity harmonically, 1/μ = c/μ₁ + (1 - c)/μ₂, the
# mean that keeps the shear stress across an interface continuous; the numerical reasons for both
# are in mac/volume_of_fluid.jl. The time schemes advect c by half a step at each step's start,
# with the velocity there, and by the other half at its end, with the new velocity
# (advect_interface!, timestepping.jl), so the flow's terms take the fluids' density, viscosity and
# curvature halfway through the step, staggered in time as Popinet staggers them.

# A volume fraction: fluid 1 fills the region where shape(x, y) > 0 at first. The surface tension is
# σ (zero by default) and, with `fluids`, the fluids have their own densities and viscosities, the
# density following the smoothed c unless smoothing = false. The sides bcs are Neumann() (by
# default), which the interface meets at right angles, or Periodic where the flow is.
VolumeOfFluid(; shape, tension::Real = 0.0, fluids::Union{Nothing, TwoFluids} = nothing,
              bcs::NamedTuple = map(_ -> Neumann(), SIDE_NAMES), smoothing::Bool = true) =
    Scalar(; diffusivity = 0.0, bcs, initial = FluidShape(shape), volume_tracking = VolumeTracking(; tension, fluids, smoothing))

# Where fluid 1 is at first: at a point, c = 1 where f > 0 and 0 elsewhere; MAC2 takes the fraction
# of each cell where f > 0 (initial_fractions!, mac/volume_of_fluid.jl).
struct FluidShape{F}
    f::F
end
(s::FluidShape)(x, y) = s.f(x, y) > 0 ? 1.0 : 0.0

# The disk of radius R centred at (x0, y0) as a shape, its signed distance from the circle: positive
# inside, or with inside = false outside.
struct Disk
    x0::Float64
    y0::Float64
    R::Float64
    inside::Bool
end
Disk(x0, y0, R) = Disk(x0, y0, R, true)
(d::Disk)(x, y) = (d.inside ? 1 : -1) * (d.R - hypot(x - d.x0, y - d.y0))

function validate_volume_of_fluid(pb, sc)
    count(s -> s.volume_tracking !== nothing, values(sc)) == 1 || error("only one volume fraction may tell the fluids apart")
    has_phase_field(pb) && error("the fluids are told apart by a phase field or by a volume fraction, not both")
    has_turbulence(pb) && error("a volume fraction cannot be carried by a turbulent flow")
    has_solids(pb) && error("a volume fraction cannot be carried around solid blocks")
    for (side, bc) in pairs(boundary_conditions(pb))
        bc isa Union{NoSlip, FreeSlip, Periodic} ||
            error("a volume fraction is carried between walls and across periodic sides only; the $side side is ",
                  "$(nameof(typeof(bc)))")
    end
    has_variable_density(pb) && !(density_model(pb) isa FractionDensity) &&
        error(phase_density(sc) === nothing ? "the fluids of a volume fraction have the same density, or their own with TwoFluids" :
              "the fluids of a volume fraction with TwoFluids have their own density and viscosity")
    has_variable_viscosity(pb) && phase_viscosity(sc) !== nothing && !(viscosity_model(pb) isa FractionViscosity) &&
        error("the fluids of a volume fraction with TwoFluids have their own density and viscosity")
    return nothing
end

# The collapse of a water column (Martin & Moyce 1952, the plane case with n² = 2): in the tank
# [0, L] × [0, H], no-slip all round, a column of water of width a and height 2a stands against the
# west wall in air, both at rest at first, and falls under gravity. Lengths are in units of a and
# times in units of √(a/g), so g = 1: Martin & Moyce's front Z = z/a is then x at the front,
# against T = n t √(g/a) = √2 t, and the column's residual height H = η/(2a) against τ = t. The
# water (c = 1) and the air have the densities and viscosities ρ and μ and the surface tension σ
# (SI units, by default water's and air's at 20 °C), in a column a metres wide (by default 2¼
# inches), under the gravity g; the problem's are those over ρ_water and the units, its viscosity
# water's μ/ρ. With level_set = true the water is the conservative level set ψ = 1 (level_set.jl)
# rather than the volume fraction c = 1.
struct DamBreak{S<:NamedTuple} <: Problem
    L::Float64
    H::Float64
    ν::Float64
    scalars::S
end
function DamBreak(; length::Real = 5.0, height::Real = 2.5, a::Real = 0.05715, g::Real = 9.81,
                  ρ = (998.2, 1.204), μ = (1.002e-3, 1.81e-5), σ::Real = 0.0728, level_set::Bool = false)
    all(x -> isfinite(x) && x > 0, (a, g)) || throw(ArgumentError("a and g must be positive and finite; got $a and $g"))
    isfinite(length) && isfinite(height) && length > 1 && height > 2 ||
        throw(ArgumentError("the tank must hold the column, 1 wide and 2 high; got $length × $height"))
    U = sqrt(g * a)
    fluids = TwoFluids(; densities = ρ ./ ρ[1], viscosities = μ ./ (ρ[1] * U * a))
    shape, tension = WaterColumn(), σ / (ρ[1] * g * a^2)
    sc = level_set ? (; ψ = ConservativeLevelSet(; shape, tension, fluids)) : (; c = VolumeOfFluid(; shape, tension, fluids))
    return DamBreak(Float64(length), Float64(height), fluids.viscosities[1], sc)
end
# The column [0, 1] × [0, 2]'s signed distance, positive inside.
struct WaterColumn end
function (::WaterColumn)(x, y)
    dx, dy = x - 1, y - 2
    return dx > 0 && dy > 0 ? -hypot(dx, dy) : -max(dx, dy)
end
domain(pb::DamBreak) = (pb.L, pb.H)
viscosity(pb::DamBreak) = pb.ν
velocity_scale(::DamBreak) = 2 * sqrt(2.0)      # 2√(g·2a), Ritter's front over a dry bed
lid_speed(::DamBreak, t) = 0.0
boundary_conditions(::DamBreak) = (south = NoSlip(), east = NoSlip(), north = NoSlip(), west = NoSlip())
scalars(pb::DamBreak) = pb.scalars
has_forcing(::DamBreak) = true
forcing(::DamBreak, x, y, t) = (0.0, -1.0)
