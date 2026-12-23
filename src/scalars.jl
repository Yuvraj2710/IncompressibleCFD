# Transported scalars: quantities c carried by the flow and diffused,
#   ∂c/∂t + ∇·(u c) = κ ∇²c + s(x, y, t),
# each with its own diffusivity κ, source s and boundary conditions. A problem declares them with
# scalars(pb), a NamedTuple of Scalar values (none by default), whose names name the state's scalar
# fields; a discretization that transports them says so with supports_scalars (interface.jl). The
# data are functions: of (x, y, t) for the source and the exact solution, of (x, y) for the initial
# value, and of (s, t) on a side, s being the coordinate along it, as for the velocity's conditions.
# A scalar is passive unless it has a buoyancy, through which it pushes the flow.

abstract type ScalarCondition end

# The scalar's value on the side, value(s, t).
struct Dirichlet{F} <: ScalarCondition
    value::F
end
Dirichlet(c::Real) = Dirichlet(let c_ = Float64(c); (s, t) -> c_; end)

# The scalar's derivative along the outward normal, ∂c/∂n = derivative(s, t): zero (an insulated
# wall, or an outflow the scalar leaves unchanged) unless given.
struct Neumann{F} <: ScalarCondition
    derivative::F
end
zero_gradient(s, t) = 0.0
Neumann() = Neumann(zero_gradient)
Neumann(q::Real) = Neumann(let q_ = Float64(q); (s, t) -> q_; end)

# A scalar's side: Dirichlet, Neumann, or Periodic on the sides where the flow is periodic.
const ScalarSide = Union{ScalarCondition, Periodic}

# How a line of a discretization's solver layer ends on a scalar's side.
scalar_end(::Dirichlet) = :dirichlet
scalar_end(::Neumann) = :neumann
scalar_end(::Periodic) = :periodic

# The Boussinesq approximation: the density varies with the scalar c only in the weight, which adds
# the body force f = -β (c - c₀) g to the momentum equation (per unit of the reference density; its
# constant part is a gradient, which the pressure takes up). β is the expansion coefficient, the
# density falling by β per unit of c; g the gravity vector; c₀ the reference value, where the force
# vanishes. With the defaults, f = c ĵ: a scalar of 1 rises with an acceleration of 1.
struct Buoyancy
    expansion::Float64                  # β
    gravity::NTuple{2, Float64}         # g
    reference::Float64                  # c₀
end
function Buoyancy(; expansion::Real = 1.0, gravity = (0.0, -1.0), reference::Real = 0.0)
    length(gravity) == 2 && all(x -> x isa Real && isfinite(x), gravity) ||
        throw(ArgumentError("gravity must be two finite numbers (gx, gy); got $gravity"))
    isfinite(expansion) && isfinite(reference) ||
        throw(ArgumentError("a buoyancy's expansion and reference must be finite; got $expansion and $reference"))
    return Buoyancy(Float64(expansion), (Float64(gravity[1]), Float64(gravity[2])), Float64(reference))
end
# The force per unit of c - c₀, -β g.
buoyancy_vector(b::Buoyancy) = (-b.expansion * b.gravity[1], -b.expansion * b.gravity[2])

# Two fluids of different densities or viscosities, told apart by a phase field (phase_field.jl):
# the fluid where φ = 1 has the density ρ₁ and the dynamic viscosity μ₁, the one where φ = -1 has
# ρ₂ and μ₂, both relative to the reference density as the problem's viscosity is (density.jl).
struct TwoFluids
    densities::NTuple{2, Float64}       # (ρ₁, ρ₂)
    viscosities::NTuple{2, Float64}     # (μ₁, μ₂)
end
function TwoFluids(; densities, viscosities)
    length(densities) == 2 && all(ρ -> isfinite(ρ) && ρ > 0, densities) ||
        throw(ArgumentError("two fluids' densities are two positive, finite numbers; got $densities"))
    length(viscosities) == 2 && all(μ -> isfinite(μ) && μ > 0, viscosities) ||
        throw(ArgumentError("two fluids' viscosities are two positive, finite numbers; got $viscosities"))
    return TwoFluids(Float64.(Tuple(densities)), Float64.(Tuple(viscosities)))
end

# A phase field's Cahn–Hilliard dynamics (phase_field.jl): the scalar φ tells two immiscible fluids
# apart, 1 in one and -1 in the other, and the equation keeps the interface between them sharp,
# ε wide, while φ diffuses with the mobility M down the gradient of its chemical potential, through
# which the surface tension σ pushes the flow. The fluids have the problem's density 1 and
# viscosity, or with `fluids`, a TwoFluids, densities and viscosities of their own.
struct CahnHilliard{F<:Union{Nothing, TwoFluids}}
    mobility::Float64                   # M
    width::Float64                      # ε
    tension::Float64                    # σ
    fluids::F                           # TwoFluids, or nothing
end
function CahnHilliard(; mobility::Real, width::Real, tension::Real, fluids::Union{Nothing, TwoFluids} = nothing)
    for (name, v) in (("mobility", mobility), ("interface width", width), ("surface tension", tension))
        isfinite(v) && v > 0 || throw(ArgumentError("a phase field's $name must be positive and finite; got $v"))
    end
    return CahnHilliard(Float64(mobility), Float64(width), Float64(tension), fluids)
end
# λ, the mixing energy in the chemical potential μ = (λ/ε²)(φ³ - φ) - λ∇²φ, for which the interface's
# free energy per unit length is σ (phase_field.jl).
mixing_energy(ch::CahnHilliard) = 3 * ch.tension * ch.width / (2 * sqrt(2))

# How the flow carries a volume fraction: with a sharp interface, reconstructed in each cell that it
# crosses (PLIC, volume_of_fluid.jl), or as a conservative level set, the fraction smoothed across
# the interface over a width of `width` cells (LevelSet, level_set.jl).
struct PLIC end
struct LevelSet
    width::Float64                      # ε, in cells
end
function LevelSet(; width::Real = 1.0)
    isfinite(width) && width > 0 || throw(ArgumentError("a level set's width must be positive and finite; got $width"))
    return LevelSet(Float64(width))
end

# A volume fraction's dynamics (volume_of_fluid.jl): the scalar c, the fraction of each cell that
# fluid 1 fills, tells two immiscible fluids apart, and the flow carries it as `method` says,
# through which the surface tension σ pushes the flow. The fluids have the problem's density 1 and
# viscosity, or with `fluids`, a TwoFluids whose first fluid is fluid 1, their own; with smoothing,
# the default with PLIC, their density follows c smoothed over the cells around each cell.
struct VolumeTracking{F<:Union{Nothing, TwoFluids}, M<:Union{PLIC, LevelSet}}
    tension::Float64                    # σ
    fluids::F                           # TwoFluids, or nothing
    smoothing::Bool                     # whether the fluids' density follows the smoothed c
    method::M                           # PLIC() or LevelSet
end
function VolumeTracking(; tension::Real = 0.0, fluids::Union{Nothing, TwoFluids} = nothing, method::Union{PLIC, LevelSet} = PLIC(),
                        smoothing::Bool = method isa PLIC)
    isfinite(tension) && tension >= 0 ||
        throw(ArgumentError("a volume fraction's surface tension must be finite and nonnegative; got $tension"))
    return VolumeTracking(Float64(tension), fluids, smoothing, method)
end

# In a turbulent flow (turbulence.jl) the scalar diffuses with κ + ν_t/σ_t, ν_t the model's eddy
# viscosity and σ_t the turbulent Prandtl number (a turbulent Schmidt number for a species):
# turbulent_prandtl, 0.9 by default, the usual value for heat in air. A phase field obeys the
# Cahn–Hilliard equation, its diffusivity, zero as a rule, adding to it; a volume fraction, which
# does not diffuse, is carried by a scheme of its own.
struct Scalar{B<:NamedTuple, S, I, E, G<:Union{Nothing, Buoyancy}, H<:Union{Nothing, CahnHilliard},
              V<:Union{Nothing, VolumeTracking}}
    diffusivity::Float64        # κ
    bcs::B                      # one condition per side: (; south, east, north, west)
    source::S                   # s(x, y, t), or nothing
    initial::I                  # c(x, y) at t = 0, or nothing for zero
    exact::E                    # c(x, y, t), or nothing
    buoyancy::G                 # Buoyancy, through which the scalar pushes the flow, or nothing
    turbulent_prandtl::Float64  # σ_t
    cahn_hilliard::H            # CahnHilliard for a phase field, or nothing
    volume_tracking::V          # VolumeTracking for a volume fraction, or nothing
end
function Scalar(; diffusivity::Real, bcs::NamedTuple, source = nothing, initial = nothing, exact = nothing,
                buoyancy::Union{Nothing, Buoyancy} = nothing, turbulent_prandtl::Real = 0.9,
                cahn_hilliard::Union{Nothing, CahnHilliard} = nothing, volume_tracking::Union{Nothing, VolumeTracking} = nothing)
    isfinite(diffusivity) && diffusivity >= 0 ||
        throw(ArgumentError("a scalar's diffusivity must be finite and nonnegative; got $diffusivity"))
    isfinite(turbulent_prandtl) && turbulent_prandtl > 0 ||
        throw(ArgumentError("a scalar's turbulent Prandtl number must be positive and finite; got $turbulent_prandtl"))
    cahn_hilliard === nothing || volume_tracking === nothing ||
        throw(ArgumentError("a scalar is a phase field or a volume fraction, not both"))
    volume_tracking === nothing || iszero(diffusivity) && source === nothing ||
        throw(ArgumentError("a volume fraction neither diffuses nor has a source"))
    return Scalar(Float64(diffusivity), bcs, source, initial, exact, buoyancy, Float64(turbulent_prandtl), cahn_hilliard,
                  volume_tracking)
end

scalars(::Problem) = (;)
has_scalars(pb) = !isempty(scalars(pb))
diffusivities(pb) = map(s -> s.diffusivity, scalars(pb))
# Whether the scalars diffuse with a variable diffusivity, κ + ν_t/σ_t in a turbulent flow; the time
# schemes then take their diffusion from scalar_diffusion! (interface.jl).
variable_diffusion(pb) = has_scalars(pb) && has_turbulence(pb)
# Whether a scalar pushes the flow, in which case the time schemes call add_buoyancy!. `map` over
# the scalars' types unrolls, so this folds to a constant.
has_buoyancy(pb) = any(map(s -> s.buoyancy !== nothing, values(scalars(pb))))
# Whether a scalar is a phase field, in which case the time schemes take its Cahn–Hilliard terms and
# add its capillary force; this folds to a constant too.
has_phase_field(pb) = any(map(s -> s.cahn_hilliard !== nothing, values(scalars(pb))))
# Whether a scalar is a volume fraction, which the time schemes then advect by half a step at each
# step's start and end (advect_interface!), its surface tension joining the capillary force.
has_volume_of_fluid(pb) = any(map(s -> s.volume_tracking !== nothing, values(scalars(pb))))
has_capillary_force(pb) = has_phase_field(pb) || has_volume_of_fluid(pb)

# Every scalar of pb must have an exact solution for its error to be taken.
function check_exact_scalars(pb)
    for (name, s) in pairs(scalars(pb))
        s.exact === nothing && error("scalar $name of $(nameof(typeof(pb))) has no exact solution")
    end
    return nothing
end

function validate_scalars(pb)
    sc = scalars(pb)
    sc isa NamedTuple && all(s -> s isa Scalar, sc) ||
        error("scalars must return a NamedTuple of Scalar values; got $sc")
    flow = boundary_conditions(pb)
    for (name, s) in pairs(sc)
        bcs = s.bcs
        length(bcs) == 4 && all(side -> haskey(bcs, side), SIDES) ||
            error("the boundary conditions of scalar $name must be a NamedTuple of the sides south, east, north and west; got $bcs")
        for side in SIDES
            bcs[side] isa ScalarSide ||
                error("a scalar's side is Dirichlet, Neumann or Periodic; $side of scalar $name is $(typeof(bcs[side]))")
            (bcs[side] isa Periodic) == (flow[side] isa Periodic) ||
                error("a scalar is periodic on the sides where the flow is, and only there; scalar $name has ",
                      "$(nameof(typeof(bcs[side]))) on the $side side, where the flow has $(nameof(typeof(flow[side])))")
            s.cahn_hilliard === nothing || bcs[side] isa Periodic || bcs[side] isa Neumann && bcs[side].derivative === zero_gradient ||
                error("a phase field's sides are Neumann(), through which neither it nor its chemical potential ",
                      "flows, or Periodic; the $side side of phase field $name is not")
            s.volume_tracking === nothing || bcs[side] isa Periodic || bcs[side] isa Neumann && bcs[side].derivative === zero_gradient ||
                error("a volume fraction's sides are Neumann(), which the interface meets at right angles, or ",
                      "Periodic; the $side side of volume fraction $name is not")
        end
    end
    has_volume_of_fluid(pb) && validate_volume_of_fluid(pb, sc)
    if has_phase_field(pb)
        has_turbulence(pb) && error("a phase field cannot be carried by a turbulent flow")
        has_variable_density(pb) && !(density_model(pb) isa PhaseDensity) &&
            error(phase_density(sc) === nothing ? "the fluids of a phase field have the same density, or their own with TwoFluids" :
                  "the fluids of a phase field with TwoFluids have their own density and viscosity")
        has_variable_viscosity(pb) && phase_viscosity(sc) !== nothing && !(viscosity_model(pb) isa PhaseViscosity) &&
            error("the fluids of a phase field with TwoFluids have their own density and viscosity")
        count(s -> s.cahn_hilliard !== nothing && s.cahn_hilliard.fluids !== nothing, values(sc)) <= 1 ||
            error("only one phase field may tell the fluids apart with TwoFluids")
    end
    return sc
end

# The problem pb with the scalars sc (a NamedTuple of Scalar) added, carried by its flow, and
# pushing it if they have a buoyancy.
struct WithScalars{P<:Problem, S<:NamedTuple} <: Problem
    pb::P
    scalars::S
end
scalars(w::WithScalars) = w.scalars
for f in (:domain, :viscosity, :velocity_scale, :boundary_conditions, :has_forcing, :has_initial_velocity,
          :has_exact_solution, :ramp_time, :has_cavity_walls, :solids, :bodies, :wall_distance)
    @eval $f(w::WithScalars) = $f(w.pb)
end
# The wrapped problem's density and viscosity, or those of a phase field's TwoFluids among sc.
density_model(w::WithScalars) = either_model(density_model(w.pb), phase_density(w.scalars))
viscosity_model(w::WithScalars) = either_model(viscosity_model(w.pb), phase_viscosity(w.scalars))
either_model(a, ::Nothing) = a
either_model(::Nothing, b) = b
either_model(::Nothing, ::Nothing) = nothing
either_model(a, b) = error("the fluids of a phase field with TwoFluids have their own density and viscosity")
lid_speed(w::WithScalars, t) = lid_speed(w.pb, t)
forcing(w::WithScalars, x, y, t) = forcing(w.pb, x, y, t)
initial_velocity(w::WithScalars, x, y) = initial_velocity(w.pb, x, y)
exact_solution(w::WithScalars, x, y, t) = exact_solution(w.pb, x, y, t)

# A manufactured scalar for a problem whose velocity is known exactly: in ξ = x/Lx and η = y/Ly,
#   c = g(t) Φ(ξ, η),  Φ = 1 + a cos(2πξ + 0.4) sin(2πη + 1.1) + b sin(2π(ξ + η) + 0.2),
# periodic in both directions (so it fits periodic sides) and symmetric about no side, with g = 1,
# or g = cos t when transient. The source balances its transport by the problem's exact velocity,
# and the data on each side are its exact ones: its value on a :dirichlet side, its outward normal
# derivative on a :neumann one; sides gives one of these for each side, :periodic where the flow is
# periodic (by default every other side is :dirichlet).
struct ManufacturedField
    Lx::Float64
    Ly::Float64
    a::Float64
    b::Float64
    transient::Bool
end

# c, ∂c/∂t, ∂c/∂x, ∂c/∂y and ∇²c at (x, y, t).
function (m::ManufacturedField)(x, y, t)
    kx, ky = 2π / m.Lx, 2π / m.Ly
    θ, φ, ψ = kx * x + 0.4, ky * y + 1.1, kx * x + ky * y + 0.2
    Φ = 1 + m.a * cos(θ) * sin(φ) + m.b * sin(ψ)
    Φx = -m.a * kx * sin(θ) * sin(φ) + m.b * kx * cos(ψ)
    Φy = m.a * ky * cos(θ) * cos(φ) + m.b * ky * cos(ψ)
    lapΦ = -(kx^2 + ky^2) * (m.a * cos(θ) * sin(φ) + m.b * sin(ψ))
    g, dg = m.transient ? (cos(t), -sin(t)) : (1.0, 0.0)
    return (g * Φ, dg * Φ, g * Φx, g * Φy, g * lapΦ)
end

# The data of a side from the exact field: its value, or its derivative along the outward normal.
struct ManufacturedSide{K}
    field::ManufacturedField
    side::Symbol
end
function side_point(m::ManufacturedField, side, s)
    side === :south && return (s, 0.0)
    side === :north && return (s, m.Ly)
    side === :west && return (0.0, s)
    return (m.Lx, s)
end
function (d::ManufacturedSide{:dirichlet})(s, t)
    x, y = side_point(d.field, d.side, s)
    return d.field(x, y, t)[1]
end
function (d::ManufacturedSide{:neumann})(s, t)
    x, y = side_point(d.field, d.side, s)
    _, _, cx, cy = d.field(x, y, t)
    side = d.side
    return side === :south ? -cy : side === :north ? cy : side === :west ? -cx : cx
end

struct ManufacturedSource{P}
    pb::P
    field::ManufacturedField
    κ::Float64
end
function (f::ManufacturedSource)(x, y, t)
    _, ct, cx, cy, lap = f.field(x, y, t)
    u, v = exact_solution(f.pb, x, y, t)
    return ct + u * cx + v * cy - f.κ * lap
end

function manufactured_scalar(pb::Problem; diffusivity::Real = 0.1, sides = nothing, a::Real = 0.5, b::Real = 0.3,
                             transient::Bool = false, buoyancy::Union{Nothing, Buoyancy} = nothing)
    check_exact(pb)
    flow = boundary_conditions(pb)
    kinds = something(sides, map(bc -> bc isa Periodic ? :periodic : :dirichlet, flow))
    kinds isa NamedTuple && length(kinds) == 4 && all(side -> haskey(kinds, side), SIDES) ||
        throw(ArgumentError("sides must give :dirichlet, :neumann or :periodic for each of south, east, north and west; got $kinds"))
    m = ManufacturedField(domain(pb)..., a, b, transient)
    side_bc(side) = begin
        k = kinds[side]
        (k === :periodic) == (flow[side] isa Periodic) ||
            throw(ArgumentError("the $side side is :periodic exactly when the flow is periodic there; got :$k"))
        k === :periodic ? Periodic() : k === :dirichlet ? Dirichlet(ManufacturedSide{:dirichlet}(m, side)) :
        k === :neumann ? Neumann(ManufacturedSide{:neumann}(m, side)) :
        throw(ArgumentError("a side is :dirichlet, :neumann or :periodic; got :$k on the $side side"))
    end
    bcs = (south = side_bc(:south), east = side_bc(:east), north = side_bc(:north), west = side_bc(:west))
    return Scalar(; diffusivity, bcs, source = ManufacturedSource(pb, m, Float64(diffusivity)),
                  initial = (x, y) -> m(x, y, 0.0)[1], exact = (x, y, t) -> m(x, y, t)[1], buoyancy)
end

# A manufactured solution of the coupled equations: pb, which has an exact velocity, carrying the
# manufactured scalar c of manufactured_scalar(pb; kw...), which pushes the flow with `buoyancy`
# while pb's body force less the buoyancy of c's exact solution drives it. pb's exact solution and
# c's then solve the coupled equations, so the errors against them measure the order of the coupled
# discretization. The default buoyancy is oblique, so that it acts on both velocity components.
struct BuoyantManufactured{P<:Problem, S<:NamedTuple} <: Problem
    pb::P
    scalars::S
end
function manufactured_buoyancy(pb::Problem; buoyancy::Buoyancy = Buoyancy(expansion = 2.0, gravity = (0.6, -0.8), reference = 0.3),
                               kw...)
    return BuoyantManufactured(pb, (; c = manufactured_scalar(pb; kw..., buoyancy)))
end
scalars(m::BuoyantManufactured) = m.scalars
for f in (:domain, :viscosity, :velocity_scale, :boundary_conditions, :has_initial_velocity, :has_exact_solution,
          :ramp_time, :has_cavity_walls, :viscosity_model, :density_model, :solids, :bodies, :wall_distance)
    @eval $f(m::BuoyantManufactured) = $f(m.pb)
end
lid_speed(m::BuoyantManufactured, t) = lid_speed(m.pb, t)
initial_velocity(m::BuoyantManufactured, x, y) = initial_velocity(m.pb, x, y)
exact_solution(m::BuoyantManufactured, x, y, t) = exact_solution(m.pb, x, y, t)
has_forcing(::BuoyantManufactured) = true
function forcing(m::BuoyantManufactured, x, y, t)
    fx, fy = has_forcing(m.pb) ? forcing(m.pb, x, y, t) : (0.0, 0.0)
    s = m.scalars.c
    bx, by = buoyancy_vector(s.buoyancy)
    c = s.exact(x, y, t) - s.buoyancy.reference
    return (fx - bx * c, fy - by * c)
end
