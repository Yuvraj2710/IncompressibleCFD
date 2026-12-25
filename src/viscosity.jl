# Variable viscosity: the viscous term of the momentum equation is ∇·[2ν S(u)], S = (∇u + ∇uᵀ)/2
# being the rate of strain, with ν varying in space, in time and with the flow. A problem declares
# how with viscosity_model(pb), a ViscosityModel; by default it has none, and then ν = viscosity(pb)
# everywhere and the viscous term is ν∇²u, as before. WithViscosity(pb, model) gives any problem a
# model; viscosity(pb) stays the problem's reference viscosity, the one in its Reynolds number. A
# discretization that handles a variable viscosity says so with supports_variable_viscosity
# (interface.jl).
#
# A model is called as model(x, y, t, γ̇): the viscosity at (x, y) and time t where the strain rate
# is γ̇ = √(2 S:S), which in a simple shear u = (γ̇ y, 0) is γ̇ itself. viscosity_bounds(model) =
# (νmin, νmax) bounds the viscosity it gives, for the default time step of the explicit time
# schemes; (0, Inf) when they are not known, and then those schemes need dt.
abstract type ViscosityModel end

viscosity_model(pb::Problem) = phase_viscosity(scalars(pb))  # nothing, but with TwoFluids (two_fluids.jl)
# `nothing` or not follows from the problem's type, so this folds to a constant.
has_variable_viscosity(pb) = viscosity_model(pb) !== nothing
viscosity_bounds(::ViscosityModel) = (0.0, Inf)
# The bounds of the problem's viscosity: its model's, or ν itself.
viscosity_bounds(pb::Problem) = has_variable_viscosity(pb) ? viscosity_bounds(viscosity_model(pb)) : (viscosity(pb), viscosity(pb))

function check_bounds(bounds)
    lo, hi = bounds
    0 <= lo <= hi && !isnan(hi) ||
        throw(ArgumentError("the bounds of a viscosity are (νmin, νmax) with 0 ≤ νmin ≤ νmax; got $bounds"))
    return (Float64(lo), Float64(hi))
end

function validate_viscosity(pb)
    m = viscosity_model(pb)
    m === nothing || m isa ViscosityModel ||
        error("viscosity_model must return a ViscosityModel or nothing; got $(typeof(m))")
    m isa LESModel && !is3d(pb) &&
        throw(ArgumentError("$(nameof(typeof(m))) is a model of large-eddy simulation, for problems in 3D; $(nameof(typeof(pb))) is in 2D"))
    return m
end

# ν = f(x, y, t), prescribed: a function of position and time, not of the flow.
struct PrescribedViscosity{F} <: ViscosityModel
    f::F
    bounds::NTuple{2, Float64}
end
PrescribedViscosity(f; bounds = (0.0, Inf)) = PrescribedViscosity(f, check_bounds(bounds))
(m::PrescribedViscosity)(x, y, t, γ̇) = m.f(x, y, t)
viscosity_bounds(m::PrescribedViscosity) = m.bounds

# Power law (Ostwald–de Waele): ν = K γ̇^(n-1), K the consistency and n the index, shear-thinning
# for n < 1 and shear-thickening for n > 1, clamped to bounds = (νmin, νmax). A shear-thinning
# fluid's viscosity grows without bound as γ̇ → 0, at rest and at the centre of a vortex, so its
# νmax must be finite.
struct PowerLaw <: ViscosityModel
    consistency::Float64
    index::Float64
    bounds::NTuple{2, Float64}
end
function PowerLaw(; consistency::Real, index::Real, bounds = (0.0, Inf))
    isfinite(consistency) && consistency > 0 && isfinite(index) && index > 0 ||
        throw(ArgumentError("a power law's consistency and index must be positive and finite; got $consistency and $index"))
    b = check_bounds(bounds)
    index < 1 && !isfinite(b[2]) &&
        throw(ArgumentError("a shear-thinning power law (index $index < 1) needs a finite upper bound on ν: " *
                            "its viscosity is infinite where the fluid does not shear"))
    return PowerLaw(Float64(consistency), Float64(index), b)
end
(m::PowerLaw)(x, y, t, γ̇) = clamp(m.consistency * γ̇^(m.index - 1), m.bounds[1], m.bounds[2])
viscosity_bounds(m::PowerLaw) = m.bounds

# Bingham plastic with the regularization of Papanastasiou (1987): ν = νp + τy (1 - e^{-mγ̇}) / γ̇,
# νp being the plastic viscosity, τy the yield stress (per unit density, as ν is) and m the
# regularization parameter. Where γ̇ ≫ 1/m the stress magnitude νγ̇ is τy + νp γ̇, Bingham's law;
# where the fluid barely moves the viscosity rises to νp + m τy, which stands in for the unyielded
# solid.
struct Bingham <: ViscosityModel
    viscosity::Float64
    yield_stress::Float64
    regularization::Float64
end
function Bingham(; viscosity::Real, yield_stress::Real, regularization::Real)
    isfinite(viscosity) && viscosity > 0 && isfinite(yield_stress) && yield_stress >= 0 &&
        isfinite(regularization) && regularization > 0 ||
        throw(ArgumentError("a Bingham fluid's viscosity and regularization must be positive and finite, and its " *
                            "yield stress nonnegative and finite; got $viscosity, $regularization and $yield_stress"))
    return Bingham(Float64(viscosity), Float64(yield_stress), Float64(regularization))
end
function (b::Bingham)(x, y, t, γ̇)
    m = b.regularization
    return b.viscosity + b.yield_stress * (γ̇ > 0 ? -expm1(-m * γ̇) / γ̇ : m)
end
viscosity_bounds(b::Bingham) = (b.viscosity, b.viscosity + b.yield_stress * b.regularization)

# Carreau: ν = ν∞ + (ν0 - ν∞) (1 + (λγ̇)²)^((n-1)/2), from the zero-shear viscosity ν0 to the
# infinite-shear one ν∞ for n < 1, λ being the relaxation time. A smooth function of γ̇², and so
# of the velocity gradient, which makes it the model for manufactured solutions.
struct Carreau <: ViscosityModel
    zero_shear::Float64
    infinite_shear::Float64
    time::Float64
    index::Float64
end
function Carreau(; zero_shear::Real, infinite_shear::Real = 0.0, time::Real, index::Real)
    all(isfinite, (zero_shear, infinite_shear, time, index)) && zero_shear >= infinite_shear >= 0 && time >= 0 &&
        0 < index <= 1 ||
        throw(ArgumentError("a Carreau fluid needs ν0 ≥ ν∞ ≥ 0, a relaxation time λ ≥ 0 and an index 0 < n ≤ 1; " *
                            "got ν0 = $zero_shear, ν∞ = $infinite_shear, λ = $time and n = $index"))
    return Carreau(Float64(zero_shear), Float64(infinite_shear), Float64(time), Float64(index))
end
(c::Carreau)(x, y, t, γ̇) = c.infinite_shear + (c.zero_shear - c.infinite_shear) * (1 + (c.time * γ̇)^2)^((c.index - 1) / 2)
viscosity_bounds(c::Carreau) = (c.infinite_shear, c.zero_shear)

# The problem pb in a fluid whose viscosity follows `model`.
struct WithViscosity{P<:Problem, M<:ViscosityModel} <: Problem
    pb::P
    model::M
end
viscosity_model(w::WithViscosity) = w.model
for f in (:domain, :viscosity, :velocity_scale, :boundary_conditions, :has_forcing, :has_initial_velocity,
          :has_exact_solution, :ramp_time, :has_cavity_walls, :scalars, :density_model, :solids, :bodies, :wall_distance)
    @eval $f(w::WithViscosity) = $f(w.pb)
end
lid_speed(w::WithViscosity, t) = lid_speed(w.pb, t)
forcing(w::WithViscosity, x, y, t) = forcing(w.pb, x, y, t)
initial_velocity(w::WithViscosity, x, y) = initial_velocity(w.pb, x, y)
exact_solution(w::WithViscosity, x, y, t) = exact_solution(w.pb, x, y, t)

# The exact velocity gradient (u_x, u_y, v_x, v_y) of pb at (x, y, t): by default from fourth-order
# central differences with step e, which a problem may replace by the exact derivatives.
function velocity_gradient(pb::Problem, x, y, t, e)
    u1, v1 = exact_solution(pb, x - 2e, y, t)
    u2, v2 = exact_solution(pb, x - e, y, t)
    u3, v3 = exact_solution(pb, x + e, y, t)
    u4, v4 = exact_solution(pb, x + 2e, y, t)
    ux, vx = (u1 - 8u2 + 8u3 - u4) / (12 * e), (v1 - 8v2 + 8v3 - v4) / (12 * e)
    u1, v1 = exact_solution(pb, x, y - 2e, t)
    u2, v2 = exact_solution(pb, x, y - e, t)
    u3, v3 = exact_solution(pb, x, y + e, t)
    u4, v4 = exact_solution(pb, x, y + 2e, t)
    return (ux, (u1 - 8u2 + 8u3 - u4) / (12 * e), vx, (v1 - 8v2 + 8v3 - v4) / (12 * e))
end

function velocity_gradient(pb::ManufacturedSolution, x, y, t, e)
    A, g = pb.A, mms_g(pb, t)
    Sx, Sx1, Sx2 = mms_S(pb, x, pb.Lx)
    Sy, Sy1, Sy2 = mms_S(pb, y, pb.Ly)
    return (A * g * Sx1 * Sy1, A * g * Sx * Sy2, -A * g * Sx2 * Sy, -A * g * Sx1 * Sy1)
end

# A manufactured solution with a variable viscosity: pb, whose exact solution solves Navier–Stokes
# with the constant viscosity ν = viscosity(pb), in a fluid whose viscosity follows `viscosity`,
# pushed by pb's body force less ∇·[2(ν_m - ν) S(u)], u being pb's exact velocity and ν_m the
# model's viscosity along it. As ∇·[2ν S(u)] = ν∇²u for a solenoidal u, pb's exact solution then
# solves the variable-viscosity equations, and the errors against it measure the order of a
# discretization's viscous stress. The force takes fourth-order central differences of that stress
# (and of the exact velocity, for its gradient, unless pb gives velocity_gradient) with the step
# e = 10⁻³ min(Lx, Ly): it is then within about 10⁻⁹ of the exact force, far below the
# discretization error. So the model must be smooth along the exact solution: a power law or a
# Bingham fluid is not where the fluid does not shear. By default the viscosity is prescribed,
#   ν_m = ν (1 + a sin(2πx/Lx + 0.3) cos(2πy/Ly + 0.7)),
# periodic in both directions and symmetric about no side.
struct ViscousManufactured{P<:Problem, M<:ViscosityModel} <: Problem
    pb::P
    model::M
    e::Float64
end

struct ManufacturedViscosity
    ν::Float64
    a::Float64
    Lx::Float64
    Ly::Float64
end
(f::ManufacturedViscosity)(x, y, t) = f.ν * (1 + f.a * sin(2π * x / f.Lx + 0.3) * cos(2π * y / f.Ly + 0.7))

function manufactured_viscosity(pb::Problem; viscosity::Union{Nothing, ViscosityModel} = nothing, a::Real = 0.5)
    check_exact(pb)
    has_variable_density(pb) &&
        throw(ArgumentError("manufactured_viscosity takes a problem of constant density; with both, take " *
                            "manufactured_density of manufactured_viscosity's problem, whose force it divides by ρ"))
    abs(a) < 1 || throw(ArgumentError("the default viscosity's amplitude a must be below 1 in magnitude, so that ν > 0; got $a"))
    Lx, Ly = domain(pb)
    ν = IncompressibleCFD.viscosity(pb)
    model = something(viscosity, PrescribedViscosity(ManufacturedViscosity(ν, a, Lx, Ly); bounds = ((1 - abs(a)) * ν, (1 + abs(a)) * ν)))
    return ViscousManufactured(pb, model, 1e-3 * min(Lx, Ly))
end
viscosity_model(m::ViscousManufactured) = m.model
for f in (:domain, :viscosity, :velocity_scale, :boundary_conditions, :has_initial_velocity, :has_exact_solution,
          :ramp_time, :has_cavity_walls, :scalars, :density_model, :solids, :bodies)
    @eval $f(m::ViscousManufactured) = $f(m.pb)
end
lid_speed(m::ViscousManufactured, t) = lid_speed(m.pb, t)
initial_velocity(m::ViscousManufactured, x, y) = initial_velocity(m.pb, x, y)
exact_solution(m::ViscousManufactured, x, y, t) = exact_solution(m.pb, x, y, t)
velocity_gradient(m::ViscousManufactured, x, y, t, e) = velocity_gradient(m.pb, x, y, t, e)
has_forcing(::ViscousManufactured) = true

# 2(ν_m - ν) S along the exact solution: (xx, xy, yy).
function excess_stress(m::ViscousManufactured, x, y, t)
    ux, uy, vx, vy = velocity_gradient(m.pb, x, y, t, m.e)
    s = uy + vx
    dν = m.model(x, y, t, sqrt(2ux^2 + 2vy^2 + s^2)) - viscosity(m.pb)
    return (2dν * ux, dν * s, 2dν * vy)
end

function forcing(m::ViscousManufactured, x, y, t)
    fx, fy = has_forcing(m.pb) ? forcing(m.pb, x, y, t) : (0.0, 0.0)
    e = m.e
    w2, w1 = excess_stress(m, x - 2e, y, t), excess_stress(m, x - e, y, t)
    e1, e2 = excess_stress(m, x + e, y, t), excess_stress(m, x + 2e, y, t)
    s2, s1 = excess_stress(m, x, y - 2e, t), excess_stress(m, x, y - e, t)
    n1, n2 = excess_stress(m, x, y + e, t), excess_stress(m, x, y + 2e, t)
    ddx(i) = (w2[i] - 8 * w1[i] + 8 * e1[i] - e2[i]) / (12 * e)      # of component i, fourth order
    ddy(i) = (s2[i] - 8 * s1[i] + 8 * n1[i] - n2[i]) / (12 * e)
    return (fx - (ddx(1) + ddy(2)), fy - (ddx(2) + ddy(3)))
end
