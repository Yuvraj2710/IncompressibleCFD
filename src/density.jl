# Variable density. In a fluid whose density varies, the momentum equation is
#   ∂u/∂t + u·∇u = (1/ρ) (-∇p + ∇·[2ν S(u)]) + f,
# ρ being the density relative to a reference density, p and ν the pressure and the dynamic
# viscosity divided by that reference density (so viscosity(pb) is the kinematic viscosity of a
# fluid of the reference density, the one in the problem's Reynolds number), and f, the body force
# and the scalars' buoyancy, an acceleration. A problem declares the density with
# density_model(pb), a DensityModel; by default it has none, and then ρ = 1 everywhere, as before.
# WithDensity(pb, model) gives any problem a model. A discretization that handles a variable
# density says so with supports_variable_density (interface.jl).
#
# A model is called as model(x, y, t, c): the density at (x, y) and time t, c being the values of
# the problem's transported scalars there, a NamedTuple named like scalars(pb), so that the flow
# can carry the density. density_bounds(model) = (ρmin, ρmax) bounds the density it gives, for the
# default time step of the explicit time schemes, whose viscous term has the coefficient ν/ρ;
# (0, Inf) when they are not known, and then those schemes need dt.
abstract type DensityModel end

density_model(pb::Problem) = phase_density(scalars(pb))      # nothing, but with TwoFluids (two_fluids.jl)
# `nothing` or not follows from the problem's type, so this folds to a constant.
has_variable_density(pb) = density_model(pb) !== nothing
density_bounds(::DensityModel) = (0.0, Inf)
# The bounds of the problem's density: its model's, or 1.
density_bounds(pb::Problem) = has_variable_density(pb) ? density_bounds(density_model(pb)) : (1.0, 1.0)

function check_density_bounds(bounds)
    lo, hi = bounds
    0 <= lo <= hi && !isnan(hi) ||
        throw(ArgumentError("the bounds of a density are (ρmin, ρmax) with 0 ≤ ρmin ≤ ρmax; got $bounds"))
    return (Float64(lo), Float64(hi))
end

# ρ = f(x, y, t), prescribed: a function of position and time, not of the flow.
struct PrescribedDensity{F} <: DensityModel
    f::F
    bounds::NTuple{2, Float64}
end
PrescribedDensity(f; bounds = (0.0, Inf)) = PrescribedDensity(f, check_density_bounds(bounds))
(m::PrescribedDensity)(x, y, t, c) = m.f(x, y, t)
density_bounds(m::PrescribedDensity) = m.bounds

# ρ = f(c), a function of the transported scalars' values c at the point, a NamedTuple named like
# scalars(pb): the flow carries the density. With ScalarDensity(c -> c.ρ) the density is the scalar
# ρ itself, which, without diffusivity, obeys ∂ρ/∂t + u·∇ρ = 0, the mass balance of an
# incompressible fluid; an equation of state ρ(T) of a temperature T makes natural convection
# without the Boussinesq approximation.
struct ScalarDensity{F} <: DensityModel
    f::F
    bounds::NTuple{2, Float64}
end
ScalarDensity(f; bounds = (0.0, Inf)) = ScalarDensity(f, check_density_bounds(bounds))
(m::ScalarDensity)(x, y, t, c) = m.f(c)
density_bounds(m::ScalarDensity) = m.bounds

function validate_density(pb)
    m = density_model(pb)
    m === nothing || m isa DensityModel ||
        error("density_model must return a DensityModel or nothing; got $(typeof(m))")
    m isa ScalarDensity && !has_scalars(pb) &&
        error("a ScalarDensity follows the transported scalars, but $(nameof(typeof(pb))) has none")
    return m
end

# The problem pb in a fluid whose density follows `model`.
struct WithDensity{P<:Problem, M<:DensityModel} <: Problem
    pb::P
    model::M
end
density_model(w::WithDensity) = w.model
for f in (:domain, :viscosity, :velocity_scale, :boundary_conditions, :has_forcing, :has_initial_velocity,
          :has_exact_solution, :ramp_time, :has_cavity_walls, :scalars, :viscosity_model, :solids, :bodies, :wall_distance)
    @eval $f(w::WithDensity) = $f(w.pb)
end
lid_speed(w::WithDensity, t) = lid_speed(w.pb, t)
forcing(w::WithDensity, x, y, t) = forcing(w.pb, x, y, t)
initial_velocity(w::WithDensity, x, y) = initial_velocity(w.pb, x, y)
exact_solution(w::WithDensity, x, y, t) = exact_solution(w.pb, x, y, t)

# The acceleration Du/Dt = ∂u/∂t + u·∇u of pb's exact solution at (x, y, t): by default from
# fourth-order central differences, in time with the step et and for the velocity gradient as
# velocity_gradient takes it, with the step e; a problem may give the exact derivatives instead.
function exact_acceleration(pb::Problem, x, y, t, e, et)
    u, v = exact_solution(pb, x, y, t)
    u1, v1 = exact_solution(pb, x, y, t - 2et)
    u2, v2 = exact_solution(pb, x, y, t - et)
    u3, v3 = exact_solution(pb, x, y, t + et)
    u4, v4 = exact_solution(pb, x, y, t + 2et)
    ut, vt = (u1 - 8u2 + 8u3 - u4) / (12 * et), (v1 - 8v2 + 8v3 - v4) / (12 * et)
    ux, uy, vx, vy = velocity_gradient(pb, x, y, t, e)
    return (ut + u * ux + v * uy, vt + u * vx + v * vy)
end

function exact_acceleration(pb::ManufacturedSolution, x, y, t, e, et)
    A, g, dg = pb.A, mms_g(pb, t), mms_dg(pb, t)
    Sx, Sx1 = mms_S(pb, x, pb.Lx)
    Sy, Sy1 = mms_S(pb, y, pb.Ly)
    u, v = A * g * Sx * Sy1, -A * g * Sx1 * Sy
    ux, uy, vx, vy = velocity_gradient(pb, x, y, t, e)
    return (A * dg * Sx * Sy1 + u * ux + v * uy, -A * dg * Sx1 * Sy + u * vx + v * vy)
end

# Problems whose exact velocity is that of the problem they wrap.
for W in (:WithScalars, :WithViscosity, :ViscousManufactured, :WithDensity)
    @eval exact_acceleration(w::$W, x, y, t, e, et) = exact_acceleration(w.pb, x, y, t, e, et)
    W === :ViscousManufactured ||
        @eval velocity_gradient(w::$W, x, y, t, e) = velocity_gradient(w.pb, x, y, t, e)
end

# A manufactured solution with a variable density: pb, whose exact solution solves the equations
# with ρ = 1, in a fluid whose density follows `density`, pushed by the body force
#   f = f_pb / ρ + (1 - 1/ρ) Du/Dt,
# f_pb being pb's body force and Du/Dt = ∂u/∂t + u·∇u the acceleration of its exact solution. For
# pb, Du/Dt = -∇p + V(u) + f_pb, V(u) being its viscous term (ν∇²u, or a viscosity model's
# stress), so pb's exact solution then solves Du/Dt = (1/ρ)(-∇p + V(u)) + f, the equations with
# the density ρ, and the errors against it measure the order of a discretization's variable-density
# terms. ρ is the model's along the exact solution: a density that follows the scalars takes their
# exact values, which pb's scalars must have (a manufactured scalar, say), and pb's scalars may not
# push the flow. Du/Dt is exact for ManufacturedSolution and otherwise takes fourth-order central
# differences, in time with the step 10⁻⁴ and in space with e = 10⁻³ min(Lx, Ly), within about
# 10⁻⁹ of the exact acceleration, far below the discretization error. By default the density is
# prescribed,
#   ρ = 1 + a sin(2πx/Lx + 0.5 + ωt) cos(2πy/Ly + 0.9),
# periodic in both directions and symmetric about no side, with ω = 0, or ω = 1 if transient (the
# pattern then travels along x).
struct DensityManufactured{P<:Problem, M<:DensityModel} <: Problem
    pb::P
    model::M
    e::Float64
end

struct ManufacturedDensity
    a::Float64
    Lx::Float64
    Ly::Float64
    ω::Float64
end
(f::ManufacturedDensity)(x, y, t) = 1 + f.a * sin(2π * x / f.Lx + 0.5 + f.ω * t) * cos(2π * y / f.Ly + 0.9)

function manufactured_density(pb::Problem; density::Union{Nothing, DensityModel} = nothing, a::Real = 0.5,
                              transient::Bool = false)
    check_exact(pb)
    has_buoyancy(pb) && throw(ArgumentError("manufactured_density takes a problem whose scalars do not push the flow"))
    abs(a) < 1 || throw(ArgumentError("the default density's amplitude a must be below 1 in magnitude, so that ρ > 0; got $a"))
    Lx, Ly = domain(pb)
    model = something(density, PrescribedDensity(ManufacturedDensity(a, Lx, Ly, transient ? 1.0 : 0.0);
                                                 bounds = (1 - abs(a), 1 + abs(a))))
    return DensityManufactured(pb, model, 1e-3 * min(Lx, Ly))
end
density_model(m::DensityManufactured) = m.model
for f in (:domain, :viscosity, :velocity_scale, :boundary_conditions, :has_initial_velocity, :has_exact_solution,
          :ramp_time, :has_cavity_walls, :scalars, :viscosity_model, :solids, :bodies)
    @eval $f(m::DensityManufactured) = $f(m.pb)
end
lid_speed(m::DensityManufactured, t) = lid_speed(m.pb, t)
initial_velocity(m::DensityManufactured, x, y) = initial_velocity(m.pb, x, y)
exact_solution(m::DensityManufactured, x, y, t) = exact_solution(m.pb, x, y, t)
velocity_gradient(m::DensityManufactured, x, y, t, e) = velocity_gradient(m.pb, x, y, t, e)
exact_acceleration(m::DensityManufactured, x, y, t, e, et) = exact_acceleration(m.pb, x, y, t, e, et)
has_forcing(::DensityManufactured) = true

# The density along the exact solution, with the scalars at their exact values.
exact_density(m::DensityManufactured, x, y, t) =
    m.model(x, y, t, map(s -> s.exact === nothing ? NaN : s.exact(x, y, t), scalars(m.pb)))

function forcing(m::DensityManufactured, x, y, t)
    fx, fy = has_forcing(m.pb) ? forcing(m.pb, x, y, t) : (0.0, 0.0)
    ax, ay = exact_acceleration(m.pb, x, y, t, m.e, 1e-4)
    ρ = exact_density(m, x, y, t)
    w = 1 - 1 / ρ
    return (fx / ρ + w * ax, fy / ρ + w * ay)
end
