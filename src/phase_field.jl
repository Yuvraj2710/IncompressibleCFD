# Two immiscible fluids of the same density and viscosity, told apart by a phase field φ, 1 in one
# and -1 in the other, which obeys the Cahn–Hilliard equation:
#   ∂φ/∂t + ∇·(u φ) = M ∇²μ + κ ∇²φ + s,   μ = (λ/ε²)(φ³ - φ) - λ ∇²φ,
# μ being the chemical potential, M the mobility, ε the width of the interface and λ = 3σε/(2√2)
# (mixing_energy) for the surface tension σ; κ, the scalar's diffusivity, is zero as a rule, and s
# its source. μ is the derivative of the free energy λ ∫ (|∇φ|²/2 + (φ² - 1)²/(4ε²)); across a flat
# interface at rest φ = tanh(n/(√2 ε)), n the distance from it, which makes μ = 0 and the free
# energy per unit length of interface σ. The flow feels the capillary force μ∇φ, per unit volume of
# a fluid of density 1:
#   ∂u/∂t + u·∇u = -∇p + ν ∇²u + μ ∇φ,
# with which, in a closed box, d/dt ∫ (|u|²/2) + free energy = -∫ (ν |∇u|² + M |∇μ|²): the flow
# and the interface trade kinetic for free energy, and both decay. At rest μ is a constant μ₀ and
# p = μ₀ φ + constant, so the pressure inside a drop of radius R exceeds the pressure outside it by
# 2μ₀, which tends to σ/R (Laplace's law) as ε/R does to zero. The equation conserves ∫ φ: the
# fluids' volumes stay as they were, but for ε-wide shifts of φ off ±1 near curved interfaces.
#
# A phase field is a Scalar with a CahnHilliard (scalars.jl), whose sides are Neumann(), through
# which neither φ nor μ flows (the interface meets a wall at right angles), or Periodic. MAC2
# carries it (mac/phase_field.jl): RK3CN takes its φ³ term in a predictor–corrector and the rest of
# its Cahn–Hilliard term with Crank–Nicolson, second order in time; Euler, AB2 and RK3 take the φ³
# term explicitly and the rest by backward Euler over each (sub)step, first order (timestepping.jl).

# A phase field of mobility M, interface width ε and surface tension σ, with the sides bcs (Neumann()
# on every side by default), the initial value initial(x, y) (by default -1 everywhere) and, for a
# manufactured solution, a source s(x, y, t) and the exact solution exact(x, y, t).
PhaseField(; mobility::Real, width::Real, tension::Real, bcs::NamedTuple = map(_ -> Neumann(), SIDE_NAMES),
           initial = nothing, source = nothing, exact = nothing, diffusivity::Real = 0.0) =
    Scalar(; diffusivity, bcs, initial = initial === nothing ? (x, y) -> -1.0 : initial, source, exact,
           cahn_hilliard = CahnHilliard(; mobility, width, tension))
const SIDE_NAMES = (south = :south, east = :east, north = :north, west = :west)

# The profile across a flat interface at rest, at the signed distance n from it, positive on the side
# where φ = 1.
interface_profile(n, ε) = tanh(n / (sqrt(2) * ε))

# A circular drop at rest, of radius R and centred in the box [0, L] × [0, L]: φ = 1 inside, -1 outside,
# the profile across the interface that of a flat one. The walls are no-slip and at rest, or with
# periodic = true the box is periodic. The fluids' kinematic viscosity is ν; their density 1.
struct StaticDrop{P, S<:NamedTuple} <: Problem
    R::Float64
    L::Float64
    ν::Float64
    scalars::S
end
struct DropShape
    x0::Float64
    y0::Float64
    R::Float64
    ε::Float64
end
(f::DropShape)(x, y) = interface_profile(f.R - hypot(x - f.x0, y - f.y0), f.ε)
function StaticDrop(; R::Real = 0.25, L::Real = 1.0, viscosity::Real = 0.1, tension::Real = 1.0, width::Real = 0.01,
                    mobility::Real = 1e-3, periodic::Bool = false)
    all(x -> isfinite(x) && x > 0, (R, L, viscosity)) ||
        throw(ArgumentError("the radius, the box and the viscosity must be positive and finite; got $R, $L and $viscosity"))
    2R < L || throw(ArgumentError("the drop must fit in the box; got R = $R in a box $L wide"))
    side = periodic ? Periodic() : Neumann()
    φ = PhaseField(; mobility, width, tension, bcs = (south = side, east = side, north = side, west = side),
                   initial = DropShape(L / 2, L / 2, R, width))
    sc = (; φ)
    return StaticDrop{periodic, typeof(sc)}(Float64(R), Float64(L), Float64(viscosity), sc)
end
domain(pb::StaticDrop) = (pb.L, pb.L)
viscosity(pb::StaticDrop) = pb.ν
velocity_scale(pb::StaticDrop) = 1.0
lid_speed(::StaticDrop, t) = 0.0
boundary_conditions(::StaticDrop{true}) = (south = Periodic(), east = Periodic(), north = Periodic(), west = Periodic())
scalars(pb::StaticDrop) = pb.scalars

# A capillary wave: in the box [0, λ] × [0, 2H], periodic across x and between free-slip walls at
# y = 0 and 2H, the interface between the fluid below (φ = 1) and the fluid above (φ = -1) starts
# at rest as y = H + a₀ cos(kx), k = 2π/λ, the profile across it a flat one's (in the distance
# along y, which differs from the normal distance by a fraction (ka₀)²/2 at most). Both fluids'
# density is 1 and their kinematic viscosity ν. On an unbounded interface the wave's amplitude
# oscillates at ω₀ = √(σk³/2) when a₀ and ν are small (Prosperetti's solution in
# examples/capillary_wave/).
struct CapillaryWave{S<:NamedTuple} <: Problem
    λ::Float64
    H::Float64
    a0::Float64
    ν::Float64
    scalars::S
end
struct WaveShape
    k::Float64
    y0::Float64
    a0::Float64
    ε::Float64
end
(f::WaveShape)(x, y) = interface_profile(f.y0 + f.a0 * cos(f.k * x) - y, f.ε)
function CapillaryWave(; λ::Real = 1.0, H::Real = 1.5, amplitude::Real = 0.01, viscosity::Real = 1 / sqrt(3000),
                       tension::Real = 1.0, width::Real = 0.01, mobility::Real = 1e-4)
    all(x -> isfinite(x) && x > 0, (λ, H, viscosity)) ||
        throw(ArgumentError("the wavelength, the depth and the viscosity must be positive and finite; got $λ, $H and $viscosity"))
    isfinite(amplitude) && abs(amplitude) < H ||
        throw(ArgumentError("the amplitude must be smaller than the depth; got $amplitude in a box 2 × $H high"))
    φ = PhaseField(; mobility, width, tension, bcs = (south = Neumann(), east = Periodic(), north = Neumann(), west = Periodic()),
                   initial = WaveShape(2π / λ, H, amplitude, width))
    sc = (; φ)
    return CapillaryWave(Float64(λ), Float64(H), Float64(amplitude), Float64(viscosity), sc)
end
domain(pb::CapillaryWave) = (pb.λ, 2pb.H)
viscosity(pb::CapillaryWave) = pb.ν
capillary_frequency(pb::CapillaryWave) = sqrt(pb.scalars.φ.cahn_hilliard.tension * (2π / pb.λ)^3 / 2)
velocity_scale(pb::CapillaryWave) = abs(pb.a0) * capillary_frequency(pb)
lid_speed(::CapillaryWave, t) = 0.0
boundary_conditions(::CapillaryWave) = (south = FreeSlip(), east = Periodic(), north = FreeSlip(), west = Periodic())
scalars(pb::CapillaryWave) = pb.scalars
