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
# With fluids = TwoFluids(; densities, viscosities) the fluids' densities and viscosities are their
# own (two_fluids.jl).
PhaseField(; mobility::Real, width::Real, tension::Real, bcs::NamedTuple = map(_ -> Neumann(), SIDE_NAMES),
           initial = nothing, source = nothing, exact = nothing, diffusivity::Real = 0.0, fluids = nothing) =
    Scalar(; diffusivity, bcs, initial = initial === nothing ? (x, y) -> -1.0 : initial, source, exact,
           cahn_hilliard = CahnHilliard(; mobility, width, tension, fluids))
const SIDE_NAMES = (south = :south, east = :east, north = :north, west = :west)

# The profile across a flat interface at rest, at the signed distance n from it, positive on the side
# where φ = 1.
interface_profile(n, ε) = tanh(n / (sqrt(2) * ε))

# A circular drop at rest, of radius R and centred in the box [0, L] × [0, L]: φ = 1 inside, -1 outside,
# the profile across the interface that of a flat one. The walls are no-slip and at rest, or with
# periodic = true the box is periodic. The fluids' kinematic viscosity is ν; their density 1, or with
# fluids = TwoFluids(; densities, viscosities) the drop's (φ = 1) and the fluid around it's. With
# vof = true the drop is the volume fraction c = 1 instead (volume_of_fluid.jl), and with
# level_set = true the conservative level set ψ = 1 (level_set.jl); width and mobility then play no
# part.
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
                    mobility::Real = 1e-3, periodic::Bool = false, fluids::Union{Nothing, TwoFluids} = nothing,
                    vof::Bool = false, level_set::Bool = false)
    all(x -> isfinite(x) && x > 0, (R, L, viscosity)) ||
        throw(ArgumentError("the radius, the box and the viscosity must be positive and finite; got $R, $L and $viscosity"))
    2R < L || throw(ArgumentError("the drop must fit in the box; got R = $R in a box $L wide"))
    vof && level_set && throw(ArgumentError("the drop is a volume fraction or a level set, not both"))
    side = periodic ? Periodic() : Neumann()
    bcs = (south = side, east = side, north = side, west = side)
    sc = vof ? (; c = VolumeOfFluid(; shape = Disk(L / 2, L / 2, R), tension, fluids, bcs)) :
         level_set ? (; ψ = ConservativeLevelSet(; shape = Disk(L / 2, L / 2, R), tension, fluids, bcs)) :
                     (; φ = PhaseField(; mobility, width, tension, bcs, initial = DropShape(L / 2, L / 2, R, width), fluids))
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

# A manufactured phase field for a problem whose velocity is known exactly: φ = g(t) Φ, g = 1 or, when
# transient, cos t, with
#   Φ = c₀ + a X₁(x) Y₂(y) + b X₂(x) Y₁(y),
# where along a direction between walls X₁ = cos(πξ) and X₂ = cos(2πξ), ξ = x/Lx, which leave ∂φ/∂n
# and ∂∇²φ/∂n zero on them, and along a periodic one X₁ = cos(2πξ + 0.4) and X₂ = cos(4πξ + 1.1)
# (likewise Y₁ and Y₂ along y). Each term is an eigenfunction of the Laplacian, so ∇²φ and ∇⁴φ are
# exact. By default φ lies between 0.64 and 0.96 (when transient, above 0.61 until t = 0.3), where
# the Cahn–Hilliard equation is stable (it is not for |φ| < 1/√3, where φ³ - φ falls). The phase
# field's source balances its transport by the exact velocity, and the problem's body force less the
# capillary force μ∇φ of the exact φ drives the flow, so that pb's exact solution and φ's solve the
# coupled equations. A run does not settle, though: between walls and across periodic sides the
# discretization keeps φ's mean, which the source, taken at the cells, changes at a rate O(h²), so
# φ's mean drifts for ever. Compare at a fixed time instead, from the exact state.
struct ManufacturedPhase
    kx::NTuple{2, Float64}      # wavenumbers of X₁ and X₂
    px::NTuple{2, Float64}      # and their phases
    ky::NTuple{2, Float64}
    py::NTuple{2, Float64}
    c0::Float64
    a::Float64
    b::Float64
    transient::Bool
end
# φ, ∂φ/∂t, ∂φ/∂x, ∂φ/∂y, ∇²φ, ∇⁴φ and ∇(∇²φ) at (x, y, t).
function (m::ManufacturedPhase)(x, y, t)
    φ = φx = φy = lap = bih = lapx = lapy = 0.0
    for (A, kx, px, ky, py) in ((m.a, m.kx[1], m.px[1], m.ky[2], m.py[2]), (m.b, m.kx[2], m.px[2], m.ky[1], m.py[1]))
        cx, sx, cy, sy = cos(kx * x + px), sin(kx * x + px), cos(ky * y + py), sin(ky * y + py)
        k2 = kx^2 + ky^2
        φ += A * cx * cy
        φx -= A * kx * sx * cy
        φy -= A * ky * cx * sy
        lap -= A * k2 * cx * cy
        bih += A * k2^2 * cx * cy
        lapx += A * k2 * kx * sx * cy
        lapy += A * k2 * ky * cx * sy
    end
    g, dg = m.transient ? (cos(t), -sin(t)) : (1.0, 0.0)
    Φ = m.c0 + φ
    return (g * Φ, dg * Φ, g * φx, g * φy, g * lap, g * bih, g * lapx, g * lapy)
end
# μ of the exact φ, and the derivatives above.
function manufactured_potential(m::ManufacturedPhase, ch::CahnHilliard, x, y, t)
    φ, φt, φx, φy, lap, bih = m(x, y, t)
    λ, ε2 = mixing_energy(ch), ch.width^2
    μ = λ / ε2 * (φ^3 - φ) - λ * lap
    lapμ = λ / ε2 * ((3φ^2 - 1) * lap + 6φ * (φx^2 + φy^2)) - λ * bih
    return μ, lapμ, φ, φt, φx, φy, lap
end

struct PhaseExact
    m::ManufacturedPhase
end
(f::PhaseExact)(x, y, t) = f.m(x, y, t)[1]
(f::PhaseExact)(x, y) = f.m(x, y, 0.0)[1]
struct PhaseSource{P}
    m::ManufacturedPhase
    ch::CahnHilliard
    κ::Float64
    pb::P
end
function (f::PhaseSource)(x, y, t)
    _, lapμ, _, φt, φx, φy, lap = manufactured_potential(f.m, f.ch, x, y, t)
    u, v = exact_solution(f.pb, x, y, t)
    return φt + u * φx + v * φy - f.ch.mobility * lapμ - f.κ * lap
end

struct PhaseFieldManufactured{P<:Problem, S<:NamedTuple} <: Problem
    pb::P
    scalars::S
end
function manufactured_phase_field(pb::Problem; mobility::Real = 0.01, width::Real = 0.2, tension::Real = 0.5,
                                  diffusivity::Real = 0.0, transient::Bool = false, c0::Real = 0.8, a::Real = 0.1,
                                  b::Real = 0.06, fluids::Union{Nothing, TwoFluids} = nothing)
    has_exact_solution(pb) || throw(ArgumentError("a manufactured phase field needs a problem with an exact velocity"))
    Lx, Ly = domain(pb)
    bcs = boundary_conditions(pb)
    wave(L, periodic) = periodic ? ((2π / L, 4π / L), (0.4, 1.1)) : ((π / L, 2π / L), (0.0, 0.0))
    kx, px = wave(Lx, bcs.west isa Periodic)
    ky, py = wave(Ly, bcs.south isa Periodic)
    m = ManufacturedPhase(kx, px, ky, py, Float64(c0), Float64(a), Float64(b), transient)
    ch = CahnHilliard(; mobility, width, tension, fluids)
    side(c) = c isa Periodic ? Periodic() : Neumann()
    φ = Scalar(; diffusivity, bcs = map(side, bcs), initial = PhaseExact(m), exact = PhaseExact(m),
               source = PhaseSource(m, ch, Float64(diffusivity), pb), cahn_hilliard = ch)
    return PhaseFieldManufactured(pb, (; φ))
end
scalars(m::PhaseFieldManufactured) = m.scalars
for f in (:domain, :viscosity, :velocity_scale, :boundary_conditions, :has_initial_velocity, :has_exact_solution,
          :ramp_time, :has_cavity_walls, :solids, :bodies)
    @eval $f(m::PhaseFieldManufactured) = $f(m.pb)
end
density_model(m::PhaseFieldManufactured) = either_model(density_model(m.pb), phase_density(m.scalars))
viscosity_model(m::PhaseFieldManufactured) = either_model(viscosity_model(m.pb), phase_viscosity(m.scalars))
lid_speed(m::PhaseFieldManufactured, t) = lid_speed(m.pb, t)
initial_velocity(m::PhaseFieldManufactured, x, y) = initial_velocity(m.pb, x, y)
exact_solution(m::PhaseFieldManufactured, x, y, t) = exact_solution(m.pb, x, y, t)
has_forcing(::PhaseFieldManufactured) = true
function forcing(m::PhaseFieldManufactured, x, y, t)
    fx, fy = has_forcing(m.pb) ? forcing(m.pb, x, y, t) : (0.0, 0.0)
    s = m.scalars.φ
    μ, _, _, _, φx, φy = manufactured_potential(s.source.m, s.cahn_hilliard, x, y, t)
    s.cahn_hilliard.fluids === nothing || return two_fluids_forcing(m, s, fx, fy, x, y, t)
    return (fx - μ * φx, fy - μ * φy)
end
