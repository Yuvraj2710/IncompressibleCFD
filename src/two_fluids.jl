# Two fluids of different densities and viscosities, told apart by a phase field φ (phase_field.jl)
# whose CahnHilliard has fluids = TwoFluids(; densities = (ρ₁, ρ₂), viscosities = (μ₁, μ₂)): the
# fluid where φ = 1 has ρ₁ and μ₁, the one where φ = -1 has ρ₂ and μ₂, and across the interface
# both vary linearly in φ, clamped to [-1, 1] so that φ's small overshoots near a curved interface
# take neither below the lesser fluid's (a density 1000 times the other's would turn negative). The
# momentum equation is that of a variable density and viscosity (density.jl):
#   ∂u/∂t + u·∇u = (1/ρ)(-∇p + ∇·[2μ S(u)] + μ_c ∇φ) + f,
# μ_c being the chemical potential, so the capillary force too is divided by the density. A problem
# whose scalars hold such a phase field has the PhaseDensity and the PhaseViscosity below as its
# density and viscosity models, which the variable density and viscosity carry from there.

# The property of the fluids (a₁, a₂) at φ: a₁ where φ ≥ 1, a₂ where φ ≤ -1, linear in between.
phase_mix(a::NTuple{2, Float64}, φ) = (a[1] + a[2]) / 2 + (a[1] - a[2]) / 2 * clamp(φ, -1.0, 1.0)

# ρ(φ) of the phase field named N.
struct PhaseDensity{N} <: DensityModel
    densities::NTuple{2, Float64}
end
(m::PhaseDensity{N})(x, y, t, c) where {N} = phase_mix(m.densities, c[N])
density_bounds(m::PhaseDensity) = extrema(m.densities)

# μ(φ) of the phase field named N; MAC2 takes φ at the cells, and at the nodes the mean of the four
# cells around them (mac/two_fluids.jl).
struct PhaseViscosity{N} <: ViscosityModel
    viscosities::NTuple{2, Float64}
end
viscosity_bounds(m::PhaseViscosity) = extrema(m.viscosities)

# ρ(c) and μ(c) of the volume fraction named N (volume_of_fluid.jl): ρ₁ and μ₁ where c = 1, ρ₂ and
# μ₂ where c = 0; ρ linear in between, phase_mix's at φ = 2c - 1, and μ harmonic,
# 1/μ = c/μ₁ + (1 - c)/μ₂. MAC2 gives the density the smoothed c, unless the volume fraction's
# smoothing is off, and takes μ as for a phase field (mac/two_fluids.jl).
struct FractionDensity{N} <: DensityModel
    densities::NTuple{2, Float64}
end
(m::FractionDensity{N})(x, y, t, c) where {N} = phase_mix(m.densities, 2c[N] - 1)
density_bounds(m::FractionDensity) = extrema(m.densities)
struct FractionViscosity{N} <: ViscosityModel
    viscosities::NTuple{2, Float64}
end
viscosity_bounds(m::FractionViscosity) = extrema(m.viscosities)
function fraction_viscosity(m::FractionViscosity, c)
    μ1, μ2 = m.viscosities
    c = clamp(c, 0.0, 1.0)
    return μ1 * μ2 / (c * μ2 + (1 - c) * μ1)
end

# The density and viscosity models of the scalars sc: those of their phase field or volume fraction
# with TwoFluids, or nothing without one. Which scalar it is follows from sc's type, so these fold
# to constants.
@generated function phase_density(sc::NamedTuple{names, T}) where {names, T}
    for (n, S) in zip(names, T.parameters)
        S <: Scalar || continue
        fieldtype(S, :cahn_hilliard) <: CahnHilliard{TwoFluids} &&
            return :(PhaseDensity{$(QuoteNode(n))}(sc.$n.cahn_hilliard.fluids.densities))
        fieldtype(S, :volume_tracking) <: VolumeTracking{TwoFluids} &&
            return :(FractionDensity{$(QuoteNode(n))}(sc.$n.volume_tracking.fluids.densities))
    end
    return :nothing
end
@generated function phase_viscosity(sc::NamedTuple{names, T}) where {names, T}
    for (n, S) in zip(names, T.parameters)
        S <: Scalar || continue
        fieldtype(S, :cahn_hilliard) <: CahnHilliard{TwoFluids} &&
            return :(PhaseViscosity{$(QuoteNode(n))}(sc.$n.cahn_hilliard.fluids.viscosities))
        fieldtype(S, :volume_tracking) <: VolumeTracking{TwoFluids} &&
            return :(FractionViscosity{$(QuoteNode(n))}(sc.$n.volume_tracking.fluids.viscosities))
    end
    return :nothing
end

# A capillary wave of wavenumber k on the interface oscillates at ω = √(σk³/(ρ₁ + ρ₂)) and is damped
# at a rate of order νk², for which the default step (mac/stepsize.jl) takes the lesser fluid's
# kinematic viscosity μ/ρ, the weaker damping; with the problem's density 1, ρ₁ + ρ₂ = 2 and ν. A
# phase field's CahnHilliard and a volume fraction's VolumeTracking alike.
const Interface{F} = Union{CahnHilliard{F}, VolumeTracking{F}}
capillary_density(::Interface{Nothing}) = 2.0
capillary_density(i::Interface{TwoFluids}) = sum(i.fluids.densities)
capillary_viscosity(::Interface{Nothing}, ν) = ν
capillary_viscosity(i::Interface{TwoFluids}, ν) = minimum(i.fluids.viscosities ./ i.fluids.densities)

# Whether pb's fluids are a phase field's or a volume fraction's TwoFluids, and the bounds of their
# kinematic viscosity μ/ρ: a ratio of two functions linear in φ, monotone in it, so the fluids' own
# are its extremes. A volume fraction's cells that the interface crosses can lie beyond them (μ
# harmonic in c, ρ linear in the smoothed c), but the default step takes the fluids' own, and
# RK3CN's implicit part the largest at the faces (largest_kinematic_viscosity, mac/two_fluids.jl).
two_fluids(pb) = density_model(pb) isa Union{PhaseDensity, FractionDensity}
kinematic_bounds(ρ::PhaseDensity, μ::PhaseViscosity) = extrema(μ.viscosities ./ ρ.densities)
kinematic_bounds(ρ::FractionDensity, μ::FractionViscosity) = extrema(μ.viscosities ./ ρ.densities)

# The rising bubble of Hysing et al. (2009), as the FEATFLOW benchmark sets it: in the box
# [0, 1] × [0, 2], no-slip at the bottom and the top and free-slip at the sides, a circular bubble of
# radius 0.25 centred at (0.5, 0.5) rises under the gravity g = 0.98 through a heavier fluid, both at
# rest at first. Case 1: densities 1000 and 100, viscosities 10 and 1, surface tension 24.5; case 2:
# 1000 and 1, 10 and 0.1, 1.96. The fluid around is φ = 1, the bubble φ = -1, the profile across
# the interface a flat one's, ε wide; the problem's viscosity is the outer fluid's μ/ρ. With
# vof = true the fluids are told apart by the volume fraction c of the fluid around instead
# (volume_of_fluid.jl), and with level_set = true by its conservative level set ψ (level_set.jl);
# width and mobility then play no part.
struct RisingBubble{S<:NamedTuple} <: Problem
    g::Float64
    ν::Float64
    scalars::S
end
const BUBBLE_CASES = (; case1 = (densities = (1000.0, 100.0), viscosities = (10.0, 1.0), tension = 24.5),
                        case2 = (densities = (1000.0, 1.0), viscosities = (10.0, 0.1), tension = 1.96))
function RisingBubble(; case::Integer = 1, width::Real = 0.01, mobility::Real = 1e-6, gravity::Real = 0.98,
                      vof::Bool = false, level_set::Bool = false)
    case in (1, 2) || throw(ArgumentError("the rising bubble's cases are 1 and 2; got $case"))
    vof && level_set && throw(ArgumentError("the fluids are told apart by a volume fraction or a level set, not both"))
    c = BUBBLE_CASES[case]
    fluids = TwoFluids(; c.densities, c.viscosities)
    if vof
        sc = (; c = VolumeOfFluid(; shape = Disk(0.5, 0.5, 0.25, false), tension = c.tension, fluids))
    elseif level_set
        sc = (; ψ = ConservativeLevelSet(; shape = Disk(0.5, 0.5, 0.25, false), tension = c.tension, fluids))
    else
        shape = DropShape(0.5, 0.5, 0.25, width)
        sc = (; φ = PhaseField(; mobility, width, tension = c.tension, initial = (x, y) -> -shape(x, y), fluids))
    end
    return RisingBubble(Float64(gravity), c.viscosities[1] / c.densities[1], sc)
end
domain(::RisingBubble) = (1.0, 2.0)
viscosity(pb::RisingBubble) = pb.ν
velocity_scale(pb::RisingBubble) = sqrt(pb.g * 0.5)      # √(g d), d the bubble's diameter
lid_speed(::RisingBubble, t) = 0.0
boundary_conditions(::RisingBubble) = (south = NoSlip(), east = FreeSlip(), north = NoSlip(), west = FreeSlip())
scalars(pb::RisingBubble) = pb.scalars
has_forcing(::RisingBubble) = true
forcing(pb::RisingBubble, x, y, t) = (0.0, -pb.g)

# A single-mode Rayleigh–Taylor instability: in the box [0, 1] × [0, 4], periodic across x and
# no-slip at the bottom and the top, a heavier fluid (φ = 1) lies over a lighter one, both at rest
# at first, the interface at y = 2 + a₀ cos(2πx) and the gravity 1. The Atwood number
# A = (ρ₁ - ρ₂)/(ρ₁ + ρ₂) sets the densities 1 ± A, both fluids have the kinematic viscosity
# ν = 1/Re, and σ is the surface tension. In units of the box's width and of √(width/g), the
# amplitude of a small wave grows at first as cosh(nt), n² = Agk - σk³/(ρ₁ + ρ₂) with k = 2π,
# when ν, the interface's width and the box's height do not damp it.
struct HeavyAbove
    wave::WaveShape
end
(f::HeavyAbove)(x, y) = -f.wave(x, y)
struct RayleighTaylor{S<:NamedTuple} <: Problem
    ν::Float64
    scalars::S
end
function RayleighTaylor(; atwood::Real = 0.5, reynolds::Real = 3000, amplitude::Real = 0.1, tension::Real = 1e-3,
                        width::Real = 0.01, mobility::Real = 1e-4)
    0 < atwood < 1 || throw(ArgumentError("the Atwood number must lie in (0, 1); got $atwood"))
    isfinite(reynolds) && reynolds > 0 || throw(ArgumentError("the Reynolds number must be positive and finite; got $reynolds"))
    isfinite(amplitude) && abs(amplitude) < 2 ||
        throw(ArgumentError("the amplitude must be smaller than half the box's height; got $amplitude"))
    ν = 1 / Float64(reynolds)
    ρ = (1 + atwood, 1 - atwood)
    φ = PhaseField(; mobility, width, tension, bcs = (south = Neumann(), east = Periodic(), north = Neumann(), west = Periodic()),
                   initial = HeavyAbove(WaveShape(2π, 2.0, amplitude, width)),
                   fluids = TwoFluids(; densities = ρ, viscosities = ν .* ρ))
    sc = (; φ)
    return RayleighTaylor(ν, sc)
end
domain(::RayleighTaylor) = (1.0, 4.0)
viscosity(pb::RayleighTaylor) = pb.ν
velocity_scale(::RayleighTaylor) = 2.0      # the fluids' peak speed, about 2 by t√(Ag) = 2.75 at A = 0.5
lid_speed(::RayleighTaylor, t) = 0.0
boundary_conditions(::RayleighTaylor) = (south = NoSlip(), east = Periodic(), north = NoSlip(), west = Periodic())
scalars(pb::RayleighTaylor) = pb.scalars
has_forcing(::RayleighTaylor) = true
forcing(::RayleighTaylor, x, y, t) = (0.0, -1.0)

# The body force of a manufactured phase field (phase_field.jl) with two fluids: pb's exact velocity
# and pressure, which solve Du/Dt = -∇p + ν∇²u + f_pb with the density 1, and the exact φ solve
#   Du/Dt = (1/ρ)(-∇p + ∇·[2μ S(u)] + μ_c ∇φ - J·∇u) + f,   J = -((ρ₁ - ρ₂)/2) M ∇μ_c,
# with ρ and μ the fluids' at the exact φ, when
#   f = (1 - 1/ρ) Du/Dt + (1/ρ)(f_pb + (ν - μ)∇²u - 2S·∇μ - μ_c ∇φ + J·∇u),
# ∇·[2μ S(u)] being μ∇²u + 2S·∇μ for a solenoidal u. Du/Dt and the velocity gradient are those of
# exact_acceleration and velocity_gradient, and ∇²u takes fourth-order central differences with
# the step e = 10⁻³ min(Lx, Ly), within about 10⁻⁹ of the exact Laplacian. φ stays within (-1, 1)
# by default, so the fluids' properties are linear in it there.
function two_fluids_forcing(m, s, fx, fy, x, y, t)
    pb, ch = m.pb, s.cahn_hilliard
    (ρ1, ρ2), (μ1, μ2) = ch.fluids.densities, ch.fluids.viscosities
    mp = s.source.m
    μc, _, φ, _, φx, φy = manufactured_potential(mp, ch, x, y, t)
    lapx, lapy = mp(x, y, t)[7:8]
    λ, ε2 = mixing_energy(ch), ch.width^2
    μcx = λ / ε2 * (3φ^2 - 1) * φx - λ * lapx
    μcy = λ / ε2 * (3φ^2 - 1) * φy - λ * lapy
    ρ, μ = phase_mix(ch.fluids.densities, φ), phase_mix(ch.fluids.viscosities, φ)
    μx, μy = (μ1 - μ2) / 2 * φx, (μ1 - μ2) / 2 * φy
    k = (ρ1 - ρ2) / 2 * ch.mobility
    Jx, Jy = -k * μcx, -k * μcy
    e = 1e-3 * minimum(domain(pb))
    ux, uy, vx, vy = velocity_gradient(pb, x, y, t, e)
    ax, ay = exact_acceleration(pb, x, y, t, e, 1e-4)
    ue(x, y) = exact_solution(pb, x, y, t)[1:2]
    u0 = ue(x, y)
    d2(dx, dy) = map((a, b, c, d, f) -> (-a + 16b - 30c + 16d - f) / (12e^2),
                     ue(x + 2dx, y + 2dy), ue(x + dx, y + dy), u0, ue(x - dx, y - dy), ue(x - 2dx, y - 2dy))
    lu = d2(e, 0.0) .+ d2(0.0, e)
    ν = viscosity(pb)
    Sx = 2ux * μx + (uy + vx) * μy
    Sy = (uy + vx) * μx + 2vy * μy
    return ((1 - 1 / ρ) * ax + (fx + (ν - μ) * lu[1] - Sx - μc * φx + Jx * ux + Jy * uy) / ρ,
            (1 - 1 / ρ) * ay + (fy + (ν - μ) * lu[2] - Sy - μc * φy + Jx * vx + Jy * vy) / ρ)
end
