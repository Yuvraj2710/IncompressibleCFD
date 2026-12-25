# Default time steps on the MAC grid, from the cell size, the velocity scale U = |p.ulid| and ν = p.nu.

# On cells of Δx by Δy the limits below depend on two lengths, both equal to Δx on square cells:
# h_c for convection, |u|/Δx + |v|/Δy <= U(1/Δx + 1/Δy) = 2U/h_c, and h_ν for diffusion, the
# five-point Laplacian's spectral radius being 4(1/Δx² + 1/Δy²) = 8/h_ν². Square cells take the
# first branch, which repeats the square-grid arithmetic exactly (the general formula can differ
# from it in the last bit). On a stretched grid Δx and Δy are the narrowest cells' widths, which
# bound both, since a stretched Laplacian's rows have no larger weights than a uniform one's of
# those cells (Gershgorin).
function hconv(g::Grid)
    dx, dy = min_width(g.xaxis), min_width(g.yaxis)
    return dx == dy ? dx : 2 / (1 / dx + 1 / dy)
end
function hvisc2(g::Grid)                                                            # h_ν²
    dx, dy = min_width(g.xaxis), min_width(g.yaxis)
    return dx == dy ? dx^2 : 2 / (1 / dx^2 + 1 / dy^2)
end

# Conservative dt estimates. The AB2 limits are my estimate, so tune them if it blows up.
# Measured at Re = 1000 with van Leer they sit at least 48x (N = 32) to 6x (N = 128) below the
# true AB2 limit (central: at least 64x to 12x), and that limit shrinks like h^1.5, so no fixed
# CFL number is safe for AB2 on fine grids.
stable_dt(g::Union{Grid, Grid3}, p::Params, ::Euler; safety = 0.5) = safety * min(hconv(g) / abs(p.ulid), hvisc2(g) / (4p.nu), 2p.nu / p.ulid^2)
stable_dt(g::Union{Grid, Grid3}, p::Params, ::AB2; safety = 0.5) = safety * min(hconv(g) / abs(p.ulid), hvisc2(g) / (8p.nu), p.nu / p.ulid^2)

# Schemes whose step does not depend on the convection scheme ignore it.
stable_dt(g::Union{Grid, Grid3}, p::Params, ts::TimeScheme, ::ConvectionScheme; kw...) = stable_dt(g, p, ts; kw...)

# A scalar's step (MAC2's stable_dt), p.nu being its diffusivity. Convected by a TVD limiter, a
# scalar needs no diffusion to be stable with Euler or AB2, so its step drops their last limit,
# which central convection needs: the limiter's upwind bias spreads the eigenvalues over a disc
# reaching -2(|u|/Δx + |v|/Δy) (see RK3's below), inside Euler's stability region while
# (|u|/Δx + |v|/Δy) dt <= 1 and AB2's while it is at most 1/2. The velocity's own step, which
# keeps that last limit with ν > 0, holds it to 0.71 for Euler and 0.35 for AB2 on square cells.
scalar_stable_dt(g::Grid, p::Params, ts::TimeScheme, cs::ConvectionScheme) = stable_dt(g, p, ts, cs)
scalar_stable_dt(g::Grid, p::Params, ts::Union{Euler, AB2}, ::Limiter) = limiter_dt(g, p, ts)
limiter_dt(g::Grid, p::Params, ::Euler; safety = 0.5) = safety * min(hconv(g) / abs(p.ulid), hvisc2(g) / (4p.nu))
limiter_dt(g::Grid, p::Params, ::AB2; safety = 0.5) = safety * min(hconv(g) / abs(p.ulid), hvisc2(g) / (8p.nu))

# RK3 is stable to |λ dt| = √3 on the imaginary axis and 2.51 on the negative real axis.
# Central convection has |λ| <= |u| / Δx + |v| / Δy <= 2U / h_c and the Laplacian 8ν / h_ν².
# Upwind-biased convection (Blend and the TVD limiters) spreads the eigenvalues over a disc
# reaching -2(|u| / Δx + |v| / Δy), which lowers RK3's linear limit to (|u| + |v|) dt / h <= 1.26
# on square cells, about 0.73 of the central one. The safety factors were measured on the cavity
# (impulsive start, N = 32-256, Re = 100-1000, cell Reynolds number 0.4-31;
# studies/rk3_stability.jl reruns the worst cases) and keep a margin of at least 1.4x (1.3x for
# Minmod). RK3CN ignores the viscous limit, so at Re << 1, where Crank–Nicolson barely damps the
# stiffest modes, AB2 converges faster.
rk_safety(::RK3,   ::Central)          = 0.7
rk_safety(::RK3,   ::ConvectionScheme) = 0.4
rk_safety(::RK3CN, ::Central)          = 1.5
rk_safety(::RK3CN, ::ConvectionScheme) = 0.8

stable_dt(g::Union{Grid, Grid3}, p::Params, ts::RK3, cs::ConvectionScheme; safety = rk_safety(ts, cs)) =
    safety * min(sqrt(3) * hconv(g) / (2abs(p.ulid)), 2.51 * hvisc2(g) / (8p.nu))
stable_dt(g::Union{Grid, Grid3}, p::Params, ts::RK3CN, cs::ConvectionScheme; safety = rk_safety(ts, cs)) =
    safety * sqrt(3) * hconv(g) / (2abs(p.ulid))

# A phase field's step (MAC2's stable_dt). Its convection and its diffusivity κ limit it as a
# scalar's, except that under Euler and AB2 central convection is stabilized by the net diffusion
# where |φ| = 1, κ + 2Mλ/ε², rather than by κ alone. The capillary force is explicit. On an interface between fluids of the momentum
# equation's unit density, capillary waves of wavenumber k have the frequency ω = √(σk³/2), largest
# at k = π/h on the narrowest cells. RK3's region reaches √3 up the imaginary axis, so dt ≤ √3/ω;
# Euler's and AB2's miss it, so the viscosity must damp the waves, at the rate νk²: dt ≤
# 2νk²/(ν²k⁴ + ω²) for Euler and half that for AB2. A diffuse interface damps the waves much shorter
# than its width by the Cahn–Hilliard terms, which RK3CN takes implicitly, so the limit is
# conservative there: on 64² and 128² cells a drop oscillating at ν = 1e-4 and 1e-3 (ε = 0.01 to
# 0.04, M = 1e-4 to 1e-2) was stable with RK3CN at 5.8 to 33 times it, and blew up at 8.2 to 46
# times, the true limit set by the interface's width and the mobility rather than by the cells.
# The explicit schemes take M(λ/ε²)∇²φ³ explicitly and the rest of the Cahn–Hilliard terms by
# backward Euler. A mode of the Laplacian's eigenvalue -Λ then grows by the factor
# (1 - 3hkφ²Λ)/(1 - hkΛ + hkε²Λ²) per step, k = Mλ/ε², whose magnitude stays at most 1 while
# hkΛ(3φ² + 1 - ε²Λ) ≤ 2. The left side is largest at Λ = (3φ² + 1)/(2ε²), so h ≤ 8ε²/(k(3φ² + 1)²),
# ε⁴/(2Mλ) at |φ| = 1. On a drop oscillating with ε = 0.02 on 64² cells the limit is 1.0 to 1.33
# times that for Euler, 0.61 to 0.74 for RK3 and 0.32 to 0.40 for AB2, and the steps below keep a
# margin of at least 1.5. RK3CN takes the φ³ term in its predictor–corrector and needs no such limit.
capillary_dt(ω, damping, ::Union{RK3, RK3CN}) = sqrt(3) / ω
capillary_dt(ω, damping, ::Euler) = 2damping / (damping^2 + ω^2)
capillary_dt(ω, damping, ::AB2) = damping / (damping^2 + ω^2)

cahn_hilliard_dt(ε, Mλ, ::RK3CN) = Inf
cahn_hilliard_dt(ε, Mλ, ::Euler; safety = 0.5) = safety * ε^4 / (2Mλ)
cahn_hilliard_dt(ε, Mλ, ::RK3; safety = 0.4) = safety * ε^4 / (2Mλ)
cahn_hilliard_dt(ε, Mλ, ::AB2; safety = 0.2) = safety * ε^4 / (2Mλ)

phase_convection_dt(g, U, κ, κn, ts::Union{RK3, RK3CN}, cs) = scalar_stable_dt(g, Params(U / κ, U, κ), ts, cs)
phase_convection_dt(g, U, κ, κn, ts::Euler, ::Limiter) = limiter_dt(g, Params(U / κ, U, κ), ts)
phase_convection_dt(g, U, κ, κn, ts::AB2, ::Limiter) = limiter_dt(g, Params(U / κ, U, κ), ts)
phase_convection_dt(g, U, κ, κn, ts::Euler, ::ConvectionScheme; safety = 0.5) =
    min(limiter_dt(g, Params(U / κ, U, κ), ts), safety * 2κn / U^2)
phase_convection_dt(g, U, κ, κn, ts::AB2, ::ConvectionScheme; safety = 0.5) =
    min(limiter_dt(g, Params(U / κ, U, κ), ts), safety * κn / U^2)

# A volume fraction's step (MAC2's stable_dt). Its advection takes half a step at a time and moves
# the interface by at most half a cell in each at the velocity scale U, dt ≤ h/U (faster faces
# split the half-step, mac/volume_of_fluid.jl). Its surface tension is explicit and limits the step
# as a phase field's does, through capillary waves of wavenumber π/h on the narrowest cells; with
# RK3, √3/ω is 0.78 times the bound √(ρ̄h³/(πσ)) of Popinet (2009), ρ̄ the mean density.
function volume_fraction_dt(g::Grid, s, U, ν, ts::TimeScheme)
    vt = s.volume_tracking
    h = min(min_width(g.xaxis), min_width(g.yaxis))
    dt = h / U
    vt.tension > 0 || return dt
    k = π / h
    ω = sqrt(vt.tension * k^3 / capillary_density(vt))
    return min(dt, capillary_dt(ω, capillary_viscosity(vt, ν) * k^2, ts))
end

function phase_field_stable_dt(g::Grid, s, U, ν, ts::TimeScheme, cs::ConvectionScheme)
    ch, κ = s.cahn_hilliard, s.diffusivity
    Mλ, ε = ch.mobility * mixing_energy(ch), ch.width
    k = π / min(min_width(g.xaxis), min_width(g.yaxis))
    ω = sqrt(ch.tension * k^3 / capillary_density(ch))
    return min(phase_convection_dt(g, U, κ, κ + 2Mλ / ε^2, ts, cs), capillary_dt(ω, capillary_viscosity(ch, ν) * k^2, ts),
               cahn_hilliard_dt(ε, Mλ, ts))
end
