abstract type TimeScheme end
struct Euler <: TimeScheme end
struct AB2   <: TimeScheme end
struct RK3   <: TimeScheme end      # low-storage RK3, convection and diffusion explicit
struct RK3CN <: TimeScheme end      # low-storage RK3 convection, Crank–Nicolson diffusion

# Adams-Bashforth weights for F^n and F^(n-1); the first step falls back to Euler.
ab_coeffs(::Euler, it) = (1.0, 0.0)
ab_coeffs(::AB2,  it) = it == 1 ? (1.0, 0.0) : (1.5, -0.5)

# Wray's low-storage third-order Runge–Kutta (Spalart, Moser & Rogers 1991) in the form of
# Le & Moin (1991): substep k advances the explicit terms by dt (γ_k F^{k-1} + ρ_k F^{k-2})
# and the implicit (Crank–Nicolson) and pressure terms by 2α_k dt, α_k = (γ_k + ρ_k) / 2.
const RK3_γ = (8/15, 5/12, 3/4)
const RK3_ρ = (0.0, -17/60, -5/12)
const RK3_α = (4/15, 1/15, 1/6)

# Conservative dt estimates. The AB2 limits are my estimate, so tune them if it blows up.
# Measured at Re = 1000 with van Leer they sit at least 48x (N = 32) to 6x (N = 128) below the
# true AB2 limit (central: at least 64x to 12x), and that limit shrinks like h^1.5, so no fixed
# CFL number is safe for AB2 on fine grids.
stable_dt(g::Grid, p::Params, ::Euler; safety = 0.5) = safety * min(g.h / p.ulid, g.h^2 / (4p.nu), 2p.nu / p.ulid^2)
stable_dt(g::Grid, p::Params, ::AB2; safety = 0.5) = safety * min(g.h / p.ulid, g.h^2 / (8p.nu), p.nu / p.ulid^2)

# Schemes whose step does not depend on the convection scheme ignore it.
stable_dt(g::Grid, p::Params, ts::TimeScheme, ::ConvectionScheme; kw...) = stable_dt(g, p, ts; kw...)

# RK3 is stable to |λ dt| = √3 on the imaginary axis and 2.51 on the negative real axis.
# Central convection has |λ| <= (|u| + |v|) / h <= 2U / h and the Laplacian 8ν / h². Upwind-biased
# convection (Blend and the TVD limiters) spreads the eigenvalues over a disc reaching
# -2(|u| + |v|) / h, which lowers RK3's linear limit to (|u| + |v|) dt / h <= 1.26, about 0.73 of
# the central one. The safety factors were measured on the cavity (impulsive start, N = 32-256,
# Re = 100-1000, cell Reynolds number 0.4-31; validation/rk3_stability.jl reruns the worst
# cases) and keep a margin of at least 1.4x (1.3x for Minmod). RK3CN ignores the viscous limit,
# so at Re << 1, where Crank–Nicolson barely damps the stiffest modes, AB2 converges faster.
rk_safety(::RK3,   ::Central)          = 0.7
rk_safety(::RK3,   ::ConvectionScheme) = 0.4
rk_safety(::RK3CN, ::Central)          = 1.5
rk_safety(::RK3CN, ::ConvectionScheme) = 0.8

stable_dt(g::Grid, p::Params, ts::RK3, cs::ConvectionScheme; safety = rk_safety(ts, cs)) =
    safety * min(sqrt(3) * g.h / (2p.ulid), 2.51 * g.h^2 / (8p.nu))
stable_dt(g::Grid, p::Params, ts::RK3CN, cs::ConvectionScheme; safety = rk_safety(ts, cs)) =
    safety * sqrt(3) * g.h / (2p.ulid)
