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
stable_dt(g::Grid, p::Params, ::Euler; safety = 0.5) = safety * min(hconv(g) / abs(p.ulid), hvisc2(g) / (4p.nu), 2p.nu / p.ulid^2)
stable_dt(g::Grid, p::Params, ::AB2; safety = 0.5) = safety * min(hconv(g) / abs(p.ulid), hvisc2(g) / (8p.nu), p.nu / p.ulid^2)

# Schemes whose step does not depend on the convection scheme ignore it.
stable_dt(g::Grid, p::Params, ts::TimeScheme, ::ConvectionScheme; kw...) = stable_dt(g, p, ts; kw...)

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

stable_dt(g::Grid, p::Params, ts::RK3, cs::ConvectionScheme; safety = rk_safety(ts, cs)) =
    safety * min(sqrt(3) * hconv(g) / (2abs(p.ulid)), 2.51 * hvisc2(g) / (8p.nu))
stable_dt(g::Grid, p::Params, ts::RK3CN, cs::ConvectionScheme; safety = rk_safety(ts, cs)) =
    safety * sqrt(3) * hconv(g) / (2abs(p.ulid))
