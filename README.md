# ns-cavity-julia

A 2D incompressible Navier–Stokes solver in Julia for the **lid-driven cavity**, validated
against Ghia, Ghia & Shin (1982) at Re = 100 and the spectral benchmark of Botella & Peyret
(1998) at Re = 1000.

The scheme is a **projection (fractional-step) method** on a **staggered MAC grid**:

- staggered layout — pressure at cell centres, `u`/`v` on faces — to avoid pressure–velocity decoupling
- time integration: forward **Euler**, 2nd-order **Adams–Bashforth (AB2)**, 3rd-order low-storage **Runge–Kutta (RK3)**, or **RK3-CN**, which treats viscosity implicitly (Crank–Nicolson) through a direct sine-transform Helmholtz solve
- incremental pressure correction; pressure-Poisson solved exactly by a **fast cosine transform** (FFTW DCT, homogeneous Neumann BC), with matrix-free **conjugate gradients** kept as an option (`psolver = :cg`)
- selectable convection: 2nd-order **central**, a central/upwind **blend**, or flux-limited **TVD** schemes (`VanLeer`, `Koren`, `Minmod`, `Superbee`, `MC`) that stay bounded at high Reynolds number
- runs to **steady state** (iterate until the velocity residual drops below `tol`) or as a **transient** to `tend` with a smooth lid ramp-up

## Quick start

```julia
using Pkg; Pkg.activate(".")
using NSCavity

s = solve_cavity(N = 128, Re = 100.0)      # steady state
r = solve_cavity(N = 128, Re = 1000.0, scheme = VanLeer(), tscheme = RK3CN(), tol = 1e-5)   # high Re
s.u_cl        # u along the vertical centreline x = 0.5
s.v_cl        # v along the horizontal centreline y = 0.5
s.divmax      # max |div u| — a projection sanity check
```

`solve_cavity` returns a NamedTuple with the centreline profiles, iteration count, residual,
`dt`, final time, max divergence, and the raw `grid` / `fields`.

## Validation

Centreline velocity profiles at Re = 100 land on Ghia et al.'s tabulated data:

![Ghia Re=100 comparison](results/ghia_re100.png)

At Re = 1000 the reference is the spectral benchmark of Botella & Peyret (1998), accurate to
~7 digits, so it measures the true discretisation error. With van Leer convection the
centreline errors fall at second order:

| N | L∞ error, u at x = 0.5 | order | L∞ error, v at y = 0.5 | order |
|---|---|---|---|---|
| 64 | 2.05e-2 | – | 2.85e-2 | – |
| 128 | 5.25e-3 | 1.97 | 8.33e-3 | 1.77 |
| 256 | 1.24e-3 | 2.08 | 2.10e-3 | 1.99 |

At N = 256 the u error is five times smaller than the deviation of Ghia et al.'s own Re = 1000
table from the same reference (6.3e-3). The centreline extrema converge at second order too: at
N = 256, u_min = −0.38791 at y = 0.1720, against −0.38857 at y = 0.1717.

The temporal-convergence study confirms each time integrator's formal order in `dt`: Euler is
1st order, AB2 2nd, RK3 3rd and RK3-CN 2nd. At `dt = 0.004` RK3's velocity error is 150 times
smaller than AB2's:

![Temporal order](results/temporal_order.png)

Reproduce the figures from the `validation/` environment:

```bash
julia --project=validation validation/cavity_ghia.jl      # Ghia comparison + spatial profiles
julia --project=validation validation/convergence.jl      # spatial self-convergence (~2nd order)
julia --project=validation validation/temporal_order.jl   # temporal order (Euler, AB2, RK3, RK3-CN)
julia --project=validation validation/botella_peyret.jl   # Re = 1000 vs Botella & Peyret (~7 min)
julia --project=validation validation/time_schemes.jl     # wall time to steady state per time scheme
julia --project=validation validation/rk3_stability.jl    # stability margin of the RK3 / RK3-CN steps
```

## Performance

The pressure solve is a direct cosine transform, so the cost of a run is set by how many steps
it takes. Each scheme has a default step (`stable_dt`). RK3-CN takes the viscous terms implicitly
and its step is limited by the CFL condition alone, with safety factors measured on the cavity;
one of its steps costs five (van Leer) to seven (central) AB2 steps. AB2's default is half its
viscous limit h²/8ν at low Re, close to where it really goes unstable, but at Re = 1000 it is a
conservative `dt = 5e-4`, at least 6 times (N = 128) to 48 times (N = 32) below the limit
measured with van Leer. Wall time to a steady state at the default steps:

| Case | AB2 | RK3 | RK3-CN |
|---|---|---|---|
| Re = 100, central, N = 64 | 0.8 s | 1.3× faster | 2.0× faster |
| Re = 100, central, N = 128 | 12.3 s | 1.2× faster | 3.9× faster |
| Re = 1000, van Leer, N = 64 | 14.5 s | 3.7× faster | 4.2× faster |
| Re = 1000, van Leer, N = 128 | 61.1 s | 1.8× faster | 2.1× faster |

All three schemes reach the same steady solution. At Re = 100 the gain is real, and RK3-CN's
grows with N because its step scales with h while AB2's and RK3's scale with h². At Re = 1000 it
comes from AB2's cautious default: tuned by hand to about 1.5 times inside its measured limit,
AB2 reaches the steady state two to three times faster than RK3-CN on these grids. That limit
shrinks like h^1.5 and has no safe closed form, so at high Re RK3-CN's advantage is a safe step
that needs no tuning, plus its accuracy in time.

## Layout

| Path | Role |
|------|------|
| [src/grid.jl](src/grid.jl) | MAC grid, `Grid` / `Params` / `Fields` |
| [src/boundary.jl](src/boundary.jl) | no-slip walls + moving lid via ghost cells |
| [src/convection.jl](src/convection.jl) | convective fluxes (central / blend / TVD limiters) |
| [src/diffusion.jl](src/diffusion.jl) | viscous Laplacian |
| [src/pressure.jl](src/pressure.jl) | divergence, Poisson operator, CG, projection |
| [src/poisson_fft.jl](src/poisson_fft.jl) | DCT fast Poisson solver (default pressure solve) |
| [src/helmholtz.jl](src/helmholtz.jl) | sine-transform Helmholtz solver for the implicit viscous step |
| [src/timestepping.jl](src/timestepping.jl) | time-scheme types, AB2 / RK3 coefficients, stable `dt` |
| [src/solver.jl](src/solver.jl) | per-scheme time step (`advance!`) and the `solve_cavity` driver |

## Tests

```bash
julia --project=test test/runtests.jl
```

Unit tests cover the pressure solves (CG and DCT), the Helmholtz solve, convection schemes and
limiters, time-stepping coefficients and temporal order, full cavity solves, and an accuracy and
convergence-order gate against Botella & Peyret at Re = 1000. CI runs them on Julia LTS and stable across Linux and macOS.
