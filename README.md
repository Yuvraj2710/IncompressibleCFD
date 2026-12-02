# ns-cavity-julia

A 2D incompressible Navier–Stokes solver in Julia for the **lid-driven cavity**, validated
against Ghia, Ghia & Shin (1982) at Re = 100 and the spectral benchmark of Botella & Peyret
(1998) at Re = 1000.

The scheme is a **projection (fractional-step) method** on a **staggered MAC grid**:

- staggered layout — pressure at cell centres, `u`/`v` on faces — to avoid pressure–velocity decoupling
- explicit time integration: forward **Euler** or 2nd-order **Adams–Bashforth (AB2)**
- incremental pressure correction; pressure-Poisson solved exactly by a **fast cosine transform** (FFTW DCT, homogeneous Neumann BC), with matrix-free **conjugate gradients** kept as an option (`psolver = :cg`)
- selectable convection: 2nd-order **central**, a central/upwind **blend**, or flux-limited **TVD** schemes (`VanLeer`, `Koren`, `Minmod`, `Superbee`, `MC`) that stay bounded at high Reynolds number
- runs to **steady state** (iterate until the velocity residual drops below `tol`) or as a **transient** to `tend` with a smooth lid ramp-up

## Quick start

```julia
using Pkg; Pkg.activate(".")
using NSCavity

s = solve_cavity(N = 128, Re = 100.0)      # steady state
r = solve_cavity(N = 128, Re = 1000.0, scheme = VanLeer(), tol = 1e-5)   # high Re: TVD convection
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

The temporal-convergence study confirms the time integrators' formal order — Euler is 1st order,
AB2 is 2nd order in `dt`:

![Temporal order](results/temporal_order.png)

Reproduce the figures from the `validation/` environment:

```bash
julia --project=validation validation/cavity_ghia.jl      # Ghia comparison + spatial profiles
julia --project=validation validation/convergence.jl      # spatial self-convergence (~2nd order)
julia --project=validation validation/temporal_order.jl   # temporal order (Euler vs AB2)
julia --project=validation validation/botella_peyret.jl   # Re = 1000 vs Botella & Peyret (~15 min)
```

## Layout

| Path | Role |
|------|------|
| [src/grid.jl](src/grid.jl) | MAC grid, `Grid` / `Params` / `Fields` |
| [src/boundary.jl](src/boundary.jl) | no-slip walls + moving lid via ghost cells |
| [src/convection.jl](src/convection.jl) | convective fluxes (central / blend / TVD limiters) |
| [src/diffusion.jl](src/diffusion.jl) | viscous Laplacian |
| [src/pressure.jl](src/pressure.jl) | divergence, Poisson operator, CG, projection |
| [src/poisson_fft.jl](src/poisson_fft.jl) | DCT fast Poisson solver (default pressure solve) |
| [src/timestepping.jl](src/timestepping.jl) | Euler / AB2 schemes, CFL `dt` |
| [src/solver.jl](src/solver.jl) | `solve_cavity` driver |

## Tests

```bash
julia --project=test test/runtests.jl
```

Unit tests cover the pressure solves (CG and DCT), convection schemes and limiters, time-stepping
weights, full cavity solves, and an accuracy and convergence-order gate against Botella & Peyret
at Re = 1000. CI runs them on Julia LTS and stable across Linux and macOS.
