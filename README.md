# ns-cavity-julia

A 2D incompressible Navier–Stokes solver in Julia for the **lid-driven cavity**, validated
against the benchmark of Ghia, Ghia & Shin (1982).

The scheme is a **projection (fractional-step) method** on a **staggered MAC grid**:

- staggered layout — pressure at cell centres, `u`/`v` on faces — to avoid pressure–velocity decoupling
- explicit time integration: forward **Euler** or 2nd-order **Adams–Bashforth (AB2)**
- incremental pressure correction; pressure-Poisson solved matrix-free by **conjugate gradients** (homogeneous Neumann BC)
- selectable convection: 2nd-order **central** or a central/upwind **blend** for robustness
- runs to **steady state** (iterate until the velocity residual drops below `tol`) or as a **transient** to `tend` with a smooth lid ramp-up

## Quick start

```julia
using Pkg; Pkg.activate(".")
using NSCavity

s = solve_cavity(N = 128, Re = 100.0)      # steady state
s.u_cl        # u along the vertical centreline x = 0.5
s.v_cl        # v along the horizontal centreline y = 0.5
s.divmax      # max |div u| — a projection sanity check
```

`solve_cavity` returns a NamedTuple with the centreline profiles, iteration count, residual,
`dt`, final time, max divergence, and the raw `grid` / `fields`.

## Validation

Centreline velocity profiles at Re = 100 land on Ghia et al.'s tabulated data:

![Ghia Re=100 comparison](results/ghia_re100.png)

The temporal-convergence study confirms the time integrators' formal order — Euler is 1st order,
AB2 is 2nd order in `dt`:

![Temporal order](results/temporal_order.png)

Reproduce the figures from the `validation/` environment:

```bash
julia --project=validation validation/cavity_ghia.jl      # Ghia comparison + spatial profiles
julia --project=validation validation/convergence.jl      # spatial self-convergence (~2nd order)
julia --project=validation validation/temporal_order.jl   # temporal order (Euler vs AB2)
```

## Layout

| Path | Role |
|------|------|
| [src/grid.jl](src/grid.jl) | MAC grid, `Grid` / `Params` / `Fields` |
| [src/boundary.jl](src/boundary.jl) | no-slip walls + moving lid via ghost cells |
| [src/convection.jl](src/convection.jl) | convective fluxes (central / blend) |
| [src/diffusion.jl](src/diffusion.jl) | viscous Laplacian |
| [src/pressure.jl](src/pressure.jl) | divergence, Poisson operator, CG, projection |
| [src/timestepping.jl](src/timestepping.jl) | Euler / AB2 schemes, CFL `dt` |
| [src/solver.jl](src/solver.jl) | `solve_cavity` driver |

## Tests

```bash
julia --project=test test/runtests.jl
```

Unit tests cover the pressure solve, convection scheme, time-stepping weights, and a full
cavity solve. CI runs them on Julia LTS and stable across Linux and macOS.
