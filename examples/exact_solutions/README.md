# Flows with exact solutions

Seven flows of the Navier–Stokes equations whose solutions are known in closed form. Between them,
they put every kind of side MAC2 and the DGSEM impose to work:

- no-slip walls, at rest, sliding or oscillating;
- free-slip walls;
- periodic sides;
- inflow and outflow.

Each run starts from the exact solution. The transient flows run to a fixed time; the steady ones
run to the discretization's own steady state. Either way, the errors are those of the
discretization.

| Flow | Domain | Sides | Exact solution |
|---|---|---|---|
| Taylor–Green vortex, free-slip walls | [0, π]² | free-slip all round | u = a sin x cos y, v = −a cos x sin y, p = (a²/4)(cos 2x + cos 2y), a = e^{−2νt} |
| Taylor–Green vortex, periodic | [0, 2π]² | periodic both ways | the same |
| Couette | [0, 1]² | a wall at rest (y = 0), one sliding at U (y = 1); periodic in x | u = Uy + A sin(πy) e^{−π²νt}, v = 0, p = 0 |
| Poiseuille, periodic | [0, 2] × [0, 1] | walls at rest; periodic in x, with a body force G for the pressure gradient | u = 4Uy(1 − y), v = 0, p = 0, G = 8νU |
| Poiseuille, inflow and outflow | [0, 2] × [0, 1] | walls at rest; the parabola flowing in at x = 0, an outflow (p = 0) at x = 2 | the same, p = G(2 − x) |
| Kovasznay (1948), Re = 40 | [0, 3/2] × [0, 2] | the exact velocity prescribed on all four sides (inflow) | u = 1 − e^{λx′} cos 2πy′, v = (λ/2π) e^{λx′} sin 2πy′, p = (1 − e^{2λx′})/2, with x′ = x − 1/2, y′ = y − 1/2, λ = Re/2 − √(Re²/4 + 4π²) |
| Stokes' second problem | [0, 1]² | a wall oscillating at U cos ωt (y = 0), free-slip at y = 1; periodic in x | u = U Re[e^{iωt}(e^{−ky} + e^{−k(2 − y)})/(1 + e^{−2k})], k = (1 + i)/δ, δ = √(2ν/ω), v = 0, p = 0 |

The problems are `TaylorGreenVortex` (with `periodic = true` for the periodic box), `CouetteFlow`,
`PoiseuilleFlow` (with `periodic = false` for the inflow and outflow), `KovasznayFlow` and
`StokesSecondProblem`. Their defaults are the ones used here:

- Taylor–Green: Re = 100, so ν = 0.01.
- Couette and Poiseuille: Re = 10 and U = 1, so ν = 0.1; Couette also has A = 0.5.
- Stokes: Re = 10, U = 1 and ω = 2π, so δ = 0.18.

Every problem takes its parameters as keywords. Stokes' second problem is in its time-periodic
state from the start.

## Results

These are the largest errors on the unknowns: velocity on the faces, pressure at the cell centres
with the means of both pressures removed. The runs use MAC2 with central convection and RK3CN,
on square cells, n across the side of length 1 (or π, or 2π). The transient flows run to t = 1
(Couette: 0.5) in steps of 6.25e-4 for Taylor–Green and 1e-3 otherwise, small enough for the
error in time not to show.

| Flow | Cells | velocity error, n = 128 | orders, n = 16 to 128 | pressure error, n = 128 | orders |
|---|---|---|---|---|---|
| Taylor–Green, free-slip walls | n × n | 9.84e-7 | 1.99, 2.00, 2.00 | 6.94e-5 | 1.98, 2.00, 2.03 |
| Taylor–Green, periodic | n × n | 3.93e-6 | 1.97, 1.99, 2.00 | 2.83e-4 | 1.90, 1.98, 2.00 |
| Couette | n × n | 7.56e-6 | 1.99, 2.00, 2.00 | 0 | – |
| Poiseuille, periodic | 2n × n | 6.10e-5 | 2.00, 2.00, 2.00 | 0 | – |
| Poiseuille, inflow and outflow | 2n × n | 5.96e-5 | 1.84, 1.93, 1.97 | 1.85e-3 | 1.09, 1.05, 1.02 |
| Kovasznay, Re = 40 | 3n/2 × 2n | 3.98e-4 | 1.92, 1.91, 1.90 | 3.34e-3 | 0.68, 0.88, 0.94 |
| Stokes' second problem | n × n | 1.60e-4 | 2.04, 2.01, 2.00 | 0 | – |

Some of these results are exact or nearly so:

- **Steady Couette flow** (A = 0): reproduced to rounding, since it is linear.
- **Periodic Poiseuille flow:** its discrete steady state is the parabola raised by U(h/H)². The
  ghost cells put the mean of the values half a cell either side of the wall at zero, instead of
  the value on the wall. The velocity error is therefore exactly U(h/H)², second order.
- **Couette, periodic Poiseuille and Stokes:** the velocity has no divergence on the grid, so the
  pressure stays exactly zero.
- **Taylor–Green vortex:** its free-slip walls are mirror planes of the periodic vortex. On n × n
  cells, the free-slip box repeats a quarter of the periodic box on 2n × 2n cells, to rounding, so
  its errors are the periodic box's on twice as many cells each way.

### Corners where an inflow meets another side

With an inflow, the largest pressure error falls only at first order, but only within a few cells
of the corners where the inflow meets another side. A quarter of the shorter side away from every
corner, the pressure converges at second order:

| Flow | pressure error away from the corners, n = 16 to 128 | orders |
|---|---|---|
| Poiseuille, inflow and outflow | 5.18e-3, 1.38e-3, 3.51e-4, 8.84e-5 | 1.91, 1.98, 1.99 |
| Kovasznay, Re = 40 | 1.46e-2, 4.88e-3, 1.37e-3, 3.59e-4 | 1.58, 1.83, 1.94 |

The cause is how MAC2 imposes a velocity on a side, through ghost cells:

- **The slip.** A ghost cell sets the mean of its value and the first value inside, half a cell
  either side of the side, to the side's value. For a smooth profile that mean differs from the
  value on the side by (h²/8)∂²u/∂n². So the discrete flow slips by that much along every wall and
  inflow, which is harmless along the side.
- **Where two walls meet,** there is no slip at the corner. There, one side's slip is set by the
  second derivative, along the other side, of the velocity normal to that other side. Along a wall
  that velocity is zero.
- **Where an inflow with a curved profile meets another side,** the slip does not vanish. The
  corner sees a velocity jump δ of O(h²). Like the lid's jump at the cavity's top corners, this
  drives a pressure singularity of about νδ/r at a distance r from the corner, which is O(νh) in
  the corner cells.

Three observations bear this out:

- The corner error scales with ν: 100 times larger at Re = 0.1.
- It is the same with the inflow profile prescribed at both ends of the channel.
- It is already there at t = 0.25, long before the steady state.

The velocity still converges at second order: 1.97 for Poiseuille. Kovasznay, whose four corners
are all of this kind, reaches 1.90.

### Convection with a limiter

The TVD limiters (`VanLeer`, `Koren`, `Minmod`, `Superbee`, `MC`) read two values upwind of each
face. Next to a closed side, the farther value lies beyond the side, so they fall back to upwind
there. This happens next to every wall and inflow, a free-slip wall included, so a limited
free-slip box no longer repeats the periodic vortex.

- **Next to a wall** the normal velocity vanishes, and the fallback costs less. With van Leer, the
  free-slip Taylor–Green vortex converges at 1.97, 2.54 and 2.90 in velocity. That is faster than
  second order, because the limiter acts less on finer grids. Its pressure converges at 1.87, 1.60
  and 1.73, against 1.74, 1.92 and 1.97 in the periodic box, which has no walls.
- **Next to an inflow**, the fallback carries the flow in. The convection is first order in the
  first row of cells, and so is the pressure there. With van Leer, Kovasznay's pressure converges
  at 0.74, 0.89 and 0.96, at 0.75, 0.90 and 0.97 away from the corners, while its velocity reaches
  1.74, 1.86 and 1.88.
- **Poiseuille's results barely change** (in the third digit): its velocity does not vary along
  the flow, so there is little to limit.

Use central convection where an inflow should keep the pressure at second order.

### The DGSEM

`DGSEM(nx, ny, p)` on the same flows, each cell above made an element of degree p (n × n elements,
and so on), with RK3CN in a quarter of MAC2's steps. In MAC2's own steps the velocity errors are
the same to the digits shown, but the free-slip vortex's pressure at n = 16 would carry an error
from time (1.08e-5 at p = 3, 2.41e-6 at p = 4). The errors are the largest at the nodes: the
velocity's at the Legendre–Gauss–Lobatto nodes, the pressure's at the Gauss nodes, with the means
by quadrature removed.

| Flow | Elements | p = 3: velocity error, n = 16 | orders, n = 4 to 16 | pressure error, n = 16 | orders |
|---|---|---|---|---|---|
| Taylor–Green, free-slip walls | n × n | 8.26e-5 | 3.89, 4.92 | 9.32e-6 | 5.07, 4.86 |
| Taylor–Green, periodic | n × n | 8.00e-4 | 2.81, 5.02 | 1.14e-4 | 3.55, 5.54 |
| Couette | n × n | 4.13e-8 | 4.95, 4.99 | 1.5e-13 | – |
| Poiseuille, periodic | 2n × n | 1.9e-15 | – | 8.2e-15 | – |
| Poiseuille, inflow and outflow | 2n × n | 4.0e-15 | – | 1.8e-13 | – |
| Kovasznay, Re = 40 | 3n/2 × 2n | 5.03e-5 | 4.14, 4.22 | 5.53e-5 | 3.92, 2.77 |
| Stokes' second problem | n × n | 6.41e-5 | 3.50, 3.78 | 1.2e-13 | – |

| Flow | p = 4: velocity error, n = 16 | orders, n = 4 to 16 | pressure error, n = 16 | orders |
|---|---|---|---|---|
| Taylor–Green, free-slip walls | 6.85e-6 | 4.55, 5.00 | 9.83e-7 | 5.19, 4.85 |
| Taylor–Green, periodic | 7.44e-5 | 3.24, 4.62 | 1.55e-5 | 3.16, 4.91 |
| Couette | 5.37e-9 | 4.99, 5.00 | 3.0e-13 | – |
| Poiseuille, periodic | 3.1e-15 | – | 1.4e-14 | – |
| Poiseuille, inflow and outflow | 1.5e-14 | – | 2.8e-13 | – |
| Kovasznay, Re = 40 | 4.52e-7 | 4.29, 5.50 | 1.19e-6 | 3.47, 4.25 |
| Stokes' second problem | 1.27e-6 | 4.84, 4.97 | 1.8e-13 | – |

- **The velocity converges at order p + 1**, and the pressure, of degree p − 1, at about order p
  or faster. The periodic vortex reaches these orders only from n = 8, and Stokes' second problem
  approaches order p + 1 from below.
- **The Poiseuille flows are reproduced to rounding:** both are polynomials of degree 2, the
  inflow and outflow's pressure linear. Where the exact pressure is zero, the DGSEM's is zero to
  rounding.
- **No corner singularity.** The DGSEM imposes an inflow through its fluxes, without MAC2's slip,
  so Kovasznay's pressure converges at about order p up to the corners. A quarter of the shorter
  side away from them, its errors are 5.71e-3, 2.52e-4 and 2.11e-5 at p = 3 (orders 4.50, 3.58).
  At p = 4 the largest errors lie that far from the corners from n = 8 on (orders 3.10, 4.25).

## Running it

```bash
julia --project=examples -e 'using Pkg; Pkg.instantiate()'          # once
julia --project=examples examples/exact_solutions/convergence.jl    # MAC2, n = 16 to 128 (under two minutes), and the DGSEM (about three)
julia --project=examples examples/exact_solutions/convergence.jl dgsem    # the DGSEM only (mac2 for MAC2 only)
```

The script prints the tables above, one per flow: MAC2's, then the periodic Taylor–Green vortex
with AB2, and both Taylor–Green boxes and the flows with an inflow with van Leer, then the DGSEM's
at p = 3 and 4. It writes MAC2's convergence plot to `results/exact_solutions.png`.

## CI check

[test.jl](test.jl) runs with the test suite:

- **Steady Couette flow:** reproduced to 1e-13 with RK3CN and AB2, on a 2 × 1 channel.
- **Periodic Poiseuille flow:** its velocity error is U(h/H)² to 1e-6, and its pressure is zero.
- **Taylor–Green vortex:** the free-slip box on 8 × 8 cells is the periodic box's quarter on
  16 × 16, to 1e-12, with RK3CN and AB2.
- **Every flow, n = 16 to 64:**
  - velocity orders above 1.8 to 1.99, depending on the flow;
  - pressure orders above 1.85 where the pressure has no corner singularity;
  - with an inflow, pressure orders above 0.6 (Kovasznay) and 0.95 (Poiseuille) overall, and above
    1.5 and 1.85 away from the corners;
  - an exactly zero pressure where the exact one is zero.
- **The DGSEM of degree 3,** in MAC2's steps, n = 4 to 8 (8 to 16 for the vortices):
  - velocity orders above 3.3 (Stokes) to 4.7, and pressure orders above 3.6 (Kovasznay), 4.3 and
    5.2 (the vortices);
  - Kovasznay's pressure away from the corners at order above 4.2;
  - both Poiseuille flows to 1e-13 in velocity, and a pressure below 1e-11 where the exact one is
    zero or linear.
