# Static drop

A circular drop of radius 0.25 at rest in the middle of a unit box with no-slip walls: `StaticDrop`,
two fluids of density 1 and kinematic viscosity ν = 0.1 told apart by a phase field φ (1 in the
drop, −1 outside), the surface tension σ = 1. The interface is 2ε wide for ε = 2h on N × N cells,
and the mobility M = 0.01. The run starts from the profile across a flat interface,
φ = tanh((0.25 − r)/(√2 ε)), r the distance from the drop's centre, and goes with RK3CN to a
residual of 1e-10.

At rest the chemical potential μ is a constant μ₀, and the pressure inside the drop exceeds that
outside by Δp = μ₀(φ_in − φ_out), which tends to σ/R (Laplace's law) as ε/R tends to zero. Two
things are measured:

- **The Laplace pressure:** Δp, the pressure in the cell at the drop's centre less that in the
  corner cell, against σ/R at the drop's radius R at the end, the radius of the circle with the
  drop's area ∫ (φ − φ_out)/(φ_in − φ_out).
- **The spurious currents:** the largest velocity, at the end and over the run. A discretization
  whose capillary force is not balanced by a pressure gradient at rest keeps a drop stirring for
  ever. Here, at rest, μ is uniform and the force μ∇φ on the faces is μ₀ times the gradient of φ,
  the discrete gradient of μ₀φ, which the pressure cancels exactly.

## Results

| N | ε | steps | t | R | Δp | σ/R | \|Δp − σ/R\|/(σ/R) | order | max\|u\|, end | max\|u\|, run |
|---|---|---|---|---|---|---|---|---|---|---|
| 32 | 0.0625 | 1877 | 4.6 | 0.2436 | 4.2168 | 4.1056 | 2.71% | | 7.0e-13 | 2.6e-3 |
| 64 | 0.03125 | 2496 | 2.1 | 0.2431 | 4.1370 | 4.1136 | 0.571% | 2.25 | 3.7e-13 | 2.5e-3 |
| 128 | 0.015625 | 3602 | 1.1 | 0.2459 | 4.0618 | 4.0661 | 0.107% | 2.42 | 1.8e-13 | 3.4e-3 |

The pressure jump converges to σ/R at second order in ε, and on every grid it is μ₀(φ_in − φ_out)
to all the digits printed. The drop ends smaller than it starts: near a curved interface φ rises
from ±1 by about μ₀ε²/(2λ) on both sides of it (λ = 3σε/(2√2), the mixing energy; on 64 cells
0.031, and φ is 1.029 at the drop's centre and −0.968 in the corner), and since ∫ φ is kept, the
drop gives up the volume that the rise takes. Hence the comparison with σ/R at the radius it
settles at.

The velocity at the end is rounding, and μ is uniform to the steady state's tolerance (its spread
1.0e-10 to 3.6e-10); ∫ φ changes by at most 1.5e-14 per cell. While the profile settles, from the
flat interface's to the drop's, the flow stirs at up to 3.4e-3.

## Running it

```bash
julia --project=examples -e 'using Pkg; Pkg.instantiate()'    # once
julia --project=examples examples/static_drop/static_drop.jl   # N = 32 to 128 (about a minute)
julia --project=examples examples/static_drop/static_drop.jl 64
```

static_drop.jl prints the table above, with μ's spread and the change in ∫ φ per cell, and plots φ,
μ and the pressure along the line through the drop's centre in `results/static_drop.png`.

## CI check

[test.jl](test.jl) runs with the test suite: the drop on 32 and 64 cells (a few seconds each), at
rest to rounding (max|u| below 1e-11), μ uniform to 1e-8, ∫ φ kept, the currents while the profile
settles below 3e-3 (observed 2.6e-3 and 2.5e-3), and Δp within 3% and 0.7% of σ/R (observed 2.71%
and 0.57%), the error falling by more than 4 (observed 4.74).
