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

## With a volume fraction

The same drop as a volume fraction c (`StaticDrop(vof = true)`), whose interface is sharp: its
fluids of density 1, or of densities 1 inside and 0.1 outside with the same kinematic viscosity
(`TwoFluids(densities = (1, 0.1), viscosities = (0.1, 0.01))`), from the fractions of the circle
with RK3CN at its default step to t = 2. The surface tension σκ∇c, with κ from height functions,
acts at the faces where the pressure gradient does, so that at rest with a uniform κ the pressure
σκc balances it exactly; at the start the height functions' κ is not quite uniform around the
circle, and the drop moves until it is.

| fluids | N | steps | Δp | \|Δp − σ/R\|/(σ/R) | order | max\|u\|, end | max\|u\|, run |
|---|---|---|---|---|---|---|---|
| densities 1 | 32 | 824 | 4.0312 | 0.781% | | 2.5e-15 | 7.8e-4 |
| | 64 | 2328 | 4.0076 | 0.189% | 2.04 | 3.8e-15 | 1.7e-4 |
| | 128 | 6585 | 4.0019 | 0.0467% | 2.02 | 5.2e-15 | 4.2e-5 |
| densities 1 and 0.1 | 32 | 1110 | 4.0313 | 0.782% | | 4.8e-15 | 1.4e-3 |
| | 64 | 3139 | 4.0076 | 0.189% | 2.04 | 1.9e-14 | 3.0e-4 |
| | 128 | 8878 | 4.0019 | 0.0468% | 2.02 | 6.6e-15 | 7.1e-5 |

The drop keeps its radius, the volume fraction conserving each fluid's volume, so Δp is compared
with σ/R = 4 at R = 0.25. It converges at second order, as the height functions' curvature does,
and by t = 2 the currents are rounding error, with either pair of densities; the largest velocity
on the way, while κ evens out, falls about fourfold per refinement.

## As a conservative level set

The same drop as a conservative level set ψ (`StaticDrop(level_set = true)`, Olsson & Kreiss
2005): ψ = ½(1 + tanh(d/(2ε))) of the signed distance d from the circle, with ε = h, its fluids
again of density 1 or of densities 1 and 0.1, from the profile with RK3CN at its default step to
t = 2. The surface tension σκ∇ψ acts at the faces as the volume fraction's does, with κ from the
profile inverted to the signed distance, ε ln(ψ/(1 − ψ)); the flow carries ψ, and after each
half-step a reinitialization over half the largest distance that it moves the fluids keeps the
profile ([src/mac/level_set.jl](../../src/mac/level_set.jl)).

| fluids | N | steps | Δp | \|Δp − σ/R\|/(σ/R) | order | max\|u\|, end | max\|u\|, run |
|---|---|---|---|---|---|---|---|
| densities 1 | 32 | 824 | 3.9949 | 0.126% | | 7.6e-5 | 9.8e-4 |
| | 64 | 2328 | 3.9995 | 0.0124% | 3.35 | 1.6e-6 | 2.7e-4 |
| | 128 | 6585 | 3.9999 | 0.0032% | 1.95 | 3.0e-7 | 6.9e-5 |
| densities 1 and 0.1 | 32 | 1110 | 3.9948 | 0.131% | | 6.0e-4 | 2.0e-3 |
| | 64 | 3139 | 3.9995 | 0.0123% | 3.40 | 1.3e-6 | 5.0e-4 |
| | 128 | 8878 | 3.9999 | 0.0031% | 1.99 | 6.1e-7 | 1.2e-4 |

Δp converges at second order or faster, 6 to 15 times nearer σ/R than the volume fraction's: the
curvature of the inverted profile is second order (around a circle 10 cells in radius κR is within
0.0031 of 1, [test/test_level_set.jl](../../test/test_level_set.jl)). The currents, though, do not
vanish: at rest σκ∇ψ is a gradient only where κ is uniform across the band around the interface,
which it is to second order, and what is left moves ψ. Their largest falls about fourfold per
refinement, as the volume fraction's does, and by t = 2 they are down to 1.6e-6 and 3.0e-7 on 64²
and 128² cells (densities 1); on 64² cells they fall on, from 5.3e-6 at t = 0.5 to 3.4e-7 at
t = 10. On 32² cells, where the drop is 8 cells in radius and the profile some 4 cells wide, they
hardly decay, from 8.4e-5 at t = 0.5 to 6.6e-5 at t = 10.

With a profile half as wide (`ConservativeLevelSet(; width = 0.5, …)`, ε = h/2) Δp is nearer σ/R
on the coarser grids, by 0.044% and 0.0099% on 32² and 64² cells (densities 1), but the currents
do not settle: on 128² cells they end at 2.6e-5 with densities 1, above the 5.7e-6 of 64² cells,
and with densities 1 and 0.1 they grow to 0.038 by t = 2.

## Running it

```bash
julia --project=examples -e 'using Pkg; Pkg.instantiate()'    # once
julia --project=examples examples/static_drop/static_drop.jl   # N = 32 to 128 (about 5 minutes)
julia --project=examples examples/static_drop/static_drop.jl 64
```

static_drop.jl prints the tables above, with μ's spread and the change in ∫ φ per cell, and plots
φ, μ and the pressure along the line through the drop's centre in `results/static_drop.png`.

## CI check

[test.jl](test.jl) runs with the test suite: the drop on 32 and 64 cells (a few seconds each), at
rest to rounding (max|u| below 1e-11), μ uniform to 1e-8, ∫ φ kept, the currents while the profile
settles below 3e-3 (observed 2.6e-3 and 2.5e-3), and Δp within 3% and 0.7% of σ/R (observed 2.71%
and 0.57%), the error falling by more than 4 (observed 4.74); and the drop as a volume fraction of
densities 1 and 0.1 on 32 and 64 cells to t = 2, at rest to rounding (max|u| below 1e-13), Δp
within 0.8% and 0.2% of σ/R (observed 0.782% and 0.189%), the error falling by more than 3.9
(observed 4.13); and the drop as a level set of the same densities on the same grids, Δp within
0.14% and 0.013% of σ/R (observed 0.131% and 0.0123%), the error falling by more than 8 (observed
10.6), the currents below 2.1e-3 and 5.1e-4 over the run (observed 2.0e-3 and 5.0e-4) and below
2e-6 at its end on 64 cells (observed 1.3e-6).
