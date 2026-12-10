# Tall cavity (8:1)

The differentially heated cavity of Christon, Gresho & Sutton (2002): air (Pr = 0.71) in a cavity
eight times as tall as it is wide, its west wall hot (θ = +1/2) and its east wall cold
(θ = −1/2), the floor and ceiling insulated, at Ra = 3.4 × 10⁵ based on the width. It is
`DifferentiallyHeatedCavity(Ra = 3.4e5, Pr = 0.71, H = 8)`, in free-fall units, started from rest
at θ = 0. Not far below this Ra the steady flow loses its stability, and at 3.4 × 10⁵ the
workshop's reference solution oscillates with a period of 3.4115.

Two pairs of eigenvalues cross into instability close together (Christon et al., Table XIII): at
Ra = 3.0619 × 10⁵ a mode that breaks the flow's centro-symmetry (period 3.676), and at
3.1117 × 10⁵ one that keeps it (period 3.424). The reference's period, 3.4115, is close to the
second's.

## Reference data

In [helpers.jl](helpers.jl), from Christon, Gresho & Sutton (2002), *Int. J. Numer. Methods
Fluids* 40, 953–980:

| Table | Gives |
|---|---|
| I | the points where the time histories are taken: point 1 at (0.181, 7.37), point 4 at (0.819, 7.37) |
| III, No. 31 | Xin & Le Quéré's Chebyshev solution, the workshop's reference: the means and peak-to-valley amplitudes of u₁, θ₁, the hot wall's Nusselt number and ΔP₁₄ = P₁ − P₄, and the period |
| IV | ψ₁, ω₁ and the global metrics û = √(∫ u·u dA / 2A) and ω̂ = √(∫ ω² dA / 2A), as the workshop's averages over the contributions |

Gresho & Sutton's preprint of their own contribution ([*8:1 Thermal Cavity Problem*](https://www.osti.gov/servlets/purl/15005964),
Lawrence Livermore National Laboratory, UCRL-JC-141033, 2000) has the same quantities from finite
elements on three meshes, at a slightly different Ra (about 3.41 × 10⁵); the results below use it
for the sign of ΔP₁₄.

## Results

MAC2 with central convection and RK3CN on uniform grids of Nx × 8Nx cells.

The flow needs a fine grid to oscillate. On 32 × 256 cells it settles into a steady state by
t ≈ 400 and stays steady to t = 3000. On 64 × 512 it oscillates after the start with a period of
3.434, but the oscillation dies away: the peak-to-valley of u₁ falls from 0.0097 over t = 100–200
to 5e-5 over t = 2400–2500. That grid is just short of the discrete Hopf bifurcation. Christon et
al. warn of this: coarse grids can give steady solutions where the true one is unsteady.

On 128 × 1024 the oscillation grows. After the start the histories beat, two oscillations of
slightly different periods superposed, as Gresho & Sutton's did; the one with the longer period
dies away, and the other grows at the rate 0.0060 per unit time (θ₁ over t = 400–500) and levels
off: over t = 1000–1200 its amplitude changes at the rate 1.5e-5. Its period there is 3.4180,
0.19% longer than Xin & Le Quéré's 3.4115. Over the same stretch, against the steady flows on the
coarser grids:

| | 32 × 256 | 64 × 512 | 128 × 1024: mean | peak-to-valley | reference: mean | peak-to-valley | source |
|---|---|---|---|---|---|---|---|
| u₁ | 0.053767 | 0.052893 | 0.055334 | 0.046273 | 0.056356 | 0.054828 | Xin & Le Quéré |
| θ₁ | 0.268235 | 0.265949 | 0.265611 | 0.036293 | 0.265480 | 0.042740 | Xin & Le Quéré |
| Nu | 4.680334 | 4.604812 | 4.585803 | 0.006115 | 4.57946 | 0.007100 | Xin & Le Quéré |
| ΔP₁₄ | −0.001834 | −0.001958 | −0.001880 | 0.017458 | 0.001850 | 0.020380 | Xin & Le Quéré |
| ψ₁ | −0.076224 | −0.075333 | −0.074172 | 0.005947 | −0.07249 | 0.007864 | workshop |
| ω₁ | −2.519564 | −2.542143 | −2.423007 | 0.893692 | −2.2845 | 1.2325 | workshop |
| û | 0.240778 | 0.239411 | 0.239451 | 0.000032 | 0.2397 | 0.000041 | workshop |
| ω̂ | 3.111776 | 3.043443 | 3.023839 | 0.002786 | 2.9998 | 0.003488 | workshop |

The means on 128 × 1024 are within 0.05% of Xin & Le Quéré's for θ₁, 0.14% for Nu and 1.8% for
u₁, and from 0.1% (û) to 6% (ω₁) off the workshop's averages. The amplitudes are 14% to 16%
smaller than Xin & Le Quéré's, but in the same proportions: the ratios of u₁'s, Nu's and ΔP₁₄'s
amplitudes to θ₁'s agree with theirs to 1.4%. The amplitude converges slowly with the grid. Near
a Hopf bifurcation it grows as the square root of the distance from it, and the grid's error moves
the bifurcation: on 64 × 512 it lies above Ra = 3.4 × 10⁵, so there the oscillation dies away.

On every grid ΔP₁₄'s mean has the opposite sign to Xin & Le Quéré's, at nearly the same magnitude
(on 128 × 1024, −0.001880 against 0.001850), and every contribution in the workshop's tables
reports a positive mean, from 0.0006 to 0.0054. Gresho & Sutton's preprint, though, reports means
of −0.00125 to −0.00326 on its three meshes, negative like ours, and its pressure differences up
the hot side, ΔP₅₁ and ΔP₃₅ (−0.532 to −0.536 and 0.535 to 0.537), match ours, P₅ − P₁ and
P₃ − P₅ (−0.541 and 0.543 on 32 × 256), in sign and size. The published tables presumably give
ΔP₁₄ the opposite sign.

Started from rest, the flow is centro-symmetric, and MAC2 keeps the skewness ε₁₂ = θ₁ + θ₂ at
rounding error. On 128 × 1024 the symmetry-breaking mode grows from it at first, at the rate 0.020
over t = 100–400, with a period of 3.68 over t = 300–500 (the first mode's is 3.676), but from
1e-15 it reaches only 1.5e-12. Once the symmetric oscillation is established it decays, at the rate
0.0012 over t = 1000–1200: the periodic flow is stable to it.

## Running it

```bash
julia --project=examples -e 'using Pkg; Pkg.instantiate()'               # once
julia --project=examples examples/tall_cavity/christon.jl                # 64 × 512 cells to t = 2000 (about an hour)
julia --project=examples examples/tall_cavity/christon.jl 128 1200 200   # 128 × 1024 cells to t = 1200 (one to two hours)
```

The arguments are the cells across, the final time and the window. Over the last `window` time
units (500 by default) the script prints each quantity's mean, peak-to-valley amplitude and period
against the references, the rate at which θ₁'s oscillation grows or decays, and the largest
skewness ε₁₂ over the run and over the window, with the rate at which it grows or decays. It
writes θ₁'s history and the final isotherms and streamlines to `results/tall_cavity_nNx.png`.

## CI check

[test.jl](test.jl) runs with the test suite:

- the oscillation helpers on known histories: the period, mean and amplitude of a sine, no period
  for a history that does not oscillate, and the decay rate of a damped sine;
- the first 20 time units on 16 × 128 cells (a few seconds): |u| + |v| within its velocity scale,
  the centro-symmetry kept to 1e-12, no net flow through any column, u₁ and θ₁ positive, ψ₁
  negative and the Nusselt number above 1.
