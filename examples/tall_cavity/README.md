# Tall cavity (8:1)

The differentially heated cavity of Christon, Gresho & Sutton (2002): air (Pr = 0.71) in a cavity
eight times as tall as it is wide, its west wall hot (θ = +1/2) and its east wall cold
(θ = −1/2), the floor and ceiling insulated, at Ra = 3.4 × 10⁵ based on the width. It is
`DifferentiallyHeatedCavity(Ra = 3.4e5, Pr = 0.71, H = 8)`, in free-fall units, started from rest
at θ = 0. Not far below this Ra the steady flow loses its stability, and at 3.4 × 10⁵ the
workshop's reference solution oscillates with a period of 3.4115.

Two pairs of eigenvalues cross into instability close together (Christon et al., Table XIII): at
Ra = 3.0619 × 10⁵ a mode that breaks the flow's centro-symmetry (period 3.676), and at
3.1117 × 10⁵ one that keeps it (period 3.424). Started from rest, which is centro-symmetric, the
flow keeps the symmetry: MAC2 keeps the skewness ε₁₂ = θ₁ + θ₂ at rounding error (1e-13), so the
oscillation it can develop is the symmetric one, whose period is the reference's.

## Reference data

In [helpers.jl](helpers.jl), from Christon, Gresho & Sutton (2002), *Int. J. Numer. Methods
Fluids* 40, 953–980:

| Table | Gives |
|---|---|
| I | the points where the time histories are taken: point 1 at (0.181, 7.37), point 4 at (0.819, 7.37) |
| III, No. 31 | Xin & Le Quéré's Chebyshev solution, the workshop's reference: the means and peak-to-valley amplitudes of u₁, θ₁, the hot wall's Nusselt number and ΔP₁₄ = P₁ − P₄, and the period |
| IV | ψ₁, ω₁ and the global metrics û = √(∫ u·u dA / 2A) and ω̂ = √(∫ ω² dA / 2A), as the workshop's averages over the contributions |

## Results

MAC2 with central convection and RK3CN on uniform grids of Nx × 8Nx cells.

The flow needs a fine grid to oscillate. On 32 × 256 cells it settles into a steady state by
t ≈ 400 and stays steady to t = 3000. On 64 × 512 it oscillates after the start with a period of
3.434 (the reference's is 3.4115), but the oscillation dies away: the peak-to-valley of u₁ falls
from 0.0097 over t = 100–200 to 5e-5 over t = 2400–2500. That grid is just short of the discrete
Hopf bifurcation. Christon et al. warn of this: coarse grids can give steady solutions where the
true one is unsteady. The run on 128 × 1024 cells is to come.

The steady flows against the oscillating reference's means (on 64 × 512, the means over
t = 2000–2500):

| | 32 × 256 | 64 × 512 | reference mean | source |
|---|---|---|---|---|
| u₁ | 0.053767 | 0.052893 | 0.056356 | Xin & Le Quéré |
| θ₁ | 0.268235 | 0.265949 | 0.265480 | Xin & Le Quéré |
| Nu | 4.680334 | 4.604812 | 4.57946 | Xin & Le Quéré |
| ΔP₁₄ | −0.001834 | −0.001958 | 0.001850 | Xin & Le Quéré |
| ψ₁ | −0.076224 | −0.075333 | −0.07249 | workshop |
| ω₁ | −2.519564 | −2.542143 | −2.2845 | workshop |
| û | 0.240778 | 0.239411 | 0.2397 | workshop |
| ω̂ | 3.111776 | 3.043443 | 2.9998 | workshop |

ΔP₁₄ has the opposite sign to the reference's mean. Every contribution to the workshop reports a
positive mean, from 0.0006 to 0.0054, about a tenth of the oscillation's peak-to-valley amplitude
(about 0.02).

## Running it

```bash
julia --project=examples -e 'using Pkg; Pkg.instantiate()'   # once
julia --project=examples examples/tall_cavity/christon.jl        # 64 × 512 cells to t = 2000 (about an hour)
julia --project=examples examples/tall_cavity/christon.jl 128    # 128 × 1024 cells (several hours)
```

The script prints, over the last 500 time units, each quantity's mean, peak-to-valley amplitude
and period against the references, and the rate at which θ₁'s oscillation grows or decays. It
writes θ₁'s history and the final isotherms and streamlines to `results/tall_cavity_nNx.png`.

## CI check

[test.jl](test.jl) runs with the test suite:

- the oscillation helpers on known histories: the period, mean and amplitude of a sine, no period
  for a history that does not oscillate, and the decay rate of a damped sine;
- the first 20 time units on 16 × 128 cells (a few seconds): |u| + |v| within its velocity scale,
  the centro-symmetry kept to 1e-12, no net flow through any column, u₁ and θ₁ positive, ψ₁
  negative and the Nusselt number above 1.
