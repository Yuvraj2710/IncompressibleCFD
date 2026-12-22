# Backward-facing step

Gartling's (1990) backward-facing step at Re = 800: a channel of height H = 1 behind a step of
height H/2 at x = 0. The flow enters through the upper half of the inlet with a parabolic profile
of mean velocity 1 and maximum 3/2, and leaves through an outflow (∂u/∂n = 0, p = 0) at x = L.
The walls are at rest. With Re = ū H/ν = 800 and L = 30, it is the standard test of an outflow
condition.

The steady flow has a large recirculation behind the step (lower eddy, reattachment x₁ ≈ 6.1) and
a smaller one on the upper wall (separation x₂ ≈ 4.9, reattachment x₃ ≈ 10.5).

## Reference data

| File | Contents | Source |
|---|---|---|
| [data/erturk_re800_x3.csv](data/erturk_re800_x3.csv) | u, v at x = 3 (x/h = 6), 21 points | Erturk (2008), *Comput. Fluids* 37, 633–655, Table 2 |
| [data/erturk_re800_x7.csv](data/erturk_re800_x7.csv) | u, v at x = 7 (x/h = 14), 21 points | Erturk (2008), Table 3 |
| [data/erturk_re800_x15.csv](data/erturk_re800_x15.csv) | u, v at x = 15 (x/h = 30), 21 points | Erturk (2008), Table 4 |

The reattachment and separation points and the eddy-centre stream functions and vorticities (in
[helpers.jl](helpers.jl)) come from four independent studies. Gartling's (1990) configuration,
without an inlet channel, is the primary reference:

| Source | x₁ | x₂ | x₃ | ψ lower | ω lower | ψ upper | ω upper |
|---|---|---|---|---|---|---|---|
| Gartling (1990) | 6.10 | 4.85 | 10.48 | −0.0342 | −2.283 | 0.5064 | 1.322 |
| Gresho et al. (1993) | 6.10 | 4.86 | 10.49 | −0.0342 | – | 0.5065 | – |
| Keskar & Lyn (1999) | 6.095 | 4.855 | 10.48 | −0.03419 | −2.2822 | 0.50639 | 1.3212 |
| Grigoriev & Dargush (1999) | 6.09 | 4.85 | 10.47 | −0.03437 | – | 0.50653 | – |

Erturk (2008) uses an inlet channel of 10 step heights ahead of the step, so the inflow at the
step is no longer a parabola and his eddies are about 3% shorter (x₁ = 5.92, x₂ = 4.74,
x₃ = 10.28). His profile tables can still score the grid convergence. Gartling's Table I (profiles
at x/h = 7 and 15) is in his paywalled paper.

## Results

MAC2 with central convection (the default), RK3CN, converged to a residual of 1e-6.

### Separation and reattachment

| N (cells across) | x₁ | x₂ | x₃ |
|---|---|---|---|
| 16 (480 × 16) | 5.209 | 3.592 | 8.987 |
| 32 (960 × 32) | 5.929 | 4.495 | 10.334 |
| 64 (1920 × 64) | 6.065 | 4.723 | 10.488 |
| 128 (3840 × 128) | 6.093 | 4.800 | 10.500 |
| extrapolated from 32, 64, 128 | 6.102 | 4.825 | 10.504 |

On the three finest grids the observed orders are 2.3 (x₁), 1.6 (x₂) and 3.7 (x₃). Extrapolated
at second order, x₁ and x₃ are within 0.25% of Gartling's and x₂ is 0.5% short. x₂ converges the
most slowly (its order was 2.0 from N = 16 to 64), so its extrapolation is the least certain.

### Eddy centres

| N | ψ lower | (x, y) lower | ω lower | ψ upper | (x, y) upper | ω upper |
|---|---|---|---|---|---|---|
| 16 | −0.03324 | (3.187, −0.233) | −2.264 | 0.51790 | (6.879, 0.302) | 1.737 |
| 32 | −0.03403 | (3.360, −0.209) | −2.253 | 0.50883 | (7.365, 0.311) | 1.248 |
| 64 | −0.03417 | (3.388, −0.205) | −2.259 | 0.50708 | (7.431, 0.314) | 1.172 |
| 128 | −0.03420 | (3.394, −0.205) | −2.261 | 0.50667 | (7.446, 0.315) | 1.155 |

The stream functions converge at second order or better. At N = 128 the lower eddy's is
Gartling's −0.0342 to the digits he gives, and the upper eddy's extrapolates to 0.50653,
Grigoriev & Dargush's value (the others give 0.50639 to 0.5065). The centres agree with Grigoriev
& Dargush's, (3.41, −0.206) and (7.44, 0.315), to within 0.02.

The vorticity at the centres converges too, to about −2.262 and 1.149, but these are 1% and 13%
smaller than Gartling's −2.283 and 1.322. ω changes steeply across each eddy (∂ω/∂y is −12 to −14
at the centres), so its value depends on exactly where the centre is put. Gartling's centres are
(3.35, −0.20) and (7.40, 0.30); there the N = 128 vorticity is −2.288 and 1.326, within 0.3% of
his.

### The outflow's position

At N = 32, moving the outflow from x = 40 to x = 15, only 4.5 past the upper eddy's
reattachment, changes the velocity upstream of x = 10 by at most 3e-6 — much less than the
discretization error — and leaves the eddy points, ψ and ω identical to the digits in the N = 32
rows above. At L = 30, the difference from L = 40 is at the level of rounding (4e-13 on x ≤ 10).
L = 30 is more than sufficient.

### Profiles against Erturk (2008)

Erturk's profiles come from his own configuration, whose eddies are shifted 0.1 to 0.2 upstream
(about 3%), so they test the trend rather than the digits. The largest deviation from his values at
his 21 points:

| | u, N = 32 | u, N = 64 | u, N = 128 | v, N = 32 | v, N = 64 | v, N = 128 |
|---|---|---|---|---|---|---|
| x = 3 | 0.024 | 0.034 | 0.036 | 0.0016 | 0.0027 | 0.0034 |
| x = 7 | 0.027 | 0.015 | 0.014 | 0.0016 | 0.0095 | 0.012 |
| x = 15 | 0.014 | 0.0052 | 0.0035 | 0.0011 | 0.00036 | 0.00017 |

The profiles themselves converge: from N = 64 to 128, u changes by at most 0.0025 at each station,
a quarter to a fifth of its change from 32 to 64. They approach Erturk's at x = 15, past both
eddies, but at x = 3 and 7 they converge to profiles that differ from his. The largest difference,
in v at x = 7, is where the stream behind the step finishes its turn: its downward velocity falls
from 0.18 at x = 5.5 to zero near x = 7.3, by 0.08 per unit length at x = 7, so the shift of
Erturk's eddies accounts for the 0.012.

### With an inlet channel (Erturk's configuration)

`BackwardFacingStep(inlet = 10.0)` puts a channel 10 long ahead of the step, its floor a solid
block, and the parabola enters it at x = 0; the points are measured from the step. MAC2 takes the
block with an explicit scheme, RK3 here, converged to a residual of 1e-6, and every column of faces
carries the inflow's flux to rounding:

| N (cells across) | x₁ | x₂ | x₃ |
|---|---|---|---|
| 16 (640 × 16) | 5.0433 | 3.4384 | 8.8301 |
| 32 (1280 × 32) | 5.7512 | 4.3234 | 10.1276 |
| 64 (2560 × 64) | 5.8858 | 4.5488 | 10.2877 |
| extrapolated at the observed order | 5.917 | 4.626 | 10.310 |
| Erturk (2008) | 5.917 | 4.738 | 10.2765 |

The observed orders are 2.4 (x₁), 2.0 (x₂) and 3.0 (x₃). Extrapolated at them, x₁ is Erturk's to
the digits he gives and x₃ is 0.3% longer; x₂, the slowest to converge as without the inlet
channel, is 2.4% short. At each N the inlet channel moves the points upstream, at N = 64 by 0.18,
0.17 and 0.20, as Erturk's lie 0.18, 0.11 and 0.20 upstream of Gartling's. A channel 5 long
instead of 10 moves them by at most 0.003 at N = 32.

### The DGSEM

`DGSEM(60, 4, p)`, 60 × 4 elements of 0.5 × 0.25 of degree p = 4, 6 and 8, with RK3CN to a
residual of 1e-6. The inflow and the outflow enter weakly, through the fluxes, and the flux of the
mean velocity through every face between elements is the inflow's, 1/2, to rounding (2.0e-14 at
most). A solution is scored from its polynomials ([helpers.jl](helpers.jl)): the zeros of the wall
flow by bisection on each element, the corner node at the foot of the step left out as MAC2
leaves out its column of faces there, and ψ and ω evaluated exactly where they are needed.

| p (nodes) | x₁ | x₂ | x₃ | ψ lower | ψ upper | ω at (3.35, −0.20) | ω at (7.40, 0.30) |
|---|---|---|---|---|---|---|---|
| 4 (300 × 20) | 6.3229 | 5.6301 | 10.5620 | −0.03426 | 0.50594 | −2.2160 | 1.3347 |
| 6 (420 × 28) | 6.1001 | 4.8048 | 10.4828 | −0.03417 | 0.50650 | −2.2804 | 1.3224 |
| 8 (540 × 36) | 6.0992 | 4.8575 | 10.4792 | −0.03420 | 0.50653 | −2.2831 | 1.3219 |
| Gartling (1990) | 6.10 | 4.85 | 10.48 | −0.0342 | 0.5064 | −2.283 | 1.322 |

At degree 8, x₁, x₃, the lower eddy's ψ and both vorticities are Gartling's to the digits he
gives. x₂ is 0.16% longer, between Keskar & Lyn's 4.855 and Gresho et al.'s 4.86, and the upper
eddy's ψ is Grigoriev & Dargush's 0.50653, the value MAC2's extrapolates to (Gartling gives 0.5064,
Gresho et al. 0.5065). The vorticity is taken at Gartling's centres for the reason given above for
MAC2. The DGSEM's own centres are (3.396, −0.204) and (7.452, 0.315), those of MAC2 on 3840 × 128
cells to 0.006, and the vorticity there, −2.2619 and 1.1487, is the value MAC2's converges to.
Degree 4 places the upper eddy's separation x₂ 16% downstream.

## Running it

```bash
julia --project=examples -e 'using Pkg; Pkg.instantiate()'                      # once
julia --project=examples examples/backward_facing_step/gartling_re800.jl 64     # N = 16 to 64 (about 20 min)
julia --project=examples examples/backward_facing_step/gartling_re800.jl        # N = 16 to 128 (over 3 hours)
julia --project=examples examples/backward_facing_step/gartling_re800.jl dgsem  # the DGSEM, p = 4, 6 and 8 (about half an hour)
julia --project=examples examples/backward_facing_step/gartling_re800.jl erturk # with an inlet channel, N = 16 to 64 (about half an hour)
```

The script prints the tables above and the outflow study, and writes figures to `results/`. Given
64, it stops at N = 64 and extrapolates from N = 16, 32 and 64; N = 128 alone takes about 3 hours.
Given `dgsem`, it runs the DGSEM's table instead, with each solution's centres; degree 8 takes
about 22 minutes, as each step gets smaller as (p + 1)⁻² and costs more with the nodes. Given
`erturk`, it runs the table with an inlet channel, with the eddies' centres.

## CI check

[test.jl](test.jl) runs with the test suite:

- the reference tables are complete (21 points each), and the scoring helpers give known answers
  (wall_flow exact on a parabola, bilinear interpolation on a bilinear field, Richardson
  extrapolation);
- Re = 800 at N = 16 (480 × 16 cells, about 10 s): converged, divergence-free, the flux through
  every section equals the inflow's to rounding, the three eddy points and both ψ values within
  their observed bounds;
- the DGSEM's scoring helpers give known answers (derivatives and integrals exact for polynomials
  of degree p, the zero of a linear wall flow, the centre of a known bowl of ψ).

With `THOROUGH=1` set, as CI's jobs without coverage do on pushes to master, weekly and on demand,
it also runs:

- Re = 800 on the DGSEM, 30 × 4 elements of degree 4 in a channel 15 long (about a minute), whose
  points are those of 60 × 4 elements at L = 30 to the four decimals shown: the same checks;
- Re = 800 at N = 32 (960 × 32 cells, about a minute): converged, the three eddy points within
  0.25, 0.45 and 0.25 of Gartling's and the two ψ values within 0.002 and 0.01;
- Re = 800 with an inlet channel at N = 16 (640 × 16 cells, about 30 s, but several minutes under
  coverage): converged, divergence-free, every column carrying the inflow's flux to rounding, and
  the three eddy points where these cells put them, about 0.16 upstream of those without the inlet
  channel.
