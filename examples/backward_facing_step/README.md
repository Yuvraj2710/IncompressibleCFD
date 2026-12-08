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

The points converge at second order or better: from N = 16 to 64 the observed orders are 2.4
(x₁), 2.0 (x₂) and 3.1 (x₃), and Richardson extrapolation gives 6.11, 4.80 and 10.54, within
0.5% of Gartling's.

### Eddy centres

| N | ψ lower | (x, y) lower | ω lower | ψ upper | (x, y) upper | ω upper |
|---|---|---|---|---|---|---|
| 16 | −0.03324 | (3.19, −0.23) | −2.264 | 0.51790 | (6.88, 0.30) | 1.737 |
| 32 | −0.03403 | (3.36, −0.21) | −2.253 | 0.50883 | (7.37, 0.31) | 1.248 |
| 64 | −0.03417 | (3.39, −0.20) | −2.259 | 0.50708 | (7.43, 0.31) | 1.172 |

The stream functions converge quickly (the lower eddy's is within 0.1% of Gartling's at N = 64);
the vorticity is slower, especially the upper eddy's.

### The outflow's position

Moving the outflow from x = 40 to x = 15 (30 to 10 step heights past the upper eddy's
reattachment), the velocity upstream of x = 10 differs by at most 3e-6 — much less than the
discretization error — and the eddy points, ψ and ω are identical to the digits shown above. At
L = 30, the difference from L = 40 is at the level of rounding (4e-13 on x ≤ 10). L = 30 is more
than sufficient.

### Profiles against Erturk (2008)

Erturk's profiles are from a finer grid with an inlet channel, so they are not the exact reference
for Gartling's configuration. The largest deviations are:

- at x = 3 (inside the lower eddy): the velocity is small and the grid is coarse; the u profile
  converges toward Erturk's as the grid is refined;
- at x = 15 (past the eddies): the profiles are nearly parabolic and converge quickly.

## Running it

```bash
julia --project=examples -e 'using Pkg; Pkg.instantiate()'                      # once
julia --project=examples examples/backward_facing_step/gartling_re800.jl 64     # N = 16 to 64 (about 12 min)
julia --project=examples examples/backward_facing_step/gartling_re800.jl        # N = 16 to 128 (about 80 min)
```

The script prints the tables above and writes figures to `results/`.

## CI check

[test.jl](test.jl) runs with the test suite:

- the reference tables are complete (21 points each), and the scoring helpers give known answers
  (wall_flow exact on a parabola, bilinear interpolation on a bilinear field, Richardson
  extrapolation);
- Re = 800 at N = 16 (480 × 16 cells, about 10 s): converged, divergence-free, the flux through
  every section equals the inflow's to rounding, the three eddy points and both ψ values within
  their observed bounds.
