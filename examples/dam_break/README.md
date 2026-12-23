# Dam break

The collapse of a column of water, as Martin & Moyce (1952) filmed it: `DamBreak`, a column of
water of width a and height 2a stands against the west wall of a tank [0, 5a] × [0, 2.5a] full of
air, no-slip all round, and falls under gravity when released. This is Martin & Moyce's plane
collapse with n² = 2 (the height over the half-base a, a corner of the symmetric column), for their
column of a = 2¼ in = 0.05715 m. The water and the air have their densities and viscosities at
20 °C, 998.2 and 1.204 kg/m³ and 1.002e-3 and 1.81e-5 Pa s, and the surface tension between them is
0.0728 N/m. Lengths are in units of a and times in units of √(a/g), so the column is the box
[0, 1] × [0, 2], gravity is 1, the water's Reynolds number √(ga) a/ν is about 42 600 and the
density ratio 829.

The water is fluid 1 of a volume fraction (`VolumeOfFluid`), the air fluid 2. The runs go with
RK3CN at its default step from rest to t = 2.5, on 2N × N square cells, with van Leer's limiter on
the velocity's convection (`MAC2(2N, N; scheme = VanLeer())`): with central differences the
largest velocity passes 4 by t = 2 on 160 × 80 cells, and the runs on 80 × 40 and 160 × 80 cells
diverge before t = 2.5. The runs stop before the front reaches the far wall, at t ≈ 2.7; on
320 × 160 cells the run diverged there, at t ≈ 2.6.

Martin & Moyce measured two things, which their scaling makes Z = z/a and H = η/(n²a):

- **The surge front** z, the distance the water has spread along the floor, against T = n t √(g/a)
  = √2 t. Here it is the length of water along the bottom row of cells, h Σ c.
- **The residual column's height** η at the wall, against τ = t √(g/a) = t. Here it is the height
  of water in the column of cells along the west wall, h Σ c, over 2.

## Reference data

In [helpers.jl](helpers.jl), from the scan of Martin & Moyce (1952), *Phil. Trans. R. Soc. A* 244,
312–324, at [math.ntu.edu.tw](https://www.math.ntu.edu.tw/~shyue/orch08/benchmarks/lowmach/broken-dam/91519.pdf):

| Table | Gives |
|---|---|
| 2 (p. 317) | Z against T, the mean of the records of the a = 2¼ in column, Z = 1.11 to 4.11 (the tank here ends at Z = 5) |
| 6 (p. 320) | H against τ, the mean of the records of the same column, H = 0.94 to 0.39 (τ ≤ 2.45) |

Their times are uncertain at the start. The column was held by a waxed paper diaphragm, stuck with
beeswax to a metal strip through which a heavy current freed it, and "it was not found possible,
during the experiments, to record the exact time of beginning of motion" (p. 314). In Table 6,
τ = 0 is when the current was applied, and this column's motion began at or before τ = 0.16. In
Table 2 every record's time is normalized to the same value at a finite spread, T = 1.19 at
Z = 1.44, a time "of the order of magnitude of that which elapsed between application of the
heating current and attainment of the degree of spread in question".

## Results

The time T at which the front reached each of Martin & Moyce's positions Z, on 80 × 40, 160 × 80
and 320 × 160 cells (164, 327 and 654 steps):

| Z | T, M&M | 80 × 40 | 160 × 80 | 320 × 160 |
|---|---|---|---|---|
| 1.11 | 0.41 | 0.444 | 0.418 | 0.413 |
| 1.22 | 0.84 | 0.633 | 0.611 | 0.612 |
| 1.44 | 1.19 | 0.916 | 0.914 | 0.921 |
| 1.67 | 1.43 | 1.163 | 1.179 | 1.188 |
| 1.89 | 1.63 | 1.382 | 1.407 | 1.414 |
| 2.11 | 1.83 | 1.590 | 1.618 | 1.623 |
| 2.33 | 1.98 | 1.788 | 1.815 | 1.817 |
| 2.56 | 2.20 | 1.986 | 2.011 | 2.010 |
| 2.78 | 2.32 | 2.168 | 2.189 | 2.185 |
| 3.00 | 2.51 | 2.342 | 2.361 | 2.353 |
| 3.22 | 2.65 | 2.510 | 2.526 | 2.516 |
| 3.44 | 2.83 | 2.674 | 2.687 | 2.675 |
| 3.67 | 2.97 | 2.841 | 2.851 | 2.836 |
| 3.89 | 3.11 | 2.997 | 3.004 | 2.986 |
| 4.11 | 3.33 | 3.150 | 3.155 | 3.135 |

and the residual column's height at each of their times τ:

| τ | H, M&M | 80 × 40 | 160 × 80 | 320 × 160 |
|---|---|---|---|---|
| 0.56 | 0.94 | 0.933 | 0.933 | 0.934 |
| 0.77 | 0.89 | 0.878 | 0.878 | 0.879 |
| 0.93 | 0.83 | 0.828 | 0.829 | 0.829 |
| 1.08 | 0.78 | 0.778 | 0.779 | 0.780 |
| 1.28 | 0.72 | 0.711 | 0.711 | 0.713 |
| 1.46 | 0.67 | 0.653 | 0.653 | 0.655 |
| 1.66 | 0.61 | 0.592 | 0.592 | 0.595 |
| 1.84 | 0.56 | 0.541 | 0.541 | 0.545 |
| 2.00 | 0.50 | 0.498 | 0.499 | 0.503 |
| 2.21 | 0.44 | 0.445 | 0.447 | 0.453 |
| 2.45 | 0.39 | 0.391 | 0.393 | 0.401 |

The grids agree to within 0.028 in T and 0.008 in H. The residual column follows Martin & Moyce's
to within 0.019 at every time they give, on every grid, with τ = 0 at the release: the time their
current was applied. The front reaches each position from Z = 1.22 on earlier than theirs, by 0.27
to 0.28 in T at Z = 1.44, where their records were normalized, and by 0.11 to 0.21 from Z = 2.33
on: it gains early and runs a little slower later (from Z = 1.44 to 3.89 it takes 2.09 in T on
160 × 80 cells and 2.07 on 320 × 160, theirs 1.92). Where their records' common time at Z = 1.44
lies after the motion began is not known; by Table 6 the motion began up to 0.23 in T after the
current was applied, an uncertainty of the size of the gap at the start. The water's volume is kept
to rounding error.

## As a conservative level set

With `DamBreak(level_set = true)` the water is fluid 1 of a conservative level set instead
(`ConservativeLevelSet`, Olsson & Kreiss 2005): ψ = ½(1 + tanh(d/(2ε))) of the signed distance d
from the column's free sides, with ε = h, carried in flux form and reinitialized after each
half-step, the density linear in ψ and the viscosity harmonic, the surface tension σκ∇ψ
([src/mac/level_set.jl](../../src/mac/level_set.jl)). The front and the column are h Σ ψ along the
same rows and columns of cells, in the same runs:

| Z | T, M&M | 80 × 40 | 160 × 80 | 320 × 160 |
|---|---|---|---|---|
| 1.11 | 0.41 | 0.482 | 0.441 | 0.419 |
| 1.22 | 0.84 | 0.686 | 0.634 | 0.611 |
| 1.44 | 1.19 | 0.981 | 0.924 | 0.908 |
| 1.67 | 1.43 | 1.230 | 1.175 | 1.167 |
| 1.89 | 1.63 | 1.441 | 1.391 | 1.389 |
| 2.11 | 1.83 | 1.637 | 1.592 | 1.594 |
| 2.33 | 1.98 | 1.821 | 1.782 | 1.787 |
| 2.56 | 2.20 | 2.006 | 1.970 | 1.977 |
| 2.78 | 2.32 | 2.176 | 2.144 | 2.152 |
| 3.00 | 2.51 | 2.341 | 2.311 | 2.320 |
| 3.22 | 2.65 | 2.502 | 2.474 | 2.483 |
| 3.44 | 2.83 | 2.660 | 2.632 | 2.642 |
| 3.67 | 2.97 | 2.822 | 2.793 | 2.804 |
| 3.89 | 3.11 | 2.975 | 2.944 | 2.956 |
| 4.11 | 3.33 | 3.126 | 3.092 | 3.104 |

| τ | H, M&M | 80 × 40 | 160 × 80 | 320 × 160 |
|---|---|---|---|---|
| 0.56 | 0.94 | 0.934 | 0.933 | 0.933 |
| 0.77 | 0.89 | 0.879 | 0.878 | 0.878 |
| 0.93 | 0.83 | 0.829 | 0.828 | 0.829 |
| 1.08 | 0.78 | 0.779 | 0.778 | 0.779 |
| 1.28 | 0.72 | 0.711 | 0.711 | 0.712 |
| 1.46 | 0.67 | 0.652 | 0.653 | 0.654 |
| 1.66 | 0.61 | 0.592 | 0.592 | 0.595 |
| 1.84 | 0.56 | 0.541 | 0.542 | 0.545 |
| 2.00 | 0.50 | 0.499 | 0.499 | 0.504 |
| 2.21 | 0.44 | 0.448 | 0.448 | 0.454 |
| 2.45 | 0.39 | 0.395 | 0.395 | 0.402 |

The residual column follows Martin & Moyce's to within 0.019 at every time they give, on every
grid, as the volume fraction's does. On 320 × 160 cells the front runs a little ahead of the
volume fraction's, reaching each position from Z = 1.44 on earlier by 0.01 to 0.03 in T. Against
Martin & Moyce's it reaches Z = 1.11 late, by 0.07, 0.03 and 0.01 in T on the three grids, and each
position from Z = 1.22 on early, by 0.21 to 0.28 at Z = 1.44 and by 0.13 to 0.24 from Z = 2.33 on.
The grids agree to within 0.075 in T, the two finer to within 0.023, and to within 0.007 in H. The
water's volume is kept to rounding error.

## Running it

```bash
julia --project=examples -e 'using Pkg; Pkg.instantiate()'    # once
julia --project=examples examples/dam_break/dam_break.jl       # 80 × 40 to 320 × 160 (about 8 minutes)
julia --project=examples examples/dam_break/dam_break.jl 80    # 80 × 40 and 160 × 80 (about 2 minutes)
```

dam_break.jl prints each grid's times and heights against Martin & Moyce's, with a volume fraction
and with a level set, and plots the front and the residual column against Martin & Moyce's in
`results/dam_break.png`, the level set's dashed.

## CI check

[test.jl](test.jl) runs with the test suite:

- the problem: its tank, gravity, the fluids' densities, viscosities and surface tension in the
  units of a and √(a/g), and the column; the helpers' interpolation;
- the collapse on 80 × 40 cells to t = 2.5 (a few seconds): the water's volume kept to rounding
  error, the residual column within 0.025 of Martin & Moyce's height at each of their times
  (observed within 0.019), and the front reaching each of their positions from Z = 1.22 on earlier
  by 0.1 to 0.3 in T (observed 0.11 to 0.27);
- the same with a level set: the water's volume kept to rounding error, the residual column within
  0.025 of Martin & Moyce's (observed within 0.019) and the front earlier from Z = 1.22 on by 0.1 to
  0.3 in T (observed 0.135 to 0.209).
