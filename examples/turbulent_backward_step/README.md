# Turbulent backward-facing step

Driver & Seegmiller's (1985) backward-facing step, a validation case of NASA's
[Turbulence Modeling Resource](https://turbmodels.larc.nasa.gov/backstep_val.html) (TMR): a
turbulent boundary layer separates at a step of height H, and the shear layer it becomes reattaches
to the wall behind the step at x/H = 6.26 ± 0.10. Here with the standard k-ε model and wall
functions, which places the reattachment too close to the step, as the model is known to.

`TurbulentBackwardStep()` sets the flow up, in lengths of H and velocities of the inflow's. The
channel is 8 high over the step and 9 behind it, as TMR poses it. The fluid enters it 100 ahead of
the step at the uniform velocity 1, with turbulence of intensity 1% and viscosity ratio
ν_t/ν = 10, and leaves through an outflow 50 behind the step. The channel's walls start at the
inflow, and its floor ahead of the step is a solid block, [0, 100] × [0, 1]. Re = 34,300 on the
inflow's velocity. The experiment's boundary layer has Re_θ ≈ 5000 at x/H = −4, where its
reference velocity U_ref is taken on the centreline. The channel's length is chosen for its
boundary layers to grow to that Re_θ there, and they make U_ref 5% faster than the inflow, so that
Re_H = U_ref H/ν is the experiment's 36,000.

## Reference data

| File | Contents | Source |
|---|---|---|
| [data/driver_seegmiller_profiles.csv](data/driver_seegmiller_profiles.csv) | u/U_ref and u'v'/U_ref² at x/H = −4 (17 points), 1, 4, 6 and 10 (28 points each) | Driver & Seegmiller (1985), *AIAA J.* 23, 163–171, as TMR's `profiles.exp.dat` gives them |
| [data/driver_seegmiller_cf.csv](data/driver_seegmiller_cf.csv) | C_f = τ_w/(U_ref²/2) on the lower wall with its uncertainty, 20 points from x/H = −4 to 36 | TMR's `cf.exp.dat` |

The reattachment, x/H = 6.26 ± 0.10, is where the measured skin friction vanishes (TMR). x is
measured from the step and y from the wall behind it, so the floor ahead of the step is at y/H = 1.

## Grids

MAC2 with van Leer's limiter convecting the velocity (central differences leave wiggles in the
channel's core that never settle) and RK3, run to a residual of 1e-5. The grids come from
[helpers.jl](helpers.jl), each level halving the cells of the one before. Along x the cells are
0.1/2^level wide either side of the step and grow by a factor of 1.06^(1/2^level) a cell toward the
inflow, up to 4/2^level wide, and toward the outflow, up to 2/2^level. Along y, 10·2^level cells
lie below the step's top and twice as many above it, clustered toward the walls and toward both
sides of y = 1, where the cells are 0.1/2^level high too.

## Results

| Level | Cells | y⁺ at x/H = −4 | Re_θ | C_f at x/H = −4 | Re_H | x_r | against the measured |
|---|---|---|---|---|---|---|---|
| 0 | 134 × 30 | 70.0 | 4931 | 3.02e-3 | 36,010 | 4.880 | −22.0% |
| 1 | 266 × 60 | 34.8 | 4969 | 2.99e-3 | 36,032 | 5.272 | −15.8% |
| 2 | 528 × 120 | 17.4 | 4933 | 2.98e-3 | 36,024 | 5.417 | −13.5% |
| Driver & Seegmiller | | | ≈ 5000 | 2.88e-3 | 36,000 | 6.26 ± 0.10 | |

y⁺ is that of the centres of the first cells over the channel's floor (the step's top), from the
wall's shear stress. The largest deviation of u/U_ref from each measured profile:

| Level | x/H = −4 | 1 | 4 | 6 | 10 |
|---|---|---|---|---|---|
| 0 | 0.042 | 0.137 | 0.111 | 0.039 | 0.060 |
| 1 | 0.039 | 0.095 | 0.076 | 0.056 | 0.058 |
| 2 | 0.038 | 0.104 | 0.072 | 0.065 | 0.057 |

The boundary layer ahead of the step is the experiment's: Re_θ = 4930 to 4970 against about 5000,
C_f 3% to 5% above the measured 2.88e-3, within its uncertainty of 7%, and the velocity profile at
x/H = −4 within 0.042 of the measured.

The reattachment falls short of the measured on every grid, by 13.5% on the finest, where the
model's shear layer also carries more shear stress than the measured one from x/H = 4 on. The peak
of −u'v'/U_ref² across it on level 2:

| x/H | k-ε (at y/H) | measured (at y/H) | difference |
|---|---|---|---|
| 1 | 0.00617 (0.99) | 0.00705 (0.90) | −12% |
| 4 | 0.01285 (0.66) | 0.01202 (0.40) | +7% |
| 6 | 0.01076 (0.61) | 0.00824 (0.50) | +31% |
| 10 | 0.00570 (0.69) | 0.00461 (0.60) | +24% |

The model's −u'v' is ν_t ∂u/∂y. At x/H = 1, where the shear layer is a few cells thick, its peak
changes with the grid, from 12% above the measured on level 0 to 12% below on level 2. Behind the
step the skin friction reverses a little more strongly than the measured, its least −1.14e-3
against −1.02e-3, and nearer the step, at x/H = 3.16 instead of 3.80; past the reattachment it
recovers faster: 33% above the measured at x/H = 10, 10% at 20 and 8% at 30.

The reattachment moves with the grid, by 0.392 from level 0 to 1 and 0.145 from 1 to 2, and what
moves it is the height of the cells either side of the step's top, y = 1. Ahead of the step those
are the first cells over the floor, at whose y⁺ the wall functions take the log law, and behind it
they hold the shear layer as it starts. Grids that change one thing at a time
(`driver_seegmiller.jl grids`):

| Along x | Along y | x_r |
|---|---|---|
| level 0 | level 0: cells 0.1 high at y = 0 and 9 and either side of y = 1 | 4.880 |
| level 1 | level 0 | 4.880 |
| level 0 | level 1: those cells 0.05 high | 5.267 |
| level 1 | level 1 | 5.272 |
| level 2 | level 1 | 5.269 |
| level 1 | level 2's counts, cells 0.05 high at y = 0 and 9 and either side of y = 1 | 5.310 |
| level 1 | level 1's counts, cells 0.025 high at y = 0 and 9 | 5.237 |
| level 1 | level 1's counts, cells 0.025 high either side of y = 1 | 5.429 |
| level 1 | level 1's counts, cells 0.025 high at y = 0 and 9 and either side of y = 1 | 5.394 |
| level 1 | level 2: cells 0.025 high at y = 0 and 9 and either side of y = 1 | 5.416 |
| level 2 | level 2 | 5.417 |

Refining along x moves x_r by 0.005 at most, doubling the cells between those at the walls and at
y = 1 by 0.038 and 0.022, and the cells at the floor and the ceiling by 0.035, the other way. The
cells at y = 1 alone move it as far as the whole of the next level's refinement does.

## The other models

`TurbulentBackwardStep(model = ...)` also takes the k-ω models with their wall treatment and
Spalart–Allmaras, with k and ν̃ zero on the floor and the ceiling, but they are not run here: on
MAC2 they would take millions of steps. They resolve the viscous sublayer, so the cells at the
walls must be about 1.4e-3 high, which puts their centres at y⁺ ≈ 1 on the floor ahead of the
step. The cells either side of y = 1 run the channel's length, and behind the step they hold the
shear layer, where the k-ε model's ν_t/ν is 181 to 462 (level 0, 0.9 < y < 1.1, x/H = 0 to 30).
With blocks MAC2 takes the viscous terms explicitly (it refuses RK3CN), and RK3 is stable for
steps up to 2.51Δy²/(4(ν + ν_t)): 9e-5 to 2.3e-4 in those cells. The k-ε runs average steps of
0.02 (10,961 to reach t = 219 at level 0), so a run would take over two million. SST on 134 × 180
cells diverged with steps of 2e-3. With steps of 5e-4 it took 18 ms a step for the first 5,000
(t = 2.5), then slowed and had not reached 10,000 after 15 minutes. Taking the viscous terms
implicitly beside the blocks would lift the limit.

## Running it

```bash
julia --project=examples -e 'using Pkg; Pkg.instantiate()'                                 # once
julia --project=examples examples/turbulent_backward_step/driver_seegmiller.jl             # levels 0 to 2 (about 25 minutes)
julia --project=examples examples/turbulent_backward_step/driver_seegmiller.jl grids       # the grids of the last table (about 35 minutes)
```

The script prints the levels' table with each profile's largest deviation, then level 2's peaks of
−u'v' and its skin friction behind the step, and plots that grid's profiles of u and −u'v' and its
skin friction with the measurements in `results/turbulent_backward_step.png`. Given a level, it
stops there: `driver_seegmiller.jl 0` takes 15 s.

## CI check

[test.jl](test.jl) runs with the test suite:

- the measurements are complete and consistent (the five stations, the core at U_ref ahead of the
  step, the flow reversed near the wall in the recirculation), the grids put the step's face and
  its top on grid lines with even cell counts, a level halves the cells of the one before, and the
  scores of a uniform flow are known;
- level 0 (134 × 30 cells, about 15 s): steady and divergence-free; Re_θ within 3% of 5000 and Re_H
  within 0.5% of 36,000; the reattachment between 4.6 and 5.2 (observed 4.88); the skin friction at
  every node of the floor ahead of the step and of the wall behind it, positive ahead and reversed
  behind, and within 10% of the measured at x/H = −4; the profiles at x/H = −4 and 10 within 0.05
  and 0.1 of the measured; and the peaks of −u'v' across the shear layer behind the step above the
  measured, by less than 30% (observed 10% to 18%).
