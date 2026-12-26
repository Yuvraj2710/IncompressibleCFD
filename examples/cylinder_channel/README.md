# Cylinder in a channel

Schäfer & Turek's (1996) benchmark of flow past a cylinder in a channel, as the FEATFLOW pages pose
it, the cylinder an immersed body: `CylinderInChannel(case = 1, 2 or 3)`. The channel
[0, 2.2] × [0, 0.41] lies between walls at rest, the cylinder, of diameter D = 0.1, at (0.2, 0.2),
a little below the centreline. The fluid, of kinematic viscosity 10⁻³ and density 1, enters through
x = 0 with the parabola u = 4U y(0.41 − y)/0.41², v = 0, and leaves through an outflow at x = 2.2.
Re = ŪD/ν, Ū = 2U/3 being the mean inflow velocity.

| Case | U | Re | the flow |
|---|---|---|---|
| 1 (2D-1) | 0.3 | 20 | steady |
| 2 (2D-2) | 1.5 | 100 | periodic, vortices shed from either side in turn |
| 3 (2D-3) | 1.5 sin(πt/8) over 0 ≤ t ≤ 8 | rising to 100 at t = 4 and back to 0 | from rest |

The runs go with RK3-CN at its default step, on MAC2's uniform cells, D/h = 20, 40 and 80 across
the cylinder (440 × 82, 880 × 164 and 1760 × 328 cells): case 1 to its steady state (tol = 1e-8),
case 2 from rest to t = 12, its cycles settled (on D/h = 40 their extremes change by less than
1e-4 after t = 8), and case 3 over [0, 8]. The default step is a Courant number of 1.3 for the
velocity 1.5U, about 1.2 for the largest velocity in cases 2 and 3; a quarter of it changes case 2
on D/h = 20 in the fourth digit.

The benchmark's quantities:

- the drag and lift coefficients C_D = 2F_x/(Ū²D) and C_L = 2F_y/(Ū²D) of the force F of the fluid
  on the cylinder (`body_force`), with Ū = 0.2 in case 1 and Ū = 1 in cases 2 and 3 (case 3's at
  its peak);
- the pressure difference Δp = p(0.15, 0.2) − p(0.25, 0.2) between the cylinder's front and back,
  each extrapolated along the grid line y = 0.2 by the parabola through the three nearest cells of
  the fluid, each the mean of the two rows on either side of the line (the cells inside the
  cylinder's forcing points hold its own pressure: [src/mac/bodies.jl](../../src/mac/bodies.jl));
- in case 2, over its last cycle, from one minimum of C_L to the next, the extremes of C_D and C_L
  and the Strouhal number St = D f/Ū; in case 3, the maxima of C_D and C_L and when they occur, and
  Δp at t = 8.

## Reference data

| Source | Gives |
|---|---|
| FEATFLOW's benchmark pages, [2D-1](https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/flow/dfg_benchmark1_re20.html), [2D-2](https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/flow/dfg_benchmark2_re100.html) and [2D-3](https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/flow/dfg_benchmark3_re100.html) | case 1: C_D = 5.57953523384, C_L = 0.010618948146 and Δp = 0.11752016697, Nabh's high-order spectral solution; case 2: on the finest of their grids (level 6) with the step 1/200, C_D from 3.1569 to 3.2200, C_L from −1.0206 to 0.9859 and St = 0.30188 (the page gives no Δp); case 3: on level 6 with the step 1/1600, C_D,max = 2.9437637214 at t = 3.9365625, C_L,max = 0.47748781595 at t = 5.6928125 and Δp(8) = −0.11154138872 |

Case 3's page prints Δp(8) as 0.11154138872, without its sign. FEATFLOW's time series of the two
pressures on level 6 (`pressure_q2_cn_lv1-6_dt4.zip`, linked from the page) end at t = 7.9996875
with p(0.15, 0.2) = −0.43873 and p(0.25, 0.2) = −0.32719, a difference of −0.11154. The values are
in helpers.jl.

## Results

**Case 1** (Re = 20, steady), against the reference:

| D/h | steps | C_D | | C_L | | Δp | |
|---|---|---|---|---|---|---|---|
| 20 | 1933 | 5.65701 | +1.39% | 0.01280 | +20.5% | 0.11826 | +0.63% |
| 40 | 3866 | 5.60600 | +0.47% | 0.01079 | +1.6% | 0.11816 | +0.54% |
| 80 | 7731 | 5.58597 | +0.12% | 0.01073 | +1.1% | 0.11779 | +0.23% |
| reference | | 5.57953 | | 0.010619 | | 0.11752 | |

The drag converges at close to second order (its error 1.39%, 0.47% and 0.12%, orders 1.55 and
2.04). The lift, about 500 times smaller, is within 1.6% from D/h = 40 on. Δp converges more slowly
and less regularly, as the pressure next to an immersed body converges at orders below 1 (on an
exact flow around a cylinder, [studies/turning_cylinder.jl](../../studies/turning_cylinder.jl)).

**Case 2** (Re = 100, periodic), over the last cycle:

| D/h | C_D min | C_D max | C_L min | C_L max | St |
|---|---|---|---|---|---|
| 20 | 3.1254 | 3.1554 | −0.6770 | 0.6458 | 0.30311 |
| 40 | 3.1688 | 3.2253 | −0.9342 | 0.9004 | 0.30210 |
| 80 | 3.1662 | 3.2270 | −0.9975 | 0.9629 | 0.30185 |
| level 6 | 3.1569 | 3.2200 | −1.0206 | 0.9859 | 0.30188 |

On D/h = 80 the Strouhal number is within 0.01% of FEATFLOW's, the drag's extremes within 0.3%
(its mean 0.26% high, its swing 3.7% smaller) and the lift's within 2.3%. The lift's swing converges
at about second order, its maximum 34.5%, 8.7% and 2.3% below FEATFLOW's on the three grids.

**Case 3** (the inflow rising and falling over [0, 8]):

| D/h | C_D,max | t | C_L,max | t | Δp(8) |
|---|---|---|---|---|---|
| 20 | 2.9727 | 3.9271 | 0.2630 | 6.2345 | −0.1089 |
| 40 | 2.9695 | 3.9337 | 0.4244 | 5.7107 | −0.1128 |
| 80 | 2.9569 | 3.9356 | 0.4624 | 5.6981 | −0.1122 |
| level 6 | 2.9438 | 3.9366 | 0.4775 | 5.6928 | −0.1115 |

On D/h = 80 the drag's maximum is within 0.44% of FEATFLOW's and comes 0.0010 earlier, the lift's
maximum is 3.2% below theirs and 0.0053 later, and Δp(8) is within 0.6%. The lift's maximum comes
after the inflow's, as the vortices shed from the cylinder grow while the inflow slows; on D/h = 20
they grow more slowly, and the lift's largest swing, 45% low, is the next one, at t = 6.23. The
times of the maxima converge at an order of about 1.7: the drag's 0.0095, 0.0029 and 0.0010 early,
the lift's 0.0179 and 0.0053 late on D/h = 40 and 80.

## Running

```bash
julia --project=examples examples/cylinder_channel/cylinder_channel.jl       # the three cases on D/h = 20, 40 and 80
julia --project=examples examples/cylinder_channel/cylinder_channel.jl 40    # on D/h = 20 and 40 only
```

The study prints the quantities in the tables above, the step counts aside, and plots case 3's C_D,
C_L and Δp against time, with FEATFLOW's maxima and Δp(8), in `results/cylinder_channel.png`. The CI check, test.jl, tests the
helpers on known fields and runs case 1 on D/h = 20.
