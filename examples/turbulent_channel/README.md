# Turbulent channel

Fully developed turbulent flow between two parallel walls, with two kinds of k-ε model:

- the standard model with wall functions (Launder & Spalding 1974), at Re_τ ≈ 1000, 2000 and
  5200, against Lee & Moser's (2015) DNS, the log law and Dean's (1978) skin-friction correlation;
- the low-Reynolds-number models of Launder & Sharma (1974) and Chien (1982), which resolve the
  viscous sublayer, at Re_τ ≈ 180 to 590, against the DNS of Moser, Kim & Mansour (1999) and Lee &
  Moser (2015).

`TurbulentChannel(Re_τ = ...)` puts the walls at y = 0 and y = 2, so the half height is δ = 1. The
flow is periodic along x, over a length of 1 by default. A body force f = (1, 0) stands for the
mean pressure gradient, so in the steady state the wall's shear stress is u_τ² = 1. Lengths are
therefore in δ, velocities in the friction velocity u_τ, and ν = 1/Re_τ. The flow is uniform along
x, so 4 cells along it are enough. It starts from the 1/7 power law, with k and ε at the model's
defaults.

## Reference data

| File | Contents | Source |
|---|---|---|
| [data/lee_moser_retau1000.csv](data/lee_moser_retau1000.csv) | U⁺ at Re_τ = 1000.512, 22 points from y⁺ = 1 to the centreline | Lee & Moser (2015), *J. Fluid Mech.* 774, 395–415: `LM_Channel_1000_mean_prof.dat` at [turbulence.oden.utexas.edu](https://turbulence.oden.utexas.edu) |
| [data/lee_moser_retau2000.csv](data/lee_moser_retau2000.csv) | U⁺ at Re_τ = 1994.756, 26 points | Lee & Moser (2015), `LM_Channel_2000_mean_prof.dat` |
| [data/lee_moser_retau5200.csv](data/lee_moser_retau5200.csv) | U⁺ at Re_τ = 5185.897, 34 points | Lee & Moser (2015), `LM_Channel_5200_mean_prof.dat` |
| [data/moser_kim_mansour_retau180.csv](data/moser_kim_mansour_retau180.csv) | U⁺ and k⁺ at Re_τ = 178.12, 24 points from y⁺ = 0.48 to the centreline | Moser, Kim & Mansour (1999), *Phys. Fluids* 11, 943–945: `chan180.means` and `chan180.reystress` at [turbulence.oden.utexas.edu](https://turbulence.oden.utexas.edu) |
| [data/moser_kim_mansour_retau395.csv](data/moser_kim_mansour_retau395.csv) | U⁺ and k⁺ at Re_τ = 392.24, 28 points | Moser, Kim & Mansour (1999), `chan395.means` and `chan395.reystress` |
| [data/lee_moser_retau550.csv](data/lee_moser_retau550.csv) | U⁺ and k⁺ at Re_τ = 543.496, 31 points | Lee & Moser (2015), `LM_Channel_0550_mean_prof.dat` and `LM_Channel_0550_vel_fluc_prof.dat` |
| [data/moser_kim_mansour_retau590.csv](data/moser_kim_mansour_retau590.csv) | U⁺ and k⁺ at Re_τ = 587.19, 29 points | Moser, Kim & Mansour (1999), `chan590.means` and `chan590.reystress` |

The points are DNS points, as given, nearest to a chosen set of y⁺ values: for the low-Re_τ runs,
ten per decade from y⁺ = 0.5, with the centreline. Between them, [helpers.jl](helpers.jl)
interpolates linearly in ln y⁺. k⁺ is (R_uu + R_vv + R_ww)/2 from Moser, Kim & Mansour's Reynolds
stresses and Lee & Moser's own k. Lee & Moser's bulk velocities U_b⁺ = U_b/u_τ are 1/u_τ in their
units, where U_b = 1: 19.990, 21.796 and 24.104 at the three high Re_τ, and 18.399 at 543.5. Moser,
Kim & Mansour's come from the trapezoid rule over all the points of their mean profiles (65 at
Re_τ = 178, 129 at the others): 15.679, 17.545 and 18.654. Dean's correlation,
C_f = 0.073 Re_m^(−1/4) with Re_m = 2U_b δ/ν, gives U_b⁺ = (2/0.073)^(4/7) (2Re_τ)^(1/7) in wall
units: 19.641, 21.675 and 24.845 at the three high Re_τ. That is 1.7% and 0.6% below the DNS at the
two lower ones, and 3.1% above it at the highest.

## Wall functions

The wall functions need the centres of the cells next to the walls in the log layer. On 4 × Ny
cells, each 2/Ny high, those centres lie at y⁺_p = Re_τ/Ny.

MAC2 with RK3CN, run until the residuals of the velocity, k and ε fall below 1e-8. k and ε are
convected with van Leer's limiter, the default. The runs use 4 × Ny cells, with the first cells'
centres near y⁺ = 100, 50 and 30. The last column is the largest relative deviation of U⁺ from the
DNS, over the cells from the wall to the centreline.

| Re_τ | Ny | y⁺_p | U_b⁺ | against the DNS | against Dean | profile: max \|ΔU⁺\|/U⁺ |
|---|---|---|---|---|---|---|
| 1000.5 | 10 | 100.1 | 20.571 | +2.91% | +4.74% | 3.70% |
| 1000.5 | 20 | 50.0 | 20.546 | +2.78% | +4.61% | 2.80% |
| 1000.5 | 34 | 29.4 | 20.580 | +2.95% | +4.78% | 3.36% |
| 1994.8 | 20 | 99.7 | 22.224 | +1.96% | +2.53% | 2.80% |
| 1994.8 | 40 | 49.9 | 22.255 | +2.10% | +2.67% | 2.57% |
| 1994.8 | 66 | 30.2 | 22.284 | +2.24% | +2.81% | 3.03% |
| 5185.9 | 52 | 99.7 | 24.575 | +1.96% | −1.09% | 2.37% |
| 5185.9 | 104 | 49.9 | 24.598 | +2.05% | −0.99% | 2.56% |
| 5185.9 | 172 | 30.2 | 24.603 | +2.07% | −0.98% | 2.92% |

In every run the shear stress on both walls balances the driving force, τ_w = 1. What the runs
test is therefore the bulk velocity at a given u_τ, which is the skin friction:
C_f = 2/U_b⁺².

- **The grid next to the wall barely matters.** Moving y⁺_p from 100 to 30 changes U_b⁺ by at most
  0.27%. That insensitivity is what wall functions are for.
- **The first cells sit on the log law.** Their u⁺ is within 0.2% to 1.6% of ln(E y⁺)/κ with
  κ = 0.41 and E = 9.8. Their k is within 1.4% of u_τ²/√Cμ, the equilibrium value, except at
  Re_τ = 1000 with y⁺_p = 100, where it is 3.6% low.
- **That log law lies above the DNS.** Between y⁺ = 30 and 100 the DNS profile is 0.27 to 0.46 below
  ln(E y⁺)/κ. So the whole profile is 0.06 to 0.67 above the DNS, and U_b⁺ is 2.0% to 2.9% high,
  which makes C_f 4% to 6% low. The largest deviation is in the first cell when y⁺_p = 30 or 100. At
  y⁺_p = 30 the DNS is still curving into the log law there. At y⁺_p = 50 the largest deviation lies
  further out, at y⁺ = 350 to 2000.
- **Against Dean**, U_b⁺ goes from 4.6% above to 1.0% below as Re_τ rises. This follows the
  correlation's own departure from the DNS, given above.

## Low-Reynolds-number models

`LaunderSharmaKEpsilon()` and `ChienKEpsilon()` resolve the viscous sublayer, so the cells next to
the walls must be fine: the runs cluster 4 × Ny cells at the walls with `ClusteredSpacing(2.5)`
along y, which puts the first centres at y⁺_1 ≈ 0.067 Re_τ/Ny. Each runs at the DNS's own Re_τ on
Ny = 64, 128 and 256 cells, with RK3CN until the residuals fall below 1e-8. The channel is 4 long
and the step dt = 0.05: the flow is uniform along x, so the length only sets the step that
convection along it allows (the default step would follow the smallest cells).

The bulk velocity on the three grids:

| Re_τ | Model | Ny = 64 | 128 | 256 | DNS | 256 against the DNS |
|---|---|---|---|---|---|---|
| 178.12 | Chien | 16.236 | 16.318 | 16.338 | 15.679 | +4.21% |
| | Launder–Sharma | 16.208 | 16.701 | 16.842 | | +7.42% |
| 392.24 | Chien | 18.126 | 18.257 | 18.290 | 17.545 | +4.25% |
| | Launder–Sharma | 17.678 | 18.467 | 18.707 | | +6.62% |
| 543.50 | Chien | 18.833 | 19.006 | 19.047 | 18.399 | +3.52% |
| | Launder–Sharma | 18.130 | 19.131 | 19.447 | | +5.69% |
| 587.19 | Chien | 18.995 | 19.181 | 19.224 | 18.654 | +3.06% |
| | Launder–Sharma | 18.227 | 19.280 | 19.619 | | +5.18% |

y⁺_1 is 0.20 to 0.67 on 64 cells, 0.10 to 0.32 on 128 and 0.05 to 0.16 on 256. On 256 cells, the
centreline velocity U_c⁺ (from the even parabola through the two cells nearest the centreline), the
largest relative deviation of U⁺ from the DNS at its points from the wall to the centreline, and the
peak of k⁺ with its height:

| Re_τ | Model | U_c⁺ | DNS | max \|ΔU⁺\|/U⁺ | k⁺ peak | at y⁺ | DNS |
|---|---|---|---|---|---|---|---|
| 178.12 | Chien | 19.118 | 18.301 | 5.78% | 3.921 | 20.8 | 4.105 at 15.3 |
| | Launder–Sharma | 19.776 | | 8.42% | 2.842 | 21.7 | |
| 392.24 | Chien | 20.722 | 20.133 | 6.29% | 4.383 | 22.9 | 4.559 at 15.5 |
| | Launder–Sharma | 21.250 | | 7.99% | 3.098 | 24.0 | |
| 543.50 | Chien | 21.415 | 21.000 | 5.38% | 4.494 | 22.7 | 4.716 at 15.9 |
| | Launder–Sharma | 21.903 | | 7.02% | 3.162 | 25.0 | |
| 587.19 | Chien | 21.583 | 21.263 | 4.91% | 4.516 | 23.3 | 4.744 at 15.9 |
| | Launder–Sharma | 22.059 | | 6.49% | 3.175 | 24.5 | |

The DNS's U_c⁺ and peak of k⁺ are those of the tables' points: Lee & Moser's last point lies at
y/δ = 0.996, and over all the DNS's points the peaks of k⁺ are 0.2% higher at most, at y⁺ = 15.3,
16.9, 17.0 and 17.6.

- **Both models resolve the sublayer.** τ_w = 1 on both walls, as with wall functions. At the first
  cells u⁺ = y⁺ to 3e-9 on 64 cells at Re_τ = 178, and k vanishes at the wall as y². On 256 cells
  the profiles are within 0.11% of the DNS below y⁺ = 1, and within 0.44% (Chien) and 2.7%
  (Launder–Sharma) below y⁺ = 5.
- **Chien's model converges at second order.** From 128 to 256 cells its U_b⁺ changes by 0.12% to
  0.22%, a quarter of the change from 64 to 128. Launder and Sharma's needs finer cells: it
  changes by 0.8% to 1.8% from 128 to 256, a third of the change before. On 512 cells at
  Re_τ = 587 (y⁺_1 = 0.08) it reaches 19.711, 0.47% above the 256 cells' 19.619, and second-order
  extrapolation puts the grid-converged value at 19.74: there the table's value lies about 0.6%
  below it.
- **Both over-predict the bulk velocity**, and so under-predict the skin friction: Chien's model by
  3.1% to 4.3% (C_f 6% to 8% low), Launder and Sharma's by 5.2% to 7.4% (C_f 10% to 13% low), the
  less the higher Re_τ. The largest deviation of the profile lies in the outer layer, at
  y⁺ = 100 to 160, where Chien's U⁺ is 0.9 to 1.1 above the DNS's and Launder and Sharma's 1.2 to 1.5.
- **Chien's k⁺ peaks 3.9% to 4.8% below the DNS's, Launder and Sharma's 31% to 33% below.** Both
  peak further from the wall, at y⁺ = 21 to 25 against 15 to 18.
- **Launder and Sharma's model also has the laminar solution, k = 0.** Started from the default
  fields with dt = 0.2 on a channel 16 long (the same Courant number along it), its turbulence died
  away at Re_τ = 587 on 256 cells, and the flow went to the laminar channel's U_b⁺ = Re_τ/3. With
  dt = 0.05 it reached the turbulent solution at every Re_τ and on every grid here. Chien's model
  reached the same solution with either step.

## Running it

```bash
julia --project=examples -e 'using Pkg; Pkg.instantiate()'           # once
julia --project=examples examples/turbulent_channel/channel.jl       # wall functions (about 2 minutes)
julia --project=examples examples/turbulent_channel/low_re.jl        # the low-Reynolds-number models (about 4 minutes)
```

channel.jl prints the wall functions' table and writes `results/turbulent_channel.png`: the profiles
at y⁺_p = 50 against the DNS and the log law. Re_τ = 5200 at y⁺_p = 30 takes over a minute of the
total: the channel takes about 200 time units δ/u_τ to settle, and the default step shrinks with
the cells, so 172 cells across need 185,000 steps. k and ε take up to 6 substeps per step, as
their diffusion is explicit.

low_re.jl prints the low-Reynolds-number models' tables and writes
`results/turbulent_channel_low_re.png`: the profiles of U⁺ and k⁺ on 256 cells against the DNS.
Launder and Sharma's model takes most of the time: on 256 cells it takes 17,000 to 20,000 steps to
settle, Chien's under 4,000. The diffusion of k and ε̃ across y is implicit, so the fine cells at
the walls cost no extra substeps.

## CI check

[test.jl](test.jl) runs with the test suite:

- the reference tables are complete (at least 20 points each, from the viscous sublayer, where
  U⁺ = y⁺, to the centreline). The helpers give known answers: the interpolation is exact along a
  log law, and Dean's U_b⁺ satisfies his correlation;
- Re_τ = 1000 on 4 × 20 cells, y⁺_p = 50, in a few seconds. The run converges to 1e-8 and is
  divergence-free, τ_w = 1 on both walls to 1e-6, and the profile is symmetric. U_b⁺ is 2% to 3.5%
  above the DNS's and 3% to 6% above Dean's. Over the cells from the wall to the centreline, the
  profile is within 3.2% of the DNS. The first cell's u⁺ is within 1% of the log law and its k
  within 2% of u_τ²/√Cμ, and k and ε are positive;
- the low-Re_τ tables also carry k⁺, small at their first points and peaking between 4 and 5 at
  y⁺ = 12 to 20, and their points give the bulk velocity within 1%;
- Re_τ = 178 with each low-Reynolds-number model on 4 × 64 cells, y⁺_1 = 0.20, in a few seconds
  each. The runs converge to 1e-8 and are divergence-free, τ_w = 1 on both walls to 1e-6, and the
  profiles of u and k are symmetric. The first cell's u⁺ is y⁺ to 1e-6, and k grows from the first
  cell to the second as y², within 5%. U_b⁺ is 3% to 4% above the DNS's with Chien's model and 2.5%
  to 4% with Launder and Sharma's (3.55% and 3.37% observed), and the peaks of k⁺ lie between 3.85
  and 4.05 and between 2.8 and 2.95 (3.950 and 2.879).
