# Turbulent channel

Fully developed turbulent flow between two parallel walls with the standard k-ε model and wall
functions (Launder & Spalding 1974), at Re_τ ≈ 1000, 2000 and 5200. The results are compared with
Lee & Moser's (2015) DNS, the log law and Dean's (1978) skin-friction correlation.

`TurbulentChannel(Re_τ = ...)` puts the walls at y = 0 and y = 2, so the half height is δ = 1. The
flow is periodic along x over a length of 1. A body force f = (1, 0) stands for the mean pressure
gradient, so in the steady state the wall's shear stress is u_τ² = 1. Lengths are therefore in δ,
velocities in the friction velocity u_τ, and ν = 1/Re_τ. The flow is uniform along x, so 4 cells
along it are enough. It starts from the 1/7 power law, with k and ε at the model's defaults.

The wall functions need the centres of the cells next to the walls in the log layer. On 4 × Ny
cells, each 2/Ny high, those centres lie at y⁺_p = Re_τ/Ny.

## Reference data

| File | Contents | Source |
|---|---|---|
| [data/lee_moser_retau1000.csv](data/lee_moser_retau1000.csv) | U⁺ at Re_τ = 1000.512, 22 points from y⁺ = 1 to the centreline | Lee & Moser (2015), *J. Fluid Mech.* 774, 395–415: `LM_Channel_1000_mean_prof.dat` at [turbulence.oden.utexas.edu](https://turbulence.oden.utexas.edu) |
| [data/lee_moser_retau2000.csv](data/lee_moser_retau2000.csv) | U⁺ at Re_τ = 1994.756, 26 points | Lee & Moser (2015), `LM_Channel_2000_mean_prof.dat` |
| [data/lee_moser_retau5200.csv](data/lee_moser_retau5200.csv) | U⁺ at Re_τ = 5185.897, 34 points | Lee & Moser (2015), `LM_Channel_5200_mean_prof.dat` |

The points are DNS points, as given, nearest to a chosen set of y⁺ values. Between them,
[helpers.jl](helpers.jl) interpolates linearly in ln y⁺. The DNS bulk velocities U_b⁺ = U_b/u_τ
are 19.990, 21.796 and 24.104 (1/u_τ in their units, where U_b = 1). Dean's correlation,
C_f = 0.073 Re_m^(−1/4) with Re_m = 2U_b δ/ν, gives U_b⁺ = (2/0.073)^(4/7) (2Re_τ)^(1/7) in wall
units: 19.641, 21.675 and 24.845. That is 1.7% and 0.6% below the DNS at the two lower Re_τ, and
3.1% above it at the highest.

## Results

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

## Running it

```bash
julia --project=examples -e 'using Pkg; Pkg.instantiate()'           # once
julia --project=examples examples/turbulent_channel/channel.jl       # about 2 minutes
```

The script prints the table above and writes `results/turbulent_channel.png`: the profiles at
y⁺_p = 50 against the DNS and the log law. Re_τ = 5200 at y⁺_p = 30 takes over a minute of the
total: the channel takes about 200 time units δ/u_τ to settle, and the default step shrinks with
the cells, so 172 cells across need 185,000 steps. k and ε take up to 6 substeps per step, as
their diffusion is explicit.

## CI check

[test.jl](test.jl) runs with the test suite:

- the reference tables are complete (at least 20 points each, from the viscous sublayer, where
  U⁺ = y⁺, to the centreline). The helpers give known answers: the interpolation is exact along a
  log law, and Dean's U_b⁺ satisfies his correlation;
- Re_τ = 1000 on 4 × 20 cells, y⁺_p = 50, in a few seconds. The run converges to 1e-8 and is
  divergence-free, τ_w = 1 on both walls to 1e-6, and the profile is symmetric. U_b⁺ is 2% to 3.5%
  above the DNS's and 3% to 6% above Dean's. Over the cells from the wall to the centreline, the
  profile is within 3.2% of the DNS. The first cell's u⁺ is within 1% of the log law and its k
  within 2% of u_τ²/√Cμ, and k and ε are positive.
