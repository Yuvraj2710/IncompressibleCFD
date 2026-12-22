# Turbulent natural convection in a tall cavity

Betts & Bokhari's experiment, case 79 of the ERCOFTAC classic database: air in a cavity 2.18 m
high, 76.2 mm wide and 0.52 m deep, between vertical plates held 19.6 K and 39.9 K apart, so that
Ra = 0.86 × 10⁶ and 1.43 × 10⁶ on the width. The core of the cavity is fully turbulent. The roof
and the floor conduct partially, and the flow is closely two-dimensional away from the front and
back walls and anti-symmetric across the cavity's diagonal (the database's description). Here with
the RANS models that resolve the viscous sublayer, the low-Reynolds-number k-ε models of Launder &
Sharma and Chien, Wilcox's k-ω, Menter's SST and Spalart–Allmaras, and the buoyancy's production
of turbulence.

`tall_cavity(case; model)` in [helpers.jl](helpers.jl) sets the flow up as
`DifferentiallyHeatedCavity(Ra = ..., Pr = 0.71, H = 2180/76.2, ends = :conducting)` with the
model. Its free-fall units are lengths of the width W, velocities of √(gβΔT W) and
θ = (T − T_m)/ΔT, with the hot plate at x = 0 (the database measures x from the cold plate). The
temperatures measured inside the roof and the floor, halfway through their 5 cm of rubber, fall
nearly linearly from the hot plate to the cold one (at mid-width they are θ = 0.03 and −0.04 at
the lower Rayleigh number), which `ends = :conducting` idealizes as θ = 1/2 − x on the roof and
the floor themselves. The temperature diffuses with
κ + ν_t/σ_t, σ_t = 0.9, and its stratification produces k at the rate G = ν_t B,
B = β g·∇T/σ_t, positive where hot fluid lies under cold. The k-ε models add C1 C3 (ε/k) G to ε's
equation, with C3 = tanh(|v|/|u|) for gravity along −y, and the k-ω models the term this makes of
ω's with ε = β*kω. Spalart–Allmaras has no buoyancy term.

## Reference data

The mean vertical velocity and temperature across the cavity's mid-depth at y/H = 0.05, 0.10, 0.30,
0.40, 0.50, 0.60, 0.70, 0.90 and 0.95, at 26 to 35 points (velocity, by LDA) and 44 to 51
(temperature, by thermocouples) from the cold plate to the hot one, for both Rayleigh numbers:
`mv_z0_<y/H>_<lo|hi>.dat` and `mt_z0_<y/H>_<lo|hi>.dat` in the
[ERCOFTAC classic database, case 79](http://cfd.mace.manchester.ac.uk/ercoftac/doku.php?id=cases:case079),
from Betts, P.L. & Bokhari, I.H. (2000), Experiments on turbulent natural convection in an enclosed
tall cavity, *Int. J. Heat Fluid Flow* 21, 675–683. The database is licensed
[CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/), so the repository does not
store the files: the script downloads them, 36 files, into `data/`, which git ignores.

The width is taken as 76.2 mm (3 inches), which the database rounds to 0.076 m: its files'
headers place the profiles normal to the roof and the floor at x = 19.05, 38.1 and 57.15 mm, a
quarter, half and three quarters of 76.2 mm, and the temperature profiles reach x = 75.87 mm. The
database gives the plates' temperature difference but not their temperatures. The anti-symmetry
gives T_m: the temperature at (x, y) lies as far above T_m as that at (W − x, H − y) lies below
it, and the mean of T(x, y) + T(W − x, H − y) over the points of each profile, the profile at
1 − y/H interpolated to W − x, makes T_m 25.15 °C at the lower Rayleigh number and 35.31 °C at the
higher. β = 1/T_m then makes the free-fall velocity 0.2216 and 0.3110 m/s.

## Grids

MAC2 on Nx × 8Nx cells clustered toward all four sides by `ClusteredSpacing(2.0)` (`cells(Nx)`),
RK3-CN with steps of 0.02, from rest to a residual of 1e-5. On 32 × 256 cells the first cells'
centres lie 0.0026 W (0.2 mm) from the plates. The models resolve the viscous sublayer as in the
turbulent channel ([examples/turbulent_channel/](../turbulent_channel/)): k, ε̃ and ν̃ vanish on the
walls, and the k-ω models hold ω at its sublayer value in the cells next to them.

## Results

All ten runs settle on 32 × 256 cells, from rest to a residual of 1e-5. The tables the script
prints, without their times:

Ra = 0.86 × 10⁶, where the measured peaks of v at mid-height are +0.632 and −0.609:

| | steps | Nu | v at y/H = 0.5 | max\|Δv\| | max\|Δθ\| |
|---|---|---|---|---|---|
| Launder & Sharma | 24072 | 6.61 | ±0.416 | 0.270 | 0.225 |
| Chien | 11551 | 5.80 | ±0.519 | 0.297 | 0.141 |
| k-ω | 13776 | 4.63 | ±0.697 | 0.149 | 0.235 |
| SST | 14554 | 4.69 | ±0.759 | 0.189 | 0.267 |
| Spalart–Allmaras | 14211 | 4.22 | ±0.911 | 0.300 | 0.290 |

Ra = 1.43 × 10⁶, where they are +0.611 and −0.608:

| | steps | Nu | v at y/H = 0.5 | max\|Δv\| | max\|Δθ\| |
|---|---|---|---|---|---|
| Launder & Sharma | 28530 | 7.87 | ±0.413 | 0.272 | 0.063 |
| Chien | 13904 | 7.21 | ±0.473 | 0.358 | 0.149 |
| k-ω | 15232 | 5.39 | ±0.681 | 0.279 | 0.059 |
| SST | 16861 | 5.46 | ±0.734 | 0.262 | 0.061 |
| Spalart–Allmaras | 16947 | 4.91 | ±0.863 | 0.330 | 0.089 |

Each model errs alike at both Rayleigh numbers. In the core, from y/H = 0.3 to 0.7, the boundary
layers along the plates carry the flow, and the measured peaks of v change little with height. At
mid-height Launder & Sharma's model puts them a third too low, Chien's 16% and 22% too low, k-ω 12%
too high, SST 22% and 20% too high and Spalart–Allmaras 47% and 42% too high. Near the ends, where the
layers turn and the peaks are largest (0.871 and 0.830 at the hot plate at y/H = 0.1, −0.812 and
−0.769 at the cold one at y/H = 0.9), all but Chien's are within 10.4% of the measured peaks, and
Chien's are 25% to 32% too low.

At mid-width the measured temperature is within 0.018 of θ = 0 from y/H = 0.3 to 0.7 and
stratified near the ends, from θ = −0.306 and −0.284 at y/H = 0.05 to +0.287 and +0.263 at 0.95. SST and
Spalart–Allmaras come within 0.023 of it at y/H = 0.05, 0.1, 0.9 and 0.95 but stratify the core,
to θ = ±0.053 to ±0.069 at y/H = 0.3 and 0.7. Launder & Sharma's and Chien's models keep the core
within 0.006 of θ = 0 but fall short of the stratification near the ends, by up to 0.052 and
0.116; k-ω lies between, 0.046 short near the ends and ±0.029 to ±0.032 in the core.

At the lower Rayleigh number four of the measured temperatures at y/H = 0.1, every other point
from 20 to 36 mm from the hot plate, lie 4 to 5 K above their neighbours, 0.20 to 0.26 in θ; no model
follows them, and they set every model's max|Δθ| there. At the higher Rayleigh number, without
them, max|Δθ| is 0.059 to 0.089, and Chien's 0.149.

The models' mean Nusselt numbers spread by 57% and 60%, from Spalart–Allmaras's to Launder &
Sharma's. Along the hot plate, Launder & Sharma's local Nusselt number dips to about 5.3 at
y/H ≈ 0.16 and jumps to a plateau of 7.3 that lasts to y/H ≈ 0.8 (6.2 and 8.9 at the higher
Rayleigh number); Chien's levels off at about 5.8 (7.4), and the k-ω models' and
Spalart–Allmaras's fall steadily up the plate. Launder & Sharma's model also takes the longest to
settle, t ≈ 481 and 571 against 231 to 339 for the others, and Spalart–Allmaras takes 1.6 to 2
times as long a step as the others, the diffusion of ν̃ across the cavity being explicit and
taking substeps in the narrow cells at the plates.

On 64 × 512 cells, Launder & Sharma's model at the lower Rayleigh number (49785 steps) gives
Nu = 6.38, 3.4% below its 6.61 on 32 × 256, and its plateau of local Nu falls from 7.3 to 7.1. Its
velocity at mid-height is ±0.414 against ±0.416, and near the ends its peaks of v and θ
at mid-width move towards the measured by at most 0.013 and 0.011 (to +0.800 and −0.193 at
y/H = 0.1). Its largest deviations from the measurements are 0.270 in v and 0.237 in θ, against
0.270 and 0.225: the finer grid changes the results far less than the models differ from each other
and from the measurements.

## Running it

```bash
julia --project=examples -e 'using Pkg; Pkg.instantiate()'                                   # once
julia --project=examples examples/turbulent_tall_cavity/betts_bokhari.jl                     # five models, both Rayleigh numbers (about 70 minutes)
julia --project=examples examples/turbulent_tall_cavity/betts_bokhari.jl 32 hi               # Ra = 1.43 × 10⁶ alone
```

The script downloads the measurements on its first run, prints for each Rayleigh number a table of
the runs (steps, residual, time, the hot plate's mean Nusselt number, the peaks of v at mid-height,
and the largest deviations of v and θ from the measured profiles), then the peaks of v and θ at
mid-width at each height against the measured, and plots the profiles at y/H = 0.1, 0.5 and 0.9,
θ at mid-width up the cavity and the hot plate's local Nusselt number in
`results/turbulent_tall_cavity_lo.png` and `_hi.png`. Given a number of cells across,
`betts_bokhari.jl 64` runs on 64 × 512 cells; a second argument, `lo` or `hi`, runs one Rayleigh
number, so the two can run side by side.

## CI check

[test.jl](test.jl) runs with the test suite and needs no measurements:

- the helpers: interpolation, the data's file names and URLs, T_m and the conversion to free-fall
  units on synthetic profiles anti-symmetric about the centre, and the computed profiles, Nusselt
  number, y⁺ and scores on known fields;
- the first 100 time units on 16 × 128 cells with Launder & Sharma's model and SST (a few seconds
  each): divergence-free, symmetric about the cavity's centre to 1e-10 (θ, u and v changing sign,
  k not), k positive, the layers rising along the hot plate and falling along the cold one, the
  first cells' centres at y⁺ below 1.5 (1.04 and 1.11 at most), and the hot plate's Nusselt
  number, the peaks of v at mid-height and the largest ν_t/ν within 2% of those observed. These cells never settle (the flow oscillates near the ends; on 32 × 256 it is steady),
  so the check stops at t = 100.
