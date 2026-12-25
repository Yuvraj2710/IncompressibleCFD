# Large-eddy simulation of the channel

Fully developed turbulent flow between two parallel walls at Re_τ = 178.12, by MAC2 in 3D with the
models of large-eddy simulation, against the direct numerical simulation (DNS) of Moser, Kim &
Mansour (1999) at the same Re_τ.

`TurbulentChannel3D(Re_τ = 178.12)` puts the walls at y = 0 and y = 2, so the half height is δ = 1,
in the box 2π × 2 × π, periodic along x (the flow's direction) and z. A body force f = (1, 0, 0)
stands for the mean pressure gradient, so once the flow is statistically steady the walls' mean
shear stress is u_τ² = 1: lengths are in δ, velocities in u_τ, times in δ/u_τ, and ν = 1/Re_τ. The
flow starts from the 1/7 power law at the bulk velocity of the log law, 15.40, with a perturbation
whose largest speed is about 3.6: the curl of a vector potential that vanishes at the walls with
its normal derivative, a sum of six waves along x and z, which sets off the turbulence.

## Reference data

The DNS's profiles of U⁺ and k⁺ at 24 points from y⁺ = 0.48 to the centreline are those of the
turbulent channel example, [../turbulent_channel/data/moser_kim_mansour_retau180.csv](../turbulent_channel/data/moser_kim_mansour_retau180.csv),
from `chan180.means` and `chan180.reystress` at
[turbulence.oden.utexas.edu](https://turbulence.oden.utexas.edu). Its bulk velocity, U_b⁺ = 15.679,
comes from the trapezoid rule over all 65 points of its mean profile, and its centreline velocity
is U_c⁺ = 18.301. Between its points [helpers.jl](helpers.jl) interpolates linearly in ln y⁺.

## Runs

[les_channel.jl](les_channel.jl) runs each model by RK3-CN to t = 200 δ/u_τ and averages from
t = 50 on, in time and over the planes along the walls, the two halves of the channel folded onto
one. The cells are clustered toward the walls (`ClusteredSpacing(2.0)`): the first centres lie at
y⁺ = 0.59, six of them below y⁺ = 10, and Δy⁺ = 15.4 at the centreline. On 32 × 48 × 32 cells,
Δx⁺ = 35 and Δz⁺ = 17.5, with dt = 0.005:

| model | U_b⁺ | | U_c⁺ | | τ_w | max \|ΔU⁺\| | max \|Δk⁺\| | k⁺ peak | at y⁺ |
|---|---|---|---|---|---|---|---|---|---|
| none | 15.013 | −4.3% | 17.392 | −5.0% | 1.000 | 4.9% | 19% | 4.49 | 12.4 |
| `Smagorinsky(constant = 0.1)` | 14.698 | −6.3% | 17.442 | −4.7% | 0.640 | 37% | 47% | 3.66 | 28.7 |
| `WALE()` | 16.901 | +7.8% | 19.421 | +6.1% | 0.998 | 10.0% | 29% | 5.30 | 15.6 |
| `Vreman()` | 17.196 | +9.7% | 19.748 | +7.9% | 0.992 | 12.4% | 28% | 5.16 | 15.6 |
| `DynamicSmagorinsky(average = (:x, :z))` | 17.454 | +11.3% | 20.035 | +9.5% | 0.999 | 14.1% | 35% | 5.51 | 15.6 |
| DNS | 15.679 | | 18.301 | | 1 | | | 4.105 | 15.3 |

τ_w is the walls' mean viscous shear stress, ν dU/dy at the wall; max |ΔU⁺| is the largest
deviation of U⁺ from the DNS's, relative to it, over the DNS's points, and max |Δk⁺| that of k⁺
relative to the DNS's peak. Every run stays turbulent: after a dip in the first 5 δ/u_τ the walls'
shear stress is back at its mean by t = 25, and the means of U_b over t = 50 to 100, 100 to 150
and 150 to 200 agree to within 1.1%.

- WALE, Vreman's model and the dynamic model put U_b 8% to 11% above the DNS's and the peak of
  k⁺ 26% to 34% above it, at its height; without a model U_b is 4.3% below and the peak 9% above.
  With these three, as without a model, the viscous stress carries the walls' whole shear stress,
  τ_w within 0.9% of 1.
- Smagorinsky's model, whose eddy viscosity does not vanish at the walls, carries 36% of their
  shear stress there (τ_w = 0.64 is the rest); it damps the turbulence next to the walls, the peak
  of k⁺ falling to 3.66 and moving out to y⁺ = 29.

[les_channel.jl](les_channel.jl) `fine dynamic none` runs the dynamic model and no model on
64 × 48 × 64 cells, the cells halved along x and z, Δx⁺ = 17.5 and Δz⁺ = 8.7, with dt = 0.004:

| model | U_b⁺ | | U_c⁺ | | τ_w | max \|ΔU⁺\| | max \|Δk⁺\| | k⁺ peak | at y⁺ |
|---|---|---|---|---|---|---|---|---|---|
| none | 15.504 | −1.1% | 17.998 | −1.7% | 1.000 | 1.7% | 3.1% | 4.03 | 15.6 |
| `DynamicSmagorinsky(average = (:x, :z))` | 16.843 | +7.4% | 19.381 | +5.9% | 1.001 | 9.8% | 20% | 4.88 | 15.6 |
| DNS | 15.679 | | 18.301 | | 1 | | | 4.105 | 15.3 |

- Halving the cells along x and z cuts the errors without a model three- to fivefold, U_b's from
  4.3% to 1.1% below the DNS's and the peak of k⁺'s from 9% above to 1.9% below, and with the
  dynamic model by a third to a half, U_b's from 11.3% to 7.4% above and the peak's from 34% to 19%
  above. On both grids the dynamic model errs more than no model.
- With the dynamic model U_b was still falling over t = 50 to 100, its mean there 1.3% above that
  over t = 100 to 200, which is 7.0% above the DNS's; without a model its means over the three
  windows of 50 δ/u_τ agree to 0.3%.
