# Cubic lid-driven cavity at Re = 12 000

The flow in a cube whose lid slides along one of its sides, at Re = 12 000, where turbulent regions
coexist with laminar ones and the flow near the downstream corner eddy is fully turbulent, by MAC2
in 3D with the dynamic Smagorinsky, WALE and Vreman models and without a model, against the direct
numerical simulation (DNS) of Leriche & Gavrilakis (2000) and the large-eddy simulations of
Bouffanais, Deville & Leriche (2007), as the latter give them.

`LidDrivenCavity3D(Re = 12_000.0, regularized = true)` is the unit cube, its side 2h, with the lid
at y = 1 sliding along x at U₀ (1 − ξ¹⁸)² (1 − ζ¹⁸)², ξ = 2x − 1 and ζ = 2z − 1, the regularized lid
of Bouffanais, Deville & Leriche (their equation 20), which slows to rest at the lid's edges with
its gradient. Re = U₀2h/ν is on the cavity's side and the lid's largest speed, as theirs is. They
give lengths in h and times in h/U₀, so the times below are twice the unit cube's.

## Reference data

Bouffanais, Deville & Leriche (2007), *Large-eddy simulation of the flow in a lid-driven cubical
cavity*, [arXiv:0709.0222](https://arxiv.org/abs/0709.0222), Table II: the time averages of K, the
volume integral of the kinetic energy, and of κ, the volume integral of the fluctuations' kinetic
energy, in units of U₀² with lengths in h, from the DNS of Leriche & Gavrilakis (2000, *Phys.
Fluids* 12, 1363–1376) over 1000 h/U₀ and from their own simulations with the dynamic Smagorinsky
model (DSM) and a dynamic mixed model (DMM) over 774 h/U₀:

| | ⟨K⟩ | ⟨κ⟩ | ⟨κ⟩/⟨K⟩ |
|---|---|---|---|
| DNS | 0.055527 | 0.004529 | 0.0816 |
| LES-DSM | 0.056296 | 0.004960 | 0.0881 |
| LES-DMM | 0.056194 | 0.004864 | 0.0866 |

The paper does not write the integrals out; [helpers.jl](helpers.jl) takes them as written, K the
integral of |u|²/2 over the cavity [−h, h]³ in units of h, so eight times its integral over the unit
cube, and κ the same of the fluctuations about the time average, ⟨κ⟩ = ⟨K⟩ − K(⟨u⟩). Their ratio
does not depend on how the integrals are scaled.

## Runs

[cubic_cavity.jl](cubic_cavity.jl) `[N] [model]` runs the cavity on N³ cells (32 by default) with
the model named (`dynamic`, the default, `wale`, `vreman` or `none`) from rest, the lid at full
speed from the start, by RK3-CN with steps of 0.56/N h/U₀ to t = 600 h/U₀, and averages K and κ over
the last 400, 300 and 200 h/U₀. The cells are clustered toward all six walls by
`ClusteredSpacing(2.0)`: on 32³ cells the first ones are 0.00518 of the side wide and the middle
ones 0.0645, on 48³ cells 0.00331 and 0.0431. The averages over t = 200 to 600 h/U₀, and in brackets
their differences from the DNS's over the last 300 and 200 h/U₀:

| Model | Cells | ⟨K⟩ | against the DNS | ⟨κ⟩ | against the DNS | ⟨κ⟩/⟨K⟩ | Wall time |
|---|---|---|---|---|---|---|---|
| none | 32³ | 0.052398 | −5.6% (−6.4%, −6.5%) | 0.005225 | +15% (+14%, +5.7%) | 0.0997 | 6 min |
| `WALE()` | 32³ | 0.050774 | −8.6% (−8.5%, −7.1%) | 0.003619 | −20% (−16%, −26%) | 0.0713 | 28 min |
| `Vreman()` | 32³ | 0.051296 | −7.6% (−9.1%, −8.2%) | 0.004344 | −4.1% (−10%, −12%) | 0.0847 | 20 min |
| `DynamicSmagorinsky()` | 32³ | 0.050241 | −9.5% (−9.7%, −8.7%) | 0.003895 | −14% (−16%, −20%) | 0.0775 | 30 min |
| `DynamicSmagorinsky()` | 48³ | 0.052899 | −4.7% (−4.5%, −3.9%) | 0.004890 | +8.0% (+6.5%, +1.7%) | 0.0924 | 2.9 h |
| LES-DSM | | 0.056296 | +1.4% | 0.004960 | +9.5% | 0.0881 | |
| LES-DMM | | 0.056194 | +1.2% | 0.004864 | +7.4% | 0.0866 | |

- On 48³ cells with the dynamic model ⟨K⟩ comes out 3.9% to 4.7% below the DNS's and ⟨κ⟩ 1.7% to
  8.0% above it, where Bouffanais, Deville & Leriche's simulations put ⟨κ⟩ 7.4% to 9.5% above; on
  32³ cells ⟨K⟩ comes out 5.6% to 9.7% below, without a model and with each.
- The models damp the fluctuations. On 32³ cells without a model ⟨κ⟩ comes out 5.7% to 15% above the
  DNS's; with WALE and the dynamic model it comes out 14% to 26% below, and with Vreman's 4.1% to
  12% below. They lower ⟨K⟩ by 2 to 4 points too.
- In each run the three averages of ⟨K⟩ agree to 1.5 points and those of ⟨κ⟩ to 10: after t = 200
  h/U₀, K's means over blocks of 50 h/U₀ differ by 6 to 10 points. The DNS's averages span 1000 h/U₀
  and the LES's 774.
- Before settling, K overshoots. Over t = 50 to 150 h/U₀ it came within 2% of the DNS's on 32³
  cells, in every run, and 4.6% above it on 48³ cells. With the models it fell after t = 150 h/U₀ on
  32³ cells and after t = 200 on 48³ cells; without one it sank slowly, to its level in the table by
  about t = 300.

The cells next to the walls set the energy here more than the model does. Clustered less, by
`ClusteredSpacing(1.2)`, the first cells 0.00954 of the side wide on 48³ cells, with steps of 0.016
h/U₀, the dynamic model's ⟨K⟩ came out 21% below the DNS's over t = 200 to 600 h/U₀, against 4.7%
with `ClusteredSpacing(2.0)`. On 32³ cells, the first ones 0.0146 wide, with steps of 0.024 h/U₀, it
came out 25% to 29% below over t = 50 to 150 h/U₀, without a model and with each, against within 2%
with `ClusteredSpacing(2.0)`, where halving the step, from 0.0176 to 0.0088 h/U₀, changed it by 0.3%
without a model. At the end of the runs on 32³ cells clustered less, the eddy viscosity's mean over
the cavity was 0.15 to 0.41 times ν.
