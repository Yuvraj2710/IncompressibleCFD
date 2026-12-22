# Free shear flows

The plane mixing layer and the plane jet far downstream, where they are self-similar, with the
k-ε model, Wilcox's (2006) k-ω, Menter's (1994) SST and Spalart–Allmaras (1992). The spreading
rates are compared with the measured ones that NASA TM 110446 (Bardina, Huang & Coakley 1997)
recommends for validating turbulence models, and with the TM's own similarity solutions. As in the
TM, the flows are solved in their self-similar form: the thin-shear-layer equations in η = y/x,
ordinary differential equations that [helpers.jl](helpers.jl) solves with the package's models,
their constants and eddy viscosities, rather than MAC2.

## The equations

x is measured from the flow's virtual origin and y across it. The velocity is u = a U(η) and the
models' fields are k = a² K, ε = a³ E/x, ω = a W/x and ν̃ = a x N, the eddy viscosity ν_t = a x N_t,
with a = U1 across the mixing layer between a stream at U1 and fluid at rest, and a = (J/x)^½
across the plane jet of momentum flux J. Molecular viscosity is negligible. The equations become

```
V U' - (N_t U')' = s_u U²,              V = v/a - η U = -c ∫₀^η U dη,
V K' - (D_k K')' = N_t U'² - E + s_k U K,  E = β* W K in the k-ω models,
```

and likewise for E, W and N, each with its model's production, destruction and diffusivity, and the
term s U φ from how the field grows or decays along x:

| Flow | s_u | c | s_k | s_ε | s_ω | s_ν̃ |
|---|---|---|---|---|---|---|
| mixing layer | 0 | 1 | 0 | 1 | 1 | −1 |
| plane jet | ½ | ½ | 1 | 5/2 | 3/2 | −½ |

The TM's appendix has the same terms, but gives the jet's ν̃ the term +U N: with it there is no
steady solution, while −½, from ν̃ ∝ x^½, reproduces the TM's spreading rate with
Spalart–Allmaras, 0.143.

Away from walls SST's blending functions vanish, which leaves the k-ε model written for ω, with
SST's second set of constants and ν_t = k/ω. Spalart–Allmaras has no destruction there, S̃ = Ω, and
at these Reynolds numbers f_v1 = 1 and f_t2 = 0. Wilcox's model keeps its stress limiter and its
cross diffusion σ_d0 max(K'W', 0)/W, which the TM's standard k-ω model (Wilcox's of 1988, with
ν_t = k/ω) lacks.

The free streams fix K∞ = 10⁻⁶ and N_t = N∞ = 10⁻⁸, the TM's values, so ε∞ = Cμ K∞²/N∞,
ω∞ = K∞/N∞ and ν̃∞ = N∞. The mixing layer's velocity is 0 and 1 at its edges, and V = 0 at η = 0
fixes where it lies. The jet's velocity is 1 on its centreline, through which the fields have no
flux, and 0 at its edge. The mixing layer is solved on −0.5 < η < 0.3, the jet on 0 < η < 0.8, both
wider than the turbulent layers.

## The solver

[helpers.jl](helpers.jl) relaxes the equations in pseudo-time to their steady state, a tridiagonal
system per field and step. Diffusion is by central differences, and convection by V exponentially
fitted: Il'in's scheme, central where the cell Péclet number is small and upwind where it is large,
is monotone at any, so that the fields stay positive at the turbulent fronts, where the
diffusivities vanish. Production is explicit and destruction implicit. Spalart–Allmaras's
cb2 N'²/σ and the k-ω models' cross diffusion, linear in a field's derivative, are taken as
convection, implicitly and fitted: explicit, both failed at the fronts, the cross diffusion on fine
grids, where it grows as 1/h². The runs start from the TM's initial velocity and stop when the
fields change by less than 10⁻¹⁰ per unit pseudo-time. With the pseudo-time step 0.05 that takes
1,200 to 2,600 steps on 801 nodes, under a second. Some free streams need smaller steps (SST's with
N∞ ≥ 10⁻⁴, the k-ε model's with 10⁻¹⁰), and the solver falls back to 0.01 and then 0.002 when a
run does not converge or blows up.

The spreading rates are the TM's: across the mixing layer the distance between the heights where
(U/U1)² = 0.9 and 0.1, and across the jet the height where U/U_c = ½.

## Reference data

| File | Contents | Source |
|---|---|---|
| [data/liepmann_laufer_mixing_layer.csv](data/liepmann_laufer_mixing_layer.csv) | u/U1 against y/x across the mixing layer, 88 points | Liepmann & Laufer (1947), NACA TN-1257, as NASA TM 110446 lists them |
| [data/bradbury_plane_jet.csv](data/bradbury_plane_jet.csv) | u/U_c against y/x across the jet, 35 points | Bradbury (1965), *J. Fluid Mech.* 23, 31–64, as NASA TM 110446 lists them |

The TM recommends the measured spreading rates 0.115 ± 10% for the mixing layer and 0.100 to 0.110
for the jet. The data agree: Liepmann and Laufer's velocity crosses U1/2 at y/x = −0.007, the TM's
displacement of their origin, and their points give 0.113 to 0.118 for the rate (they cross
(U/U1)² = 0.9 three times); Bradbury's cross U_c/2 at 0.110.

## Results

The spreading rates on 801 to 6401 nodes, against the TM's own solutions and the measured rates:

| Flow | Model | n = 801 | 1601 | 3201 | 6401 | TM 110446 | Measured |
|---|---|---|---|---|---|---|---|
| mixing layer | k-ε | 0.098312 | 0.098311 | 0.098311 | 0.098311 | 0.098594 | 0.115 ± 10% |
| | k-ω | 0.066827 | 0.066676 | 0.066590 | 0.066541 | 0.068 to 0.143 (1988) | |
| | SST | 0.099306 | 0.099239 | 0.099195 | 0.099179 | 0.100237 | |
| | Spalart–Allmaras | 0.108585 | 0.108584 | 0.108585 | 0.108585 | 0.108637 | |
| plane jet | k-ε | 0.107998 | 0.108001 | 0.108001 | 0.108001 | 0.108 | 0.100 to 0.110 |
| | k-ω | 0.098053 | 0.098072 | 0.098081 | 0.098085 | 0.092 to 0.132 (1988) | |
| | SST | 0.110378 | 0.110370 | 0.110363 | 0.110361 | 0.112 | |
| | Spalart–Allmaras | 0.143570 | 0.143572 | 0.143573 | 0.143573 | 0.143 | |

- **The k-ε model and Spalart–Allmaras reproduce the TM's solutions**: the k-ε model's rates (the
  TM's is Launder and Sharma's, the standard model away from walls) within 0.29%, and
  Spalart–Allmaras's within 0.05% and 0.40%. SST's lie 1.1% and 1.5% below the TM's, and as far on
  the TM's own grids (501 nodes across −0.3 < η < 0.2 and 150 across 0 < η < 0.35: 0.099295 and
  0.110392).
- **The grids.** The k-ε model's and Spalart–Allmaras's rates change by 3e-6 at most from 801
  to 6401 nodes. The k-ω models' still change in the fifth digit, at about first order: from 3201
  to 6401 nodes by 0.07% at most (k-ω's mixing layer).
- **Against the measurements**, every model spreads the mixing layer too slowly:
  Spalart–Allmaras by 5.6%, within the measurement's 10%, the k-ε model and SST by 14.5% and
  13.8%, and Wilcox's k-ω by 42%. Across the jet the k-ε model's rate lies inside the measured
  range, SST's 0.3% above it and k-ω's 1.9% below, and Spalart–Allmaras's 31% above, as the TM
  found.

The rates with the free streams' eddy viscosity N∞ from 10⁻¹⁰ to 10⁻³, K∞ staying at 10⁻⁶ (so
ω∞ = K∞/N∞ falls from 10⁴ to 10⁻³), on 3201 nodes:

| Flow | Model | N∞ = 10⁻¹⁰ | 10⁻⁸ | 10⁻⁶ | 10⁻⁵ | 10⁻⁴ | 10⁻³ |
|---|---|---|---|---|---|---|---|
| mixing layer | k-ε | 0.0983 | 0.0983 | 0.0983 | 0.0983 | 0.0983 | 0.0983 |
| | k-ω | 0.0664 | 0.0666 | 0.0810 | 0.0940 | 0.0960 | 0.0962 |
| | SST | 0.0992 | 0.0992 | 0.0992 | 0.0992 | 0.0992 | 0.0992 |
| | Spalart–Allmaras | 0.1086 | 0.1086 | 0.1086 | 0.1086 | 0.1088 | 0.1172 |
| plane jet | k-ε | 0.1080 | 0.1080 | 0.1080 | 0.1080 | 0.1080 | 0.1080 |
| | k-ω | 0.0980 | 0.0981 | 0.1026 | 0.1064 | 0.1071 | 0.1072 |
| | SST | 0.1104 | 0.1104 | 0.1104 | 0.1104 | 0.1104 | 0.1104 |
| | Spalart–Allmaras | 0.1436 | 0.1436 | 0.1436 | 0.1436 | 0.1437 | 0.1471 |

- **The k-ε model and SST do not depend on the free streams**, as the TM found.
- **Spalart–Allmaras does not below N∞ = 10⁻⁵**, and above it spreads both flows faster, by 7.9%
  and 2.4% at 10⁻³. The TM reports the same: no sensitivity below 10⁻⁵, larger rates beyond 10⁻³.
- **Wilcox's k-ω does**: its rates rise as ω∞ falls, from 0.0664 to 0.0962 across the mixing layer
  and from 0.0980 to 0.1072 across the jet, and at the TM's N∞ = 10⁻⁸ lie near their low ends. The
  TM's standard model of 1988 spans 0.068 to 0.143 and 0.092 to 0.132 over its own range of N∞,
  the jet's low end with large ω∞ too.

`spreading.jl` plots the profiles on 3201 nodes in `results/free_shear_flows.png`: the velocity
across each flow with the measurements, the mixing layer's centred where U = ½ and Liepmann and
Laufer's data displaced by the TM's 0.007, and the eddy viscosity. The models' velocity follows the
measured shapes; k-ω's mixing layer is the narrowest and Spalart–Allmaras's jet the widest, as
their spreading rates say.

## Running it

```bash
julia --project=examples -e 'using Pkg; Pkg.instantiate()'             # once
julia --project=examples examples/free_shear_flows/spreading.jl         # about 3 minutes
```

The script prints the spreading rates on the four grids with their last change and the TM's, then
their sensitivity to N∞, and plots the profiles in `results/free_shear_flows.png`.

## CI check

[test.jl](test.jl) runs with the test suite, in about 4 s once compiled:

- the measured profiles are complete and consistent: the mixing layer's u/U1 = ½ at the TM's
  y/x = −0.007 and its spreading rate within the TM's 10% of 0.115, the jet's half width in the
  TM's range;
- the solver's parts: Thomas's algorithm, the limits of Il'in's diffusivity, a step that is exact
  at the nodes for constant coefficients at the cell Péclet number 2, the jet's centreline without
  flux, and V exact for a linear U;
- on 801 nodes, each model's mixing layer and jet converge with the step 0.05 in at most 4,000
  steps (observed 1,200 to 2,600), the velocity monotone and the eddy viscosity positive, at its
  free-stream value at the edges; the k-ε model's and Spalart–Allmaras's spreading rates within
  0.5% of the TM's and SST's within 2% (observed −0.29% and −0.00%, −0.05% and +0.40%, −0.93% and
  −1.45%), and Wilcox's k-ω's within 0.1% of its observed 0.066827 and 0.098053; every model
  spreads the mixing layer too slowly, k-ω by over 40%, Spalart–Allmaras the jet more than 25% too
  fast, and the k-ε model and SST the jet within 1% of the measured range.
