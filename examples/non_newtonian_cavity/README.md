# Non-Newtonian lid-driven cavity

The lid-driven cavity (the unit square, its lid y = 1 sliding at u = 1, no slip on every wall)
filled with fluids whose viscosity depends on the strain rate γ̇ = √(2 S:S): a Bingham plastic,
which flows only where its stress exceeds a yield stress, and power-law fluids, which thin or
thicken as they shear. Each is `WithViscosity(LidDrivenCavity(Re = Re), model)` with a model of
[src/viscosity.jl](../../src/viscosity.jl), set up in [helpers.jl](helpers.jl). MAC2 with central
convection and RK3CN, from rest to a residual of 1e-7.

## Bingham plastic

A Bingham plastic is rigid where the magnitude of its stress, τ = √(½ τ:τ), is below the yield
stress τy, and flows as τ = τy + μγ̇ beyond it. Papanastasiou's (1987) regularization makes the
viscosity a smooth function of the strain rate everywhere,

  μ(γ̇) = μ + τy (1 − e^(−mγ̇))/γ̇,

very large (μ + mτy) where the plastic barely moves. In the cavity's units the problem has three
numbers: the Reynolds number Re = ρUL/μ, the Bingham number Bn = τy L/(μU) and the regularization
parameter M = mU/L. With U = L = 1 the model is `Bingham(viscosity = 1/Re, yield_stress = Bn/Re,
regularization = M)`. The solver always convects, so creeping flow (Re = 0) takes Re = 10⁻⁶, which
changes the velocity by about 10⁻⁶. Syrakos et al. take M = 400, and so does this example; the
unyielded zones are where τ ≤ τy, as they draw them.

### Reference data

| File | Contents | Source |
|---|---|---|
| [data/syrakos2014_re1000_bn10.csv](data/syrakos2014_re1000_bn10.csv) | u on x = 0.5 at Re = 1000, Bn = 10, on their 2048 × 2048 grid, and the errors of their 256², 512² and 1024² solutions in % of u | Syrakos, Georgiou & Alexandrou (2014), *J. Non-Newtonian Fluid Mech.* 208–209, 88–107 (arXiv:1605.00590), Table 2 |
| [data/syrakos2013_bn2.csv](data/syrakos2013_bn2.csv) | u on x = 0.5 in creeping flow at Bn = 2, on their 64², 128² and 256² grids with M = 400, and on 256² with M = 200 and 100 | Syrakos, Georgiou & Alexandrou (2013), *J. Non-Newtonian Fluid Mech.* 195, 19–31 (arXiv:1604.08461), Table 1 |

Both use second-order finite volumes on collocated grids, with central differences. The L¹ norms
of u and v at Re = 1000, Bn = 10 (the averages of |u| and |v| over the cells, 5.555 × 10⁻² and
3.260 × 10⁻² on their 2048² grid) are from Table 1 of the 2014 paper.

### Results

**Creeping flow, Bn = 2.** u on the vertical centreline against Syrakos et al. (2013), ours on the
left of each pair, linearly interpolated between the faces as theirs is; the extrapolations are
each solution's second order from its two finest grids:

| y | N = 64 | Syrakos | N = 128 | Syrakos | N = 256 | Syrakos | extrapolated | Syrakos |
|---|---|---|---|---|---|---|---|---|
| 0.975 | 0.81523 | 0.81421 | 0.81581 | 0.81544 | 0.81587 | 0.81581 | 0.81589 | 0.81593 |
| 0.950 | 0.64240 | 0.63974 | 0.64278 | 0.64222 | 0.64296 | 0.64279 | 0.64302 | 0.64298 |
| 0.900 | 0.34093 | 0.33677 | 0.34160 | 0.34016 | 0.34157 | 0.34121 | 0.34156 | 0.34156 |
| 0.850 | 0.11260 | 0.10671 | 0.11252 | 0.11033 | 0.11224 | 0.11160 | 0.11215 | 0.11202 |
| 0.800 | −0.03529 | −0.04182 | −0.03694 | −0.03945 | −0.03737 | −0.03834 | −0.03751 | −0.03797 |
| 0.750 | −0.10605 | −0.10310 | −0.10731 | −0.10602 | −0.10753 | −0.10703 | −0.10760 | −0.10737 |
| 0.700 | −0.14226 | −0.13840 | −0.14312 | −0.14159 | −0.14325 | −0.14267 | −0.14329 | −0.14303 |
| 0.650 | −0.17782 | −0.17334 | −0.17867 | −0.17689 | −0.17876 | −0.17810 | −0.17879 | −0.17850 |
| 0.600 | −0.20377 | −0.20322 | −0.20531 | −0.20575 | −0.20582 | −0.20606 | −0.20599 | −0.20616 |
| 0.550 | −0.20492 | −0.20660 | −0.20622 | −0.20681 | −0.20658 | −0.20679 | −0.20669 | −0.20678 |
| 0.500 | −0.18786 | −0.18918 | −0.18860 | −0.18905 | −0.18883 | −0.18898 | −0.18891 | −0.18896 |
| 0.450 | −0.15992 | −0.16059 | −0.16018 | −0.16039 | −0.16026 | −0.16033 | −0.16028 | −0.16031 |
| 0.400 | −0.12692 | −0.12699 | −0.12678 | −0.12678 | −0.12674 | −0.12674 | −0.12673 | −0.12673 |
| 0.350 | −0.09327 | −0.09272 | −0.09282 | −0.09260 | −0.09269 | −0.09261 | −0.09264 | −0.09261 |
| 0.300 | −0.06228 | −0.06101 | −0.06157 | −0.06112 | −0.06136 | −0.06120 | −0.06129 | −0.06123 |
| 0.250 | −0.03627 | −0.03421 | −0.03538 | −0.03464 | −0.03509 | −0.03485 | −0.03499 | −0.03492 |
| 0.200 | −0.01686 | −0.01443 | −0.01588 | −0.01493 | −0.01555 | −0.01523 | −0.01544 | −0.01533 |
| 0.150 | −0.00509 | −0.00365 | −0.00424 | −0.00344 | −0.00390 | −0.00356 | −0.00378 | −0.00360 |
| 0.100 | −0.00084 | −0.00078 | −0.00063 | −0.00063 | −0.00058 | −0.00058 | −0.00057 | −0.00056 |
| 0.050 | −0.00030 | −0.00030 | −0.00028 | −0.00028 | −0.00027 | −0.00027 | −0.00027 | −0.00027 |

The two codes differ by at most 6.5 × 10⁻³ on 64², 2.5 × 10⁻³ on 128² and 9.7 × 10⁻⁴ on 256², and
their extrapolations by 4.6 × 10⁻⁴. Ours changes less from grid to grid (by up to 2.1 × 10⁻³ from
64² to 256², theirs by up to 4.9 × 10⁻³), and the largest differences fall at y = 0.65 to 0.85,
around the rigid plug inside the vortex. Lowering M on 256² changes u as it changes theirs, with
the same sign and of the same order:

| y | u(200) − u(400) | Syrakos | u(100) − u(400) | Syrakos |
|---|---|---|---|---|
| 0.80 | 0.00010 | 0.00023 | 0.00033 | 0.00060 |
| 0.60 | 0.00021 | 0.00032 | 0.00068 | 0.00090 |
| 0.40 | 0.00009 | 0.00009 | 0.00026 | 0.00027 |
| 0.20 | −0.00022 | −0.00031 | −0.00073 | −0.00090 |
| 0.10 | −0.00052 | −0.00053 | −0.00150 | −0.00150 |
| 0.05 | −0.00026 | −0.00026 | −0.00074 | −0.00074 |

![Bingham plastic, creeping flow, Bn = 2](../../results/bingham_creeping_bn2.png)

Each steady state takes about 1300 steps whatever the grid (1244, 1303 and 1361 from 64² to 256²),
and fewer with a smaller M (709 with M = 200, 369 with M = 100): in creeping flow the residual falls
at the rate at which RK3CN's predictor–corrector damps the explicit part of the stress, which
depends on the viscosity's range, 1 + Bn·M, and not on the grid.

**Re = 1000, Bn = 10.** u on the vertical centreline against Syrakos et al.'s (2014) 2048 × 2048
solution, ours interpolated with cubics through the four nearest points (linear interpolation would
add up to 6 × 10⁻⁴ of its own under the lid on 256²). The last two columns are the errors of our
256² solution and of theirs, in % of u:

| y | N = 64 | N = 128 | N = 256 | extrapolated | Syrakos | ours, 256² (%) | theirs, 256² (%) |
|---|---|---|---|---|---|---|---|
| 0.99 | 0.77336 | 0.78150 | 0.78295 | 0.78343 | 0.78310 | 0.02 | 0.09 |
| 0.98 | 0.57531 | 0.58501 | 0.58693 | 0.58757 | 0.58701 | 0.01 | 0.25 |
| 0.96 | 0.28476 | 0.29302 | 0.29448 | 0.29496 | 0.29412 | 0.12 | 0.60 |
| 0.92 | 0.03833 | 0.04505 | 0.04616 | 0.04653 | 0.04561 | 1.21 | 5.07 |
| 0.88 | −0.02350 | −0.01995 | −0.01949 | −0.01933 | −0.02002 | 2.66 | 8.29 |
| 0.85 | −0.03893 | −0.03821 | −0.03837 | −0.03842 | −0.03879 | 1.09 | 0.63 |
| 0.75 | −0.05422 | −0.05520 | −0.05531 | −0.05535 | −0.05521 | 0.19 | 0.02 |
| 0.65 | −0.06517 | −0.06735 | −0.06807 | −0.06831 | −0.06820 | 0.19 | 0.84 |
| 0.58 | −0.07384 | −0.07560 | −0.07603 | −0.07617 | −0.07597 | 0.07 | 0.28 |
| 0.54 | −0.07755 | −0.07929 | −0.07953 | −0.07960 | −0.07941 | 0.15 | 0.19 |
| 0.50 | −0.07419 | −0.07863 | −0.07952 | −0.07981 | −0.07966 | 0.18 | 0.69 |
| 0.46 | −0.05900 | −0.06448 | −0.06566 | −0.06605 | −0.06587 | 0.32 | 1.35 |
| 0.42 | −0.03779 | −0.04214 | −0.04295 | −0.04322 | −0.04296 | 0.02 | 3.02 |
| 0.38 | −0.01839 | −0.02044 | −0.02055 | −0.02059 | −0.02024 | 1.55 | 7.25 |
| 0.34 | −0.00602 | −0.00589 | −0.00531 | −0.00512 | −0.00467 | 13.77 | 16.51 |
| 0.30 | −0.00140 | −0.00104 | −0.00086 | −0.00080 | −0.00083 | 3.96 | 4.72 |
| 0.20 | −0.00043 | −0.00043 | −0.00042 | −0.00042 | −0.00042 | 1.07 | 0.97 |
| 0.10 | −0.00020 | −0.00020 | −0.00020 | −0.00020 | −0.00020 | 1.66 | 0.56 |

Our largest deviation from their solution falls from 1.17 × 10⁻² on 64² to 2.00 × 10⁻³ on 128² and
6.4 × 10⁻⁴ on 256² (orders 2.55 and 1.64). It lies under the lid on the two coarser grids and, on
256², at y = 0.34, near the edge of the lower unyielded zone. Their own solutions' largest errors
are 2.3 × 10⁻³ on 256² and 8.2 × 10⁻⁴ on 512², both at y = 0.92. So our 128² solution is about as
accurate as their 256² one, and our 256² one more accurate than their 512² one; on 256², ours is
the closer to their 2048² solution at 14 of the 18 heights. Richardson extrapolation does not help
here: between y = 0.88 and 0.96 our error changes sign or grows from 128² to 256². The
extrapolation's largest deviation, 9.3 × 10⁻⁴ at y = 0.92, exceeds that of 256². The averages of
|u| and |v| over the cavity (Syrakos et al.'s L¹ norms) are 0.16% and 0.31% below theirs on 256²
(1.05% and 1.76% on 128², 4.42% and 7.57% on 64²).

![Bingham plastic, Re = 1000, Bn = 10](../../results/bingham_re1000_bn10.png)

The plastic is unyielded over the lower part of the cavity, where it barely moves, and in a zone
inside the vortex. The steady states take 5587, 7764 and 11472 steps from 64² to 256² (5 s, 30 s
and 192 s).

## Power-law fluids

A power-law fluid has the viscosity ν = K γ̇ⁿ⁻¹. It thins as it shears for n < 1, thickens for
n > 1, and is Newtonian for n = 1. The references define Re = U²⁻ⁿLⁿ/K, so with U = L = 1 the model
is `PowerLaw(consistency = 1/Re, index = n)`. A shear-thinning fluid's viscosity is infinite where
it does not shear, so for n < 1 it is capped at 100K (`bounds = (0, 100/Re)`). The cap binds only
where the fluid barely moves, in the floor's corners (figure below). Caps of 10K and 1000K give
the same vortex to five digits, at Re = 100 on 64² and at Re = 500 on 64² and 128².

### Reference data

| Source | Method | Values, kept in [helpers.jl](helpers.jl) |
|---|---|---|
| Neofytou (2005), *Adv. Eng. Softw.* 36, 664–680 | third-order upwind finite volumes | the primary vortex's centre at Re = 100 (n = 0.5, 0.75, 1, 1.5) and 500 (n = 0.5, 1, 1.5), as Li et al. quote it (their Table 1) |
| Li, Hong, Shi & Chai (2014), *Commun. Comput. Phys.* 15, 265–284 | lattice Boltzmann with multiple relaxation times, 256 × 256 nodes | the same centres (Table 1), and the stream function there (Tables 2–4), except for n = 0.75 and for n = 1 at Re = 500 |
| Bell & Surana (1994), *Int. J. Numer. Meth. Fluids* 18, 127–162 | p-version least-squares finite elements | the stream function at the centre at Re = 100, −0.103 for n = 1 and −0.117 for n = 1.5, as Li et al. quote it (their Table 2) |

### Results

The primary vortex, the minimum of the stream function ψ and where it lies (the stationary point of
the quadratic through the lowest node and its eight neighbours), against the references; the order
is ψ's, from the three grids:

| Re | n | ψ, N = 64 | N = 128 | N = 256 | order | Li et al. | centre, N = 256 | Neofytou | Li et al. |
|---|---|---|---|---|---|---|---|---|---|
| 100 | 0.5 | −0.06347 | −0.06502 | −0.06557 | 1.47 | −0.0648 | 0.71551, 0.78045 | 0.7166, 0.7804 | 0.7168, 0.7826 |
| 100 | 0.75 | −0.08848 | −0.08914 | −0.08931 | 1.97 | – | 0.65527, 0.74673 | 0.6577, 0.7478 | 0.6576, 0.7498 |
| 100 | 1 | −0.10321 | −0.10345 | −0.10350 | 2.05 | −0.1023 | 0.61576, 0.73732 | 0.6123, 0.7359 | 0.6166, 0.7379 |
| 100 | 1.5 | −0.11721 | −0.11722 | −0.11723 | 0.89 | −0.1152 | 0.56104, 0.72940 | 0.5647, 0.7240 | 0.5628, 0.7282 |
| 500 | 0.5 | −0.05567 | −0.06011 | −0.06243 | 0.93 | −0.0611 | 0.57710, 0.54642 | 0.5731, 0.5490 | 0.5793, 0.5497 |
| 500 | 1 | −0.11286 | −0.11478 | −0.11526 | 1.98 | – | 0.54600, 0.59388 | 0.5494, 0.5935 | 0.5467, 0.5947 |
| 500 | 1.5 | −0.13006 | −0.13043 | −0.13052 | 1.97 | −0.1284 | 0.54828, 0.63770 | 0.5495, 0.6380 | 0.5495, 0.6378 |

On 256² our vortex centres are within 0.0065 of Neofytou's and 0.0039 of Li et al.'s in all seven
cases, which is about as far apart as those two lie (up to 0.0062). Our ψ is 1.2% to 2.2% stronger
than Li et al.'s in the five cases they give, the Newtonian one included. Li et al.'s own
comparison puts theirs 0.7% and 1.5% below Bell & Surana's at n = 1 and 1.5, which ours matches to
0.5% and 0.2%. ψ converges at second order (orders 1.97 to 2.05), except where the fluid thins
most, at n = 0.5: there at order 1.5 at Re = 100, and 0.9 at Re = 500, where it still changes by
3.9% from 128² to 256². At Re = 100, n = 1.5, ψ changes by only 2 × 10⁻⁵ from 64² to 256², too
little for its order to mean anything. The steady states take from 753 steps (Re = 100, n = 1.5,
64²) to 23652 (Re = 500, n = 0.5, 256²).

![Power-law fluids at Re = 100](../../results/power_law_re100.png)

At Re = 100 on 256², the shear-thinning fluid (n = 0.5, left) is thinnest under the lid and
reaches the cap in the floor's corners, and its vortex lies nearer the lid's downstream corner. The
shear-thickening one (n = 1.5, right) is thickest under the lid and thinnest in the floor's corners
and inside the vortex.

## Running it

```bash
julia --project=examples -e 'using Pkg; Pkg.instantiate()'                 # once
julia --project=examples examples/non_newtonian_cavity/syrakos_creeping.jl     # Bn = 2, Re = 0 (about a minute)
julia --project=examples examples/non_newtonian_cavity/syrakos_re1000.jl       # Bn = 10, Re = 1000 (about 4 minutes)
julia --project=examples examples/non_newtonian_cavity/power_law.jl            # Re = 100 and 500 (about half an hour)
```

Each script prints its tables and writes its figures to `results/`; each takes the grids as
arguments (`syrakos_re1000.jl 64 128`, say), 64, 128 and 256 by default.

## CI check

[test.jl](test.jl) runs with the test suite:

- the reference tables are complete and well formed, and the helpers give known answers (the
  centreline's interpolation, the strain rate and stress of a uniform shear, its L¹ norm, the
  minimum of a known stream function);
- the Bingham plastic at Re = 1000, Bn = 10 on 32 × 32 cells: steady and divergence-free, within
  0.025 of Syrakos et al.'s centreline (0.017 below y = 0.96), unyielded at the floor, where it
  barely moves (|u| < 6 × 10⁻⁴ at y = 0.1 and 0.2), and yielded under the lid;
- in creeping flow at Bn = 2 on 32 × 32 cells, within 0.01 of their 256 × 256 centreline;
- at Re = 100 the shear-thinning fluid's vortex (n = 0.5) on 32² and 64² cells, closing on Li et
  al.'s centre and strength, and the shear-thickening one's (n = 1.5) on 32², within 0.003 of Li et
  al.'s centre and 10⁻³ of Bell & Surana's ψ.
