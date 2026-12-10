# Mixed convection in a lid-driven cavity

Iwatsu, Hyun & Kuwahara's (1993) cavity: the lid-driven cavity with its lid (y = 1, sliding at
u = 1) hot, θ = +1/2, and its floor cold, θ = −1/2; the sides are insulated and Pr = 0.71. The hot
fluid lies over the cold, so the stratification is stable, and the lid's stirring works against
it. The Richardson number Ri = Gr/Re² measures the contest: at Ri ≪ 1 the flow is the lid-driven
cavity's, mixing the temperature through most of the cavity; at Ri ≫ 1 the stirring is confined to
a layer under the lid, and below it the fluid is nearly still and the heat crosses by conduction.

In the lid's units (the side L, the lid speed U) the buoyancy is Ri θ ĵ and the diffusivity
1/(Re Pr). [helpers.jl](helpers.jl) adds the temperature to `LidDrivenCavity` with `WithScalars`:
a `Scalar` with `Dirichlet` conditions on the lid and floor, `Neumann` on the sides, and
`Buoyancy(expansion = Gr / Re^2)`.

## Reference data

The lid's average Nusselt number, Nu = ∫₀¹ ∂θ/∂y dx along it, at Re = 100, 400 and 1000 and
Gr = 10², 10⁴ and 10⁶ (in [helpers.jl](helpers.jl)):

| Source | Cases |
|---|---|
| Iwatsu, Hyun & Kuwahara (1993), *Int. J. Heat Mass Transfer* 36, 1601–1608 | all but Re = 100, Gr = 10⁶ |
| Sharif (2007), *Appl. Therm. Eng.* 27, 1036–1042 | Re = 400 and 1000 |
| Abu-Nada & Chamkha (2010), *Eur. J. Mech. B Fluids* 29, 472–482 | Gr = 10² |

Iwatsu et al.'s paper is paywalled; their values are quoted in Ambethkar & Kushawaha (2017),
*Int. J. Heat Technol.* 35, 235–242 (arXiv:1705.00707), Table 1 (Gr = 10⁴), Mekroussi et al.
(2017), *Int. J. Heat Technol.* 35, 1023–1033, Table 1 (Re = 400 and 1000), and Korukçu (2024),
*Processes* 12, 1079, Table 3 (Gr = 10²). Sharif's values are as Mekroussi et al. quote them, and
Abu-Nada & Chamkha's as Korukçu does.

## Results

MAC2 with central convection and RK3CN, from rest at θ = 0 to a residual of 1e-7, on 32, 64 and 128
cells across, with the observed order from the three and the second-order extrapolation from the two
finest:

| Gr = 10² | N = 32 | N = 64 | N = 128 | extrapolated | order | Iwatsu | Sharif | Abu-Nada |
|---|---|---|---|---|---|---|---|---|
| Re = 100 | 2.0286 | 2.0373 | 2.0393 | 2.0399 | 2.18 | 1.94 | – | 2.09 |
| Re = 400 | 3.9579 | 4.0605 | 4.0855 | 4.0938 | 2.04 | 3.84 | 4.05 | 4.16 |
| Re = 1000 | 6.2066 | 6.4998 | 6.5920 | 6.6228 | 1.67 | 6.33 | 6.55 | 6.55 |

| Gr = 10⁴ | N = 32 | N = 64 | N = 128 | extrapolated | order | Iwatsu | Sharif |
|---|---|---|---|---|---|---|---|
| Re = 100 | 1.3897 | 1.3977 | 1.3996 | 1.4002 | 2.08 | 1.34 | – |
| Re = 400 | 3.6904 | 3.8158 | 3.8464 | 3.8565 | 2.04 | 3.62 | 3.82 |
| Re = 1000 | 6.1494 | 6.4487 | 6.5430 | 6.5744 | 1.67 | 6.29 | 6.50 |

| Gr = 10⁶ | N = 32 | N = 64 | N = 128 | extrapolated | order | Iwatsu | Sharif |
|---|---|---|---|---|---|---|---|
| Re = 100 | 1.0184 | 1.0199 | 1.0203 | 1.0204 | 1.91 | – | – |
| Re = 400 | 1.1654 | 1.1771 | 1.1811 | 1.1825 | 1.53 | 1.22 | 1.17 |
| Re = 1000 | 1.6242 | 1.7158 | 1.7639 | 1.7799 | 0.93 | 1.77 | 1.81 |

Nu converges at close to second order (observed 1.5 to 2.2), except at Re = 1000, Gr = 10⁶ (0.93),
where the layer under the lid is thinnest and the extrapolation is the least certain. The
extrapolated values are within 1.2% of Sharif's in five of his six cases (1.7% below at Re = 1000,
Gr = 10⁶) and within 2.4% of Abu-Nada & Chamkha's. Iwatsu et al.'s values at Gr ≤ 10⁴ lie 4.3% to
6.2% below these, as they lie 3.2% to 5.2% below Sharif's and 3.4% to 7.7% below Abu-Nada &
Chamkha's: the later studies agree with each other, and with this code, better than with the
original.

The heat the lid gives the fluid is the heat the floor takes: at Re = 400, Gr = 10⁴ on 128 cells,
3.846365 and 3.846352, the difference set by how close to steady the run stops.

## Running it

```bash
julia --project=examples -e 'using Pkg; Pkg.instantiate()'   # once
julia --project=examples examples/mixed_convection/iwatsu.jl     # N = 32 to 128 (about half an hour)
julia --project=examples examples/mixed_convection/iwatsu.jl 64  # N = 32 and 64 (about 3 minutes)
```

The script prints the tables above and the lid and floor's heat at Re = 400, Gr = 10⁴, and writes
the streamlines and isotherms at Re = 400 for each Gr to `results/mixed_re400.png`.

## CI check

[test.jl](test.jl) runs with the test suite:

- the problem's buoyancy is Gr/Re², its diffusivity 1/(Re Pr), and its lid and floor at +1/2
  and −1/2;
- Re = 100 on 32 cells at Gr = 10², 10⁴ and 10⁶ (about a second each): steady, divergence-free,
  the lid's and floor's Nu equal to 1e-5, Nu falling as Gr grows, between Iwatsu et al.'s and
  Abu-Nada & Chamkha's at Gr = 10², within 5% of Iwatsu et al.'s at 10⁴, and close to conduction
  (between 1 and 1.05) at 10⁶.
