# Differentially heated cavity

Air (Pr = 0.71) in a square cavity whose west wall is hot (θ = +1/2) and east wall cold
(θ = −1/2), with the floor and ceiling insulated and no slip on every wall. The fluid rises along
the hot wall, crosses under the ceiling, sinks along the cold wall and returns along the floor:
one clockwise cell. As the Rayleigh number Ra = gβΔT L³/(νκ) grows, the motion gathers into thin
layers on the heated walls around a core that is still and stratified. De Vahl Davis's (1983)
benchmark covers Ra = 10³ to 10⁶; Le Quéré (1991) took it to 10⁸, where the flow is still steady.

The problem is `DifferentiallyHeatedCavity(Ra = Ra, Pr = 0.71)`, in free-fall units (velocity
√(gβΔT L)). The references use κ/L as the unit of velocity, so the tables multiply velocities and
the stream function by √(Ra Pr); Nusselt numbers are the same in both.

## Reference data

In [helpers.jl](helpers.jl):

| Source | Ra | Method |
|---|---|---|
| de Vahl Davis (1983), *Int. J. Numer. Methods Fluids* 3, 249–264, Table V | 10³–10⁶ | finite differences on up to 81 × 81 points, extrapolated |
| Hortmann, Perić & Scheuerer (1990), *Int. J. Numer. Methods Fluids* 11, 189–207 | 10⁴–10⁶ | finite volumes with multigrid, extrapolated |
| Le Quéré (1991), *Comput. Fluids* 20, 29–41 | 10⁶–10⁸ | Chebyshev pseudo-spectral |

Hortmann et al.'s values are as Liu, He, Li & Li quote them (arXiv:1510.08224, Table 3), Le
Quéré's at 10⁶ and 10⁷ as Leal & Pérez Guerrero quote them (ENCIT 2000, Table 1), and at 10⁸ as
Wang, Tao & Guo do (arXiv:1412.2866, Table 3).

The quantities: ψ_mid, the stream function at the centre; ψ_max, its largest magnitude, and where
(the flow is centro-symmetric, so of its two extrema the one left of the centre is reported); u_max,
the largest u on the vertical centreline, and its height; v_max, the largest v on the horizontal
centreline, and its x; Nu, the hot wall's average Nusselt number; Nu_max, its largest local
Nusselt number, and its height.

## Results

MAC2 with central convection and RK3CN, from rest at θ = 0 to a residual of 1e-7, on three grids,
each twice as fine as the last; the observed order is from the three and the second-order
extrapolation from the two finest. The boundary layers thin as Ra^(−1/4), so the grids grow with Ra.
Where a position moves by less than its last digit, its observed order is noise.

### Ra = 10³

| | N = 32 | N = 64 | N = 128 | extrapolated | order | de Vahl Davis |
|---|---|---|---|---|---|---|
| ψ_mid | 1.1836 | 1.1769 | 1.1752 | 1.1746 | 1.99 | 1.174 |
| u_max | 3.6631 | 3.6526 | 3.6502 | 3.6494 | 2.11 | 3.649 |
| at y | 0.8135 | 0.8133 | 0.8132 | 0.8132 | 2.17 | 0.813 |
| v_max | 3.711 | 3.701 | 3.698 | 3.697 | 2.22 | 3.697 |
| at x | 0.1786 | 0.1784 | 0.1783 | 0.1783 | 0.65 | 0.178 |
| Nu | 1.1199 | 1.1183 | 1.1179 | 1.1178 | 2.00 | 1.118 |
| Nu_max | 1.5153 | 1.5086 | 1.5069 | 1.5063 | 1.97 | 1.505 |
| at y | 0.0868 | 0.0879 | 0.0883 | 0.0884 | 1.59 | 0.092 |

### Ra = 10⁴

| | N = 32 | N = 64 | N = 128 | extrapolated | order | de Vahl Davis | Hortmann et al. |
|---|---|---|---|---|---|---|---|
| ψ_mid | 5.0967 | 5.0795 | 5.0751 | 5.0737 | 1.99 | 5.071 | – |
| u_max | 16.1885 | 16.1831 | 16.1835 | 16.1836 | – | 16.178 | 16.1802 |
| at y | 0.8226 | 0.8231 | 0.8232 | 0.8232 | 2.10 | 0.823 | 0.8265 |
| v_max | 19.708 | 19.641 | 19.631 | 19.627 | 2.63 | 19.617 | 19.6295 |
| at x | 0.1185 | 0.1189 | 0.1188 | 0.1188 | – | 0.119 | 0.1193 |
| Nu | 2.2680 | 2.2506 | 2.2463 | 2.2448 | 1.99 | 2.243 | 2.2448 |
| Nu_max | 3.6110 | 3.5513 | 3.5361 | 3.5311 | 1.98 | 3.528 | 3.5309 |
| at y | 0.1362 | 0.1419 | 0.1436 | 0.1442 | 1.78 | 0.143 | 0.1469 |

At 10³ and 10⁴ the stream function's extremum is at the centre, ψ_max = ψ_mid.

### Ra = 10⁵

| | N = 32 | N = 64 | N = 128 | extrapolated | order | de Vahl Davis | Hortmann et al. |
|---|---|---|---|---|---|---|---|
| ψ_mid | 9.2655 | 9.1538 | 9.1251 | 9.1156 | 1.96 | 9.111 | – |
| ψ_max | 9.7568 | 9.6527 | 9.6258 | 9.6169 | 1.96 | 9.612 | – |
| at x | 0.2848 | 0.2846 | 0.2844 | 0.2844 | 0.76 | 0.285 | – |
| at y | 0.5978 | 0.6007 | 0.6013 | 0.6015 | 2.46 | 0.601 | – |
| u_max | 35.0054 | 34.8032 | 34.7573 | 34.7420 | 2.14 | 34.73 | 34.7399 |
| at y | 0.8543 | 0.8545 | 0.8546 | 0.8546 | 2.36 | 0.855 | 0.8558 |
| v_max | 68.388 | 68.703 | 68.671 | 68.660 | – | 68.59 | 68.6396 |
| at x | 0.0636 | 0.0657 | 0.0659 | 0.0659 | 3.35 | 0.066 | 0.0657 |
| Nu | 4.6790 | 4.5615 | 4.5316 | 4.5217 | 1.98 | 4.519 | 4.5216 |
| Nu_max | 8.4196 | 7.9106 | 7.7677 | 7.7201 | 1.83 | 7.717 | 7.7201 |
| at y | 0.0659 | 0.0756 | 0.0803 | 0.0819 | 1.05 | 0.081 | 0.0820 |

### Ra = 10⁶

| | N = 64 | N = 128 | N = 256 | extrapolated | order | de Vahl Davis | Hortmann et al. | Le Quéré |
|---|---|---|---|---|---|---|---|---|
| ψ_mid | 16.6575 | 16.4556 | 16.4037 | 16.3865 | 1.96 | 16.32 | – | 16.386 |
| ψ_max | 17.0582 | 16.8759 | 16.8274 | 16.8112 | 1.91 | 16.750 | – | 16.811 |
| at x | 0.1505 | 0.1505 | 0.1504 | 0.1503 | −2.18 | 0.151 | – | 0.150 |
| at y | 0.5463 | 0.5466 | 0.5467 | 0.5468 | 0.67 | 0.547 | – | 0.547 |
| u_max | 65.4889 | 65.0065 | 64.8780 | 64.8351 | 1.91 | 64.63 | 64.8367 | – |
| at y | 0.8512 | 0.8503 | 0.8500 | 0.8499 | 1.83 | 0.850 | 0.8505 | – |
| v_max | 221.932 | 221.264 | 220.706 | 220.520 | 0.26 | 219.36 | 220.461 | – |
| at x | 0.0378 | 0.0376 | 0.0377 | 0.0378 | – | 0.0379 | 0.0390 | – |
| Nu | 9.0687 | 8.8869 | 8.8407 | 8.8253 | 1.98 | 8.800 | 8.8251 | 8.825 |
| Nu_max | 19.2934 | 18.0240 | 17.6583 | 17.5364 | 1.80 | 17.925 | 17.5360 | – |
| at y | 0.0303 | 0.0356 | 0.0382 | 0.0390 | 1.07 | 0.0378 | 0.0392 | – |

Nu and ψ converge at second order at every Ra (observed orders 1.91 to 2.00). Extrapolated, the
Nusselt numbers agree with Hortmann et al.'s to four or five digits (Nu 2.2448, 4.5217 and 8.8253
against 2.2448, 4.5216 and 8.8251; Nu_max 3.5311, 7.7201 and 17.5364 against 3.5309, 7.7201 and
17.5360) and u_max to 0.03%. At 10⁶ ψ agrees with Le Quéré's spectral solution to five
significant digits: ψ_mid 16.3865 against 16.386, ψ_max 16.8112 at (0.1503, 0.5468) against
16.811 at (0.150, 0.547). v_max converges irregularly at 10⁵ and 10⁶ (at 10⁶ its observed order
is 0.26), and on 256 cells at 10⁶ it is 0.11% above Hortmann et al.'s. De Vahl Davis's values,
extrapolated from coarser grids, are the least accurate at 10⁶: his Nu is 0.3% low and his Nu_max
2.2% high.

At a steady state every column of faces carries the hot wall's heat. The largest difference is
4.6e-8 to 1.1e-7 at 10³ and 1.3e-5 to 1.4e-5 at 10⁶, set by how close to steady the run stops.

### Ra = 10⁷ and 10⁸

(to come)

## Running it

```bash
julia --project=examples -e 'using Pkg; Pkg.instantiate()'                      # once
julia --project=examples examples/differentially_heated_cavity/benchmark.jl     # Ra = 10³ to 10⁶ (about 10 minutes)
julia --project=examples examples/differentially_heated_cavity/benchmark.jl 1e7 1e8
```

The script prints a table for each Ra given (10³ to 10⁶ by default) and writes the isotherms,
streamlines and the hot wall's local Nusselt number to `results/dhc_ra1eN.png`.

## CI check

[test.jl](test.jl) runs with the test suite:

- conduction (θ = 1/2 − x, no flow) carries one unit of heat through every column of faces, and
  the sources' Nu agree to 0.3% where they overlap;
- Ra = 10³, 10⁴ and 10⁵ on 32 × 32 cells (under a second each): steady, divergence-free, the same
  heat through every column to 1e-5, and ψ_mid, u_max, v_max and Nu within 1%, 1.5% and 4% of de
  Vahl Davis's (largest deviations observed 0.8%, 1.1% and 3.5%).
