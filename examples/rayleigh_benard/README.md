# Rayleigh–Bénard convection

A fluid (Pr = 0.71) between a hot floor, θ = +1/2, and a cold ceiling, θ = −1/2, both no-slip:
`RayleighBenard`, in free-fall units (velocity √(gβΔT H), the height H = 1). Two problems:

- **The onset of convection.** In an infinite layer the fluid stays at rest, the heat crossing it
  by conduction (θ = 1/2 − y), until the Rayleigh number Ra = gβΔT H³/(νκ) reaches 1707.762; there
  rolls of wavenumber 3.117 begin to grow (Chandrasekhar 1961). Here the layer is one critical
  wavelength long, 2π/3.117, and periodic along it. It starts from conduction plus the
  perturbation a cos(kx) sin(πy), a = 1e-4, which is close to the critical mode, so by t = 10 the
  mode is all that is left of it. The growth rate is the slope of log ‖v‖ from t = 10 to 30, and on
  each grid the critical Ra is where it vanishes (the secant method).
- **The box heated from below.** The square box of Ouertatani et al. (2008), its sides insulated, at
  Ra = 10⁴, 10⁵ and 10⁶. It starts from conduction, the perturbation lifting the fluid at the west
  wall, and settles into one steady roll rising there.

## Reference data

In [helpers.jl](helpers.jl):

| Source | Gives |
|---|---|
| Chandrasekhar (1961), *Hydrodynamic and Hydromagnetic Stability*, §15 | the onset between rigid plates: Ra_c = 1707.762 at k_c = 3.117, whatever Pr |
| Ouertatani, Ben Cheikh, Ben Beya & Lili (2008), *C. R. Mécanique* 336, 464–470: finite volumes with multigrid on a non-uniform 256 × 256 grid | the box: Nu averaged over the floor and over the ceiling, the largest u on the vertical centreline and the largest downward v on the horizontal one (as speeds) with their positions (Tables 4 and 5), and the floor's largest local Nu with its position (text) |

## Results

MAC2 with central convection and RK3CN.

### Onset

The growth rate (free-fall units) of the critical mode:

| N (cells across the layer) | Ra = 1600 | Ra = 1700 | Ra = 1800 |
|---|---|---|---|
| 16 (32 × 16) | −0.015051 | 0.005046 | 0.023464 |
| 32 (64 × 32) | −0.020009 | 0.000183 | 0.018688 |
| 64 (128 × 64) | −0.021288 | −0.001073 | 0.017453 |
| 128 (256 × 128) | −0.021610 | −0.001390 | 0.017142 |

and the Rayleigh number at which it vanishes:

| N | Ra_c | error |
|---|---|---|
| 16 | 1674.042 | −33.720 |
| 32 | 1699.055 | −8.707 |
| 64 | 1705.567 | −2.195 |
| 128 | 1707.212 | −0.550 |
| extrapolated from 32, 64, 128 | 1707.760 | −0.002 |
| linear theory | 1707.762 | |

The error falls by close to four with each halving of the cells (3.87, 3.97 and 3.99; observed
order 1.99 from the three finest), and extrapolated at second order it is 0.002, in the last digit
the theory gives. The discrete onset lies below the true one on every grid: the coarser grid lets
the rolls grow at smaller Ra (at Ra = 1700, they grow on 16 and 32 cells and decay on 64 and 128).

### The box

The runs go from the perturbed conduction state to a residual of 1e-7 on 64, 128 and 256 cells
across; the tables give the observed order from the three and the second-order extrapolation from
the two finest. On 32 cells the flow at Ra = 10⁶ never settles: its boundary layers are two cells
thick. Where a position moves by less than its last digit, its observed order is noise.

| Ra = 10⁴ | N = 64 | N = 128 | N = 256 | extrapolated | order | Ouertatani et al. |
|---|---|---|---|---|---|---|
| Nu, floor | 2.1610 | 2.1588 | 2.1583 | 2.1581 | 2.00 | 2.1581 |
| Nu, ceiling | 2.1610 | 2.1588 | 2.1583 | 2.1581 | 2.00 | 2.1580 |
| u_max | 0.25157 | 0.25147 | 0.25145 | 0.25145 | 2.10 | 0.25228 |
| at y | 0.8036 | 0.8036 | 0.8036 | 0.8036 | – | 0.8023 |
| v_max | 0.26360 | 0.26348 | 0.26345 | 0.26344 | 1.86 | 0.26369 |
| at x | 0.8247 | 0.8247 | 0.8247 | 0.8247 | – | 0.8263 |
| Nu_max | 3.032 | 3.025 | 3.023 | 3.023 | 1.99 | 3.023 |
| at x | 0.7176 | 0.7172 | 0.7170 | 0.7170 | 1.98 | 0.7183 |

| Ra = 10⁵ | N = 64 | N = 128 | N = 256 | extrapolated | order | Ouertatani et al. |
|---|---|---|---|---|---|---|
| Nu, floor | 3.9164 | 3.9120 | 3.9109 | 3.9105 | 1.99 | 3.9103 |
| Nu, ceiling | 3.9164 | 3.9120 | 3.9109 | 3.9105 | 1.99 | 3.9103 |
| u_max | 0.34348 | 0.34413 | 0.34430 | 0.34436 | 1.92 | 0.34434 |
| at y | 0.8634 | 0.8635 | 0.8636 | 0.8636 | 1.00 | 0.8636 |
| v_max | 0.37490 | 0.37544 | 0.37561 | 0.37566 | 1.64 | 0.37569 |
| at x | 0.8968 | 0.8972 | 0.8972 | 0.8972 | – | 0.8973 |
| Nu_max | 6.121 | 6.078 | 6.068 | 6.064 | 1.98 | 6.065 |
| at x | 0.7006 | 0.6984 | 0.6979 | 0.6977 | 1.95 | 0.6993 |

| Ra = 10⁶ | N = 64 | N = 128 | N = 256 | extrapolated | order | Ouertatani et al. |
|---|---|---|---|---|---|---|
| Nu, floor | 6.1582 | 6.2815 | 6.3056 | 6.3136 | 2.36 | 6.3092 |
| Nu, ceiling | 6.1582 | 6.2815 | 6.3056 | 6.3136 | 2.36 | 6.3092 |
| u_max | 0.35606 | 0.36664 | 0.36908 | 0.36990 | 2.12 | 0.37088 |
| at y | 0.8940 | 0.9011 | 0.9024 | 0.9029 | 2.34 | 0.9036 |
| v_max | 0.39141 | 0.40231 | 0.40460 | 0.40537 | 2.25 | 0.40600 |
| at x | 0.9351 | 0.9361 | 0.9364 | 0.9364 | 2.16 | 0.9359 |
| Nu_max | 11.580 | 11.703 | 11.699 | 11.698 | – | 11.690 |
| at x | 0.6314 | 0.6446 | 0.6468 | 0.6475 | 2.58 | 0.6448 |

The Nusselt numbers and velocity maxima converge at observed orders of 1.64 to 2.36, except Nu_max
at 10⁶, which changes by 0.03% from N = 128 to 256. Extrapolated, the Nusselt numbers are within
0.02% of Ouertatani et al.'s at Ra = 10⁴ and 10⁵ and 0.07% above them at 10⁶. The velocity maxima
agree with theirs to 0.01% at 10⁵ and lie below them at 10⁴ (u_max by 0.33%, v_max by 0.09%) and at
10⁶ (by 0.26% and 0.16%). At 10⁴ the difference is larger than our grids' error: u_max is 0.25157,
0.25147 and 0.25145 on the three.

### The DGSEM

The onset on `DGSEM(Kx, Ky, p)`, Kx × Ky elements with Ky across the layer, by the same runs:

| Elements | p | Ra = 1600 | Ra = 1700 | Ra = 1800 | Ra_c | error |
|---|---|---|---|---|---|---|
| 2 × 1 | 4 | −0.032873 | −0.012629 | 0.005936 | 1767.104 | 59.342 |
| 2 × 1 | 5 | −0.021674 | −0.001450 | 0.017087 | 1707.520 | −0.242 |
| 2 × 1 | 6 | −0.021718 | −0.001494 | 0.017041 | 1707.754 | −0.008 |
| 2 × 1 | 7 | −0.021718 | −0.001496 | 0.017038 | 1707.763 | 0.001 |
| 2 × 1 | 8 | −0.021718 | −0.001496 | 0.017038 | 1707.762 | −0.000 |
| 4 × 2 | 4 | −0.021729 | −0.001506 | 0.017028 | 1707.816 | 0.054 |
| 4 × 2 | 6 | −0.021718 | −0.001496 | 0.017038 | 1707.762 | −0.000 |

With one element across the layer the error falls from 59 at degree 4, five nodes across, to 0.24
at degree 5 and 0.008 at degree 6, and at degrees 7 and 8 the critical Ra is within 0.001 of the
theory's. The growth rates settle to six decimals from degree 7 on 2 × 1 elements and degree 6 on
4 × 2; MAC2's on 256 × 128 cells are still about 1e-4 from them. The error changes sign from mesh
to mesh, where MAC2's grids all put the onset below the true one.

The box on `DGSEM(8, p)`, 8 × 8 elements of degree p = 4, 6 and 8, from the same start to a
residual of 1e-7, is scored from its polynomials ([../dgsem.jl](../dgsem.jl)): the centrelines'
maxima by zooming in on them, and the Nusselt numbers from `wall_gradient` on the floor and the
ceiling, integrated by their quadrature. At degree 8:

| | Ra = 10⁴ | 10⁵ | 10⁶ |
|---|---|---|---|
| Nu, floor | 2.1581 | 3.9105 | 6.3134 |
| u_max | 0.25144 | 0.34436 | 0.36989 |
| at y | 0.8036 | 0.8636 | 0.9027 |
| v_max | 0.26344 | 0.37566 | 0.40534 |
| at x | 0.8247 | 0.8972 | 0.9366 |
| Nu_max | 3.023 | 6.064 | 11.696 |
| at x | 0.7170 | 0.6977 | 0.6475 |

These are MAC2's extrapolations to 0.01%, but for Nu_max at 10⁶ (11.696 against 11.698), whose
convergence on MAC2's grids is irregular. Degree 4 is within 0.004% of degree 8 at 10⁴ and 0.1% at
10⁵, but at 10⁶ the boundary layers are too thin for it: its Nu is 3.8% low (6.0748), and degree 6
is still 0.2% high (6.3250). Like MAC2's, the DGSEM's Nusselt numbers are within 0.01% of
Ouertatani et al.'s at 10⁴ and 10⁵ and 0.07% above at 10⁶, and its velocity maxima lie below
theirs at 10⁴ (u_max by 0.33%, v_max by 0.09%) and 10⁶ (by 0.27% and 0.16%), while at 10⁵ they
agree to 0.01%. The two discretizations agree with each other far better than with Ouertatani et
al., whose u_max at 10⁴ is 0.33% above both.

The velocity's divergence is at most 4e-14 at the nodes. The ceiling takes the floor's heat to
rounding (at most 6.4e-14), at every step and not only at the steady state: the scalar is
conserved, and the flow, centro-symmetric, keeps the total heat at zero. Degree 8 takes about 6.5
minutes at 10⁶.

## Running it

```bash
julia --project=examples -e 'using Pkg; Pkg.instantiate()'           # once
julia --project=examples examples/rayleigh_benard/onset.jl            # N = 16 to 128 (about 15 minutes)
julia --project=examples examples/rayleigh_benard/onset.jl 64         # N = 16 to 64 (about a minute)
julia --project=examples examples/rayleigh_benard/ouertatani.jl       # the box at Ra = 10⁴, 10⁵ and 10⁶ (about an hour and a half)
julia --project=examples examples/rayleigh_benard/ouertatani.jl 1e5   # one Ra
julia --project=examples examples/rayleigh_benard/onset.jl dgsem      # the onset on the DGSEM (about 10 seconds)
julia --project=examples examples/rayleigh_benard/ouertatani.jl dgsem # the box on the DGSEM, p = 4, 6 and 8 (about 12 minutes)
```

onset.jl prints the tables above and writes the error of the critical Ra against the grid to
`results/rb_onset.png`; ouertatani.jl prints a table for each Ra and writes the isotherms and
streamlines to `results/rb_box_ra1eN.png`. Given `dgsem`, onset.jl prints the DGSEM's table
instead, and ouertatani.jl runs the DGSEM at p = 4, 6 and 8 for each Ra given after it (10⁴, 10⁵
and 10⁶ by default) and prints a table for each against Ouertatani et al.'s, with the floor's heat
less the ceiling's; neither writes a figure.

## CI check

[test.jl](test.jl) runs with the test suite:

- the onset on 16 and 32 cells (a few seconds): the critical mode decays at Ra = 1600 and grows at
  1800, and the critical Ra is within 40 and 10 of 1707.762, its error falling by 3.5 to 4.5 from
  one grid to the next (observed 33.7, 8.7 and 3.9);
- the box at Ra = 10⁴ on 32 cells (a few seconds): steady, divergence-free, the same heat through
  floor and ceiling, and Nu, u_max and v_max within 1% of Ouertatani et al.'s (observed 0.54%,
  0.16% and 0.20%);
- the onset on the DGSEM, 2 × 1 elements of degree 6 (about a second): the critical mode decays at
  Ra = 1600 and grows at 1800, and the critical Ra is within 0.05 of 1707.762 (observed 0.008);
- the box at Ra = 10⁴ on the DGSEM, 8 × 8 elements of degree 4 (a few seconds): steady,
  divergence-free, the same heat through floor and ceiling to rounding, Nu, u_max and v_max within
  0.5% of Ouertatani et al.'s (observed 0.001%, 0.33% and 0.10%) and within 0.01% of MAC2's
  extrapolations.
