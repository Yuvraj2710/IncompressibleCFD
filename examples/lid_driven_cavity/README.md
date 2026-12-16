# Lid-driven cavity

The unit square with its lid (y = 1) sliding at u = 1 and no slip on the other three walls;
Re = UL/ν. At Re = 100 the steady flow is one primary vortex with two tiny counter-rotating eddies
in the lower corners (stream function about 1e-5, against 0.1 for the primary vortex). By
Re = 1000 those corner eddies have grown, and the corners where the lid meets the side walls are
singular throughout. It is the standard first test of an incompressible solver.

## Reference data

| File | Contents | Source |
|---|---|---|
| [data/ghia_re100_u.csv](data/ghia_re100_u.csv) | u on x = 0.5, 17 points | Ghia, Ghia & Shin (1982), *J. Comput. Phys.* 48, 387–411, Table I |
| [data/ghia_re100_v.csv](data/ghia_re100_v.csv) | v on y = 0.5, 17 points | Ghia, Ghia & Shin (1982), Table II |
| [data/botella_re1000_u.csv](data/botella_re1000_u.csv) | u on x = 0.5 at Ghia's points | Botella & Peyret (1998), *Comput. Fluids* 27, 421–433, Table 9 |
| [data/botella_re1000_v.csv](data/botella_re1000_v.csv) | v on y = 0.5 at Ghia's points | Botella & Peyret (1998), Table 10 |

The centreline extrema at Re = 1000 (in [helpers.jl](helpers.jl)) come from Papadopoulos's
independent benchmark (acenumerics.com), which agrees with Botella & Peyret to about 1e-7 where
both tabulate values.

## Results

### Re = 100 against Ghia et al. (1982)

Largest deviation of the centreline profiles from the table (MAC2 with central convection, scored
with linear interpolation of its profiles; MAC4 with cubic; the DGSEM, K × K elements of degree p,
by its polynomials at the table's points):

| Solution | u on x = 0.5 | v on y = 0.5 |
|---|---|---|
| MAC2, N = 16 | 1.88e-2 | 1.39e-2 |
| MAC2, N = 32 | 2.04e-3 | 8.42e-3 |
| MAC2, N = 64 | 3.82e-3 | 8.56e-3 |
| MAC2, N = 128 | 4.93e-3 | 9.08e-3 |
| MAC4, N = 64 | 5.06e-3 | 9.25e-3 |
| DGSEM, K = 4, p = 4 | 2.68e-2 | 4.93e-3 |
| DGSEM, K = 8, p = 4 | 4.57e-3 | 8.84e-3 |
| DGSEM, K = 4, p = 6 | 4.70e-3 | 8.93e-3 |
| DGSEM, K = 8, p = 6 | 5.02e-3 | 9.24e-3 |

![Ghia Re=100 comparison](../../results/ghia_re100.png)

From N = 32 on, the deviation no longer falls: it approaches about 5e-3 in u and 9e-3 in v, the
accuracy of the table itself. MAC4's N = 64 and N = 128 solutions agree to 4e-5 at the table's
points, and both differ from it by up to 5.1e-3 in u (at y = 0.85) and 9.2e-3 in v (at x = 0.86).
The smaller u deviation at N = 32 is MAC2's discretization error partly cancelling the table's. The
DGSEM reaches the same plateau from 40 nodes a side (K = 8, p = 4) or 28 (K = 4, p = 6) on, and
on 8 × 8 elements of degree 6 its deviations are MAC4's to 4e-5. Ghia et al.'s data are
good for a plot but cannot measure accuracy. At Re = 1000, Botella & Peyret's can.

### Re = 1000 against Botella & Peyret (1998)

Botella & Peyret's Chebyshev solution, with the corner singularity subtracted, is accurate to
about seven digits, so it measures the true discretization error. With van Leer convection, MAC2's
centreline errors fall at second order:

| N | u on x = 0.5 | order | v on y = 0.5 | order |
|---|---|---|---|---|
| 64 | 2.05e-2 | – | 2.85e-2 | – |
| 128 | 5.25e-3 | 1.97 | 8.33e-3 | 1.77 |
| 256 | 1.24e-3 | 2.08 | 2.10e-3 | 1.99 |

At N = 256 the u error is five times smaller than the deviation of Ghia et al.'s own Re = 1000
table from the same reference (6.3e-3). The centreline extrema converge at second order too: at
N = 256, u_min = −0.38791 at y = 0.1720, against −0.38857 at y = 0.1717.

MAC4's centrelines converge at close to fourth order despite the corner singularities. They are
scored with cubic interpolation of the profiles, since linear interpolation adds an O(h²) error of
its own:

| N | u on x = 0.5 | order | v on y = 0.5 | order |
|---|---|---|---|---|
| 32 | 1.63e-2 | – | 4.40e-2 | – |
| 64 | 2.89e-3 | 2.50 | 2.84e-3 | 3.95 |
| 128 | 1.66e-4 | 4.12 | 2.07e-4 | 3.78 |

At N = 128 the u error is 7.5 times smaller than MAC2's at N = 256, and the extrema are within
about 1e-4 of the reference: u_min = −0.38845 at y = 0.1717, against −0.38857 at y = 0.1717. MAC4
at N = 128 reaches the steady state in 70 s, against 371 s for MAC2 at N = 256.

The DGSEM is scored by its polynomials at the reference points, the walls included. On 8 × 8
elements, raising the degree p:

| p | nodes per side | u on x = 0.5 | v on y = 0.5 |
|---|---|---|---|
| 4 | 40 | 8.86e-2 | 4.10e-2 |
| 5 | 48 | 3.00e-2 | 1.71e-2 |
| 6 | 56 | 3.25e-3 | 4.64e-3 |
| 7 | 64 | 2.50e-3 | 2.20e-3 |
| 8 | 72 | 1.54e-3 | 1.63e-3 |

Under-resolved, its largest errors are the velocities on the walls, which it imposes weakly: on
8 × 8 elements of degree 4 the lid moves at 1.089 at x = 0.5, and v on the east wall is −0.031 at
y = 0.5. From p = 6 on the boundary layers are resolved, and the errors fall algebraically, as the
lid's corner singularities allow. At 64 nodes a side (p = 7) the DGSEM is a little closer to the
reference than MAC4 on 64 × 64 cells. Refining the elements instead, at p = 4, the errors fall
from 8 × 8 elements to 16 × 16 at orders 4.15 (u) and 3.07 (v), to 5.00e-3 and 4.89e-3, with
u_min = −0.38637 at y = 0.1724.

## Running it

```bash
julia --project=examples -e 'using Pkg; Pkg.instantiate()'           # once
julia --project=examples examples/lid_driven_cavity/ghia_re100.jl       # Re = 100 against Ghia et al.
julia --project=examples examples/lid_driven_cavity/botella_re1000.jl   # Re = 1000, MAC2, MAC4 and the DGSEM (about 14 min)
```

Each script prints its tables and writes its figures to `results/`.

## CI check

[test.jl](test.jl) runs with the test suite:

- the reference tables are complete (17 points each), and the scoring helpers give known answers
  (a profile shifted by ±0.01 scores 0.01, a DGSEM solution's polynomials too; the vertex of a
  sampled parabola);
- Re = 100 against Ghia et al., MAC2 at N = 32, MAC4 at N = 16 and the DGSEM on 4 × 4 elements of
  degree 6: steady, divergence-free, and within 8e-3 (u) and 1.2e-2 (v) of the table;
- Re = 1000 against Botella & Peyret, MAC2 with van Leer at N = 32 and 64: errors at N = 64 below
  0.026 (u) and 0.035 (v), about 20% above those observed, observed orders above 1.5 and 1.4, the
  three extrema and their locations (within a cell), and no net flux through either centreline;
- MAC4 at N = 48: errors below 8e-3 (6.96e-3 and 6.90e-3 observed);
- the DGSEM on 8 × 8 elements of degree 6: errors below 4e-3 (u) and 5.6e-3 (v), about 20% above
  those observed (3.25e-3 and 4.71e-3), and the three extrema within 3e-3, 3e-3 and 6e-3 of the
  reference and 2e-3 of their locations.
