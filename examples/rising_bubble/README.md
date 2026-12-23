# Rising bubble

The two rising bubbles of Hysing et al. (2009), a benchmark of two-fluid flow: `RisingBubble`, in
the box [0, 1] × [0, 2], no-slip at the bottom and the top and free-slip at the sides, a circular
bubble of radius 0.25 centred at (0.5, 0.5) rises under the gravity g = 0.98 through a heavier
fluid, both at rest at first.

| Case | densities | viscosities | surface tension |
|---|---|---|---|
| 1 | 1000 and 100 | 10 and 1 | 24.5 |
| 2 | 1000 and 1 | 10 and 0.1 | 1.96 |

The fluid around is φ = 1 and the bubble φ = −1, their densities and viscosities given by the
phase field's `TwoFluids`. The runs go with RK3CN at its default step from rest to t = 3, on
N × 2N cells, the interface 2ε wide for ε = 2h, with the mobility M = 1e-5 on every grid. In case 1
the bubble settles into an ellipse; in case 2, of density ratio 1000 and less surface tension, it
spreads into a skirt that trails two thin filaments.

With `vof = true` a volume fraction c of the fluid around tells the fluids apart instead, the
bubble c = 0 and the interface sharp, in the same runs without ε or M: the density follows c
smoothed over the 3 × 3 cells around each cell, the viscosity is harmonic in c, and every
projection is settled (`VolumeOfFluid`,
[src/mac/volume_of_fluid.jl](../../src/mac/volume_of_fluid.jl)). With `level_set = true` a
conservative level set ψ of the fluid around does (`ConservativeLevelSet`, Olsson & Kreiss 2005):
ψ = ½(1 + tanh(d/(2ε))) of the signed distance d from the interface with ε = h, carried in flux form
and reinitialized after each half-step, the density linear in ψ and the viscosity harmonic, every
projection settled too ([src/mac/level_set.jl](../../src/mac/level_set.jl)).

The benchmark's quantities, as Hysing et al. define them:

- the centre of mass's height y_c and the rise velocity v_c, weighted here by the bubble's fraction
  (1 − φ)/2, 1 − c or 1 − ψ;
- the circularity, the perimeter of the circle of the bubble's area over the bubble's perimeter,
  2√(πA)/P, from the φ = 0 contour by marching squares, or from the volume 1 − c and the length of
  the interface's PLIC segments. These give a circle's perimeter within 0.3% on 32 × 64 cells,
  unless it runs nearly along the cells' sides, as the bubble does at first: centred at a node with
  a radius of whole cells, its perimeter falls short by 1.5 cells, so its circularity starts at
  1.028 on 32 × 64 cells and 1.014 on 64 × 128. With a level set, from the volume 1 − ψ and the
  length of the 0.5-contour's segments: the volume exceeds the circle's area by the profile's
  π³ε²/3 (5.1% on 32 × 64 cells and 1.3% on 64 × 128) while the contour's perimeter is within 0.1%,
  so its circularity starts at 1.026 and 1.0066.

## Reference data

| Source | Gives |
|---|---|
| The FEATFLOW benchmark pages, [wwwold.mathematik.tu-dortmund.de/~featflow](https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/bubble.html) | the time series of the three groups of Hysing et al. (2009), TP2D (Dortmund), FreeLIFE (Lausanne) and MooNMD (Magdeburg), on each group's finest mesh: rising_bubble.jl downloads them into `data/` on its first run (the site states no licence, so the repository does not store them) |
| Aland & Voigt (2012), *Int. J. Numer. Meth. Fluids* 69, 747–761, Tables V and XII | the same quantities by three diffuse-interface models, finite elements refined at the interface: here their Model 3, Abels, Garcke & Grün's, whose momentum carries the mass flux J·∇u as this one does, with ε = 0.005. In case 2 they compare over t ≤ 2, where the groups agree; the last column of their Table XII, headed y_c(t = 3), is at t = 2, its reference value 0.9154 being MooNMD's then |

## Results

**Case 1** (density ratio 10): the least circularity and its time, the peak rise velocity and its
time, and the centre of mass's height at t = 3:

| | c_min | t | v_max | t | y_c(3) |
|---|---|---|---|---|---|
| TP2D | 0.9012 | 1.904 | 0.2417 | 0.921 | 1.0813 |
| FreeLIFE | 0.9011 | 1.875 | 0.2421 | 0.931 | 1.0799 |
| MooNMD | 0.9013 | 1.900 | 0.2417 | 0.924 | 1.0817 |
| Aland & Voigt, Model 3, ε = 0.005 | 0.9045 | 1.946 | 0.2401 | 0.946 | 1.0785 |
| N = 64, ε = 0.03125 (737 steps) | 0.9343 | 1.991 | 0.2144 | 1.014 | 1.0239 |
| N = 128, ε = 0.015625 (2085 steps) | 0.9127 | 1.931 | 0.2328 | 0.941 | 1.0589 |
| N = 256, ε = 0.0078125 (5896 steps) | 0.9069 | 1.930 | 0.2380 | 0.920 | 1.0727 |
| VOF, N = 64 (737 steps) | 0.8994 | 1.763 | 0.2425 | 0.924 | 1.0838 |
| VOF, N = 128 (2085 steps) | 0.9011 | 1.881 | 0.2422 | 0.921 | 1.0830 |
| VOF, N = 256 (5896 steps) | 0.9013 | 1.860 | 0.2420 | 0.920 | 1.0825 |
| LS, N = 64 (737 steps) | 0.8922 | 1.783 | 0.2363 | 0.904 | 1.0717 |
| LS, N = 128 (2085 steps) | 0.8979 | 1.850 | 0.2414 | 0.911 | 1.0792 |
| LS, N = 256 (5896 steps) | 0.9006 | 1.880 | 0.2422 | 0.920 | 1.0822 |

Each quantity nears the groups' as the grid and the interface are refined: on 256 cells the least
circularity is 0.6% above TP2D's, the peak rise velocity 1.5% below and the centre of mass 0.8%
below, at times within 0.03 of TP2D's. Aland & Voigt's Model 3, with an interface 0.64 times as
wide, lies between these and the groups' in all three.

With a volume fraction the bubble is within 0.33% of TP2D's in all three on 64 cells already, where
the phase field is 3.7% to 11% off, and on 256 cells its least circularity and peak rise velocity
lie within the groups' spread and its centre of mass at t = 3 is 0.11% above TP2D's (0.0008 above
MooNMD's, the groups' highest). Its least circularity comes a little early, at t = 1.86 against
the groups' 1.875 to 1.904.

With a level set each quantity nears TP2D's as the grid, and the profile with it, is refined: on 64
cells it is 0.9% to 2.2% off, between the phase field and the volume fraction, and on 256 cells
within 0.21% (the least circularity 0.07% below, the peak rise velocity 0.21% above and the centre
of mass 0.08% above), at times within 0.03 of TP2D's.

**Case 2** (density ratio 1000), the same quantities, with the largest rise velocity after t = 1.5:

| | c_min | t | v_max | t | v_max after 1.5 | t | y_c(3) |
|---|---|---|---|---|---|---|---|
| TP2D | 0.5869 | 2.400 | 0.2524 | 0.733 | 0.2434 | 2.071 | 1.1380 |
| FreeLIFE | 0.4647 | 3.000 | 0.2514 | 0.728 | 0.2440 | 1.984 | 1.1249 |
| MooNMD | 0.5144 | 2.999 | 0.2502 | 0.732 | 0.2393 | 2.060 | 1.1376 |
| N = 64 (219 steps) | 0.5456 | 3.000 | 0.2453 | 0.877 | 0.2137 | 1.521 | 1.0895 |
| N = 128 (619 steps) | 0.5104 | 3.000 | 0.2474 | 0.751 | 0.2128 | 1.502 | 1.0906 |
| N = 256 (1749 steps) | 0.4998 | 3.000 | 0.2493 | 0.741 | 0.2200 | 1.851 | 1.1042 |
| VOF, N = 64 (219 steps) | 0.5197 | 2.986 | 0.2500 | 0.726 | 0.2397 | 1.959 | 1.1414 |
| VOF, N = 128 (619 steps) | 0.5736 | 3.000 | 0.2508 | 0.722 | 0.2412 | 2.040 | 1.1426 |
| VOF, N = 256 (1749 steps) | 0.5937 | 2.921 | 0.2506 | 0.731 | 0.2409 | 2.031 | 1.1413 |
| LS, N = 64 (219 steps) | 0.4194 | 2.904 | 0.2352 | 0.616 | 0.1936 | 1.767 | 1.0457 |
| LS, N = 128 (619 steps) | 0.4969 | 3.000 | 0.2443 | 0.674 | 0.2326 | 1.924 | 1.1145 |
| LS, N = 256 (1749 steps) | 0.6046 | 2.281 | 0.2497 | 0.710 | 0.2373 | 1.942 | 1.1361 |

and over t ≤ 2, as Aland & Voigt compare them, the circularity at t = 2, the peak rise velocity and
its time, and the centre of mass's height at t = 2:

| | c(2) | v_max | t | y_c(2) |
|---|---|---|---|---|
| TP2D | 0.6913 | 0.2524 | 0.733 | 0.9165 |
| FreeLIFE | 0.6744 | 0.2514 | 0.728 | 0.9119 |
| MooNMD | 0.6902 | 0.2502 | 0.732 | 0.9152 |
| Aland & Voigt, Model 3, ε = 0.005 | 0.6722 | 0.2490 | 0.754 | 0.9098 |
| N = 64 | 0.7016 | 0.2453 | 0.877 | 0.8936 |
| N = 128 | 0.6808 | 0.2474 | 0.751 | 0.8994 |
| N = 256 | 0.6801 | 0.2493 | 0.741 | 0.9083 |
| VOF, N = 64 | 0.6760 | 0.2500 | 0.726 | 0.9196 |
| VOF, N = 128 | 0.7116 | 0.2508 | 0.722 | 0.9170 |
| VOF, N = 256 | 0.7084 | 0.2506 | 0.731 | 0.9177 |
| LS, N = 64 | 0.5692 | 0.2352 | 0.616 | 0.8795 |
| LS, N = 128 | 0.6176 | 0.2443 | 0.674 | 0.9087 |
| LS, N = 256 | 0.6731 | 0.2497 | 0.710 | 0.9182 |

Up to t = 2 the bubble agrees with the groups as Aland & Voigt's does: on 256 cells its first peak
is 1.2% below TP2D's, at a time within 0.01, and its circularity and centre of mass at t = 2 are
within 0.008 of Aland & Voigt's. After that the groups themselves part (their least circularities
range from 0.46 to 0.59, and Aland & Voigt stop at t = 2 because the reference solutions agree
less well later), and the groups' bubbles speed up again, to 0.24 near t = 2. This one does less:
the largest rise velocity after t = 1.5 sits at its start on 64 and 128 cells, and on 256 cells is
a small rise to 0.2200 at t = 1.85; on 512 × 1024 cells the velocity rises from 0.2199 at t = 1.5
to 0.2285 at t = 2, with the centre of mass at t = 3 at 1.1165, so the second peak appears as the
interface thins.

With a volume fraction the bubble keeps near TP2D's to t = 3 on every grid. Its first peak is
0.2500, 0.2508 and 0.2506 on 64, 128 and 256 cells, 0.7% below TP2D's on 256 cells at a time within
0.002; the second peak appears on every grid, 0.2409 at t = 2.03 on 256 cells against TP2D's
0.2434 at 2.07; and its centre of mass at t = 3 is 0.29% to 0.40% above TP2D's. Its least
circularity, 0.520, 0.574 and 0.594, comes within 0.007 of TP2D's 0.587, the highest of the
groups'. Up to t = 2 its centre of mass is within 0.0031 of TP2D's, and its circularity at t = 2 is
0.020 and 0.017 above TP2D's on 128 and 256 cells, above the groups' and Aland & Voigt's. Settling
every projection is what this costs: on 128 × 256 cells the run takes 101 s, against 8 s with the
pressure extrapolated (which leaves the bubble rising too fast,
[src/mac/volume_of_fluid.jl](../../src/mac/volume_of_fluid.jl)), and on 256 × 512 cells about 28
minutes.

With a level set the bubble converges more slowly, the profile thinning with the grid: its first
peak, 0.2352, 0.2443 and 0.2497 on 64, 128 and 256 cells, comes at t = 0.616, 0.674 and 0.710,
nearing TP2D's 0.2524 at 0.733 by about half or more per refinement; on 256 cells it is 1.1% below.
The second peak appears on every grid, 0.1936, 0.2326 and 0.2373 on 64, 128 and 256 cells, the last
at t = 1.94 against TP2D's 0.2434 at 2.07, and the centre of mass at t = 3, 1.1361 on 256 cells, is
0.17% below TP2D's, within the groups' spread. At t = 2 on 256 cells its circularity, 0.6731, lies
between Aland & Voigt's 0.6722 and the groups' 0.6744 to 0.6913, and its centre of mass, 0.9182, is
0.0017 above TP2D's, the groups' highest. Its least circularity, 0.6046, comes at t = 2.28 and lies
above the groups'. The first peak follows the profile's width rather than the grid: with the
profile half as wide (width = 0.5, ε = h/2) it is 0.2434 at t = 0.671 on 64 cells and 0.2495 at
0.712 on 128, near the default's on 128 and 256 cells.

The case of density ratio 1000 needs at least 64 × 128 cells: on 32 × 64 it blows up near t = 0.9
at the default step and at half of it, and runs at a quarter. The mass flux's J/ρ is a velocity
that the step does not see, so the mobility must stay small at this ratio: with M = 1e-4 on
256 × 512 cells case 2 blows up near t = 1.6, at t = 1.9 with the step halved, and runs to t = 3
without the term J·∇u.

## Running it

```bash
julia --project=examples -e 'using Pkg; Pkg.instantiate()'        # once
julia --project=examples examples/rising_bubble/rising_bubble.jl       # N = 64 to 256 (about an hour and a half)
julia --project=examples examples/rising_bubble/rising_bubble.jl 128   # N = 64 and 128 (about 8 minutes)
```

rising_bubble.jl prints the tables above and plots the centre of mass, the rise velocity and the
circularity against TP2D's in `results/rising_bubble_1.png` and `results/rising_bubble_2.png`, the
phase field's solid, the volume fraction's dashed and the level set's dotted.

## CI check

[test.jl](test.jl) runs with the test suite, without the data:

- the helpers: the data files' names, reading a series (numbers only), the benchmark's quantities
  from a series, the contour of a circle (its perimeter within 0.2% and its area within 0.5%), and
  the same circle as a volume fraction (its centre of mass, and its circularity between 1.02 and
  1.035, the segments falling short where it runs along the cells' sides) and moved off the grid's
  nodes (its centre of mass to a relative 1e-4 and its circularity within 0.3% of 1), and as a
  level set (its centre of mass, and its circularity between 1.025 and 1.028, the profile's volume
  exceeding the circle's area);
- both cases on 64 × 128 cells from rest to t = 3 (a few seconds each), against TP2D's finest
  mesh: case 1 has its peak rise velocity within 15% of 0.2417 (observed 11% below), its centre of
  mass at t = 3 within 7% of 1.0813 (5.3% below) and its least circularity within 5% of 0.9012
  (3.7% above); case 2 its first peak within 5% of 0.2524 (2.8% below) and its centre of mass
  within 6% of 1.1380 (4.3% below);
- both cases as a volume fraction on 64 × 128 cells (about ten seconds each), nearer TP2D's: case 1
  has its peak rise velocity within 1% of 0.2417 (observed 0.33% above), its centre of mass at
  t = 3 within 0.5% of 1.0813 (0.23% above) and its least circularity within 0.5% of 0.9012 (0.20%
  below); case 2 its first peak within 2% of 0.2524 (0.95% below) and its centre of mass within 1%
  of 1.1380 (0.30% above);
- both cases as a level set on 64 × 128 cells (about ten seconds each): case 1 has its peak rise
  velocity within 3% of 0.2417 (observed 2.2% below), its centre of mass at t = 3 within 1.5% of
  1.0813 (0.89% below) and its least circularity within 1.5% of 0.9012 (1.0% below); case 2 its
  first peak within 8% of 0.2524 (6.8% below) and its centre of mass within 9% of 1.1380 (8.1%
  below).
