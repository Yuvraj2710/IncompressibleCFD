# Dipole–wall collision

Clercx & Bruneau's (2006) benchmark of a vortex dipole driven against a no-slip wall, the normal
collision: `DipoleWallCollision(Re = 625, 1250, 2500 or 5000)`. Two shielded monopoles of opposite
signs,

ω = ±ω_e (1 − r²/r₀²) exp(−r²/r₀²),  u_θ = ±(ω_e r/2) exp(−r²/r₀²),

r₀ = 0.1 and r the distance to a monopole's centre, lie in the square [0, 2] × [0, 2] (Clercx &
Bruneau's [−1, 1]², shifted), the positive one at (1, 1.1) and the negative one at (1, 0.9), and
each carries the other toward the wall x = 2. ω_e = √(32/(π r₀⁴ (1 + e⁻²))) ≈ 299.528 makes their
kinetic energy E = ½∫|u|² equal to 2, a root-mean-square velocity of 1 over the square. All four
walls are no-slip and at rest. Re = UW/ν, U = 1 the root-mean-square velocity and W = 1 the square's
half-width, so ν = 1/Re. The run starts from the monopoles' velocity, below rounding at the walls,
its enstrophy Ω = ½∫ω² equal to 800 and ∫|∇ω|² to 32(3 + e⁻²)/(r₀⁴(1 + e⁻²)) ≈ 883,710.

As the dipole reaches the wall, the flow it drives along the wall grows boundary layers of
vorticity of the opposite sign, and the enstrophy reaches its first maximum, at t = 0.32 to 0.37.
The boundary layers come off the wall and roll up into vortices, each of which pairs with a monopole
and takes it away from the wall and back to it: the second collision gives the second maximum, at
t = 0.60 to 0.65. The higher Re, the thinner the boundary layers and the larger the maxima.

The runs go with RK3-CN at its default step to t = 1 on N × N cells, N = 256, 512 and 1024 at
Re = 625 and 512, 1024 and 2048 at the higher Re, whose thinner boundary layers need the finer
cells. The step is a Courant number of 1.3 for the velocity 17.5. The largest |u| is 11.0 at the
start and, as the dipole speeds up, 13.9 (Re = 5000), but in the collision |u| + |v| reaches 18.4
(at the cells' centres, Re = 5000 on 1024² cells), and central convection by RK3 is stable only
while (|u| + |v|)Δt/h ≤ √3: the step keeps it below 1.37. At 1.4 times the step the runs stay stable
too, on up to 2048² cells, and the maxima below move by at most 0.05% (the run at Re = 1250 on 2048²
cells was not repeated): their errors are the grids'. At 1.96 times it, the run at Re = 5000 on
1024² cells blows up. The enstrophy is the trapezoidal rule's over the cells' corners, the vorticity
there from the faces on either side (with the ghosts on the walls).

## Reference data

In [helpers.jl](helpers.jl):

| Source | Gives |
|---|---|
| Clercx & Bruneau (2006), *Computers & Fluids* 35, 245–279: spectral runs, as [Lam (2018)](https://arxiv.org/abs/1804.09640) quotes them (his Tables 1 and 2) | the times and values of the enstrophy's first two maxima at Re = 625, 1250, 2500 and 5000; at Re = 2500, E, ∫ω² and ∫\|∇ω\|² at t = 0, 0.25, 0.5 and 0.75 (Clercx & Bruneau's Table 5) |

The maxima are of Ω = ½∫ω², 800 at t = 0, as the runs below converge to them; [Reyes-Gil, Thomsen,
Rowe & Diamessis (2025, §3.1)](https://arxiv.org/abs/2509.20833), who pose the same initial field
(ω_e = 299.5284, E = 2), define the enstrophy so. Clercx & Bruneau's Table 5 gives ∫ω², 1600 at
t = 0, and ∫|∇ω|², 8.84 × 10⁵.

## Results

The times and values of the enstrophy's first two maxima, against Clercx & Bruneau's, with
Richardson's extrapolation from the three grids at second order and the order the three grids show
in the maxima (none where they do not converge monotonically):

| Re | N | t₁ | Ω₁ | t₂ | Ω₂ |
|---|---|---|---|---|---|
| 625 | 256 | 0.3699 | 997.01 | 0.6603 | 284.88 |
| | 512 | 0.3702 | 949.07 | 0.6521 | 299.95 |
| | 1024 | 0.3708 | 937.63 | 0.6490 | 303.86 |
| | extrapolated | 0.3710 | 933.82 | 0.6480 | 305.16 |
| | order | | 2.07 | | 1.95 |
| | Clercx & Bruneau | 0.3711 | 933.6 | 0.6479 | 305.2 |
| 1250 | 512 | 0.3410 | 2007.76 | 0.6309 | 683.80 |
| | 1024 | 0.3411 | 1921.19 | 0.6192 | 719.20 |
| | 2048 | 0.3413 | 1904.79 | 0.6169 | 724.26 |
| | extrapolated | 0.3414 | 1899.32 | 0.6161 | 725.95 |
| | order | | 2.40 | | 2.81 |
| | Clercx & Bruneau | 0.3414 | 1899 | 0.6162 | 725.3 |
| 2500 | 512 | 0.3307 | 3774.41 | 0.6673 | 1293.87 |
| | 1024 | 0.3276 | 3429.37 | 0.6120 | 1325.21 |
| | 2048 | 0.3278 | 3339.54 | 0.6100 | 1403.31 |
| | extrapolated | 0.3278 | 3309.60 | 0.6094 | 1429.35 |
| | order | | 1.94 | | −1.32 |
| | Clercx & Bruneau | 0.3279 | 3313 | 0.6089 | 1418 |
| 5000 | 512 | 0.3248 | 5894.04 | 0.6047 | 2422.19 |
| | 1024 | 0.3240 | 6172.84 | 0.5933 | 3588.55 |
| | 2048 | 0.3237 | 5672.21 | 0.6072 | 3869.99 |
| | extrapolated | 0.3236 | 5505.34 | 0.6119 | 3963.80 |
| | order | | | | 2.05 |
| | Clercx & Bruneau | 0.3234 | 5536 | 0.6035 | 3733 |

At Re = 625 the maxima converge at second order, and their extrapolation is within 0.03% of Clercx &
Bruneau's values, its times within 0.0001 of theirs. The higher Re, the thinner the boundary layers
the collision raises and the finer the cells they need. At Re = 1250 the maxima converge too, at
orders 2.4 and 2.8 from 512² to 2048² cells, and their extrapolation is within 0.1% of theirs (the
first's within 0.02%), its times within 0.0002. At Re = 2500 the first maximum converges at second
order too, its extrapolation 0.1% below theirs, but the second, from the second collision, still
grows from 1024² cells to 2048², which give it 1.0% below theirs. At Re = 5000 the first maximum
overshoots on 1024² cells, 11.5% above theirs, and comes back to 2.5% above on 2048²; the second
converges at second order, from 35% below theirs on 512² cells, but to 3964, 6.2% above their 3733:
2048² cells do not settle Re = 5000.

At Re = 2500, the kinetic energy and the enstrophy against Clercx & Bruneau's Table 5 (its ∫ω²
halved):

| N | E(0.25) | Ω(0.25) | E(0.5) | Ω(0.5) | E(0.75) | Ω(0.75) |
|---|---|---|---|---|---|---|
| 512 | 1.8511 | 731.0 | 1.5203 | 881.8 | 1.3184 | 813.7 |
| 1024 | 1.8510 | 729.5 | 1.5360 | 913.9 | 1.3307 | 715.9 |
| 2048 | 1.8509 | 728.6 | 1.5402 | 918.9 | 1.3264 | 786.3 |
| Clercx & Bruneau | 1.8509 | 728.2 | 1.5416 | 920.5 | 1.3262 | 808.1 |

On 2048² cells the energy is within 0.0014 of theirs and the enstrophy within 0.2% at t = 0.25
and 0.5; at t = 0.75, after the second collision, it is 2.7% short, where the grids still differ
the most.

## Running

```bash
julia --project=examples examples/dipole_wall/dipole_wall.jl          # N up to 2048 (about 12 hours)
julia --project=examples examples/dipole_wall/dipole_wall.jl 1024     # N up to 1024 (about an hour and a half)
julia --project=examples examples/dipole_wall/dipole_wall.jl 512      # N up to 512 (about 10 minutes)
```

The study prints the tables above and plots the enstrophy against time, with Clercx & Bruneau's
maxima, in `results/dipole_wall.png`. The CI check, test.jl, tests the helpers on known series and
the initial field's energy and enstrophy, and runs Re = 625 on 128 × 128 cells to t = 0.5, past the
first maximum.
