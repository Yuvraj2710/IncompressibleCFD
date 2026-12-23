# Interface advection

The volume fraction alone, carried by a prescribed flow (`advect_fraction`): the scheme that moves
the fluids across the faces in a coupled run, Weymouth & Yue's (2010) directionally split geometric
advection of the PLIC interface, here without the momentum equation. Two shapes go round in the
unit box and come back to where they started, so that the end can be compared with the start:

- **Rider & Kothe's (1998) single vortex:** the disk of radius 0.15 centred at (0.5, 0.75), carried
  by the stream function ψ = sin²(πx) sin²(πy) cos(πt/T)/π with T = 8, which winds it into a thin
  spiral until T/2 and unwinds it again by T. On N × N cells, in 8N steps: the Courant number
  reaches 1/2 per half-step.
- **Zalesak's (1979) slotted disk,** as Rider & Kothe scale it to the unit box: the disk of radius
  0.15 centred at (0.5, 0.75) less a slot 0.05 wide from its bottom up to y = 0.85, turning once
  about the box's centre in 2π (ψ = ((x − ½)² + (y − ½)²)/2), on N × N cells in round(2πN) steps.

The flow's velocity at the faces comes from ψ's differences between the nodes, so it is solenoidal
to rounding error; each step advects over its first half with the velocity at its start, x then y,
and over the second with that at its end, y then x, as a coupled run does. The error is the
interface's largest distance from the exact one: the distance of the PLIC segments' ends and
midpoints from the circle, or from the slotted disk's boundary.

## Results

| N | error at the start | at the end | order | volume change | c in |
|---|---|---|---|---|---|
| **single vortex** | | | | | |
| 32 | 9.48e-4 | 1.451e-1 | | +3.9e-16 | [0, 1] |
| 64 | 2.14e-4 | 8.686e-2 | 0.74 | −3.9e-16 | [0, 1] |
| 128 | 7.15e-5 | 1.905e-2 | 2.19 | −9.8e-16 | [0, 1] |
| 256 | 1.62e-5 | 6.127e-3 | 1.64 | +1.6e-15 | [0, 1] |
| **Zalesak's disk** | | | | | |
| 50 | 5.63e-3 | 2.284e-2 | | +5.9e-16 | [0, 1] |
| 100 | 3.75e-3 | 1.000e-2 | 1.19 | −3.9e-16 | [0, 1] |
| 200 | 2.05e-3 | 6.666e-3 | 0.59 | −1.8e-15 | [0, 1] |
| 400 | 6.72e-4 | 4.283e-3 | 0.64 | −1.4e-15 | [0, 1] |

Each fluid's volume is kept to rounding error, relative to it, and c stays within [0, 1]:
Weymouth & Yue's correction keeps it there while the Courant number is at most 1/2 (fractions
within 1e-12 of 0 or 1 are rounded to them).

On the single vortex the error falls at second order once the spiral's arm, thinnest at T/2,
spans some cells; on 32² cells the shape that comes back is off by 0.145, about the disk's radius.
On Zalesak's disk the error is that of the slot's corners, which one straight segment per cell
cuts: at the start, from the reconstruction alone, 0.3 to 0.4 cells, and after the turn 1.0 to 1.7
cells, the corners rounding off as they go, so that it falls more slowly than at first order.

## As a conservative level set

With `method = LevelSet()` the same runs carry a conservative level set (Olsson & Kreiss 2005,
`ConservativeLevelSet`): ψ = ½(1 + tanh(d/(2ε))) of the signed distance d from the interface, with
ε = Δ, moved in flux form by the scalars' van Leer fluxes and Shu & Osher's three-stage Runge–Kutta
scheme, and after each half-step reinitialized over half the largest distance the fluids moved
([src/mac/level_set.jl](../../src/mac/level_set.jl)). The interface is ψ's 0.5-contour, by
marching squares over the cell centres interpolated linearly in the inverted profile
ε ln(ψ/(1 − ψ)), and the error the largest distance of its segments' ends and midpoints from the
exact interface.

| N | error at the start | at the end | order | volume change | ψ in |
|---|---|---|---|---|---|
| **single vortex** | | | | | |
| 32 | 1.05e-3 | 2.553e-1 | | +2.8e-15 | [3.7e-7, 0.915] |
| 64 | 3.13e-4 | 1.473e-1 | 0.79 | +3.2e-15 | [4.1e-13, 0.99932] |
| 128 | 9.05e-5 | 4.573e-2 | 1.69 | +6.0e-15 | [1.7e-24, 1 − 4.4e-7] |
| 256 | 2.26e-5 | 1.743e-2 | 1.39 | −1.1e-14 | [1.2e-47, 1 − 1.2e-13] |
| **Zalesak's disk** | | | | | |
| 50 | 7.50e-3 | 3.008e-2 | | +1.3e-15 | [1.3e-18, 0.9974] |
| 100 | 2.50e-3 | 2.598e-2 | 0.21 | +9.4e-15 | [8.7e-36, 0.9974] |
| 200 | 1.25e-3 | 1.127e-2 | 1.21 | −4.9e-15 | [1.6e-70, 1 − 2.1e-6] |
| 400 | 6.25e-4 | 6.250e-3 | 0.85 | +1.4e-14 | [1.7e-140, 1 − 2.5e-12] |

Each fluid's volume is kept to rounding error and ψ stays within [0, 1]. At the start the contour
of the profile alone is within second order of the circle, and cuts the slot's corners by a quarter
of a cell. After the single vortex the error falls at between first and second order, 1.7 to 2.8
times the volume fraction's, and on 32² cells the disk does not come back, ψ peaking at 0.915. On
Zalesak's disk the corners round off by 1.5 to 2.6 cells after the turn, the error 1.3 to 2.6
times the volume fraction's.

## Running it

```bash
julia --project=examples -e 'using Pkg; Pkg.instantiate()'                      # once
julia --project=examples examples/interface_advection/interface_advection.jl       # N to 256 and 400 (about two minutes)
julia --project=examples examples/interface_advection/interface_advection.jl 128   # N to 128 and 200
```

interface_advection.jl prints the tables above and plots the spiral at T/2, the single vortex's
interfaces at T against the circle and Zalesak's disk after one turn in
`results/interface_advection.png`, the volume fraction's in the first row and the level set's in
the second.

## CI check

[test.jl](test.jl) runs with the test suite:

- the shapes: the slotted disk's sign, and the distance from its boundary and from the circle at
  points whose distance is known;
- the single vortex on 64² and 128² cells: each fluid's volume kept to rounding error, c within
  [0, 1], the interface back within 0.09 and 0.02 of the circle (observed 0.0869 and 0.0191) and
  the error falling at second order between them (observed 2.19); Zalesak's disk on 100² cells:
  the volume kept, c within [0, 1], the interface within 0.004 of the disk's boundary at the start
  (observed 0.00375) and within 0.0105 after one turn (observed 0.0100);
- the same as a level set: the single vortex's volume kept to rounding error, ψ within [0, 1], the
  interface back within 0.15 and 0.047 of the circle (observed 0.147 and 0.0457) and the error
  falling faster than at order 1.6 between them (observed 1.69); Zalesak's disk's volume kept, ψ
  within [0, 1], the interface within 0.0026 of the disk's boundary at the start (observed 0.0025)
  and within 0.027 after one turn (observed 0.0260).
