# Rayleigh–Taylor instability

A heavier fluid over a lighter one under gravity: `RayleighTaylor`, in the box [0, 1] × [0, 4],
periodic across x and no-slip at the bottom and the top, the heavier fluid (φ = 1) above the
interface y = 2 + a₀ cos(2πx), both at rest at first. The Atwood number A = (ρ₁ − ρ₂)/(ρ₁ + ρ₂)
sets the densities 1 ± A, both fluids have the kinematic viscosity ν = 1/Re, and σ is the surface
tension; lengths are in the box's width and times in √(width/g). The light fluid rises at x = 0 as a
bubble and the heavy one falls at x = 1/2 as a spike, which rolls up at its sides.

## Reference data

The linear theory of the instability, solved here. A small wave e^{ikx + nt} on a fluid at rest of
density ρ(y), without viscosity or surface tension, has the vertical velocity w(y) of Rayleigh's
equation,

  (ρw′)′ − k²ρw = −(gk²/n²) ρ′w,  w = 0 at the walls,

so n²/(gk²) is the largest eigenvalue of a symmetric problem, which
[helpers.jl](helpers.jl) solves by second-order differences on 4000 intervals across the box. For
ρ = e^{βy}, w = e^{−βy/2} sin(πy/H) and n² = gβk²/(k² + β²/4 + (π/H)²), which the CI check
matches within 1e-8. Two cases matter here:

- a sharp interface, for which n = √(Agk) = 1.77245 at A = 0.5 and k = 2π (the walls, two widths
  away, multiply n² by tanh(4π), which differs from 1 by 2e-11);
- the phase field's own profile, ρ = 1 + A tanh((y − 2)/(√2ε)), whose n lies below the sharp
  interface's by 6.72% for ε = 0.02 and by 10.0%, 5.35% and 2.76% for ε = 1/32, 1/64 and 1/128,
  nearly in proportion to ε.

A wave that starts at rest grows as a₀ cosh(nt). Beyond the linear stage there is no exact
solution, and no published table of the bubble's and the spike's positions in this setup was
found (the ones seen give positions in figures only), so the nonlinear stage here is a convergence
study only.

## Results

**A small wave.** a₀ = 1e-3, A = 0.5, σ = 1e-5 and Re = 10⁶, so that the surface tension changes n
by 2e-5 and the viscosity's νk² is 4e-5 of it, and M = 1e-4, from rest to t = 2 on N × 4N cells by
RK3CN at its default step. The amplitude is half the difference of the interface's heights at x = 0
and 1/2 (the columns of cells next to them, corrected by cos(πh)), and n the least-squares fit of
ln a = c + ln cosh(nt) over 0.5 ≤ t ≤ 2, where a grows to about 15 a₀ (ka < 0.1):

| ε | N | steps | n | the profile's n | difference | below the sharp interface's |
|---|---|---|---|---|---|---|
| 0.02 | 64 | 198 | 1.66551 | 1.65329 | +0.74% | 6.03% |
| 0.02 | 128 | 395 | 1.66417 | 1.65329 | +0.66% | 6.11% |
| 0.02 | 256 | 789 | 1.66432 | 1.65329 | +0.67% | 6.10% |
| 2h = 1/32 | 64 | 198 | 1.61110 | 1.59467 | +1.03% | 9.10% |
| 2h = 1/64 | 128 | 395 | 1.68545 | 1.67764 | +0.47% | 4.91% |
| 2h = 1/128 | 256 | 789 | 1.71625 | 1.72346 | −0.42% | 3.17% |

With the interface's width fixed the growth rate settles within 0.7% of its profile's linear
theory, and with ε = 2h it nears the sharp interface's, 3.17% below it on 256 cells: the gap is
the diffuse profile's, whose own theory is 2.76% below there. The mobility, the step and the
amplitude barely matter (on 128 cells with ε = 2h and σ = 1e-3: n changes by 0.1% for M = 1e-5 or
half the step, and by 0.8% for a₀ = 1e-4); at Re = 10⁴ the viscosity lowers n by a further 0.3%,
0.5% and 0.9% on 64, 128 and 256 cells.

**The instability.** A = 0.5, Re = 3000, a₀ = 0.1, σ = 1e-3, ε = 2h and M = 1e-4, φ convected
with the van Leer limiter, from rest to t* = t√(Ag) = 3, the bubble's front (x = 0) and the spike's
tip (x = 1/2) above y = 2:

| N | steps | bubble, t* = 1 | 2 | 3 | spike, t* = 1 | 2 | 3 |
|---|---|---|---|---|---|---|---|
| 64 | 784 | 0.2888 | 0.5609 | 0.8414 | −0.3440 | −0.8332 | −1.3627 |
| 128 | 1568 | 0.2934 | 0.5637 | 0.8387 | −0.3577 | −0.8517 | −1.3998 |
| 256 | 3136 | 0.2959 | 0.5665 | 0.8402 | −0.3652 | −0.8632 | −1.4168 |

The bubble's front moves by at most 0.005 between grids. The spike's tip, which the roll-up
thins, moves by 0.037 and then 0.017 at t* = 3, about first order. The fluids reach a speed of
about 2 near t* = 2.75, which sets the default step (`velocity_scale`); with central convection of
φ, M = 1e-4 lets φ overshoot to 2.2 on 128 cells, and the bubble's front, read along x = 0, falls
back from 0.672 to 0.468 between t* = 2.5 and 3; the van Leer limiter keeps φ within 1.06.

## Running it

```bash
julia --project=examples -e 'using Pkg; Pkg.instantiate()'        # once
julia --project=examples examples/rayleigh_taylor/rayleigh_taylor.jl       # N = 64 to 256 (about 10 minutes)
julia --project=examples examples/rayleigh_taylor/rayleigh_taylor.jl 128   # N = 64 and 128 (about 2 minutes)
```

rayleigh_taylor.jl prints the tables above and plots the small wave's amplitudes against
cosh(nt) in `results/rayleigh_taylor_growth.png` and φ at t* = 3 on the finest grid in
`results/rayleigh_taylor.png`.

## CI check

[test.jl](test.jl) runs with the test suite:

- the helpers: Rayleigh's equation for ρ = e^{βy} within 1e-8 of its exact n, the diffuse profile's
  n below the sharp interface's and nearing it as ε falls (6.72% below for ε = 0.02), the fit
  recovering n from 3 cosh(1.3t), and the fronts of a wave with a flat profile;
- a small wave on 64 × 256 cells with ε = 0.02 from rest to t = 2 (a few seconds): its growth rate
  within 1.5% of the profile's linear theory (observed 0.74% above it).
