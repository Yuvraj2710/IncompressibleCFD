# Capillary wave

A small wave on the interface between two fluids, without gravity: `CapillaryWave`, in the box
[0, 1] × [0, 3], periodic across x and between free-slip walls at y = 0 and 3. The fluids have
density 1 and kinematic viscosity ν = 1/√3000 (the Laplace number σλ/ν² is 3000), the fluid below
is φ = 1 and the one above φ = −1, and the surface tension is σ = 1. The interface starts at rest as
y = 3/2 + a₀ cos(kx), with wavelength λ = 1 (k = 2π) and a₀ = 0.01, the profile across it a flat
interface's. Surface tension pulls it flat; it overshoots, and the wave oscillates while viscosity
damps it, at ω₀ = √(σk³/2) = 11.137 were there no viscosity. The runs go with RK3CN from rest to
τ = ω₀t = 25, about four periods, on N × 3N cells, the interface 2ε wide for ε = 2h, with the
mobility M = 1e-4 on every grid.

The wave's amplitude is (1/λ) ∫∫ φ cos(kx) dx dy, which for the interface y = 3/2 + a cos(kx) is a
to first order in a, whatever the profile across it.

## Reference data

In [helpers.jl](helpers.jl):

| Source | Gives |
|---|---|
| Prosperetti (1981), *Phys. Fluids* 24, 1217–1223, as Denner (2016), arXiv:1607.08266, gives it in his eqs. (12) and (13) | the amplitude of a small wave started from rest between two unbounded fluids, here of the same density and viscosity: a sum over the four roots of a quartic of terms in erfc. The quartic's last term is ω₀², where Denner prints ω₀. |
| Basilisk's capillary wave test, [prosperetti.h](http://basilisk.fr/src/test/prosperetti.h) | the same solution tabulated for this case: the CI check compares two of its values |

The box's walls are 1.5 wavelengths from the interface, where the wave's flow, which falls off as
e^{−k|y − 3/2|}, is down to e^{−3π} ≈ 8e-5 of its strength at the interface.

## Results

The largest difference between the amplitude and Prosperetti's over τ ≤ 25, relative to a₀:

| N | ε | steps | max\|a − a_P\|/a₀ | order |
|---|---|---|---|---|
| 32 | 0.0625 | 924 | 0.324 | |
| 64 | 0.03125 | 2613 | 0.172 | 0.92 |
| 128 | 0.015625 | 7391 | 0.0529 | 1.70 |
| 256 | 0.0078125 | 20903 | 0.00716 | 2.88 |

The difference is mostly one of phase. Prosperetti's wave, slowed by viscosity, crosses zero every
3.457 in τ (it oscillates at 0.909ω₀); the wave here crosses every 3.799, 3.621 and 3.501 on 32, 64
and 128 cells, intervals 9.9%, 4.8% and 1.3% longer, so the largest difference comes between
τ = 8.3 and 9.2, about the third crossing, where the amplitude changes fastest. The crests and
troughs are within 0.064, 0.021 and 0.019 a₀ of Prosperetti's; on 64 and 128 cells they decay a
little more slowly.

The interface must be at least two cells wide: on 64 cells the error is 0.94 for ε = h, then 0.172,
0.236 and 0.308 for ε = 2h, 3h and 4h. Beyond that, most of the error comes from the interface's
width, not the grid's: on 128 cells with ε = 4h, the width of 64 cells' ε = 2h, it is 0.160 against
64 cells' 0.172. The mobility must not fall too far as the interface thins. On 64 cells with
ε = 2h the error is 0.166 for M = 1e-5 and 0.183 for M = 1e-3, little changed from 0.172, but with
M falling as ε² (1e-4 on 64 cells) it falls to 0.0396 on 128 cells and then rises to 0.121 on 256:
there the wave decays too fast with M = 2.5e-5, its error 0.034 by τ = 10, against 0.0072 with
M = 1e-4.

## Running it

```bash
julia --project=examples -e 'using Pkg; Pkg.instantiate()'        # once
julia --project=examples examples/capillary_wave/capillary_wave.jl       # N = 32 to 128 (about 2 minutes)
julia --project=examples examples/capillary_wave/capillary_wave.jl 256   # N = 32 to 256 (about 20 minutes)
```

capillary_wave.jl prints the table above and plots the amplitudes against Prosperetti's in
`results/capillary_wave.png`.

## CI check

[test.jl](test.jl) runs with the test suite:

- Prosperetti's amplitude, a₀ at the start, and within 0.02% of the table of Basilisk's test near
  the first trough and at τ = 25 (ω₀ to ten digits);
- the wave on 32 × 96 and 64 × 192 cells, from rest to τ = 25 (a few seconds and about 15 seconds):
  the amplitude within 0.35 a₀ and 0.2 a₀ of Prosperetti's (observed 0.324 and 0.172).
