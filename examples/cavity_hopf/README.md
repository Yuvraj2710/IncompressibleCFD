# The cavity's first Hopf bifurcation

The lid-driven square cavity (`LidDrivenCavity`, its lid sliding at u = 1 from the start, without a
ramp) is steady up to Re of about 8000; there its steady flow loses its stability to an oscillation,
a pair of complex eigenvalues of the flow linearized about the steady one crossing the imaginary
axis, and the flow settles into a periodic one. Where the crossing comes is the critical Reynolds
number Re_c, and the oscillation's angular frequency there is ω_c.

Each run here starts from the steady flow at a nearby Re, or on a coarser grid, and goes on by
RK3-CN at its default step. The change sets off an oscillation which, once the faster modes have
decayed, follows the least stable pair of eigenvalues σ ± iω: e^{σt} cos(ωt + φ) at a fixed point,
decaying while σ < 0. Probes record u at (0.0625, 0.0625), (0.9375, 0.0625) and (0.0625, 0.9375),
near the lower corners and the upper left one; the second difference of each signal in time takes
out the slowly drifting mean (a real mode decaying at a rate α keeps a share α²/ω² of its
amplitude), and its maxima give ω from their spacing and σ from the least-squares slope of their
logarithms (`oscillation`, in [helpers.jl](helpers.jl)). On each grid two runs below the
bifurcation, 600 time units each, give σ and ω over their last third; Re_c is where σ, linear in Re
through the two, vanishes, and ω_c the frequency there. The runs stay below the bifurcation as the
oscillation would otherwise not stay small: above it, the change of Re sets it off at an amplitude
close to the one at which it saturates.

## Reference data

| Source | Gives |
|---|---|
| [King, Kaszás, Buza, Jussiau & Haller (2026), §4.2](https://arxiv.org/abs/2603.19079) | from the eigenvalues of the flow linearized about the steady one, on P2–P1 finite elements: Re_c ≈ 8015 and ω_c = 2.83; they quote Re_c in [8017.6, 8018.8] from Auteri, Parolini & Quartapelle (2002) and in [8000, 8050] from Bruneau & Saad (2006), and ω_c in [2.83, 2.87] |

## Results

The first grid's runs start from the steady flow on 128 × 128 cells at Re = 8000, from rest to
t = 1500. That grid is too coarse for the bifurcation: there the flow is still steady at Re = 8500,
its least stable oscillation another one, of period about 3.7, and at Re = 10 000 it oscillates
with a period of 1.58.

The oscillation's rate and angular frequency over each run's last third, t from 400 to 600 (the
means of the three probes', which agree to 2.3 × 10⁻⁵ in σ and 3 × 10⁻⁵ in ω):

| N | Re | σ | ω | steps |
|---|---|---|---|---|
| 256 | 8000 | −0.006933 | 2.7562 | 118242 |
| 256 | 8150 | −0.002377 | 2.7529 | 118242 |
| 512 | 8000 | −0.002248 | 2.8092 | 236483 |
| 512 | 8060 | −0.000394 | 2.8081 | 236483 |

and the bifurcation, where σ, linear in Re through the two runs', vanishes:

| N | Re_c | ω_c |
|---|---|---|
| 256 | 8228.3 | 2.7512 |
| 512 | 8072.8 | 2.8078 |
| extrapolated (second order) | 8020.9 | 2.8267 |
| King et al. (2026) | 8015 | 2.83 |

On 256² cells the bifurcation comes at Re = 8228, 2.6% above Auteri et al.'s 8017.6 to 8018.8, and
on 512² cells at 8073, 0.67% to 0.69% above: the error falls by a factor of 3.8 to 3.9, as at MAC2's
second order, and the extrapolation, Re_c = 8020.9, is within 0.03% of their interval and 0.07% of
King et al.'s 8015. The frequency, ω_c = 2.7512 and 2.8078 on the two grids, extrapolates to 2.8267,
0.12% below King et al.'s 2.83. Two grids cannot show the order by themselves, and a third, of 1024²
cells, would take about eight times as long as the 512² runs. The extension of σ to zero is short,
78 past the second run's Re on 256² cells and 13 on 512², and the oscillations stay below 4% of the
amplitude at which the flow saturates at Re = 8500 on 256² cells: small enough to decay at the
linear rate.

## Running

```bash
julia --project=examples examples/cavity_hopf/cavity_hopf.jl          # N = 256 and 512 (about 6 hours)
julia --project=examples examples/cavity_hopf/cavity_hopf.jl 256      # N = 256 only (about 35 minutes)
```

The study prints the tables above and plots the maxima of ∂²u/∂t² at the first probe against time,
on a logarithmic scale, in `results/cavity_hopf.png`. The CI check, test.jl, tests `oscillation` on
known signals and runs the cavity at Re = 1000 on 32 × 32 cells, from rest and continued from its
own state.