# IncompressibleCFD.jl

[![CI](https://github.com/Yuvraj2710/IncompressibleCFD/actions/workflows/CI.yml/badge.svg?branch=master)](https://github.com/Yuvraj2710/IncompressibleCFD/actions/workflows/CI.yml)
[![codecov](https://codecov.io/gh/Yuvraj2710/IncompressibleCFD/graph/badge.svg)](https://codecov.io/gh/Yuvraj2710/IncompressibleCFD)

A Julia framework for incompressible flow in 2D and 3D, growing from a lid-driven cavity solver into
a collection of flow models (heat transfer, turbulence, multiphase) that each ship with verification
and validation. So far it solves the **lid-driven cavity**, validated against Ghia, Ghia & Shin
(1982) at Re = 100 and the spectral benchmark of Botella & Peyret (1998) at Re = 1000, and verified
against a manufactured solution at second and fourth order in the unit square, at order p + 1 with
discontinuous Galerkin spectral elements of degree p, and at second order on 2:1 rectangles in both
orientations. Each side of the domain takes its own **boundary condition**: a no-slip wall (moving
along itself, in time too), a free-slip wall, periodic, an inflow or an outflow. These are verified
against seven flows with exact solutions (Taylor–Green, Couette, Poiseuille, Kovasznay, Stokes'
second problem) and manufactured flows through each kind of side, and validated on the
**backward-facing step** at Re = 800 against Gartling (1990). Any number of **transported scalars**
(a temperature, a concentration) ride on the flow, each with its own diffusivity, sources and
boundary conditions, verified against manufactured solutions through every kind of side, at second
order on MAC2 and at order p + 1 on the DGSEM. A scalar can drive the flow by **Boussinesq
buoyancy**, verified against coupled manufactured solutions and validated on natural convection in a
square cavity heated from the side (de Vahl Davis 1983; Le Quéré 1991, up to Ra = 10⁸), the onset of
Rayleigh–Bénard convection and a box heated from below (Ouertatani et al. 2008), mixed convection in
a lid-driven cavity (Iwatsu, Hyun & Kuwahara 1993) and the oscillating 8:1 tall cavity (Christon,
Gresho & Sutton 2002). The **viscosity** can vary in space and time and with the rate of strain
(power-law, Bingham and Carreau fluids, or a model of one's own), verified against manufactured
solutions with a prescribed and a shear-thinning viscosity through every kind of side, and validated
on Bingham plastics (Syrakos, Georgiou & Alexandrou 2013, 2014) and power-law fluids (Neofytou 2005;
Li et al. 2014) in the lid-driven cavity. The **density** can vary too, prescribed or carried by the
flow, with a pressure equation that keeps its constant coefficient (Dodd & Ferrante 2014), verified
at second order in space through every kind of side and in time. The cells can be **stretched**,
clustered toward the sides or laid out by a map of one's own, keeping second order against
manufactured solutions through every kind of side, and the DGSEM's elements alike, keeping order
p + 1. **Turbulence** closes the Reynolds-averaged
equations with the standard **k-ε model** and wall functions (Launder & Spalding 1974), or with
models that resolve the viscous sublayer on grids clustered at the walls: the **low-Reynolds-number
k-ε models** of Launder & Sharma (1974) and Chien (1982), Wilcox's (2006) **k-ω**, Menter's (1994)
**SST** and **Spalart–Allmaras** (1992). Each is verified at second order against a manufactured
solution after Eça and co-workers' for eddy-viscosity models, and validated on fully developed
channel flow: wall functions at Re_τ ≈ 1000 to 5200 against Lee & Moser's (2015) DNS, the log law
and Dean's (1978) correlation, the others at Re_τ ≈ 180 to 590 against the DNS of Moser, Kim &
Mansour (1999) and Lee & Moser. The self-similar **plane mixing layer and plane jet** compare the
models' spreading rates with the measured ones NASA TM 110446 compiles. Driver & Seegmiller's (1985)
**turbulent backward-facing step** validates the standard model with wall functions on a separating
flow, its step a **solid block**: MAC2 takes rectangles of wall at rest inside the domain on its
grid lines, verified against channels without them and validated on the laminar step with Erturk's
(2008) inlet channel too. In a turbulent flow the scalars diffuse with the eddy viscosity, and a
buoyant one feeds the k-ε and k-ω models or damps them, verified against manufactured solutions with
every model and validated on **turbulent natural convection** in Betts & Bokhari's (2000) tall
cavity. Two immiscible fluids, told apart by a **phase field** that obeys the Cahn–Hilliard
equation, are verified against manufactured solutions and validated on a **static drop**, at rest to
rounding with Laplace's pressure jump, and a **capillary wave** against Prosperetti's (1981)
solution. The fluids can have **densities and viscosities of their own**, up to 1000:1, with Dong &
Shen's (2012) mass flux; they are validated on both **rising bubbles** of Hysing et al. (2009)
against the FEATFLOW groups' data and on the **Rayleigh–Taylor instability** against linear theory.
A **volume of fluid** keeps the interface sharp: a line in each cell (PLIC), advected with Weymouth
& Yue's (2010) correction, it keeps each fluid's volume to rounding on Zalesak's disk and Rider &
Kothe's (1998) single vortex, and with balanced-force surface tension and curvature from height
functions a drop comes to rest to rounding, its pressure jump converging to Laplace's at second
order. It is validated on the rising bubbles too and on Martin & Moyce's (1952) **dam break**. A
**conservative level set** (Olsson & Kreiss 2005), the volume fraction smoothed into a profile of
width ε = h, keeps each fluid's volume to rounding as well; its curvature from the profile inverted
puts a drop's pressure jump within 0.14% of Laplace's on 32 cells, and it is validated on the same
cases. **Immersed bodies** need not follow the grid: forces at the velocity points next to a body's
surface, found with the pressure in one projection, hold the flow there to the surface's velocity,
at second order on an exact flow around a turning cylinder, and they are validated on Schäfer &
Turek's (1996) **cylinder in a channel** against FEATFLOW's benchmark values. At high Reynolds
numbers, Clercx & Bruneau's (2006) **dipole–wall collision** tests the thin boundary layers on a
no-slip wall up to Re = 5000 against their enstrophy maxima, and the lid-driven cavity's **first
Hopf bifurcation**, near Re = 8000, is found from the decay of its oscillation, against the
literature's critical Reynolds number and frequency. In **3D**, MAC2 solves flows in a box, verified
at second order against the Arnold–Beltrami–Childress flow and manufactured solutions, and
**large-eddy simulation** adds the eddy viscosity of the Smagorinsky, WALE, Vreman or dynamic
Smagorinsky model, validated on the **turbulent channel** at Re_τ = 180 against Moser, Kim &
Mansour's (1999) DNS and on the **cubic lid-driven cavity** at Re = 12 000 against Leriche &
Gavrilakis's (2000) DNS and Bouffanais, Deville & Leriche's (2007) large-eddy simulations. With
several threads, MAC2 spreads its kernels and fast transforms over them, a run giving the same bits
on any number of threads, and a BenchmarkTools suite tracks the speed. Problems, spatial
discretizations and time schemes are separate modules behind a small interface, so a new
discretization plugs into the existing time schemes and verification, as the DGSEM did
([Architecture](#architecture)). [ROADMAP.md](ROADMAP.md) lists what may come next.

The scheme is a **projection (fractional-step) method** on a **staggered MAC grid**:

- staggered layout — pressure at cell centres, `u`/`v` on faces — to avoid pressure–velocity decoupling
- time integration: forward **Euler**, 2nd-order **Adams–Bashforth (AB2)**, 3rd-order low-storage **Runge–Kutta (RK3)**, or **RK3-CN**, which treats viscosity implicitly (Crank–Nicolson) through a direct Helmholtz solve by fast transforms
- incremental pressure correction; pressure-Poisson solved exactly by **fast transforms** matched to the sides (FFTW: cosine transforms between walls, sine or quarter-wave transforms where an outflow fixes the pressure, real FFTs across periodic sides), with matrix-free **conjugate gradients** kept as an option for walls and inflows (`psolver = :cg`)
- **boundary conditions per side**: `NoSlip` walls moving along themselves in time, `FreeSlip` walls, `Periodic` sides, `Inflow` with any velocity profile, and `Outflow` (MAC2 and the DGSEM)
- selectable convection: 2nd-order **central**, a central/upwind **blend**, or flux-limited **TVD** schemes (`VanLeer`, `Koren`, `Minmod`, `Superbee`, `MC`) that stay bounded at high Reynolds number
- **transported scalars** (MAC2 and the DGSEM): any number, each with its own diffusivity, source and `Dirichlet`, `Neumann` or `Periodic` sides; on MAC2 convected in flux form by any of these schemes (the TVD ones keep a front within its bounds) and diffused explicitly or, with RK3-CN, implicitly by a direct solve by fast transforms; on the DGSEM of degree p, convected with an upwind flux by the velocity reconstructed to be divergence-free at every node, and diffused by the interior-penalty Laplacian, implicitly with RK3-CN by fast diagonalization
- **Boussinesq buoyancy** (MAC2 and the DGSEM): a scalar with a `Buoyancy` pushes the flow with the body force −β(c − c₀)g, taken on MAC2 at each velocity face from the two cells either side and on the DGSEM at its nodes; `DifferentiallyHeatedCavity` and `RayleighBenard` set up natural convection in free-fall units
- **variable viscosity** (MAC2 and the DGSEM): the stress ∇·[2ν S(u)] with ν from a model of the position, the time and the rate of strain (`PowerLaw`, `Bingham`, `Carreau`, `PrescribedViscosity`, or one's own), normal stresses at the cell centres and shear stresses at the nodes; RK3-CN keeps its fast implicit solves, taking a constant viscosity implicitly and the rest explicitly in a predictor–corrector
- **variable density** (MAC2 and the DGSEM): ρ prescribed, or a function of the transported scalars so that the flow carries it; the pressure equation keeps its constant coefficient and its fast solves, the pressure term split as Dodd & Ferrante (2014) split it, and AB2, RK3 and RK3-CN are second order in time
- **RANS turbulence** (MAC2): the standard k-ε model, its eddy viscosity ν_t = Cμk²/ε entering the momentum through the variable viscosity's stress; k and ε at the cell centres, convected by a TVD limiter (van Leer's by default), diffused and produced explicitly in substeps and destroyed point-implicitly; wall functions put the cells next to a no-slip wall in the log layer, with the log law's shear stress, production and dissipation; or the low-Reynolds-number models of Launder & Sharma and Chien resolve the viscous sublayer, k and ε̃ vanishing on the walls, with ghosts exact for the y² of k there and their diffusion across y implicit; so do Wilcox's k-ω, Menter's SST and Spalart–Allmaras, the k-ω models holding ω at its sublayer value in the cells next to the walls, SST and Spalart–Allmaras reading the distance to the nearest wall; `TurbulentChannel` sets up fully developed channel flow in wall units, and `TurbulentBackwardStep` Driver & Seegmiller's backward-facing step; the scalars diffuse with κ + ν_t/σ_t, and a buoyant one produces or destroys turbulence in the k-ε and k-ω models, as in Betts & Bokhari's tall cavity heated from the side
- **phase fields** (MAC2): two immiscible fluids of the same density and viscosity told apart by a scalar φ that obeys the Cahn–Hilliard equation (`PhaseField`, a `Scalar` with a `CahnHilliard`), the surface tension pushing the flow through the capillary force μ∇φ; ∇⁴φ is the five-point Laplacian twice, and RK3-CN takes the φ³ term in a predictor–corrector and the rest by Crank–Nicolson, one fast biharmonic solve a substep; at rest the force is a discrete gradient, which the pressure balances exactly; `StaticDrop` and `CapillaryWave` set up a drop at rest and a small wave between two layers
- **two fluids** (MAC2): a phase field's `TwoFluids` gives the fluids densities and viscosities of their own, linear in φ, with Dong & Shen's (2012) mass flux J·∇u in the momentum; the pressure keeps its constant coefficient and fast solves, and the run's first projection settles by conjugate gradients preconditioned by the fast solve, in about 35 iterations at 10:1 and 350 at 1000:1; `RisingBubble` sets up both cases of Hysing et al.'s (2009) benchmark and `RayleighTaylor` a single-mode Rayleigh–Taylor instability
- **volumes of fluid** (MAC2): two immiscible fluids told apart by the fraction c of each cell that one of them fills (`VolumeOfFluid`, a `Scalar` with a `VolumeTracking`), the interface a line in each cell (PLIC) with the mixed Youngs-centred normal, moved geometrically in direction-split sweeps with Weymouth & Yue's (2010) correction, which keeps c within [0, 1] and each fluid's volume to rounding; balanced-force surface tension (Francois et al. 2006) with the curvature from height functions (Popinet 2009), so that a drop comes to rest to rounding; with `TwoFluids` the density follows c smoothed over the 3 × 3 cells around each cell, the viscosity is harmonic in c and every projection is settled by conjugate gradients, which together carry the bubble of density ratio 1000; `DamBreak` sets up Martin & Moyce's (1952) collapsing water column, and `StaticDrop` and `RisingBubble` take `vof = true`
- **conservative level sets** (MAC2): the same two fluids told apart by Olsson & Kreiss's (2005) profile ψ = ½(1 + tanh(d/(2ε))) of the signed distance d (`ConservativeLevelSet`, a `VolumeTracking` whose `method` is `LevelSet()`), ε = h by default; ψ is carried in flux form by van Leer's fluxes and Shu & Osher's three-stage Runge–Kutta scheme, which keep each fluid's volume to rounding and ψ within [0, 1], and reinitialized after each half-step over half the distance the fluids moved, its normals from ψ smoothed; the curvature comes from the profile inverted to the signed distance, at second order, and the surface tension, the density and the viscosity are a volume fraction's; `StaticDrop`, `RisingBubble` and `DamBreak` take `level_set = true`
- **solid blocks** (MAC2): rectangles of no-slip wall inside the domain or against its sides, between grid lines; the faces of their cells carry no velocity but for ghosts that make their sides walls, and the pressure keeps the rectangle's fast transforms, corrected by the capacitance-matrix method
- **3D** (MAC2): `MAC2(Nx, Ny, Nz)` covers the box `Lx × Ly × Lz` with cells uniform or stretched along each direction, each side a no-slip wall (moving along itself in both its directions), a free-slip wall or periodic; the 2D operators in each direction (central, energy-conserving convection, the seven-point Laplacian), the pressure and RK3-CN's implicit viscosity solved directly by fast transforms along the uniform directions and dense eigendecompositions along stretched ones, and every time scheme; `LidDrivenCavity3D` (its lid uniform, or regularized as Leriche & Gavrilakis's), `BeltramiFlow`, `ManufacturedSolution3D`, `TurbulentChannel3D` and `Extruded`, a 2D problem extruded along z
- **large-eddy simulation** (MAC2 in 3D): an `LESModel`, `Smagorinsky` (with a damping function if wanted), `WALE`, `Vreman` or `DynamicSmagorinsky` (its coefficient from the resolved field and a test filter twice as wide, as Bouffanais, Deville & Leriche (2007) write it, averaged along any of x, y and z, and clipped), given to a problem by `WithViscosity`, sets the eddy viscosity ν_t at the cell centres from the whole velocity gradient, Δ the cube root of the cell's volume; the stress ∇·[2(ν + ν_t)S] takes the shear stresses at the cells' edges, and RK3-CN keeps its fast implicit solves through the variable viscosity's predictor–corrector
- **immersed bodies** (MAC2): bodies whose surfaces need not follow the grid (`Cylinder`, at rest or turning), by a sharp-interface immersed boundary method: the velocity points next to a surface are tied to its velocity and to the flow further out along its normal by linear interpolation, and the forces that hold them, Lagrange multipliers of these ties, are found with the pressure in one projection from a capacitance matrix of the points, factorized at the start; the velocity stays divergence-free to rounding, steady states do not depend on the step or the scheme, `body_force` gives the force of the fluid on a body, and `CylinderInChannel` sets up Schäfer & Turek's (1996) benchmark
- a **fourth-order** discretization of the same grid (`MAC4`): fourth-order differences and interpolations inside, one-sided closures at the walls that need no pressure boundary condition, and the resulting non-symmetric pressure and viscous systems inverted exactly by **fast diagonalization** (both are separable, with nearly normal 1D factors)
- **discontinuous Galerkin spectral elements** (`DGSEM(Kx, Ky, p)`) of any degree p on Kx × Ky rectangular elements, of equal sizes or spaced along each direction as MAC2's stretched cells are, the velocity at Legendre–Gauss–Lobatto nodes and the pressure one degree lower at Gauss nodes: skew-symmetric convection with a local Lax–Friedrichs flux, an interior-penalty viscous term, every boundary condition imposed weakly, and an exact projection that leaves the velocity divergence-free to rounding; the pressure and viscous systems are sums of 1D operators, inverted directly by fast diagonalization (any rectangle, every boundary condition)
- runs to **steady state** (iterate until the residual of the velocity, and of every scalar, drops below `tol`) or as a **transient** to `tend` with a smooth lid ramp-up
- **rectangular domains**: a problem is posed on `Lx × Ly`, and `MAC2(Nx, Ny)` covers it with `Nx × Ny` cells and `DGSEM(Kx, Ky, p)` with `Kx × Ky` elements, which need not be square
- **stretched grids** (MAC2 and the DGSEM): the cells, or the elements, along each direction uniform, clustered toward one side or both by a hyperbolic tangent (`ClusteredSpacing`), or laid out by a map of one's own (`MappedSpacing`); MAC2's direct solves take dense eigendecompositions along a stretched direction and keep the fast transforms along a uniform one

## Quick start

The releases are listed in [CHANGELOG.md](CHANGELOG.md); install one by its tag, for example
`Pkg.add(url = "https://github.com/Yuvraj2710/IncompressibleCFD", rev = "v0.9.0")`. In a clone of
the repository:

```julia
using Pkg; Pkg.activate(".")
using IncompressibleCFD

s = solve_cavity(N = 128, Re = 100.0)      # steady state
r = solve_cavity(N = 128, Re = 1000.0, scheme = VanLeer(), tscheme = RK3CN(), tol = 1e-5)   # high Re
s.u_cl        # u along the vertical centreline x = 0.5
s.v_cl        # v along the horizontal centreline y = 0.5
s.divmax      # max |div u| — a projection sanity check
```

`solve_cavity` returns a NamedTuple with the centreline profiles, iteration count, residual,
`dt`, final time, max divergence, and the raw `grid` / `fields`. It is shorthand for the
general entry point, which takes a problem, a discretization and a time scheme:

```julia
s = simulate(LidDrivenCavity(Re = 1000.0), MAC2(128; scheme = VanLeer()), RK3CN(); tol = 1e-5)
f = simulate(LidDrivenCavity(Re = 100.0), MAC4(64), RK3CN())   # fourth order in space
g = simulate(LidDrivenCavity(Re = 100.0), DGSEM(8, 4), RK3CN())   # 8 × 8 spectral elements of degree 4
r = mms_convergence(n -> MAC2(n), (16, 32, 64))   # errors and observed orders against the exact solution
d = simulate(LidDrivenCavity(Re = 100.0, Ly = 2.0), MAC2(32, 64), RK3CN())   # a cavity twice as deep as wide
e = simulate(LidDrivenCavity(Re = 100.0, Ly = 2.0), DGSEM(8, 16, 4), RK3CN())   # the same with 8 × 16 elements
```

The problem sets the domain, `[0, Lx] × [0, Ly]` (the unit square by default), and the
discretization its resolution: `MAC2(Nx, Ny)` has `Nx × Ny` cells of `Lx/Nx` by `Ly/Ny`, and
`MAC2(N)` is `MAC2(N, N)`; `DGSEM(Kx, Ky, p)` has `Kx × Ky` elements of `Lx/Kx` by `Ly/Ky`, and
`DGSEM(K, p)` is `DGSEM(K, K, p)`. `solve_cavity` takes `Nx`, `Ny`, `Lx` and `Ly` as well. MAC4
covers the unit square only and refuses other domains.

MAC2's cells can be **stretched** along either direction, `MAC2(Nx, Ny; x = spacing, y = spacing)`,
to resolve a thin layer with fewer cells:

```julia
c = ClusteredSpacing(1.5)                    # cells clustered toward both ends of a direction
s = simulate(LidDrivenCavity(Re = 1000.0), MAC2(64; scheme = VanLeer(), x = c, y = c), RK3CN(); tol = 1e-6)
cell_centres(s.state.grid).y                 # where the cells' centres lie along y
w = simulate(StokesSecondProblem(Re = 100.0), MAC2(16, 64; y = ClusteredSpacing(2.0; toward = :south)), RK3CN(); tend = 1.0)
```

| Spacing | The faces of the N cells along a direction of length L |
|---|---|
| `UniformSpacing()` | at L(i − 1)/N, the default |
| `ClusteredSpacing(β; toward = :both)` | clustered by a hyperbolic tangent of strength β toward both ends, or toward one side (`:west` or `:east` along x, `:south` or `:north` along y) |
| `MappedSpacing(s)` | at L s((i − 1)/N), for a smooth map s increasing from s(0) = 0 to s(1) = 1 |

On 64 cells `ClusteredSpacing(1.5)` makes the cells at the ends 0.31 times as wide as uniform
cells and those in the middle 1.66 times, and `ClusteredSpacing(2.0; toward = :south)` makes them
0.15 times as wide at the south and 2.07 times at the north. Second order needs a smooth map.
Across periodic sides the cells at the two ends should match, as they do with `toward = :both`:
where the widths jump, the TVD limiters clip ([Verification](#verification)). `cell_centres(grid)`
and `cell_faces(grid)` give the positions along each direction, and the centreline profiles that
`simulate` returns interpolate linearly where the middle of the domain is not a face. The default
step follows the narrowest cells, and the solves along a stretched direction are dense, so
clustering costs time as well as buying accuracy: in the cavity above, it makes the centreline
errors against Botella & Peyret 2.7 and 3.6 times smaller (u and v), in 3.5 times as many steps
([Verification](#verification)). With `psolver = :cg` the cells must be uniform, and MAC4's cells
are uniform only. The DGSEM takes the same spacings for its elements, `DGSEM(Kx, Ky, p; x, y)`,
the faces between elements lying where MAC2's cell faces would; its default step follows the
smallest elements too.

The problem also sets one boundary condition per side, `south`, `east`, `north` and `west`, by
default the cavity's walls. The data of a condition are functions of `(s, t)`, `s` being the
coordinate along the side (x on south and north, y on west and east):

| Condition | Imposes |
|---|---|
| `NoSlip()`, `NoSlip(u)`, `NoSlip((s, t) -> u)` | a wall: no normal velocity, the tangential velocity of the wall (at rest, constant, or varying along it and in time) |
| `FreeSlip()` | a wall without shear: no normal velocity, no normal derivative of the tangential one |
| `Periodic()` | on two opposite sides together: what leaves through one comes back through the other |
| `Inflow((s, t) -> (u, v))` | the velocity, both components |
| `Outflow()` | no normal derivative of either velocity component, and p = 0 |

A new problem declares them by extending `boundary_conditions`, here a channel fed by a parabola:

```julia
struct Channel <: Problem end
IncompressibleCFD.domain(::Channel) = (4.0, 1.0)
IncompressibleCFD.viscosity(::Channel) = 0.01
IncompressibleCFD.velocity_scale(::Channel) = 1.0
IncompressibleCFD.boundary_conditions(::Channel) =
    (south = NoSlip(), east = Outflow(), north = NoSlip(), west = Inflow((y, t) -> (4y * (1 - y), 0.0)))
c = simulate(Channel(), MAC2(128, 32), RK3CN(); tol = 1e-8)       # steady Poiseuille flow, in 2 s
k = simulate(KovasznayFlow(), MAC2(48, 64), RK3CN(); tol = 1e-10)  # a flow with an exact solution
```

MAC2 and the DGSEM impose every condition (MAC2 with `psolver = :cg`, walls and inflows only);
MAC4 imposes the cavity's walls only and refuses the others.

A problem can also hold **solid blocks**: rectangles of no-slip wall at rest inside the domain or
against its sides, such as a step. `SolidBlock((x0, x1), (y0, y1))` is one, `WithSolids(pb,
blocks...)` adds blocks to any problem, and a problem of your own lists its blocks by extending
`IncompressibleCFD.solids(pb)`. `BackwardFacingStep(inlet = 10.0)` puts an inlet channel 10 long
ahead of the step, its floor a block, as Erturk (2008) does:

```julia
e = simulate(BackwardFacingStep(inlet = 10.0), MAC2(640, 16), RK3(); tol = 1e-6)   # in 30 s
b = WithSolids(Channel(), SolidBlock((1.0, 1.5), (0.0, 0.25)))                     # a rib on the channel's floor
r = simulate(b, MAC2(128, 32), RK3(); tol = 1e-8)                                  # in 4 s
wall_shear_stress(r.state, b, 1, :north)                                           # along the rib's top
```

MAC2 takes blocks whose edges lie on its grid lines, each at least two cells across each way, the
blocks neither overlapping nor touching. The faces of a block's cells carry no velocity, but for
those next to the fluid across its sides, ghosts whose velocity is the image of the fluid's, so the
sides are walls. The pressure keeps the rectangle's fast transforms, corrected by the
capacitance-matrix method: a dense system with an unknown per face on the blocks' sides and one per
block, factorized once at the start. The rectangle's own pressure problem must then be regular, so
the domain needs an outflow. MAC2 takes blocks with the explicit schemes, Euler, AB2 and RK3, with
`psolver = :fft`, without scalars or a variable density, and with a constant viscosity, the k-ε
model with wall functions, the k-ω models or Spalart–Allmaras. `wall_shear_stress(state, pb, n,
side)` gives the shear stress along a side of the n-th block, at the grid lines inside its extent.
MAC4 and the DGSEM refuse blocks.

A problem can also hold **immersed bodies**, whose surfaces need not follow the grid lines.
`Cylinder(center, radius; rotation = ω)` is a circular cylinder at rest or turning at the angular
velocity ω, `WithBodies(pb, bodies...)` adds bodies to any problem, and a problem of your own lists
its bodies by extending `IncompressibleCFD.bodies(pb)`. `CylinderInChannel(case = 1)` sets up
Schäfer & Turek's (1996) flow past a cylinder in a channel, its cases 1, 2 and 3:

```julia
c = CylinderInChannel()                                          # case 1: steady, Re = 20
r = simulate(c, MAC2(440, 82), RK3CN(); tol = 1e-8)              # 20 cells across the cylinder
F = body_force(r.state, c)                                       # the fluid's force on it, (; x, y)
w = WithBodies(Channel(), Cylinder((1.0, 0.5), 0.1; rotation = 2.0))   # a turning cylinder in a channel
```

The fluid fills the whole rectangle, the bodies' insides too. A velocity point outside the bodies
with a neighbour of its component inside one is a forcing point: its velocity is tied by linear
interpolation along the surface's normal to the surface's velocity and to the flow a diagonal of a
cell further out. The forces that hold the forcing points are found with the pressure in one
projection, from a dense system with an unknown per forcing point factorized once at the start, so
the velocity is divergence-free to rounding, and like the pressure they enter each step
incrementally, so a steady state does not depend on the step or the time scheme. Inside a body, and
in the cells next to its surface behind its forcing points, the pressure is the body's own; the
fluid's is in the cells further out. `body_force(state, pb, n)` gives the force of the fluid on the
n-th body.
MAC2 immerses bodies in uniform grids, with `psolver = :fft` and every time scheme, each body at
least three cells from the domain's sides and the bodies apart, without solid blocks, scalars, a
variable viscosity or density, or a turbulence model. MAC4 and the DGSEM refuse bodies.

A problem can also carry **transported scalars**, each obeying ∂c/∂t + ∇·(u c) = κ∇²c + s with
its own diffusivity κ, source s and boundary conditions. `WithScalars` adds them to any problem,
here heat to the channel above, entering cold, with its lower wall hot and its upper wall
insulated:

```julia
heat = Scalar(diffusivity = 0.01, bcs = (south = Dirichlet(1.0), east = Neumann(), north = Neumann(), west = Dirichlet(0.0)))
h = simulate(WithScalars(Channel(), (; T = heat)), MAC2(128, 32), RK3CN(); tol = 1e-8)   # 2 s
h.state.C.T      # the temperature at the cell centres, with a layer of ghost cells around them
```

`Scalar` also takes a `source`, `(x, y, t) -> s`, an `initial` value, `(x, y) -> c` (zero by
default), and an `exact` solution, `(x, y, t) -> c`. A problem of your own declares its scalars by
extending `IncompressibleCFD.scalars(pb)` to return such a NamedTuple. Their conditions, one per
side, take functions of `(s, t)` as the velocity's do:

| Condition | Imposes |
|---|---|
| `Dirichlet(c)`, `Dirichlet((s, t) -> c)` | the scalar's value on the side |
| `Neumann()`, `Neumann(q)`, `Neumann((s, t) -> q)` | its derivative along the outward normal: zero unless given (an insulated wall, or an outflow the scalar leaves unchanged) |
| `Periodic()` | where the flow is periodic, and only there |

A scalar without a buoyancy is passive: the flow is the same, bit for bit, with it or without.
MAC2 convects the scalars with its velocity's scheme or with another
(`MAC2(n; scalar_scheme = VanLeer())`), and diffuses them implicitly with RK3-CN and explicitly
with the other schemes; the default step accounts for each one's diffusivity and scheme, and a
steady run waits for them too. Euler and AB2 have a default step for a scalar without diffusion
only if a TVD limiter convects it: with central differences they need it to diffuse. The DGSEM
holds each scalar at the velocity nodes, of degree p as a velocity component is, and convects it in
skew-symmetric form with an upwind flux. The velocity that carries it is the DGSEM's made
continuous across the faces between elements and projected to degree p − 1 along them (Bastian &
Rivière 2003), divergence-free at every node: the DGSEM's own is divergence-free only against the
pressures of degree p − 1. A uniform scalar then stays uniform, insulated walls conserve the
scalar to rounding, and convection neither adds to ∫ c² nor takes from it but through the upwind
flux. The DGSEM diffuses the scalars with its interior-penalty Laplacian, implicitly with RK3-CN by
fast diagonalization, and its default step accounts for them as MAC2's does. MAC4 refuses problems
with scalars.

A scalar with a `buoyancy` pushes the flow. `Buoyancy(expansion = β, gravity = (gx, gy),
reference = c₀)` adds the body force −β(c − c₀)g to the momentum equation (the Boussinesq
approximation); the defaults, β = 1, g = (0, −1) and c₀ = 0, make it c ĵ. Two problems set up
natural convection in the free-fall units of Christon, Gresho & Sutton (2002), from the Rayleigh
and Prandtl numbers: a cavity heated from the side (`H` tall) and a layer, periodic or boxed in,
heated from below. Each has a temperature `T`:

```julia
c = simulate(DifferentiallyHeatedCavity(Ra = 1e5, Pr = 0.71), MAC2(64), RK3CN())   # steady, in about 3 s
sum(wall_gradient(c.state, :T, :west)) / 64    # the hot wall's average Nusselt number, 4.5615
b = simulate(RayleighBenard(Ra = 1e4), MAC2(64), RK3CN())                        # one roll in a box
```

`wall_gradient(state, name, side)` is a scalar's derivative along a side's outward normal, as the
diffusive flux through the side takes it: on MAC2 at the faces along the side, on the DGSEM at the
nodes along it, where a wall's mean is the integral by the side's quadrature
(`sum(st.mesh.y.ω .* wall_gradient(st, :T, :west))` on the west wall of a DGSEM state `st`). On the
DGSEM the diffusive fluxes through a closed box's walls add up to the rate of change of the
scalar's total, to rounding, so they balance as closely as the run is steady. To follow a run as
it goes, `simulate` takes a `callback`, called as `callback(state, t, it)` after every step (a
probe, a time series); it must leave the state as it is. `DipoleWallCollision(Re = 625)` is Clercx
& Bruneau's (2006) vortex dipole driven against a no-slip wall, a flow to follow in time:

```julia
umax = Float64[]                                                 # the largest |u| after each step
d = simulate(DipoleWallCollision(Re = 625.0), MAC2(256), RK3CN(); tend = 1.0,
             callback = (st, t, it) -> push!(umax, maximum(abs, st.U)))   # both collisions, in about 15 s
```

A fluid can have a **variable viscosity**: the viscous term is then ∇·[2ν S(u)], S = (∇u + ∇uᵀ)/2
being the rate of strain, with ν from a model of the position, the time and the strain rate
γ̇ = √(2 S:S). `WithViscosity` gives any problem one, here a Bingham plastic in the cavity, at
Re = 1000 and Bn = 10:

```julia
plastic = Bingham(viscosity = 1e-3, yield_stress = 1e-2, regularization = 400)
b = simulate(WithViscosity(LidDrivenCavity(Re = 1000.0), plastic), MAC2(64), RK3CN())   # 5 s
```

| Model | ν |
|---|---|
| `PrescribedViscosity(f; bounds)` | f(x, y, t) |
| `PowerLaw(; consistency = K, index = n, bounds)` | K γ̇ⁿ⁻¹, within `bounds`; a shear-thinning fluid (n < 1) needs a finite upper bound, as its viscosity is infinite where it does not shear |
| `Bingham(; viscosity = νp, yield_stress = τy, regularization = m)` | νp + τy (1 − e^(−mγ̇))/γ̇, Papanastasiou's (1987) regularized plastic: where γ̇ ≫ 1/m the stress is τy + νp γ̇, Bingham's law, and where the fluid barely moves ν rises to νp + mτy |
| `Carreau(; zero_shear = ν₀, infinite_shear = ν∞, time = λ, index = n)` | ν∞ + (ν₀ − ν∞)(1 + (λγ̇)²)^((n−1)/2) |

`bounds = (νmin, νmax)` bound the viscosity a model gives, for the default step of the explicit
schemes: without a finite νmax (and, for Euler and AB2, a positive νmin) they need `dt`.
`viscosity(pb)` stays the problem's own, the one in its Reynolds number. A model of your own
subtypes `ViscosityModel`, is called as `model(x, y, t, γ̇)`, and gives its bounds by extending
`IncompressibleCFD.viscosity_bounds(model)`. MAC2 takes the stress explicitly with Euler, AB2 and
RK3. RK3-CN takes 1.2 times the largest viscosity implicitly, by the same fast solves as a constant
one, and the rest explicitly in a predictor–corrector. A run without a model repeats the earlier
arithmetic bit for bit. The DGSEM builds the stress from the velocity's gradients with central
fluxes, at its nodes, and its penalty makes it, where ν is constant, its interior-penalty Laplacian
plus ν∇(∇·u), so that RK3-CN splits it as on MAC2. MAC4 refuses a variable viscosity.

A fluid can have a **variable density** too: the momentum equation is then
∂u/∂t + u·∇u = (1/ρ)(−∇p + ∇·[2ν S(u)]) + f, ρ being relative to a reference density by which p and
ν are divided (so `viscosity(pb)` is that of a fluid of the reference density), and the body force
f an acceleration. `WithDensity` gives any problem one. The flow carries a density that is a
function of the transported scalars, here a scalar ρ without diffusivity, which then obeys the mass
balance ∂ρ/∂t + u·∇ρ = 0, in a lock exchange: a fluid three times as dense as its neighbour,
released beside it in a closed tank under gravity.

```julia
struct Tank <: Problem end                       # a closed 2 × 1 box under gravity, g = 1
IncompressibleCFD.domain(::Tank) = (2.0, 1.0)
IncompressibleCFD.viscosity(::Tank) = 1e-3
IncompressibleCFD.velocity_scale(::Tank) = 1.0
IncompressibleCFD.lid_speed(::Tank, t) = 0.0
IncompressibleCFD.has_forcing(::Tank) = true
IncompressibleCFD.forcing(::Tank, x, y, t) = (0.0, -1.0)
lock = Scalar(diffusivity = 0.0, bcs = (south = Neumann(), east = Neumann(), north = Neumann(), west = Neumann()),
              initial = (x, y) -> 2 - tanh((x - 1) / 0.02))                    # 3 left of x = 1, 1 right of it
pb = WithDensity(WithScalars(Tank(), (; ρ = lock)), ScalarDensity(c -> c.ρ; bounds = (1, 3)))
s = simulate(pb, MAC2(256, 128; scalar_scheme = VanLeer()), RK3CN(); tend = 2.0)   # 3 s
```

The heavy fluid slumps along the floor and the light one spreads along the ceiling, the heavy
front running ahead, and the TVD scheme keeps the density between 1 and 3.

| Model | ρ |
|---|---|
| `PrescribedDensity(f; bounds)` | f(x, y, t) |
| `ScalarDensity(f; bounds)` | f(c), c being the transported scalars' values at the point, named as in `scalars(pb)` (`c.ρ`, `c.T`) |

`bounds = (ρmin, ρmax)` bound the density a model gives, for the default step of the explicit
schemes, whose viscous term has the coefficient ν/ρ: without them those schemes need `dt`. A
density that the flow does not carry conserves no mass unless the flow runs along its contours, so
a prescribed one suits manufactured solutions and flows such as a stratified fluid at rest. A
model of your own subtypes `DensityModel`, is called as `model(x, y, t, c)`, and gives its bounds by
extending `IncompressibleCFD.density_bounds(model)`. MAC2 keeps its pressure equation's constant
coefficient and its fast solves, splitting the pressure term as Dodd & Ferrante (2014) do (see the
[roadmap's notes](ROADMAP.md#notes-for-implementers)). Euler stays first order in time and the
other schemes are second order, RK3 included. A run without a density repeats the earlier
arithmetic bit for bit. The run's first projection settles by conjugate gradients preconditioned by
the fast solve, which a repetition of the projection then checks, or with the conjugate-gradient
pressure solver by repetitions alone. The DGSEM takes the density at its nodes, with the same
split, and settles its first projection by repetitions. MAC4 refuses a variable density.

A **turbulence model** closes the Reynolds-averaged equations with an eddy viscosity ν_t, which
joins the fluid's own in the stress, ∇·[2(ν + ν_t) S(u)]. `KEpsilon()` is the standard k-ε model
(Launder & Spalding 1974) with wall functions. `TurbulentChannel` sets up fully developed flow
between parallel walls, here at Re_τ = 1000: the walls are at y = 0 and 2, the flow is periodic
along x and driven by a body force that makes the wall's shear stress u_τ² = 1, so lengths are in
the half height and velocities in u_τ.

```julia
pb = TurbulentChannel(Re_τ = 1000)
s = simulate(pb, MAC2(4, 20), RK3CN(); tol = 1e-8)      # steady in a second, the first cells at y⁺ = 50
wall_shear_stress(s.state, pb, :south)                  # u_τ² = 1 along the wall
```

The model carries k and ε at the cell centres. They are convected by its `scheme` (van Leer's
limiter by default, which keeps them positive), diffused with ν + ν_t/σ, produced by the shear and
destroyed point-implicitly. They take a step after each step of the flow, in substeps where their
explicit diffusion needs them, and a steady run waits for them too. They lag the flow by a step
and are first order in time, so the model is for steady flows. With wall functions (the default)
the cells next to a no-slip wall must lie in the log layer, y⁺ ≳ 30. There the wall's shear stress,
k's production and ε follow the log law u⁺ = ln(E y⁺)/κ at the friction velocity Cμ^(1/4)√k, and k
has no flux through the wall. Each field is periodic where the flow is and has no flux through the
other sides. An inflow needs their values, as does a wall without wall functions:
`bcs = (k = sides, ε = sides)` gives each field `Dirichlet`, `Neumann` or `Periodic` sides.
`initial = (k = ..., ε = ...)` gives the fields at t = 0, by default an intensity of 5% of the
velocity scale and a length of 7% of the domain's smaller side. The constants are keywords,
`KEpsilon(Cμ = 0.09, C1 = 1.44, C2 = 1.92, σk = 1.0, σε = 1.3, κ = 0.41, E = 9.8)`.
`WithViscosity(pb, KEpsilon())` gives any problem the model. The eddy viscosity has no bound known
in advance, so Euler, AB2 and RK3 need `dt`. MAC4 and the DGSEM refuse a turbulence model, and MAC2
refuses one in a fluid of variable density.

`LaunderSharmaKEpsilon()` (Launder & Sharma 1974, as OpenFOAM's LaunderSharmaKE takes it) and
`ChienKEpsilon()` (Chien 1982, as NASA's Turbulence Modeling Resource specifies it) are
low-Reynolds-number k-ε models. Instead of bridging the viscous sublayer with wall functions they
resolve it, on grids whose first cells' centres lie at y⁺ ≲ 1. They carry k and ε̃, the dissipation
less its value at the wall, both zero on a no-slip wall, and damp ν_t = Cμ fμ k²/ε̃ there: Launder
and Sharma's fμ depends on the turbulence's Reynolds number k²/(νε̃), Chien's on y⁺ = u_τ d/ν, d
being the distance to the nearest no-slip wall. Their extra terms carry k and ε̃ to the wall (for
Chien's model, u_τ comes from the three cells nearest each wall, so it needs at least 4 cells
across). Beyond a wall the ghosts lie on the parabola through the wall and the two cells nearest,
exact for the y² at which k vanishes, and the diffusion of k and ε̃ across y is implicit, a
tridiagonal solve along each column, so the fine cells at the walls cost no extra substeps. Here at
Re_τ = 395, on cells clustered at the walls:

```julia
pb = TurbulentChannel(Re_τ = 395, L = 4, model = ChienKEpsilon())
s = simulate(pb, MAC2(4, 128; y = ClusteredSpacing(2.5)), RK3CN(); dt = 0.05, tol = 1e-8)   # y⁺ = 0.22 at the first cells
```

The flow is uniform along the channel, so its length L only sets the step that convection along it
allows; the default step would follow the smallest cells. The constants are keywords
(`ChienKEpsilon(Cμ = 0.09, C1 = 1.35, C2 = 1.8, σk = 1.0, σε = 1.3)`, and Launder and Sharma's
C1 = 1.44 and C2 = 1.92), and `bcs`, `initial`, `sources` and `exact` are as for `KEpsilon`, by
default k = ε̃ = 0 on the no-slip walls. In the channel, Launder and Sharma's model needs finer
cells than Chien's: with the first centres at y⁺ ≈ 0.15 its bulk velocity is within 0.6% of its
grid-converged value, Chien's within 0.1%.

`KOmega()` (Wilcox 2006), `KOmegaSST()` (Menter 1994) and `SpalartAllmaras()` (Spalart & Allmaras
1992), as NASA's Turbulence Modeling Resource specifies them, resolve the sublayer too. The k-ω
models carry k and ω, the turbulence's specific rate of dissipation, with ν_t = k/ω̂ (Wilcox's
stress limiter ω̂) or SST's a1k/max(a1ω, ΩF2). k vanishes on a no-slip wall, and ω, which grows
toward one as 6ν/(βy²), takes that value at the centres of the cells next to it
(`wall_treatment = true`, the default, as OpenFOAM's ω condition does in the sublayer).
Spalart–Allmaras carries ν̃, zero on a no-slip wall, with ν_t = ν̃ f_v1. SST's blending functions
and Spalart–Allmaras's terms read the distance from each cell's centre to the nearest no-slip side
or block side. MAC2 takes them as it takes the low-Reynolds-number k-ε models, on the same grids:

```julia
pb = TurbulentChannel(Re_τ = 395, L = 4, model = SpalartAllmaras())
s = simulate(pb, MAC2(4, 128; y = ClusteredSpacing(2.5)), RK3CN(); dt = 0.05, tol = 1e-8)
```

The constants are keywords (`KOmega(βstar = 0.09, β0 = 0.0708, γ = 13/25, σk = 0.6, σω = 0.5,
σd0 = 0.125, Clim = 7/8)`, SST's two sets `σk1`, `σω1`, `β1` and `σk2`, `σω2`, `β2`, and
Spalart–Allmaras's `cb1`, `σ`, `cb2`, `cw2`, `cw3`, `cv1`, `ct3` and `ct4`), and `bcs`, `initial`,
`sources` and `exact` name their fields, `(k = ..., ω = ...)` or `(ν̃ = ...,)`. In the channel the
k-ω models converge only at first order with the grid, since ω's sublayer profile is singular at
the wall, and Spalart–Allmaras at second, as Chien's model does.

`TurbulentBackwardStep` is Driver & Seegmiller's (1985) backward-facing step, a validation case of
NASA's Turbulence Modeling Resource, for the standard model with wall functions; `model` takes the
k-ω models or Spalart–Allmaras instead, though the cells they need at the walls would make a run on
MAC2 take millions of steps ([examples/turbulent_backward_step/](examples/turbulent_backward_step/)).
Lengths are in the step's height H: the channel is 8 high over the step and 9 behind it, and the
fluid enters it 100 ahead of the step at the uniform velocity 1, with turbulence of intensity
`Tu = 0.01` and viscosity ratio `ratio = 10`. The step is a solid block, and the channel's boundary
layers grow along it to the experiment's Re_θ ≈ 5000 at x/H = −4, where Re_H = 34,300 on the
inflow's velocity becomes the experiment's 36,000 on the centreline velocity U_ref. The example's
helpers build the stretched grids and score a run:

```julia
include("examples/turbulent_backward_step/helpers.jl")
pb = TurbulentBackwardStep()
s = simulate(pb, step_discretization(pb; level = 1), RK3(); dt = step_dt(1), tol = 1e-5)   # 266 × 60 cells, 2 minutes
reattachment(s.state, pb)                # 5.27 step heights behind the step, against the measured 6.26
```

**Turbulent natural convection.** In a turbulent flow a scalar diffuses with κ + ν_t/σ_t, σ_t
being its `turbulent_prandtl` (`Scalar(...; turbulent_prandtl = 0.9)`, the default), and a buoyant
scalar's stratification feeds the turbulence: it produces k at the rate G = ν_t B, B = −b·∇c/σ_t
summed over the buoyant scalars, b = −βg being each one's force per unit of c. G is positive where
the fluid is unstably stratified and destroys k where it is stable. The k-ε models add
C1 C3 (ε/k) G to ε's equation, with C3 = tanh(|u_b|/|u_⊥|), u_b being the velocity along g and u_⊥
across it, so that the term is whole in a layer rising along a heated wall and vanishes in one
flowing across gravity. The k-ω models add (ω/k)[(γ + 1)C3 G − G] to ω's, what those terms become
with ε = β*kω, as γ = C1 − 1 (SST blending γ). Each term's positive part is a source and its
negative part a destruction, taken point-implicitly, so that the fields stay positive.
Spalart–Allmaras has no buoyancy term: ν̃ feels the buoyancy only through the flow. MAC2 diffuses
the scalars as it does the velocity with a variable viscosity: at a face the diffusivity is the
mean of the cells' either side, and RK3-CN takes 1.2 times the largest implicitly and the rest
explicitly, in a predictor–corrector. The models that resolve the sublayer make ν_t vanish on a
no-slip wall, so the wall's flux is molecular; the k-ε model's wall functions have no thermal
counterpart, and with them the wall cell's eddy diffusivity reaches the wall.
`DifferentiallyHeatedCavity(; ends = :conducting)` holds the floor and the ceiling at θ = 1/2 − x,
falling linearly from the hot wall to the cold one, as the partially conducting ends of Betts &
Bokhari's (2000) tall cavity nearly do ([examples/turbulent_tall_cavity/](examples/turbulent_tall_cavity/));
the default, `ends = :insulated`, lets no heat through them:

```julia
pb = WithViscosity(DifferentiallyHeatedCavity(Ra = 0.86e6, H = 2180 / 76.2, ends = :conducting), LaunderSharmaKEpsilon())
s = simulate(pb, MAC2(32, 256; x = ClusteredSpacing(2.0), y = ClusteredSpacing(2.0)), RK3CN(); dt = 0.02, tol = 1e-5)
```

**Phase fields.** Two immiscible fluids of the same density and viscosity are told apart by a
phase field φ, 1 in one and −1 in the other, which obeys the Cahn–Hilliard equation
∂φ/∂t + ∇·(uφ) = M∇²μ, μ = (λ/ε²)(φ³ − φ) − λ∇²φ being the chemical potential, M the mobility, ε
the interface's width and λ = 3σε/(2√2) for the surface tension σ. Across a flat interface at rest
φ = tanh(n/(√2ε)), n the distance from it, and the flow feels the capillary force μ∇φ (the
fluids' density is 1). `PhaseField(; mobility, width, tension)` is a `Scalar` with a
`CahnHilliard`, its sides `Neumann()`, through which neither φ nor μ flows, or periodic, and
`chemical_potential(state, pb, name)` gives μ. MAC2 takes ∇⁴φ as the five-point Laplacian twice,
the first with ghosts that mirror it through a wall as φ's do. RK3-CN takes the φ³ term in a
predictor–corrector, as it takes a variable viscosity, and the rest by Crank–Nicolson, one fast
biharmonic solve per substep, second order in time; Euler, AB2 and RK3 take the φ³ term explicitly
and the rest by backward Euler, first order. The capillary force on a face is the mean of the two
cells' μ times the difference of their φ: at rest μ is uniform, and the force is then the discrete
gradient of μφ, which the pressure takes up exactly, so a drop at rest stays at rest to rounding.
The default step keeps within the capillary waves' limit, for RK3-CN √3/ω with ω = √(σk³/2) at
the grid's shortest wave, k = π/h, and for the explicit schemes within the Cahn–Hilliard term's
too ([examples/static_drop/](examples/static_drop/), [examples/capillary_wave/](examples/capillary_wave/)):

```julia
pb = StaticDrop(width = 2 / 64, mobility = 0.01)     # R = 0.25 in the unit box, σ = 1, ν = 0.1
s = simulate(pb, MAC2(64), RK3CN(); tol = 1e-10)
μ = chemical_potential(s.state, pb, :φ)              # uniform at rest: the pressure jump is μ₀(φ_in − φ_out) ≈ σ/R
```

**Two fluids.** `TwoFluids(; densities, viscosities)`, a phase field's `fluids` (`PhaseField(;
mobility, width, tension, fluids)`), gives the fluids densities (ρ₁, ρ₂) and viscosities (μ₁, μ₂) of
their own, the first those of φ = 1. Both are linear in φ, clamped to [−1, 1], and the momentum
equation is that of Dong & Shen (2012),
∂u/∂t + u·∇u = (1/ρ)(−∇p + ∇·[2μ S(u)] + μ_c∇φ − J·∇u) + f, J = −((ρ₁ − ρ₂)/2) M∇μ_c,
μ_c the chemical potential and f an acceleration such as gravity; J is the mass flux that the
Cahn–Hilliard diffusion carries, and with it the momentum is consistent with the mass. The problem's
`viscosity(pb)` sets only its Reynolds number's scale: the fluids' own μ/ρ are those of the flow.
MAC2 keeps the variable density's constant-coefficient pressure equation (Dodd & Ferrante's split)
and takes J·∇u by central differences. The run's first projection, which has no earlier pressure to
extrapolate, settles by conjugate gradients preconditioned by the fast solve, in about 35 iterations
at 10:1 and 350 at 1000:1 on every grid, and a repetition of the projection then finds nothing left
to settle. RK3-CN takes 1.2 times the largest μ/ρ of the faces implicitly, and the default step
keeps within the capillary waves' limit with ω = √(σk³/(ρ₁ + ρ₂)). A phase field with `TwoFluids` is
the problem's only density and viscosity model, so `WithDensity` and `WithViscosity` refuse it, and
only one phase field may have it. J/ρ is a velocity that the step does not see: in the bubble of
density ratio 1000 a mobility of 1e-4 blows up on 256 × 512 cells, with the step halved too, where
1e-5 runs. `RisingBubble(; case, width, mobility)` sets up the two cases of Hysing et al.'s (2009)
benchmark and `RayleighTaylor(; atwood, reynolds, amplitude, tension, width, mobility)` a
single-mode Rayleigh–Taylor instability
([examples/rising_bubble/](examples/rising_bubble/), [examples/rayleigh_taylor/](examples/rayleigh_taylor/)):

```julia
pb = RisingBubble(case = 2, width = 2 / 128, mobility = 1e-5)   # densities 1000 and 1, viscosities 10 and 0.1
s = simulate(pb, MAC2(128, 256), RK3CN(); tend = 3.0)           # 7 s
```

**Volumes of fluid.** `VolumeOfFluid(; shape, tension, fluids, bcs, smoothing)` is a `Scalar` with a
`VolumeTracking`: the fraction c of each cell that fluid 1 fills, at first the part where
`shape(x, y) > 0`, which the flow carries without diffusion, ∂c/∂t + ∇·(uc) = 0. Unlike a phase
field's, the interface stays sharp: MAC2 reconstructs it in each cell that it crosses as a straight
segment (PLIC), its normal the mixed Youngs-centred estimate from the 3 × 3 cells around, and moves
the fluids across the faces geometrically, one direction after the other, with Weymouth & Yue's
(2010) correction, which keeps c within [0, 1] and each fluid's volume to rounding. The time schemes
advect c by half a step at each step's start, x then y, and by the other half at its end, y then x,
a half-step split into parts where a face's Courant number would exceed 1/2. The surface tension σ
pushes the flow with the force σκ∇c, the curvature κ from Popinet's (2009) height functions, taken
at the faces as the pressure gradient is, so that the pressure can balance it exactly (balanced
force, Francois et al. 2006), and a drop comes to rest to rounding. The fluids have the problem's
density 1 and viscosity, or with `fluids = TwoFluids(; densities, viscosities)` their own, the
density linear in c smoothed over the 3 × 3 cells around each cell (unless `smoothing = false`) and
the viscosity harmonic in c, and every projection is then settled by conjugate gradients
preconditioned by the fast solve, so the conjugate-gradient pressure solver is refused. The bubble
of density ratio 1000 needs all three: without any one of them it ends too high or too low, or the
run diverges ([src/mac/volume_of_fluid.jl](src/mac/volume_of_fluid.jl)). The default step keeps the
interface within half a cell in each half-step at the velocity scale, dt ≤ h/U, and within the
capillary waves' limit, as a phase field's does. MAC2 tracks one volume fraction, on uniform square
cells, between walls and across periodic sides, its own sides `Neumann()` (the interface meets a
wall at right angles) or periodic, and refuses it with a phase field, a turbulence model or solid
blocks; MAC4 and the DGSEM refuse it. `interface_segments(state, pb)` gives the PLIC segments,
`interface_curvature(state, pb)` the curvature at the cells, and `advect_fraction(shape, ψ; N,
tend, steps)` advects a volume fraction alone in the velocity of a stream function ψ. `StaticDrop`
and `RisingBubble` take `vof = true`, and `DamBreak()` sets up Martin & Moyce's (1952) collapsing
water column, in units of the column's width a and of √(a/g)
([examples/interface_advection/](examples/interface_advection/),
[examples/static_drop/](examples/static_drop/), [examples/rising_bubble/](examples/rising_bubble/),
[examples/dam_break/](examples/dam_break/)):

```julia
pb = RisingBubble(case = 2, vof = true)                       # the same bubble, a volume fraction
s = simulate(pb, MAC2(128, 256), RK3CN(); tend = 3.0)         # 101 s, every projection settled
segs = interface_segments(s.state, pb)                        # ((x₁, y₁), (x₂, y₂)) in each cell
s = simulate(DamBreak(), MAC2(160, 80; scheme = VanLeer()), RK3CN(); tend = 2.5)   # 20 s
```

**Conservative level sets.** `ConservativeLevelSet(; shape, tension, fluids, bcs, width)` is the
same `Scalar` with a `VolumeTracking` whose `method` is `LevelSet(; width)` rather than `PLIC()`:
fluid 1's volume fraction ψ smoothed across the interface into Olsson & Kreiss's (2005) profile
ψ = ½(1 + tanh(d/(2ε))) of the signed distance d, positive in fluid 1, with ε = `width` cells (1 by
default), at first from `shape`, which should be the signed distance (`Disk` is). MAC2 carries ψ in
flux form, ∂ψ/∂t + ∇·(uψ) = 0, with the scalars' van Leer fluxes and Shu & Osher's three-stage
Runge–Kutta scheme, half a step at each step's start and end as it advects a volume fraction, which
keeps ψ within [0, 1] and each fluid's volume to rounding. After each half-step it restores the
profile that the advection smears by Olsson & Kreiss's reinitialization, ψ_τ + ∇·(ψ(1 − ψ)n) = ε∇²ψ,
over the pseudo-time τ of half the largest distance that the fluids moved, so that fluids at rest
are left alone, its normals n from ψ smoothed twice (from ψ itself it gathers what the advection
leaves behind the interface into droplets). The curvature comes from the profile inverted to the
signed distance, ε ln(ψ/(1 − ψ)), at second order, and the surface tension σκ∇ψ, the density and the
viscosity are a volume fraction's, the density from ψ itself, without smoothing
([src/mac/level_set.jl](src/mac/level_set.jl)). The interface is ψ's 0.5-contour, whose segments
`interface_segments(state, pb)` gives by marching squares; `advect_fraction` takes
`method = LevelSet()`. Against the volume fraction, a drop's pressure jump is 6 to 15 times nearer
Laplace's but its currents, which fall fourfold per refinement, do not vanish; the interface
advection's errors are 1.3 to 2.8 times larger; and the bubbles near the reference data more
slowly, as the profile thins with the grid. `StaticDrop`, `RisingBubble` and `DamBreak` take
`level_set = true`:

```julia
pb = RisingBubble(case = 2, level_set = true)                 # the same bubble, a conservative level set
s = simulate(pb, MAC2(128, 256), RK3CN(); tend = 3.0)         # every projection settled
```

**3D.** A problem in 3D subtypes `Problem3D`. Its `domain` is `(Lx, Ly, Lz)`, its
`boundary_conditions` name six sides, `west`, `east`, `south`, `north`, `back` (z = 0) and `front`
(z = Lz), each `NoSlip`, `FreeSlip` or `Periodic`, and its data take the position as `(x, y, z)`:
`forcing(pb, x, y, z, t)` and `initial_velocity(pb, x, y, z)` give `(u, v, w)`. A wall moves along
itself at a velocity `(s1, s2, t) -> (a, b)` of its two coordinates, taken in the order x, y, z.
`MAC2(Nx, Ny, Nz)` covers the box with `Nx × Ny × Nz` cells (`MAC2(N)` with `N³`), uniform or
stretched along each direction (`x`, `y` and `z` take the spacings), and the state's velocity is
`(U, V, W)`. Its operators are the 2D ones in each direction, central convection that conserves the
kinetic energy and the seven-point Laplacian, and it solves for the pressure and RK3-CN's implicit
viscous step directly, by fast transforms along the uniform directions and dense eigendecompositions
along the stretched ones, so every time scheme runs. `LidDrivenCavity3D` slides its lid at y = Ly
along x, uniformly or, with `regularized = true`, slowing to rest at the lid's edges with its
gradient, as the lid of Bouffanais, Deville & Leriche (2007) does; `BeltramiFlow` is an exact
solution in a periodic box, `ManufacturedSolution3D` a manufactured one between walls, and
`Extruded(pb; Lz)` extends a 2D problem along z, periodically, which MAC2 in 3D then solves as MAC2
in 2D does, to rounding. In 3D MAC2 convects centrally and solves for the pressure directly;
scalars, a variable density, solid blocks, bodies and RANS models are 2D only, and MAC4 and the
DGSEM refuse problems in 3D ([src/mac/mac2_3d.jl](src/mac/mac2_3d.jl)).

**Large-eddy simulation.** An `LESModel` given to a problem in 3D by `WithViscosity` adds an eddy
viscosity ν_t to the viscosity, computed at the cell centres from the whole velocity gradient, the
filter width Δ the cube root of the cell's volume: `Smagorinsky(; constant = 0.18, damping)`,
ν_t = (C_s Δ)²|S|, where `damping(x, y, z)` scales C_s; `WALE(; constant = 0.586)` (Ducros, Nicoud &
Poinsot 1998), which vanishes in pure shear and at walls; `Vreman(; constant = 0.07)` (Vreman 2004),
on the anisotropic cell; and `DynamicSmagorinsky(; average, max_coefficient = 0.18^2)`, whose
coefficient comes from the resolved field and a test filter twice as wide as Bouffanais, Deville &
Leriche (2007) write it, averaged along the homogeneous directions named in `average` and clipped to
[0, `max_coefficient`]. MAC2 takes the stress ∇·[2(ν + ν_t)S] with its shear stresses at the cells'
edges, each with the mean viscosity of the four cells around it, and RK3-CN keeps its fast implicit
solves by the variable viscosity's predictor–corrector. `TurbulentChannel3D` sets up the channel in
wall units, starting from the 1/7 power law with eddies that set off the turbulence
([src/les.jl](src/les.jl), [src/mac/stress3.jl](src/mac/stress3.jl),
[examples/les_channel/](examples/les_channel/), [examples/cubic_cavity/](examples/cubic_cavity/)):

```julia
s = simulate(LidDrivenCavity3D(Re = 400.0), MAC2(32), RK3CN(); tend = 10.0)   # 4 s
s.u_cl                                                        # u along x = Lx/2, z = Lz/2
pb = WithViscosity(TurbulentChannel3D(), WALE())              # Re_τ = 180
d = MAC2(32, 48, 32; y = ClusteredSpacing(2.0))               # the first centres at y⁺ = 0.6
s = simulate(pb, d, RK3CN(); tend = 20.0, dt = 0.005)         # 5 min
```

## Examples

Each example is a flow with reference data (an exact solution or a published benchmark) in a folder
of its own under [examples/](examples/):

- `README.md`: the setup, the source of the reference data, and the results;
- scripts that run the full study and print its tables;
- `data/`: the reference data of a published benchmark;
- `test.jl`: a coarse version of the comparison that runs with the test suite, so CI checks every
  example.

| Example | Checks | Reference | Result |
|---|---|---|---|
| [Lid-driven cavity](examples/lid_driven_cavity/) | steady centreline profiles at Re = 100 and 1000, MAC2, MAC4 and the DGSEM | Ghia, Ghia & Shin (1982); Botella & Peyret (1998) | at Re = 1000, centreline errors (u, v) of 1.24e-3 and 2.10e-3 with MAC2 (N = 256, second order), 1.66e-4 and 2.07e-4 with MAC4 (N = 128, fourth order), 1.54e-3 and 1.63e-3 with the DGSEM (8 × 8 elements of degree 8) |
| [Flows with exact solutions](examples/exact_solutions/) | Taylor–Green (free-slip and periodic), Couette, Poiseuille (periodic, and inflow with outflow), Kovasznay and Stokes' second problem, MAC2 and the DGSEM: every kind of side | the exact solutions | MAC2: second order in velocity for all seven (orders 1.90–2.00 from n = 64 to 128); in pressure too, except within a few cells of the corners where an inflow meets another side, where it is first order. The DGSEM of degree 3 and 4: order p + 1 in velocity, about p in pressure, both Poiseuille flows to rounding |
| [Backward-facing step](examples/backward_facing_step/) | Gartling's (1990) step at Re = 800: separation and reattachment points, eddy-centre ψ and ω, outlet sensitivity, MAC2 and the DGSEM; Erturk's (2008) configuration, with an inlet channel ahead of the step, MAC2 | Gartling (1990); Gresho et al. (1993); Keskar & Lyn (1999); Erturk (2008) | MAC2, extrapolated from N = 32 to 128: reattachment points within 0.25% of Gartling's and the separation point 0.5% short; moving the outlet from x = 40 to 15 changes the velocity upstream of x = 10 by at most 3e-6. The DGSEM on 60 × 4 elements of degree 8: the reattachment points, the lower eddy's ψ and the vorticity at his centres to the digits he gives, the separation point 0.16% long. With the inlet channel, extrapolated from N = 16 to 64: the lower eddy's reattachment Erturk's to the digits he gives, the upper eddy's points within 2.4% |
| [Differentially heated cavity](examples/differentially_heated_cavity/) | the steady flow in a square cavity heated from the side at Ra = 10³ to 10⁸: stream function, velocity maxima, mean and largest local Nusselt numbers, MAC2 and (to 10⁶) the DGSEM | de Vahl Davis (1983); Hortmann, Perić & Scheuerer (1990); Le Quéré (1991) | MAC2, extrapolated from three grids: the mean Nusselt numbers within 0.003% of Hortmann et al.'s at Ra = 10⁴ to 10⁶ and within 0.01% of Le Quéré's at 10⁶ to 10⁸, ψ within 0.02% of his at 10⁶ and 10⁷, and the velocity maxima within 0.08% at 10⁸. The DGSEM of degree 8 at 10³ to 10⁶: MAC2's extrapolations to 0.005% in ψ, u_max and the Nusselt numbers, and at 10⁶ Le Quéré's ψ to the digits he gives |
| [Rayleigh–Bénard convection](examples/rayleigh_benard/) | the onset of convection between rigid plates; the steady roll in a square box heated from below at Ra = 10⁴, 10⁵ and 10⁶; MAC2 and the DGSEM | linear theory (Chandrasekhar 1961); Ouertatani et al. (2008) | MAC2: the critical Ra converges at second order and extrapolates to 1707.760, against 1707.762; in the box, extrapolated from N = 64 to 256, the Nusselt numbers within 0.07% of Ouertatani et al.'s and the velocity maxima within 0.33%. The DGSEM: the critical Ra within 0.001 on 2 × 1 elements of degree 7 and 8, and in the box on 8 × 8 elements of degree 8 the mean Nusselt numbers and velocity maxima within 0.01% of MAC2's extrapolations |
| [Mixed convection](examples/mixed_convection/) | the lid-driven cavity with a hot lid over a cold floor at Re = 100, 400 and 1000 and Gr = 10², 10⁴ and 10⁶: the lid's mean Nusselt number, MAC2 and the DGSEM | Iwatsu, Hyun & Kuwahara (1993); Sharif (2007); Abu-Nada & Chamkha (2010) | MAC2, extrapolated from N = 32 to 128: within 1.2% of Sharif's in five of his six cases (1.7% below in the sixth) and within 2.4% of Abu-Nada & Chamkha's; at Gr ≤ 10⁴ Iwatsu et al.'s lie 3% to 8% below the other two studies and this code. The DGSEM on 8 × 8 elements of degree 8: within 0.07% of MAC2's extrapolations, 0.15% where they are least certain |
| [Tall cavity](examples/tall_cavity/) | the 8:1 cavity heated from the side at Ra = 3.4 × 10⁵, which oscillates: the means, amplitudes and period of the workshop's time histories, MAC2 and the DGSEM | Christon, Gresho & Sutton (2002); Xin & Le Quéré (2002) | MAC2: steady on 32 × 256 cells and damped on 64 × 512; on 128 × 1024 periodic, with a period of 3.4180 against 3.4115, the means of θ₁ and Nu within 0.14% of Xin & Le Quéré's and the amplitudes 14% to 16% smaller, in their proportions to 1.4%. The DGSEM on 4 × 32 elements of degree 8: a period of 3.4120, the means within 0.18% of Xin & Le Quéré's and the amplitudes within 1.5% |
| [Turbulent channel](examples/turbulent_channel/) | fully developed channel flow with the k-ε model and wall functions at Re_τ ≈ 1000, 2000 and 5200, the first cells at y⁺ ≈ 30 to 100; with the low-Reynolds-number models of Launder & Sharma and Chien, Wilcox's k-ω, Menter's SST and Spalart–Allmaras at Re_τ ≈ 180 to 590, the first cells at y⁺ = 0.05 to 0.67: the bulk velocity (the skin friction), the mean velocity profile and k, MAC2 | Lee & Moser (2015); Moser, Kim & Mansour (1999); the log law; Dean (1978) | wall functions: the bulk velocity within 2.0% to 2.9% of the DNS's (C_f 4% to 6% low), changing by at most 0.27% from y⁺ = 100 to 30, and within 4.8% of Dean's correlation, which itself lies 1.7% below to 3.1% above the DNS; the profile within 3.7% of the DNS from the first cell to the centreline. The models that resolve the sublayer, on 256 cells: the profile within 0.11% of the DNS below y⁺ = 1; the bulk velocity 3.1% to 4.3% above the DNS's with Chien's model (C_f 6% to 8% low), converging at second order with the grid, 5.2% to 7.4% with Launder and Sharma's (C_f 10% to 13% low), which needs finer cells, within 1.1% with Spalart–Allmaras, and with k-ω and SST 3.4% and 3.3% below at Re_τ = 178 and within 0.6% and 1.2% at the higher Re_τ, converging at first order; Chien's peak of k⁺ 3.9% to 4.8% below the DNS's, Launder and Sharma's 31% to 33%, the k-ω models' 41% to 44% |
| [Turbulent backward-facing step](examples/turbulent_backward_step/) | Driver & Seegmiller's (1985) step at Re_H = 36,000 with the k-ε model and wall functions, the step a solid block: the boundary layer ahead of the step, the reattachment, the profiles of u and −u'v' at x/H = −4 to 10 and the skin friction, MAC2 | Driver & Seegmiller (1985), as NASA's Turbulence Modeling Resource gives them | on three grids to 528 × 120 cells: the boundary layer at x/H = −4 the experiment's (Re_θ within 1.4% of 5000, C_f within 5%, u within 0.042); the reattachment 13.5% to 22% short of the measured 6.26, as the model's is known to be, moving with the height of the cells along the step's top; from x/H = 4 on, the shear layer's peak shear stress 7% to 31% above the measured |
| [Free shear flows](examples/free_shear_flows/) | the self-similar plane mixing layer and plane jet with the k-ε model, Wilcox's k-ω, Menter's SST and Spalart–Allmaras, their similarity equations solved directly: the spreading rates, their dependence on the free streams' turbulence, and the velocity profiles | the measured rates NASA TM 110446 recommends (Liepmann & Laufer 1947; Bradbury 1965) and its own similarity solutions | the k-ε model's and Spalart–Allmaras's rates within 0.4% of the TM's, SST's 1.1% and 1.5% below; every model spreads the mixing layer too slowly (Spalart–Allmaras by 5.6%, the k-ε model and SST by 14%, k-ω by 42%), the k-ε model and SST the jet within 0.3% of the measured range and Spalart–Allmaras 31% too fast; k-ω's rates rise with the free streams' eddy viscosity, by 45% and 9% from 10⁻¹⁰ to 10⁻³ |
| [Turbulent tall cavity](examples/turbulent_tall_cavity/) | Betts & Bokhari's (2000) cavity, 28.6 times as tall as it is wide, heated from the side at Ra = 0.86 × 10⁶ and 1.43 × 10⁶, with the low-Reynolds-number models of Launder & Sharma and Chien, Wilcox's k-ω, Menter's SST and Spalart–Allmaras, the floor and the ceiling conducting: the profiles of v and θ at nine heights and the hot plate's Nusselt number, MAC2 | Betts & Bokhari (2000), as the ERCOFTAC database (case 79) gives them | on 32 × 256 cells every model settles, each erring alike at both Rayleigh numbers: the peaks of v at mid-height a third below the measured with Launder & Sharma's model, 16% and 22% below with Chien's, 12% above with k-ω, 22% and 20% with SST and 47% and 42% with Spalart–Allmaras, and near the ends within 10.4% of the measured but for Chien's (25% to 32% low); θ at mid-width within 0.023 of the measured near the ends with SST and Spalart–Allmaras, which stratify the isothermal core (±0.053 to ±0.069 at y/H = 0.3 and 0.7), the core within 0.006 of θ = 0 with Launder & Sharma's and Chien's models, which fall short near the ends by up to 0.052 and 0.116; the hot plate's mean Nusselt number from 4.22 to 6.61 and 4.91 to 7.87 across the models |
| [Static drop](examples/static_drop/) | a circular drop at rest in a box with no-slip walls, its interface a phase field 2ε wide for ε = 2h, a volume fraction or a conservative level set: the pressure jump and the spurious currents, MAC2 | Laplace's law | the phase field's pressure jump within 2.71%, 0.571% and 0.107% of σ/R on 32, 64 and 128 cells, the volume fraction's within 0.781%, 0.189% and 0.0467%, alike with densities 1 and 0.1, both converging at second order; at rest the velocity is rounding, and while the interface settles the flow stirs at up to 3.4e-3 with the phase field and 1.4e-3 with the volume fraction. The level set's within 0.126%, 0.0124% and 0.0032%, at second order or faster, its currents falling fourfold per refinement but not vanishing (3.0e-7 by t = 2 on 128 cells) |
| [Capillary wave](examples/capillary_wave/) | a small wave on the interface between two fluids of the same density and viscosity (Laplace number 3000), from rest to τ = ω₀t = 25: its amplitude, MAC2 | Prosperetti (1981), as Denner (2016) gives it | with ε = 2h the amplitude within 0.32, 0.17, 0.053 and 0.0072 a₀ of Prosperetti's on 32, 64, 128 and 256 cells, its half-period 9.9%, 4.8% and 1.3% longer than Prosperetti's on 32, 64 and 128 cells; the error is mostly the interface's width, which must be at least two cells, and the mobility must not fall with it as ε² |
| [Rising bubble](examples/rising_bubble/) | Hysing et al.'s (2009) two rising bubbles, density ratios 10 and 1000, from rest to t = 3, with a phase field, a volume fraction and a conservative level set: circularity, centre of mass and rise velocity, MAC2 | the FEATFLOW groups' time series (TP2D, FreeLIFE, MooNMD); Aland & Voigt (2012) | with the phase field, case 1 on 256 × 512 cells within 0.6%, 1.5% and 0.8% of TP2D's least circularity, peak rise velocity and final centre of mass, between them and the groups Aland & Voigt's diffuse interface; case 2, up to t = 2, its first peak 1.2% below TP2D's and its circularity and centre of mass within 0.008 of Aland & Voigt's; after that the groups part, and the second peak of the rise velocity appears only as the interface thins. With a volume fraction, case 1 within 0.13% of TP2D's on 256 × 512 cells and 0.33% on 64 × 128; case 2 near TP2D's to t = 3 on every grid, its first peak 0.7% below and its final centre of mass 0.29% above on 256 × 512 cells, with the second peak. With a level set, case 1 within 0.21% of TP2D's on 256 × 512 cells and 2.2% on 64 × 128; case 2 nearing TP2D's more slowly, its first peak 1.1% below and its final centre of mass 0.17% below on 256 × 512 cells |
| [Rayleigh–Taylor instability](examples/rayleigh_taylor/) | a heavier fluid over a lighter one, Atwood number 0.5: the growth rate of a small wave, and the bubble and spike at Re = 3000 to t√(Ag) = 3, MAC2 | the linear theory, Rayleigh's equation solved for the diffuse profile and for a sharp interface | with the interface's width fixed the growth rate within 0.7% of its profile's theory on 64 to 256 cells; with ε = 2h it nears the sharp interface's, 3.2% below it on 256 cells, the gap the diffuse profile's; the bubble's front changes by at most 0.005 between grids, the spike's tip by 0.037 and 0.017 |
| [Interface advection](examples/interface_advection/) | a volume fraction, or a conservative level set, carried by a prescribed flow that brings it back: Rider & Kothe's (1998) single vortex, a disk wound into a spiral and unwound, and Zalesak's (1979) slotted disk turned once round, MAC2 | the shapes at the start | each fluid's volume kept to rounding and c within [0, 1]; the single vortex's interface back within 0.087, 0.019 and 0.0061 of the circle on 64, 128 and 256 cells, at second order once the spiral's arm spans some cells; Zalesak's disk within 1.0 to 1.7 cells of its shape after the turn, at the slot's corners, which one segment per cell cuts. The level set's volume kept to rounding too, its vortex back within 0.147, 0.0457 and 0.0174, 1.7 to 2.8 times the volume fraction's, and Zalesak's disk within 1.5 to 2.6 cells |
| [Dam break](examples/dam_break/) | the collapse of a water column 2¼ inches wide and twice as high in air, a volume fraction or a conservative level set with densities 998.2 and 1.204: the surge front and the residual column's height against time, MAC2 | Martin & Moyce (1952) | on 80 × 40 to 320 × 160 cells the residual column within 0.019 of theirs at every time they give; the front ahead of theirs from Z = 1.22 on, by 0.27 to 0.28 in T at Z = 1.44, where their records' times were normalized, and by 0.11 to 0.21 later, their time origin uncertain by up to 0.23 in T; the grids agree to 0.028 in T and 0.008 in H. The level set's column within 0.019 of theirs too, and its front 0.01 to 0.03 in T ahead of the volume fraction's on 320 × 160 cells |
| [Cylinder in a channel](examples/cylinder_channel/) | Schäfer & Turek's (1996) flow past a cylinder in a channel, the cylinder an immersed body: case 1 (steady, Re = 20), case 2 (periodic, Re = 100) and case 3 (the inflow rising and falling over 0 ≤ t ≤ 8): drag and lift coefficients, the pressure difference across the cylinder, the Strouhal number, MAC2 | FEATFLOW's reference values | on 20, 40 and 80 cells across the cylinder, case 1's drag within 1.39%, 0.47% and 0.12% of theirs, its lift within 1.6% and Δp within 0.54% from 40 cells on; on 80 cells, case 2's Strouhal number within 0.01%, its drag's extremes within 0.3% and its lift's within 2.3%, the lift's error falling about four times as the cells halve, and case 3's largest drag within 0.44% and its time within 0.0008, its largest lift within 3.2% and Δp at t = 8 within 0.6%. FEATFLOW's page for case 3 prints Δp(8) without its sign, which their time series give |
| [Dipole–wall collision](examples/dipole_wall/) | Clercx & Bruneau's (2006) vortex dipole driven against a no-slip wall, the normal collision at Re = 625, 1250, 2500 and 5000 to t = 1: the times and values of the enstrophy's first two maxima, and at Re = 2500 the kinetic energy and the enstrophy at three times, MAC2 | Clercx & Bruneau (2006), as Lam (2018) quotes them | at Re = 625 the maxima at second order, extrapolated within 0.03% of theirs; on 2048² cells at Re = 1250 within 0.3% and 0.14%, at Re = 2500 within 0.8% and 1.0%, and at Re = 5000 2.5% and 3.7% above theirs |
| [The cavity's Hopf bifurcation](examples/cavity_hopf/) | where the lid-driven cavity's steady flow loses its stability to an oscillation, near Re = 8000, from the rate at which the oscillation decays at two Re below it on 256² and 512² cells: the critical Reynolds number and the angular frequency there, MAC2 | King et al. (2026), who quote Auteri, Parolini & Quartapelle (2002) and Bruneau & Saad (2006) | Re_c = 8228 on 256² cells and 8073 on 512², the error falling as at second order; extrapolated, 8020.9, within 0.03% of Auteri et al.'s, and ω_c = 2.827, 0.12% below King et al.'s |
| [Large-eddy simulation of the channel](examples/les_channel/) | fully developed channel flow at Re_τ = 178.12, from the 1/7 power law with eddies that set off the turbulence to t = 200 δ/u_τ, by large-eddy simulation with the Smagorinsky, WALE, Vreman and dynamic Smagorinsky models and without a model on 32 × 48 × 32 cells, and with the dynamic model and without one on 64 × 48 × 64: the bulk and centreline velocities, the walls' shear stress, the mean velocity profile and k⁺, MAC2 in 3D | Moser, Kim & Mansour (1999) | on 32 × 48 × 32 cells WALE, Vreman's model and the dynamic model put U_b 8% to 11% above the DNS's and the peak of k⁺ 26% to 34% above, at its height, without a model U_b is 4.3% below and the peak 9% above, and Smagorinsky's model, whose eddy viscosity does not vanish at the walls, carries 36% of their shear stress; on 64 × 48 × 64 cells U_b is 1.1% below without a model and 7.4% above with the dynamic model, the peak of k⁺ 1.9% below and 19% above |
| [Cubic lid-driven cavity](examples/cubic_cavity/) | the lid-driven cube at Re = 12 000 with Bouffanais, Deville & Leriche's regularized lid, by large-eddy simulation with the dynamic Smagorinsky, WALE and Vreman models and without a model, on 32³ and 48³ cells clustered toward the walls, to t = 600 h/U₀: the time averages of the kinetic energy and of the fluctuations' kinetic energy over the cavity, MAC2 in 3D | Leriche & Gavrilakis's (2000) DNS and Bouffanais, Deville & Leriche's (2007) large-eddy simulations, as the latter give them | over t = 200 to 600 h/U₀, on 48³ cells with the dynamic model the kinetic energy 4.7% below the DNS's and the fluctuations' 8.0% above, where Bouffanais et al.'s simulations put the latter 7.4% to 9.5% above; on 32³ cells the kinetic energy 5.6% to 9.5% below, without a model and with each, the models damping the fluctuations, whose energy comes out 15% above the DNS's without a model and 4.1% to 20% below with one; with the first cells three times as wide, the kinetic energy 21% below on 48³ cells |
| [Non-Newtonian cavity](examples/non_newtonian_cavity/) | Bingham plastics in creeping flow (Bn = 2) and at Re = 1000 (Bn = 10): centreline profiles; power-law fluids at Re = 100 and 500 (n = 0.5 to 1.5): the primary vortex | Syrakos, Georgiou & Alexandrou (2013, 2014); Neofytou (2005); Li et al. (2014) | at Re = 1000 on 256², the centreline within 6.4e-4 of Syrakos et al.'s 2048² solution, closer than their own 512² one; in creeping flow within 9.7e-4 of theirs on 256²; the power-law vortex centres within 0.0065 of Neofytou's and 0.0039 of Li et al.'s, about as far as those two lie apart |

The full studies run from the `examples` environment:

```bash
julia --project=examples -e 'using Pkg; Pkg.instantiate()'           # once
julia --project=examples examples/lid_driven_cavity/botella_re1000.jl
julia --project=examples examples/exact_solutions/convergence.jl              # MAC2 and the DGSEM (about 5 minutes)
julia --project=examples examples/backward_facing_step/gartling_re800.jl 64   # about 20 min
julia --project=examples examples/backward_facing_step/gartling_re800.jl dgsem   # the DGSEM (about half an hour)
julia --project=examples examples/backward_facing_step/gartling_re800.jl erturk  # with an inlet channel (about half an hour)
julia --project=examples examples/differentially_heated_cavity/benchmark.jl   # Ra = 10³ to 10⁶ (about 10 minutes)
julia --project=examples examples/differentially_heated_cavity/benchmark.jl dgsem   # the DGSEM (about 7 minutes)
julia --project=examples examples/rayleigh_benard/onset.jl                    # about 15 minutes
julia --project=examples examples/mixed_convection/iwatsu.jl                  # about half an hour
julia --project=examples examples/tall_cavity/christon.jl                     # 64 × 512 cells (about an hour)
julia --project=examples examples/non_newtonian_cavity/syrakos_re1000.jl      # a Bingham plastic at Re = 1000 (about 4 minutes)
julia --project=examples examples/turbulent_channel/channel.jl                # wall functions at Re_τ ≈ 1000 to 5200 (about 2 minutes)
julia --project=examples examples/turbulent_channel/low_re.jl                 # the models that resolve the sublayer at Re_τ ≈ 180 to 590 (about 10 minutes)
julia --project=examples examples/turbulent_backward_step/driver_seegmiller.jl   # k-ε with wall functions on three grids (about 25 minutes)
julia --project=examples examples/free_shear_flows/spreading.jl               # the mixing layer and the plane jet with four models (about 3 minutes)
julia --project=examples examples/static_drop/static_drop.jl                 # Laplace's law on 32 to 128 cells, a phase field, a volume fraction and a level set (about 5 minutes)
julia --project=examples examples/capillary_wave/capillary_wave.jl           # the wave against Prosperetti's on 32 to 128 cells (about 2 minutes)
julia --project=examples examples/rising_bubble/rising_bubble.jl             # both bubbles against the FEATFLOW groups' data on 64 to 256 cells, a phase field, a volume fraction and a level set (about an hour and a half; downloads the data)
julia --project=examples examples/rayleigh_taylor/rayleigh_taylor.jl         # the growth rate against linear theory and the instability on 64 to 256 cells (about 10 minutes)
julia --project=examples examples/interface_advection/interface_advection.jl   # the single vortex and Zalesak's disk on up to 256² and 400² cells, a volume fraction and a level set (about two minutes)
julia --project=examples examples/dam_break/dam_break.jl                     # Martin & Moyce's collapse on 80 × 40 to 320 × 160 cells, a volume fraction and a level set (about 8 minutes)
julia --project=examples examples/cylinder_channel/cylinder_channel.jl       # Schäfer & Turek's three cases on 20, 40 and 80 cells across the cylinder (about two hours)
julia --project=examples examples/dipole_wall/dipole_wall.jl                 # Clercx & Bruneau's collision at four Re on up to 2048² cells (about 12 hours; 1024 for up to 1024², an hour and a half)
julia --project=examples examples/cavity_hopf/cavity_hopf.jl                 # the Hopf bifurcation from runs on 256² and 512² cells (about 6 hours)
julia --project=examples examples/les_channel/les_channel.jl                 # the channel at Re_τ = 178 on 32 × 48 × 32 cells with no model and four models (about two hours; fine dynamic none for 64 × 48 × 64 cells, about six hours)
julia --project=examples examples/cubic_cavity/cubic_cavity.jl               # the cubic cavity at Re = 12 000 on 32³ cells with the dynamic model (about half an hour; 48 for 48³ cells, about three hours)
julia --project=examples examples/turbulent_tall_cavity/betts_bokhari.jl     # five models at both Rayleigh numbers on 32 × 256 cells (about 70 minutes)
```

[ROADMAP.md](ROADMAP.md) lists the examples to come. A new example is a folder with a `README.md`
and a `test.jl`, which [test/runtests.jl](test/runtests.jl) finds and runs in a module of its own
(a check that runs no tests fails); [examples/common.jl](examples/common.jl) holds what they share:
reading reference-data files, interpolating profiles and fields, extrema, the stream function, the
vorticity and Richardson extrapolation. [examples/dgsem.jl](examples/dgsem.jl) scores DGSEM
solutions from their polynomials: derivatives and integrals along a line, ψ, ω and the pressure
anywhere, and extrema found by zooming in on them.

## Verification

Against the manufactured solution in [src/problems.jl](src/problems.jl) (no-slip on every wall,
exact velocity and pressure known), MAC2 with central convection converges at second order in
velocity and pressure:

| N | 16 | 32 | 64 | 128 |
|---|---|---|---|---|
| max velocity error | 3.49e-2 | 8.86e-3 | 2.23e-3 | 5.58e-4 |
| order | – | 1.98 | 1.99 | 2.00 |
| max pressure error | 2.27e-1 | 5.26e-2 | 1.28e-2 | 3.18e-3 |
| order | – | 2.11 | 2.04 | 2.01 |

With its forcing varying in time, the time schemes keep their orders (N = 16, steps up to each
scheme's default): Euler 1.05, AB2 2.00, RK3 3.04, RK3-CN 2.55. RK3-CN is second order, but on
these steps the third-order part of its error, from RK3, still outweighs the second-order part,
which shows on 32 × 32 cells, whose steps are half as large (2.02). A temporal-convergence study on
the cavity, with the lid ramped up smoothly, confirms each time integrator's formal order in `dt`:
Euler is 1st order, AB2 2nd, RK3 3rd and RK3-CN 2nd. At `dt = 0.004` RK3's velocity error is 150
times smaller than AB2's:

![Temporal order](results/temporal_order.png)

**The pressure in time.** The pressure a (sub)step finds, as the multiplier that makes its velocity
solenoidal, balances its explicit terms, which stand for their mean over it, so it stands for the
pressure's mean over it: a second-order approximation of the pressure at the time the explicit terms
are centred at (halfway through the step for AB2, at 5/6 of it for RK3 and RK3-CN, at its start for
Euler), and only a first-order one at the step's end, whatever the scheme, as Sanderse & Koren
(2012) show for explicit Runge–Kutta methods. So after every step `simulate` leaves in the state the
pressure extrapolated to the step's end from the last two steps' (MAC2's bodies' forces with it),
and starts each step from the scheme's own, which leaves the velocity as it was, bit for bit. With
the forcing varying in time as above, the state's pressure converges at second order with AB2, RK3
and RK3-CN (2.00, 2.01 and 2.01) and at first order with Euler, as its velocity does (1.05);
likewise on MAC4, the DGSEM and stretched cells, and with buoyancy and a variable viscosity or
density (orders 1.96 to 2.06 on the smallest steps, and 1.05 with Euler), and the tests check it
with a phase field too. RK3's pressure stays second order, an order below its velocity; a pressure
solve at the step's end, from the velocity there, would give it the velocity's order (Sanderse &
Koren).

**Fourth order (MAC4).** The manufactured solution above is even or odd about every wall and its
pressure has zero normal derivative there, so a wall treatment that is exact only for such fields
(a reflection ghost, say) would pass it unnoticed. `ManufacturedSolution(generic = true)` has no
symmetry about any wall and a nonzero wall-normal pressure gradient. Against it (steady, Re = 10),
MAC4 converges at fourth order in velocity and pressure:

| N | 16 | 32 | 64 | 128 |
|---|---|---|---|---|
| MAC4 max velocity error | 6.18e-3 | 3.87e-4 | 2.23e-5 | 1.36e-6 |
| order | – | 4.00 | 4.12 | 4.03 |
| MAC4 max pressure error | 6.58e-2 | 3.75e-3 | 2.33e-4 | 1.44e-5 |
| order | – | 4.13 | 4.01 | 4.01 |
| MAC2 max velocity error | 1.19e-1 | 3.07e-2 | 7.70e-3 | 1.93e-3 |

MAC4 on 16 × 16 cells beats MAC2 on 64 × 64, and on 32 × 32 it is five times more accurate than
MAC2 on 128 × 128. The pressure is fourth order because the divergence closure at the walls is: a
third-order one leaves an O(h³) error in the normal velocity of the wall cells, whose viscous
stress shifts the pressure by O(νh³); with one, the pressure order on the default solution fell to
3.2 between N = 64 and 128. The time schemes keep their orders on MAC4 (Euler 1.05, AB2 2.00,
RK3 3.01, RK3-CN 2.03). An independent check: the slowest decay rate of the discrete Stokes
operator, 52.3447 for the unit square (the buckling eigenvalue of a clamped square plate), comes
out as 52.3342 and 52.3439 at N = 16 and 32, against 51.62 and 52.16 with MAC2.

**Spectral elements (DGSEM).** On the unit square `DGSEM(K, p)` has K × K elements, the
velocity of degree p and the pressure of degree p − 1 ([Adding a discretization](#adding-a-discretization)
describes how it is built). Against the generic manufactured solution (steady, Re = 10) its
velocity converges at order p + 1 or a little faster, and its pressure at p + 1 (errors at K = 32,
orders from K = 16):

| p | 2 | 3 | 4 |
|---|---|---|---|
| max velocity error | 1.31e-3 | 1.66e-5 | 2.81e-7 |
| order | 3.28 | 4.45 | 5.43 |
| max pressure error | 6.73e-3 | 1.53e-4 | 2.15e-6 |
| order | 3.01 | 3.98 | 4.98 |

Raising the degree on 4 × 4 elements, the velocity error falls exponentially, from 9.29e-1 at
p = 2 to 2.98e-6 at p = 8, by a factor growing from 5 to 13 per degree. Each operator applied to
the exact velocity converges as its construction implies (K = 8 to 16, p = 2 to 5): convection's
truncation error at about order p (1.91, 2.76, 3.96, 4.83), the interior-penalty Laplacian's at
about p − 1, better at odd p (0.87, 2.29, 2.93, 4.23), and the implicit viscous solve at p + 1
(2.88, 4.23, 4.84, 6.20). The time schemes keep their orders with time-dependent forcing (steps
up to each scheme's default, K = 4, p = 3): Euler 1.06, AB2 2.00, RK3 3.03; RK3-CN is second order
on K = 8 (1.99), while on K = 4 the third-order part of its error still shows (2.36), as on MAC2's
16 × 16 cells. On the cavity at Re = 1000, 8 × 8 elements of degree 7 (64 nodes a side) match
Botella & Peyret as closely as MAC4 on 64 × 64 cells
([examples/lid_driven_cavity/](examples/lid_driven_cavity/)).

**Rectangles (MAC2).** On `[0, Lx] × [0, Ly]` the manufactured solution is stretched to fit:
ψ = A S(x/Lx) S(y/Ly), the pressure likewise, and the forcing with them. On 2:1 rectangles in both
orientations, with square cells (n per unit length) and with cells of aspect ratio 2 (n × n),
MAC2 converges at second order (steady, Re = 10; errors at n = 128, orders from n = 64):

| Domain | Cells | max velocity error | order | max pressure error | order |
|---|---|---|---|---|---|
| 2 × 1 | 256 × 128, square | 7.16e-4 | 2.00 | 1.09e-3 | 1.99 |
| 2 × 1 | 128 × 128, 2:1 | 7.27e-4 | 2.00 | 1.63e-3 | 2.00 |
| 1 × 2 | 128 × 256, square | 7.10e-4 | 2.00 | 1.11e-3 | 1.99 |
| 1 × 2 | 128 × 128, 1:2 | 7.27e-4 | 2.00 | 1.63e-3 | 2.00 |

The generic solution converges at the same rates (orders 1.99–2.00). An independent check: the
slowest Stokes decay rate of the 2:1 rectangle, 38.7228 by the Rayleigh–Ritz method (which gives
52.3447 for the unit square), comes out as 38.2248 and 38.5005 on 32 × 16 and 48 × 24 cells and as
38.5929 on 32 × 32, converging at second order. With the walls at rest, exchanging x and y maps
every operator, and whole runs, on `Lx × Ly` to their transposes on `Ly × Lx`, to rounding. On
square grids the generalized kernels repeat the earlier arithmetic bit for bit, so every result
above is unchanged.

On a 2:1 rectangle the steady manufactured flows are stable only at moderate Re: the default one
loses linear stability at Re ≈ 40 in either orientation and the generic one at Re ≈ 17 on 2 × 1
(≈ 19 on 1 × 2), while on the unit square both are stable up to Re = 400 at least. Above the threshold a steady run can settle on another steady
state, with its residual below `tol` and no warning: the generic solution at Re = 20 ends with a
velocity error of 2.5 on 32 × 16 cells, against 0.22 at Re = 10. (The default solution's
symmetric start keeps the unstable mode at rounding level for a while, so unperturbed runs of it
often settle on it up to about Re = 70 anyway.) Hence Re = 10 here.

**Rectangles (DGSEM).** On the same rectangles, with K square elements along the short side and
with K × K elements of aspect ratio 2, the DGSEM converges at order p + 1 or faster (steady generic
solution, Re = 10; max velocity errors at K = 16, orders from K = 8 in brackets):

| Domain | Elements | p = 2 | p = 3 | p = 4 |
|---|---|---|---|---|
| 2 × 1 | 32 × 16, square | 1.02e-2 (3.09) | 2.42e-4 (4.78) | 8.20e-6 (5.00) |
| 2 × 1 | 16 × 16, 2:1 | 1.02e-2 (3.25) | 4.34e-4 (4.20) | 1.03e-5 (6.44) |
| 1 × 2 | 16 × 32, square | 1.01e-2 (3.09) | 2.36e-4 (4.76) | 7.99e-6 (5.01) |
| 1 × 2 | 16 × 16, 1:2 | 1.01e-2 (3.22) | 5.18e-4 (4.01) | 1.29e-5 (6.24) |

The pressure converges at about p + 1 too (orders 2.93–4.06 at p = 2, 3.73–4.25 at p = 3,
4.79–5.05 at p = 4). Runs on 2 × 1 and on 1 × 2 with x and y exchanged are each other's transposes
to rounding under every time scheme. The slowest Stokes decay rate converges to the Rayleigh–Ritz
value with p: on 2 × 1 with 4 × 2 elements its error falls from 1.31e-1 at p = 3 to 7.14e-7 at
p = 7 (with 2 × 2 elements, from 3.22 to 1.01e-5), and on 1 × 2 the errors are the same. On the
unit square the generalized operators repeat the earlier arithmetic bit for bit, so the DGSEM's
results above are unchanged.

**Boundary conditions (MAC2).** Each kind of side is verified on its own by a manufactured flow
that is periodic in the other direction, so that no corner interferes. Its stream function is
ψ = U0 y + A cos t X(x) Y(y), with factors chosen for the sides: zero on a wall, without first
and second derivatives at an outflow. The forcing makes it exact
([test/test_boundary_conditions.jl](test/test_boundary_conditions.jl)). With central convection
and RK3-CN, from n = 16 to 64:

| Sides | velocity orders | pressure orders |
|---|---|---|
| an inflow and an outflow, periodic across | 2.03, 2.00 | 1.68, 1.81 (1.88 from n = 64 to 128) |
| a moving no-slip wall and a free-slip wall, periodic across | 1.97, 2.00 | 1.83, 1.92 |

Exchanging x and y gives the same errors to rounding. The tests also check MAC2's operators
directly:

- Its direct pressure and viscous solves invert their operators to rounding under ten combinations
  of sides.
- The projection leaves no divergence. On a grid closed all round, only the net inflow is left,
  spread uniformly.
- On a periodic grid, every operator commutes with translations.
- Under every combination of sides, every operator commutes with the exchange of x and y.
- A time step allocates nothing.

The seven flows with exact solutions in [examples/exact_solutions/](examples/exact_solutions/)
converge at second order in velocity. They converge at second order in pressure too, except within
a few cells of the corners where an inflow meets another side. There the ghost cells leave an
O(h²) jump in the velocity, which makes the pressure first order. The example's README explains
this, and why TVD limiters lose an order next to an inflow. With the cavity's walls, the
generalized kernels repeat the earlier arithmetic, so every result above is unchanged bit for
bit.

**Boundary conditions (DGSEM).** The same manufactured flows, at p = 3 with RK3-CN in steps of
2.5e-4, from K = 4 to 16 elements a side:

| Sides | velocity orders | pressure orders |
|---|---|---|
| an inflow and an outflow, periodic across | 4.55, 4.97 | 3.44, 3.83 |
| a moving no-slip wall and a free-slip wall, periodic across | 4.40, 4.78 | 4.36, 3.87 |

Exchanging x and y gives the same errors to rounding. The tests check the DGSEM's operators as
they check MAC2's, under the same ten combinations of sides: the viscous solve inverts its
operator, the projection leaves no divergence (on a mesh closed all round, only the net inflow,
spread uniformly), every operator commutes with translations on a periodic mesh and with the
exchange of x and y under every combination, and a time step allocates nothing. Its 1D operators
stay adjoint and exact with every kind of end. The seven flows with exact solutions converge at
order p + 1 in velocity and about p in pressure, both Poiseuille flows to rounding, with no
corner singularity: an inflow enters through the fluxes, without MAC2's slip
([examples/exact_solutions/](examples/exact_solutions/)). With the cavity's walls the operators
repeat the earlier arithmetic bit for bit, so the DGSEM's results above are unchanged.

**Transported scalars (MAC2).** `manufactured_scalar(pb; diffusivity, sides)` builds a smooth
scalar with no symmetry about any side, carried by a flow whose velocity is exact; its source
makes it exact, and its data on each side are its own (value or outward derivative). From the
exact scalar at t = 0 to t = 0.25 with RK3-CN and κ = 0.02, MAC2 converges at second order through
every kind of side (errors at N = 128, orders from N = 64):

| Flow | Scalar's sides | central | order | van Leer | order |
|---|---|---|---|---|---|
| generic manufactured solution | Dirichlet | 6.08e-4 | 2.00 | 4.44e-4 | 2.36 |
| generic manufactured solution | Neumann on three | 7.97e-4 | 2.00 | 5.77e-4 | 2.10 |
| Poiseuille, inflow and outflow (256 × 128) | Dirichlet in, Neumann out, one of each on the walls | 1.42e-4 | 1.96 | 1.42e-4 | 1.96 |
| Taylor–Green, periodic | periodic | 1.02e-4 | 2.00 | 2.41e-4 | 2.32 |
| Couette, periodic across | Neumann and Dirichlet walls | 3.32e-4 | 2.00 | 2.30e-4 | 2.21 |

The limiters stay second order up to every side, because their far neighbours there are the
ghost cells, which carry the side's condition; the velocity's limiters fall back to upwind next to
a closed side, for want of such a value. With a source varying in time, the time schemes keep their
orders on the scalar (N = 16): Euler 1.05, AB2 2.00, RK3 3.11, RK3-CN 2.00. A front between 0 and
1 carried around the cavity without diffusion stays within [0, 1] to 6e-14 with every limiter and
with upwinding (N = 64, t = 1), where central differences overshoot to −0.41 and 1.8. The tests
also check MAC2's scalar operators directly. The ghosts reproduce linear fields under every
combination of Dirichlet and Neumann sides, and quadratic ones next to Neumann sides. Under all 25
combinations of Dirichlet, Neumann and periodic sides, the fluxes of a solenoidal flow cancel
between cells and carry each side's own value through it, and the implicit diffusion solve
inverts I − c∇² to rounding.

**Buoyancy (MAC2).** `manufactured_buoyancy(pb; diffusivity, sides)` couples such a scalar to the
flow: the scalar pushes it through an oblique buoyancy (β = 2, g = (0.6, −0.8), so that both
velocity components feel it), and the flow's forcing takes away the push of the exact scalar, so
that the exact pair solves the coupled equations. From the exact solution at t = 0 to t = 0.25 with
RK3-CN and κ = 0.02, MAC2 converges at second order in both through every kind of side (errors at
N = 128, orders from N = 64):

| Flow | Scalar's sides | velocity | order | scalar | order |
|---|---|---|---|---|---|
| generic manufactured solution | Dirichlet on two, Neumann on two | 1.95e-3 | 1.99 | 8.05e-4 | 2.00 |
| Poiseuille, inflow and outflow (256 × 128) | Dirichlet in, Neumann out, one of each on the walls | 6.26e-5 | 2.00 | 1.42e-4 | 1.96 |
| Taylor–Green, periodic | periodic | 5.83e-5 | 2.00 | 1.01e-4 | 2.00 |
| Couette, periodic across | Neumann and Dirichlet walls | 3.10e-5 | 2.00 | 3.33e-4 | 2.00 |

At a steady state on the manufactured solution's walls, the pressure converges at second order too
(orders 2.00, 2.03 and 2.01 for the velocity, pressure and scalar from N = 32 to 64), and with a
source varying in time the time schemes keep their orders on the coupled solution (N = 16,
velocity and scalar): Euler 1.05 and 1.05, AB2 2.00 and 2.00, RK3 3.03 and 3.11, RK3-CN 2.44 and
2.00 (its velocity 2.06 on 32 × 32 cells, as above). The force at a face, the mean of the two cells
either side, is exact for a linear scalar, so a layer heated from below stays at rest in its
conduction state: the buoyancy is a gradient there, which the pressure takes up to within 1e-10. The
examples validate the coupling against published benchmarks of natural and mixed convection.

**Transported scalars (DGSEM).** The same manufactured scalars, with κ = 0.02, at steady states
with RK3-CN at p = 3, from K = 4 to 8 elements a side (errors at K = 8):

| Flow | Scalar's sides | scalar | order |
|---|---|---|---|
| manufactured solution | Dirichlet | 2.47e-3 | 4.21 |
| manufactured solution | Neumann on three | 2.96e-3 | 3.96 |
| Poiseuille, inflow and outflow (2K × K) | Dirichlet in, Neumann out, Dirichlet walls | 2.71e-4 | 4.04 |
| Couette, periodic across | Neumann and Dirichlet walls | 1.77e-4 | 4.07 |

On the manufactured solution the DGSEM's steady velocity is not exact (9.60e-3 at K = 8), and the
scalar's error follows it; it computes Poiseuille's and Couette's flows to rounding. With a source
varying in time, the time schemes keep their orders on the scalar (4 × 4 elements, 8 × 8 for
RK3-CN): Euler 1.05, AB2 2.00, RK3 3.04, RK3-CN 2.02. The tests also check the DGSEM's scalar
operators directly, under every kind of side. The Laplacian is exact on linear fields, and on a
quadratic one with Neumann data, and the implicit diffusion solve inverts I − c∇² to rounding. The
velocity that carries the scalars is continuous across the faces it crosses and, once projected,
divergence-free at every node (on a mesh closed all round, its divergence is the net inflow,
spread uniformly). Convection keeps a uniform scalar uniform whatever the velocity, carries a
linear field exactly in a uniform flow, and conserves the scalar but for what crosses the sides. A
passive scalar leaves the flow unchanged bit for bit, a time step allocates nothing, and runs with
x and y exchanged are each other's transposes to rounding.

**Buoyancy (DGSEM).** The same coupled manufactured solutions at p = 3, at steady states, from
K = 4 to 8 elements a side (errors at K = 8):

| Flow | Scalar's sides | velocity | order | scalar | order |
|---|---|---|---|---|---|
| manufactured solution | Dirichlet on two, Neumann on two | 9.75e-3 | 3.93 | 2.53e-3 | 3.98 |
| Poiseuille, inflow and outflow (2K × K) | Dirichlet in, Neumann out, Dirichlet walls | 1.34e-6 | 5.96 | 2.71e-4 | 4.04 |
| Couette, periodic across | Neumann and Dirichlet walls | 1.27e-6 | 5.85 | 1.77e-4 | 4.07 |

On the manufactured solution the pressure converges at 3.53 (1.14e-2 at K = 8). On Poiseuille's and
Couette's flows the velocity's error is the scalar's, carried by the buoyancy. With a source varying
in time the time schemes keep their orders on the coupled solution (velocity and scalar): Euler 1.06
and 1.05, AB2 2.00 and 2.00, RK3 3.05 and 3.04, RK3-CN 1.99 and 2.02. The force is exact at the
nodes, where the scalar is, and the pressure, of degree p − 1, takes up the conduction state's
buoyancy exactly, so a layer heated from below stays at rest in it to 3e-16. `wall_gradient` is
exact for a linear scalar on each kind of wall, and its integral over the sides is what the
Laplacian takes from the scalar. The examples validate the DGSEM's coupling on MAC2's benchmarks.

**Variable viscosity (MAC2).** `manufactured_viscosity(pb; viscosity)` puts a problem with an exact
solution in a fluid of variable viscosity and keeps the solution exact: its forcing gains the
divergence of the extra stress 2(ν_m − ν)S(u) along the solution, ν_m being the model's viscosity
and ν the problem's. By default ν_m = ν(1 + 0.5 sin(2πx/Lx + 0.3) cos(2πy/Ly + 0.7)), which varies
by ±50% and is symmetric about no side. A Carreau fluid (ν₀ = 2ν, ν∞ = 0.2ν, n = 0.5, λ the flow's
time scale) is the other model here; its viscosity falls tenfold with the rate of strain. The runs
go from the exact solution at t = 0 to t = 0.25 with RK3-CN; the flows that change in time take
steps of 5 × 10⁻⁴, so that the spatial error dominates. MAC2 converges at second order in velocity
through every kind of side (errors at N = 128, orders from N = 64):

| Flow | Sides | ν(x, y) | order | Carreau | order |
|---|---|---|---|---|---|
| generic manufactured solution | walls | 1.74e-3 | 1.99 | 1.96e-3 | 2.03 |
| the same on 2 × 1 (256 × 128) | walls | 3.29e-3 | 2.01 | 3.44e-3 | 2.01 |
| Poiseuille (256 × 128) | inflow, outflow, walls | 6.01e-5 | 1.98 | 5.91e-5 | 1.95 |
| Kovasznay (192 × 256) | inflow on every side | 4.01e-4 | 1.91 | 4.06e-4 | 1.92 |
| Couette | walls, periodic across | 8.20e-6 | 2.00 | 8.10e-6 | 2.00 |
| Taylor–Green | periodic | 1.57e-6 | 2.00 | 3.05e-6 | 3.23 |
| Taylor–Green | free-slip walls | 8.89e-7 | 1.99 | 5.63e-7 | 2.00 |
| Stokes' second problem | an oscillating wall, free-slip, periodic across | 4.68e-4 | 1.96 | 4.64e-4 | 1.95 |

Kovasznay's order is that of its constant viscosity (1.90), and the periodic Taylor–Green vortex
in the Carreau fluid converges faster than second order on these grids. The pressure converges at
second order too (orders 1.91 to 2.01 from N = 64), except where an inflow meets another side. As
with a constant viscosity, it is first order there (0.98 to 1.05), and second order a quarter of
the shorter side away from every corner (1.88 to 2.00). Couette's and Stokes' flows shear along a
single direction, so the Carreau fluid's viscosity varies only across them and their pressure
stays zero to rounding. Couette's needs the small step: at the default one, which shrinks with the
cells, its pressure's order falls to 1.12 from N = 64 to 128. At a steady state on the
manufactured solution's walls, the pressure converges at second order with both viscosities
(orders 2.05 from N = 32 to 64). With a viscosity that varies in time as well, the time schemes
keep their orders (N = 16): Euler 1.05, AB2 2.00, RK3 3.04, RK3-CN 2.30 (2.05 on 32 × 32 cells, as
above).

The tests also check MAC2's stress directly. Where ν is constant, it equals ν∇²u on a projected
velocity to rounding, at every unknown face but those on an outflow, under the ten combinations of
sides. A simple shear has the same viscosity everywhere whatever the fluid, at every cell and node,
walls and corners included, and stays exact. A constant model reaches the Newtonian steady state,
and a step allocates nothing.

**Variable viscosity (DGSEM).** The DGSEM takes the velocity's gradients with central fluxes
between elements and the sides' data at Dirichlet ends (BR1), the model's viscosity and the
stresses at its nodes, and their divergence with central fluxes again, adding a penalty on the
jumps whose coefficient, in each direction, is the mean of ν either side. Where ν is constant the
stress is the DGSEM's interior-penalty Laplacian times ν, plus ν∇(∇·u). The same runs at p = 3,
from K = 4 to 16 elements a side (errors at K = 16, orders from K = 8):

| Flow | Sides | ν(x, y) | order | Carreau | order |
|---|---|---|---|---|---|
| generic manufactured solution | walls | 3.67e-3 | 4.44 | 3.84e-3 | 4.23 |
| the same on 2 × 1 (32 × 16) | walls | 2.10e-3 | 4.54 | 2.86e-3 | 4.41 |
| Poiseuille (32 × 16) | inflow, outflow, walls | 1.72e-6 | 4.74 | 1.86e-6 | 5.07 |
| Kovasznay (24 × 32) | inflow on every side | 5.00e-5 | 4.20 | 2.11e-4 | 3.21 |
| Couette | walls, periodic across | 6.64e-7 | 4.89 | 6.29e-8 | 4.91 |
| Taylor–Green | periodic | 4.64e-4 | 4.01 | 5.20e-4 | 3.94 |
| Taylor–Green | free-slip walls | 5.05e-5 | 4.34 | 4.69e-5 | 4.52 |
| Stokes' second problem | an oscillating wall, free-slip, periodic across | 2.10e-5 | 4.53 | 7.70e-5 | 3.54 |

The Carreau fluid's Kovasznay flow and Stokes layer, whose viscosity falls furthest, are not yet in
their asymptotic range at K = 16: the first converges at 4.33 from K = 16 to 24, and at 5.12 from
K = 8 to 16 with p = 4; the second at 3.86 from K = 16 to 32, and a quarter of the step leaves
its errors unchanged.
The pressure converges at orders 2.46 to 6.58 from K = 8, about p as with a constant viscosity. With
a viscosity that varies in time as well, the time schemes keep their orders in velocity and
pressure (4 × 4 elements, 8 × 8 for RK3-CN): Euler 1.05 and 1.05, AB2 2.00 and 2.01, RK3 3.01 and
2.00, RK3-CN 2.01 and 2.00.

The tests also check the DGSEM's stress directly. Where ν is constant it equals ν times the viscous
term on a shear to rounding. With ν varying by ±50% it is symmetric in the nodes' weights, but next
to an outflow or a free-slip wall, and negative under every kind of side, and its eigenvalues
against RK3-CN's implicit part lie between 0.30 and 1.63, within (0, 2), where the split is stable.
The Carreau fluid's runs with x and y exchanged give the same errors to rounding, and a step
allocates nothing.

**Variable density (MAC2).** `manufactured_density(pb; density, transient)` puts a problem with an
exact solution in a fluid of variable density and keeps the solution exact: its force f becomes
f/ρ + (1 − 1/ρ) Du/Dt, Du/Dt being the acceleration of the exact solution. By default
ρ = 1 + 0.5 sin(2πx/Lx + 0.5 + ωt) cos(2πy/Ly + 0.9), which varies threefold and is symmetric about
no side, at rest (ω = 0) or, with `transient`, travelling along x (ω = 1). The runs are those of
the variable viscosity, and MAC2 converges at second order in velocity through every kind of side
(errors at N = 128, orders from N = 64):

| Flow | Sides | ρ(x, y) | order | ρ(x, y, t) | order |
|---|---|---|---|---|---|
| generic manufactured solution | walls | 2.97e-3 | 2.00 | 3.10e-3 | 2.00 |
| the same on 2 × 1 (256 × 128) | walls | 4.48e-3 | 2.00 | 4.69e-3 | 2.00 |
| Poiseuille (256 × 128) | inflow, outflow, walls | 5.95e-5 | 1.96 | 5.97e-5 | 1.96 |
| Kovasznay (192 × 256) | inflow on every side | 3.97e-4 | 1.91 | 3.96e-4 | 1.91 |
| Couette | walls, periodic across | 1.05e-5 | 2.00 | 1.05e-5 | 2.00 |
| Taylor–Green | periodic | 5.15e-5 | 2.00 | 5.18e-5 | 2.00 |
| Taylor–Green | free-slip walls | 3.00e-5 | 2.00 | 3.08e-5 | 2.00 |
| Stokes' second problem | an oscillating wall, free-slip, periodic across | 4.67e-4 | 1.96 | 4.67e-4 | 1.96 |

Kovasznay's order is that of its constant density (1.90). The pressure converges at second order
too (orders 1.94 to 2.01 from N = 64), except where an inflow meets another side, where it is first
order as with a constant density (Poiseuille 1.03, Kovasznay 0.96). Carried by the flow as a
manufactured scalar without diffusion, the density converges at second order along with the velocity
and pressure (orders 1.94, 2.00 and 2.00 from N = 64, on the walls). At a steady state on the walls,
the pressure converges at second order too (2.04 from N = 32 to 64). In time, with the density
travelling (N = 16), Euler is first order (1.06) and AB2 second (2.00). RK3 and RK3-CN fall toward
second order, the order of the pressure term's split: from 2.77 and 2.94 on the largest steps to
2.05 and 2.51 on the smallest. With the density carried by the flow they reach 2.77 and 2.96 in
velocity, and 3.00 and 2.89 in density.

The tests also check the projection and flows that a density cannot disturb. The first projection
of a run, settled, is the projection with the coefficient 1/ρ under the ten combinations of sides.
A uniform density repeats the constant density's flow at ν/ρ, its pressure ρ times as large. A
fluid stratified in height stays at rest under gravity to rounding with every scheme, its pressure
balancing its weight from the first step. A simple shear is exact for any density, and a step
allocates nothing. With a viscosity
that varies too, a Carreau fluid or a steady ν(x, y) each varying tenfold, and ρ from 0.5 to 1.5,
RK3-CN at its default step on 64 × 64 cells comes within 0.3% of RK3's velocity error.

**Variable density (DGSEM).** The DGSEM takes the density at its velocity nodes, where the scalars
are, and splits the pressure term as MAC2 does; its run's first projection is settled by repeating
it, each time with the pressure gradient of the last. The same runs at p = 3 in steps of 5 × 10⁻⁴,
from K = 4 to 16 elements a side (errors at K = 16, orders from K = 8):

| Flow | Sides | ρ(x, y) | order | ρ(x, y, t) | order |
|---|---|---|---|---|---|
| generic manufactured solution | walls | 3.37e-3 | 4.93 | 3.16e-3 | 5.01 |
| the same on 2 × 1 (32 × 16) | walls | 1.76e-3 | 5.29 | 1.62e-3 | 5.36 |
| Poiseuille (32 × 16) | inflow, outflow, walls | 8.55e-15 | | 4.65e-9 | |
| Kovasznay (24 × 32) | inflow on every side | 5.16e-5 | 4.29 | 5.19e-5 | 4.29 |
| Couette | walls, periodic across | 5.33e-8 | 4.98 | 5.34e-8 | 4.97 |
| Taylor–Green | periodic | 7.15e-4 | 3.80 | 7.20e-4 | 3.80 |
| Taylor–Green | free-slip walls | 8.35e-5 | 4.02 | 8.43e-5 | 4.00 |
| Stokes' second problem | an oscillating wall, free-slip, periodic across | 8.37e-6 | 4.79 | 8.37e-6 | 4.79 |

Poiseuille's flow is exact in space: with the density at rest the error is rounding, and with it
travelling the error from time alone. The pressure converges at orders 4.24 to 7.26 from K = 8, but
for Kovasznay's 2.76, and Couette's and Stokes' reach the error from time at K = 16 (1e-8 and 1e-6).
Carried by the flow, the density converges at 2.86, the order of the DGSEM's upwind convection of a
scalar without diffusion, along with the velocity and pressure at 4.98 and 5.85 (on the walls). In
time, with the density travelling (4 × 4 elements, 8 × 8 for RK3-CN), the velocity and pressure
converge at Euler 1.06 and 1.05, AB2 2.00 and 2.00, RK3 2.02 and 2.02 and RK3-CN 1.94 and 1.98,
second order being the split's; with the density carried by the flow RK3-CN gives 1.93, 1.99 and
2.83 in density. The tests also check that the settled projection is the one with the coefficient
1/ρ under the ten combinations of sides, after fewer than 62 repetitions, and that a step allocates
nothing. With a Carreau fluid or a steady ν(x, y) and ρ from 0.5 to 1.5, RK3-CN at its default step
on 16 × 16 elements comes within 0.1% of RK3's velocity error.

**Turbulence (MAC2).** `manufactured_turbulence(pb; model)` follows Eça and co-workers' manufactured
solutions for eddy-viscosity models. It adds smooth positive fields k and ε to a problem with an
exact solution, by default the generic manufactured solution on the walls at Re = 100, and sources
that balance their equations along it. The momentum's force loses ∇·[2ν_t S(u)], so the exact
velocity, pressure, k and ε solve the k-ε equations. k and ε take their exact values on the sides,
without wall functions. By default ν_t is about as large as ν and the production an eighth of ε, on
average over the domain. Production near ε would not do: with the sources fixed, the equilibrium of
the k-ε equations at a production rε is a saddle for 0.54 < r < 2.46, the growth of k-ε turbulence
in homogeneous shear, and the discrete solution leaves the exact one (at 0.42 ε/k at r = 1). The
runs therefore go from the exact state to t = 0.5 rather than to a steady state. With RK3-CN at its
default step and k and ε convected by van Leer's limiter, MAC2 converges at second order in all
four (k₀ = 3.06 and ε₀ = 84.0 set the fields' scales; [studies/kepsilon_mms.jl](studies/kepsilon_mms.jl)):

| N | velocity | order | pressure | order | k | order | ε | order |
|---|---|---|---|---|---|---|---|---|
| 16 | 1.228e-1 | | 1.505 | | 6.781e-2 | | 1.264 | |
| 32 | 2.900e-2 | 2.08 | 3.666e-1 | 2.04 | 1.350e-2 | 2.33 | 3.537e-1 | 1.84 |
| 64 | 7.420e-3 | 1.97 | 9.137e-2 | 2.00 | 3.271e-3 | 2.05 | 9.541e-2 | 1.89 |
| 128 | 1.860e-3 | 2.00 | 2.286e-2 | 2.00 | 7.074e-4 | 2.21 | 2.192e-2 | 2.12 |

k and ε lag the flow by a step and are first order in time. The manufactured solution is steady,
though, and their update keeps the discrete steady state whatever the step, so their time error is
only that of the small drift from the exact state toward it, and the spatial error dominates at
every N. With the fluid at rest and the fields uniform, the model is the decay of homogeneous
turbulence, whose exact solution is k = k₀(1 + t/τ)^(−n) with n = 1/(C2 − 1): k and ε follow it at
first order in time (k 0.94 and 0.97 from dt = 0.05 to 0.0125, ε 1.01 and 1.005). The tests also
check the wall functions, which give the log law's shear stress above the viscous sublayer and the
viscous one below it, continuously, and make the production in a wall cell equal to its ε in
equilibrium. They check MAC2's viscosity at the cells, nodes and walls, the corners' ghosts, the
cells next to two walls taking the larger production and ε, and that a step allocates nothing.

With a low-Reynolds-number model, `manufactured_turbulence(; model = ChienKEpsilon())` takes a
channel, by default Poiseuille flow on the unit square at Re = 100, whose k and ε̃ vanish on the
walls as sin²(πy), as k does in a flow (each with a cosine along x). The sources then balance the
model's damping functions and near-wall terms too, Chien's y⁺ taking u_τ from the exact velocity.
MAC2 converges at second order in all four on uniform grids and on grids clustered at the walls
(`ClusteredSpacing(1.5)` along y), from the exact state to t = 0.5 (k₀ = 0.221, ε₀ = 0.44):

| Model, grid | N | velocity | order | pressure | order | k | order | ε̃ | order |
|---|---|---|---|---|---|---|---|---|---|
| Launder–Sharma, uniform | 16 | 2.957e-3 | | 7.675e-5 | | 2.055e-3 | | 2.432e-3 | |
| | 32 | 8.659e-4 | 1.77 | 2.096e-5 | 1.87 | 5.552e-4 | 1.89 | 4.898e-4 | 2.31 |
| | 64 | 2.305e-4 | 1.91 | 5.165e-6 | 2.02 | 1.466e-4 | 1.92 | 1.262e-4 | 1.96 |
| | 128 | 5.934e-5 | 1.96 | 1.270e-6 | 2.02 | 3.726e-5 | 1.98 | 3.386e-5 | 1.90 |
| Launder–Sharma, clustered | 16 | 1.015e-3 | | 8.071e-5 | | 2.471e-3 | | 3.083e-3 | |
| | 32 | 2.900e-4 | 1.81 | 2.487e-5 | 1.70 | 6.961e-4 | 1.83 | 7.516e-4 | 2.04 |
| | 64 | 7.461e-5 | 1.96 | 6.411e-6 | 1.96 | 1.869e-4 | 1.90 | 1.952e-4 | 1.95 |
| | 128 | 1.874e-5 | 1.99 | 1.603e-6 | 2.00 | 4.756e-5 | 1.97 | 5.144e-5 | 1.92 |
| Chien, uniform | 16 | 2.942e-3 | | 2.287e-5 | | 2.030e-3 | | 1.960e-3 | |
| | 32 | 8.637e-4 | 1.77 | 5.998e-6 | 1.93 | 5.391e-4 | 1.91 | 4.698e-4 | 2.06 |
| | 64 | 2.302e-4 | 1.91 | 1.501e-6 | 2.00 | 1.416e-4 | 1.93 | 1.210e-4 | 1.96 |
| | 128 | 5.930e-5 | 1.96 | 3.775e-7 | 1.99 | 3.600e-5 | 1.98 | 3.262e-5 | 1.89 |
| Chien, clustered | 16 | 7.409e-4 | | 2.075e-5 | | 2.346e-3 | | 2.512e-3 | |
| | 32 | 2.064e-4 | 1.84 | 6.072e-6 | 1.77 | 6.570e-4 | 1.84 | 6.813e-4 | 1.88 |
| | 64 | 5.297e-5 | 1.96 | 1.598e-6 | 1.93 | 1.750e-4 | 1.91 | 1.770e-4 | 1.94 |
| | 128 | 1.332e-5 | 1.99 | 4.069e-7 | 1.97 | 4.451e-5 | 1.98 | 4.686e-5 | 1.92 |

That takes ghosts beyond the walls exact for the y² at which k and ε̃ vanish there: the mirror
image would make the diffusive flux through the wall 2νk/Δy instead of zero, an error of order one
in the cells next to the wall, and the first cells' k would settle at about 60% of its value. It
takes Chien's u_τ from the parabola through the three cells nearest the wall too, as a fit through
the wall's own value is only first order. The tests also check the damping functions, the fields'
default conditions, the ghosts at a wall, the implicit diffusion across y against the explicit
differences, Chien's y⁺ in a laminar channel, the models laminarizing in a cavity at Re = 100, and
steps that allocate nothing.

With the k-ω models or Spalart–Allmaras, `manufactured_turbulence(; model = KOmegaSST())` takes the
generic manufactured flow at Re = 100, with smooth positive fields that take their exact values on
the walls (the k-ω models without the wall treatment) and a manufactured wall distance, 0.05 to 0.45
of the side, which SST's blending functions and Spalart–Allmaras's terms read. The k-ω models'
ν_t is about ν (k₀ = 3.06, ω₀ = 306), and Spalart–Allmaras's ν̃₀ = 3ν is TMR's free-stream value,
where its near-wall functions have not vanished. MAC2 converges at second order from the exact
state to t = 0.5 ([studies/komega_sa_mms.jl](studies/komega_sa_mms.jl)):

| Model | N | velocity | order | pressure | order | k or ν̃ | order | ω | order |
|---|---|---|---|---|---|---|---|---|---|
| k-ω | 16 | 1.286e-1 | | 1.523 | | 5.641e-2 | | 5.345 | |
| | 32 | 2.932e-2 | 2.13 | 3.655e-1 | 2.06 | 1.180e-2 | 2.26 | 1.604 | 1.74 |
| | 64 | 7.481e-3 | 1.97 | 9.078e-2 | 2.01 | 2.875e-3 | 2.04 | 3.874e-1 | 2.05 |
| | 128 | 1.873e-3 | 2.00 | 2.272e-2 | 2.00 | 6.507e-4 | 2.14 | 8.075e-2 | 2.26 |
| SST | 16 | 1.283e-1 | | 1.527 | | 4.948e-2 | | 4.879 | |
| | 32 | 2.931e-2 | 2.13 | 3.674e-1 | 2.06 | 1.165e-2 | 2.09 | 1.473 | 1.73 |
| | 64 | 7.474e-3 | 1.97 | 9.130e-2 | 2.01 | 2.719e-3 | 2.10 | 3.497e-1 | 2.07 |
| | 128 | 1.870e-3 | 2.00 | 2.285e-2 | 2.00 | 5.894e-4 | 2.21 | 7.367e-2 | 2.25 |
| Spalart–Allmaras | 16 | 2.757e-1 | | 7.454e-1 | | 4.229e-2 | | | |
| | 32 | 9.163e-2 | 1.59 | 4.060e-1 | 0.88 | 8.349e-3 | 2.34 | | |
| | 64 | 2.358e-2 | 1.96 | 1.144e-1 | 1.83 | 1.921e-3 | 2.12 | | |
| | 128 | 5.883e-3 | 2.00 | 2.869e-2 | 2.00 | 4.638e-4 | 2.05 | | |

The tests also check the models' constants, eddy viscosities and blending functions, the fields'
default conditions, the wall distances to the sides and to solid blocks, ω's sublayer value in the
cells next to the walls, and steps that allocate nothing.

With `buoyancy`, `manufactured_turbulence(; model, buoyancy = Buoyancy(...))` adds a manufactured
scalar c that pushes the flow and diffuses with κ + ν_t/σ_t (the keywords `diffusivity = 0.01` and
`turbulent_prandtl = 0.9`), and its sources balance the buoyancy's production of k, ν_t B, and its
share in ε's or ω's equation, from the exact velocity and c. Every model then takes the channel,
Poiseuille flow at Re = 100, where the buoyancy produces about half as much k as the shear does
(more than twice as much with the low-Reynolds-number models); on the generic flow it produces
less than 1%. With β = 2 and g = (0.6, −0.8), so that C3 varies across the channel, MAC2 converges
at second order in everything from the exact state to t = 0.5 (errors at N = 128, orders from
N = 64; [studies/buoyant_turbulence_mms.jl](studies/buoyant_turbulence_mms.jl)):

| Model | velocity | order | pressure | order | k or ν̃ | order | ε or ω | order | c | order |
|---|---|---|---|---|---|---|---|---|---|---|
| k-ε | 8.486e-5 | 2.01 | 4.788e-5 | 1.99 | 4.843e-5 | 2.09 | 4.998e-5 | 2.13 | 4.018e-4 | 2.00 |
| Launder–Sharma | 1.048e-4 | 2.00 | 6.689e-5 | 1.99 | 3.632e-5 | 2.02 | 4.136e-5 | 1.92 | 4.712e-4 | 2.00 |
| Chien | 1.045e-4 | 2.00 | 6.666e-5 | 1.99 | 3.732e-5 | 2.01 | 4.051e-5 | 1.92 | 4.713e-4 | 2.00 |
| k-ω | 8.187e-5 | 2.00 | 4.987e-5 | 1.99 | 4.221e-5 | 2.12 | 3.034e-3 | 2.25 | 3.952e-4 | 2.00 |
| SST | 8.182e-5 | 2.00 | 4.991e-5 | 1.99 | 4.071e-5 | 2.16 | 3.001e-3 | 2.25 | 3.951e-4 | 2.00 |
| Spalart–Allmaras | 1.021e-4 | 2.00 | 6.470e-5 | 1.99 | 2.160e-6 | 2.37 | | | 4.532e-4 | 2.00 |

The tests also check the turbulent diffusion of a scalar against the Laplacian and a cell computed
by hand, the buoyancy's production and C3 along, across and at 45° to gravity, the cavity's
conducting ends, and that a step with a buoyant scalar in a turbulent flow allocates nothing.
Turbulent runs without scalars and laminar runs with them repeat the earlier arithmetic bit for
bit.

**Phase fields (MAC2).** `manufactured_phase_field(pb)` gives a problem with an exact velocity a
manufactured phase field, built of eigenfunctions of the Laplacian that leave the normal
derivatives of φ and ∇²φ zero on walls, so that ∇⁴φ is exact too, and between 0.61 and 0.96, where
the Cahn–Hilliard equation is stable. Its source balances its transport by the exact velocity, and
the problem's forcing less its capillary force drives the flow. No run settles: MAC2 keeps φ's mean,
which the source, taken at the cells, changes at a rate O(h²). So the runs go from the exact state
to t = 0.5, between walls (the generic transient flow) and across periodic sides (the Taylor–Green
vortex), and MAC2 converges at second order (errors at N = 128, orders from N = 64;
[studies/phase_field_mms.jl](studies/phase_field_mms.jl)):

| Flow | velocity | order | pressure | order | φ | order |
|---|---|---|---|---|---|---|
| between walls (the generic transient flow) | 1.786e-3 | 2.00 | 1.991e-2 | 2.00 | 1.028e-4 | 2.02 |
| across periodic sides (the Taylor–Green vortex) | 1.454e-5 | 2.00 | 3.797e-4 | 2.00 | 1.794e-4 | 2.00 |

The tests also check MAC2's Cahn–Hilliard terms against their limits and its implicit solve against
them, uniform, stretched and periodic, the order in time, that a drop at rest comes to rest to
rounding with the pressure μ₀φ + constant, the default step, and that a step with a phase field
allocates nothing. Runs without a phase field repeat the earlier arithmetic bit for bit.

**Two fluids (MAC2).** `manufactured_phase_field(pb; fluids)` gives the manufactured phase field
two fluids of their own densities and viscosities, here 10 and 1 and 0.05 and 0.005, and keeps the
velocity and pressure exact: its force balances the momentum equation's terms at the exact φ, the
mass flux J·∇u and the viscous stress's 2S(u)·∇μ among them. The runs go from the exact state to
t = 0.5 as above, and MAC2 converges at second order (errors at N = 128, orders from N = 64;
[studies/two_fluids_mms.jl](studies/two_fluids_mms.jl)):

| Flow | velocity | order | pressure | order | φ | order |
|---|---|---|---|---|---|---|
| between walls (the generic transient flow) | 2.132e-3 | 2.00 | 1.653e-1 | 2.01 | 1.204e-4 | 2.03 |
| across periodic sides (the Taylor–Green vortex) | 1.233e-5 | 1.99 | 4.142e-3 | 2.00 | 1.790e-4 | 2.00 |

The tests also check the fluids' density and viscosity against φ, the default step, that the first
projection settled by conjugate gradients agrees with the one repeated until it settles (within
1e-9 of the velocity and the pressure, at 10:1 and 1000:1), that a drop at rest in a fluid ten
times lighter stays at rest to rounding with the pressure μ₀φ + constant, between walls and across
periodic sides, and that a step allocates nothing. Runs without `TwoFluids` repeat the earlier
arithmetic bit for bit, but for those of a variable density, whose first projection the conjugate
gradients now settle: they agree with the repetitions' to rounding (the manufactured density's
velocity after 50 steps on 16 × 16 cells within 3.8e-14 with RK3-CN and 5.7e-13 with AB2, of
velocities up to 0.88 and 3.1).

**Volumes of fluid (MAC2).** [test/test_volume_of_fluid.jl](test/test_volume_of_fluid.jl). The
geometry is exact: a cell's PLIC area and its inverse, the intercept, agree to 1e-15 at 20 000
random normals and fractions, and the segments' ends lie on the line and on the cell's sides. The
mixed Youngs-centred normal is exact for lines within 26° of an axis, which cross no column's top or
bottom, and for 10 190 of 10 800 lines at 3600 angles, the others within 0.0047. The height
functions' curvature converges at second order on circles of radius 10, 20 and 40 cells, each at 10
random centres: the largest |κR − 1| over the cells that a circle crosses is 9.86e-3, 2.06e-3 and
4.84e-4 (orders 2.26 and 2.09; smaller circles in
[studies/vof_curvature.jl](studies/vof_curvature.jl)). The advection keeps each fluid's volume to
rounding and c within [0, 1]: on Rider & Kothe's single vortex, back within 8.69e-2 and 1.91e-2 of
the circle on 64² and 128² cells, and on a disk carried diagonally across periodic sides, within
6.63e-3 and 2.23e-3 after one period on 32² and 64² cells. A drop at rest comes to rest to rounding
by t = 2, between walls and across periodic sides, with fluids of one density and of two, and its
pressure jump nears σ/R at second order. With two fluids the tests check the smoothed density and
the harmonic viscosity, and that after five steps of the 1000:1 bubble the velocity is
divergence-free to 1e-12 and a repeated projection moves it by less than 1e-6 of itself. They also
check what a volume fraction refuses, the default step, and that a step allocates nothing with
every time scheme. Runs without a volume fraction repeat the earlier arithmetic bit for bit.

**Conservative level sets (MAC2).** [test/test_level_set.jl](test/test_level_set.jl). Across a flat
interface the profile inverted is linear and the 0.5-contour exact, to 1e-16; around a circle of
radius 0.15 the contour is within 1.05e-3, 3.13e-4 and 9.05e-5 on 32², 64² and 128² cells. The
curvature converges at second order on circles of radius 10, 20 and 40 cells, each at 10 random
centres: the largest |κR − 1| over the cells within two of the circle is 3.09e-3, 6.89e-4 and
1.64e-4 (orders 2.17 and 2.07). The advection keeps each fluid's volume to rounding and ψ within
[0, 1]: on the single vortex, back within 1.47e-1 and 4.57e-2 of the circle on 64² and 128² cells,
and on the disk carried across periodic sides, within 6.72e-3 and 4.54e-3 after one period on 32²
and 64² cells. The reinitialization brings the profile of a flat interface twice as wide back to
within 0.0102 of the profile by τ = 16Δ, keeping the volume to rounding. From the profile of a
circle a drop's pressure jump nears σ/R faster than at second order (by 0.0052 and 0.00049 on 32²
and 64² cells), and its currents fall about fourfold, to 5.0e-4 on 64² cells, and decay to 1.3e-6
by t = 2, between walls and across periodic sides. The tests also check the fluids' density and
viscosity, the settled projections, the default step, and that a step allocates nothing with every
time scheme. Runs without a level set, volumes of fluid among them, repeat the earlier arithmetic
bit for bit.

**Immersed bodies (MAC2).** [test/test_bodies.jl](test/test_bodies.jl). Around a cylinder of
radius R turning at ω in a fluid that turns rigidly at A far from it, u_θ = Ar + B/r with
B = (ω − A)R² and p = A²r²/2 + 2AB ln r − B²/(2r²) is a steady solution of the Navier–Stokes
equations at any viscosity, neither part of u_θ having a viscous term, and the torque of the fluid
on the cylinder is −4πνB. With the cylinder at the centre of the unit box, R = 0.2, A = 1 and
ν = 0.05, the box's sides taking the exact velocity, MAC2 converges at second order in the velocity
outside the cylinder and in the torque from the forcing points' forces, at rest and turning at
ω = 2 (RK3-CN to the steady state, the torque's error relative;
[studies/turning_cylinder.jl](studies/turning_cylinder.jl)):

| N | velocity, at rest | order | torque | velocity, turning | order | torque |
|---|---|---|---|---|---|---|
| 32 | 3.759e-3 | | +2.00% | 3.770e-3 | | +2.00% |
| 64 | 1.594e-3 | 1.24 | +0.739% | 1.596e-3 | 1.24 | +0.740% |
| 128 | 5.458e-4 | 1.55 | +0.219% | 5.465e-4 | 1.55 | +0.219% |
| 256 | 1.305e-4 | 2.06 | +0.052% | 1.304e-4 | 2.07 | +0.052% |
| 512 | 3.273e-5 | 2.00 | +0.012% | 3.277e-5 | 1.99 | +0.012% |

The pressure in the fluid's cells converges more slowly, at orders from 0.5 to 1.0 (1.12e-3 on 512²
cells), its largest error in the first cells outside the forcing points. The tests also check the
bodies and the problems that carry them (the other features' wrappers keep them), what MAC2 refuses
along with them, that every forcing point lies outside the bodies with a neighbour inside, that a
random field projected is divergence-free to rounding and that a second projection changes nothing,
that at the steady states above the forcing points miss their ties by less than 1e-6, that the
steady state is the same with every time scheme (within 1e-8), and that a step allocates nothing
with every time scheme. Runs without bodies repeat the earlier arithmetic bit for bit.

**Stretched grids (MAC2).** The exact and manufactured flows above run again on three kinds of
stretched cells, and on uniform ones for comparison: clustered toward both ends of each direction
(β = 1.5, from 0.31 to 1.66 times the uniform width on 64 cells), toward the west and the north
(β = 2, from 0.15 to 2.07 times), and laid out by maps, along x a cubic (0.43 to 1.30 times) and
along y a geometric progression (0.32 to 2.28 times), each cell e^(2/N) times as wide as the one
below it. Across a periodic side the widths of the last two jump: 14-fold where the cells cluster
toward the west and north, 7-fold along the geometric progression. The runs are those of the
variable viscosity, with central convection, and MAC2 converges at second order in velocity
through every kind of side (errors at N = 128, orders from N = 64):

| Flow | Sides | uniform | both ends | order | west and north | order | maps | order |
|---|---|---|---|---|---|---|---|---|
| generic manufactured solution | walls | 1.94e-3 | 2.80e-3 | 2.00 | 1.07e-2 | 1.99 | 1.07e-2 | 2.01 |
| the same on 2 × 1 (256 × 128) | walls | 3.06e-3 | 7.23e-3 | 2.00 | 8.46e-3 | 2.01 | 9.10e-3 | 2.09 |
| Poiseuille (256 × 128) | inflow, outflow, walls | 5.95e-5 | 1.69e-5 | 1.99 | 2.53e-4 | 1.94 | 3.12e-4 | 1.93 |
| Kovasznay (192 × 256) | inflow on every side | 3.98e-4 | 4.72e-4 | 1.99 | 1.60e-3 | 1.92 | 1.96e-3 | 1.91 |
| Couette | walls, periodic across | 4.84e-6 | 2.78e-5 | 2.00 | 2.41e-5 | 2.00 | 1.96e-5 | 2.00 |
| Taylor–Green | periodic | 9.99e-7 | 3.20e-4 | 2.00 | 7.02e-4 | 1.96 | 7.32e-4 | 1.84 |
| Taylor–Green | free-slip walls | 2.50e-7 | 6.40e-5 | 1.99 | 1.29e-4 | 2.00 | 1.39e-4 | 1.96 |
| Stokes' second problem | an oscillating wall, free-slip, periodic across | 4.66e-4 | 6.14e-5 | 2.00 | 1.95e-3 | 1.91 | 4.69e-5 | 2.00 |

The periodic Taylor–Green vortex on the maps nears second order more slowly (1.28, 1.74 and 1.84
from N = 16 on), its cells jumping sevenfold in width across the periodic sides along y. These
smooth flows need no clustering, so the stretched cells are mostly less accurate than uniform ones,
the Taylor–Green vortices most of all: uniform cells repeat their Fourier modes almost exactly.
Where a flow has a layer the cells cluster toward, they gain. Poiseuille's flow between walls is
3.5 times as accurate on cells clustered toward both ends, and Stokes' layer by the oscillating
wall 7.6 times, and 9.9 times on the geometric progression, whose narrowest cells lie at that
wall. The pressure converges at second order too (orders 1.88 to 2.06 from N = 64), except where
an inflow meets another side, where it is first order as on uniform cells (Poiseuille 1.00 to
1.11, Kovasznay 0.88 to 0.95).

On the walls, a transported scalar under Dirichlet and Neumann sides converges at second order
too (orders 2.00 to 2.09 from N = 64), diffused implicitly through the dense lines by RK3-CN or
explicitly by RK3. So does the flow of a fluid with a variable viscosity or density: ν(x, y), the
Carreau fluid, ρ(x, y, t), and the Carreau fluid with ρ(x, y, t) (velocity 1.99 to 2.09, pressure
1.99 to 2.03). At a steady state the pressure converges at second order (1.98 to 2.07 from N = 32
to 64). On cells clustered toward both ends the time schemes keep their orders (N = 16): Euler
1.06, AB2 2.00, RK3 2.99, and RK3-CN 2.47 on the smallest steps (2.76 on the largest). The TVD
limiters take their ratios of differences along the indices. Where the spacing is smooth they stay
second order (van Leer and Koren, 1.95 to 2.37 from N = 64), but where the widths jump across a
periodic side they clip there: the periodic Taylor–Green vortex's velocity converges at 1.52 to
1.66, against 1.84 and 1.96 with central convection.

Clustering pays where a flow has a thin layer. In Stokes' second problem the layer by the
oscillating wall is √(2ν/ω) deep. On N × 2N cells clustered toward that wall (β = 2), the velocity
is 13.6 to 14.9 times as accurate as on uniform cells at Re = 10, where the layer is 0.18 deep, and
30 to 45 times at Re = 100 (0.056), where the uniform cells are still short of second order (1.93
from N = 64). In the lid-driven cavity at Re = 1000, against Botella & Peyret (64 × 64 cells, van
Leer, RK3-CN, cells clustered toward every wall):

| Cells | u error | v error | default dt | steps to the steady state |
|---|---|---|---|---|
| uniform | 2.05e-2 | 2.85e-2 | 1.08e-2 | 9899 |
| β = 1 | 8.28e-3 | 1.18e-2 | 6.11e-3 | 18478 |
| β = 1.5 | 7.54e-3 | 8.00e-3 | 3.38e-3 | 34156 |
| β = 2 | 1.08e-2 | 8.22e-3 | 1.69e-3 | 69685 |

The default step follows the narrowest cells, so the steps grow with β. The tests also check the
stretched kernels directly. Cells of equal width laid out by a map (`MappedSpacing(identity)`) run
the stretched kernels and the dense lines and repeat the uniform runs to rounding, with scalars, a
variable viscosity and density, an outflow and periodic sides. Central convection conserves
kinetic energy to rounding between walls and across periodic sides. Under every combination of
sides, the projection, the implicit viscous step and the scalars' implicit diffusion invert MAC2's
operators to rounding. A simple shear stays exact with every scheme, a fluid stratified in height
stays at rest under gravity, and a step allocates nothing.

**Unequal elements (DGSEM).** The same flows run on the DGSEM of degree 3 with its elements spaced
as MAC2's stretched cells, and on equal elements for comparison, from 4 to 16 elements a side. Each
element has its own Jacobian, and the penalty between neighbours of sizes h₁ and h₂ is
(p + 1)²(1/h₁ + 1/h₂)/2. The velocity converges at about order p + 1 (errors at K = 16, orders from
K = 8; [studies/stretched_mms.jl](studies/stretched_mms.jl) with the argument `dgsem`):

| Flow | Sides | equal | both ends | order | west and north | order | maps | order |
|---|---|---|---|---|---|---|---|---|
| generic manufactured solution | walls | 2.84e-3 | 8.19e-3 | 4.14 | 9.20e-2 | 2.74 | 1.03e-1 | 2.80 |
| the same on 2 × 1 (32 × 16) | walls | 1.41e-3 | 7.63e-3 | 4.08 | 2.12e-2 | 4.10 | 8.18e-2 | 2.76 |
| Poiseuille (32 × 16) | inflow, outflow, walls | 7.49e-15 | 2.89e-15 | — | 5.22e-15 | — | 7.77e-15 | — |
| Kovasznay (24 × 32) | inflow on every side | 5.03e-5 | 1.37e-4 | 4.39 | 1.09e-3 | 4.12 | 1.51e-3 | 3.95 |
| Couette | walls, periodic across | 5.29e-8 | 2.13e-7 | 4.71 | 1.91e-6 | 4.77 | 2.33e-6 | 4.47 |
| Taylor–Green | periodic | 7.03e-4 | 4.71e-3 | 3.10 | 6.36e-3 | 3.30 | 4.52e-3 | 3.45 |
| Taylor–Green | free-slip walls | 8.05e-5 | 1.66e-4 | 4.25 | 1.52e-3 | 2.98 | 1.74e-3 | 2.83 |
| Stokes' second problem | an oscillating wall, free-slip, periodic across | 8.28e-6 | 2.82e-6 | 4.58 | 2.61e-4 | 4.50 | 7.21e-7 | 4.96 |

Where the sizes change sharply, 16 elements a side are short of the asymptotic range: from K = 16 to
32 the generic solution converges at 4.84 west and north and 4.45 on the maps, 5.03 and 5.21 on the
2 × 1 domain, Kovasznay's flow at 4.22 and 4.14, and the free-slip Taylor–Green vortex at 4.01 and
3.74. The periodic Taylor–Green vortex, whose elements jump in size across the periodic sides,
converges at 3.10 to 3.45, below its 3.71 on equal elements. Poiseuille's flow is computed to
rounding on every spacing. Where the velocity has reached its order the pressure converges at 4.23
to 6.12, Kovasznay's at 2.54 to 3.15 (2.76 on equal elements); Couette's and Stokes' pressure is
zero to rounding.

On elements clustered toward both ends, a transported scalar under Dirichlet and Neumann sides
converges at 4.44 with RK3-CN and RK3, the Carreau fluid at 4.22 (pressure 4.36) and ρ(x, y, t) at
4.00 (pressure 4.18); on the other two spacings these too are short of their order at K = 16 (2.22
to 3.09). The time schemes keep their orders (K = 4, and 8 for RK3-CN): Euler 1.05, AB2 2.00, RK3
3.34 and RK3-CN 2.03, the pressure 1.05, 2.00, 2.00 and 2.00. In Stokes' second problem on K × 2K
elements clustered toward the oscillating wall (β = 2), the velocity is 4.5 to 5.1 times as
accurate as on equal elements at Re = 10, and 78 to 207 times at Re = 100, where equal elements
reach their order only from K = 8 (3.15, then 4.34) and clustered ones from the start (4.49, 4.41).

The tests also check the unequal lines directly. On faces at 0.05, 0.3, 0.45 and 0.95 the
derivative, the interpolation and the weights are exact on polynomials of degree p, and the
interior-penalty Laplacian is symmetric in the nodes' weights and definite. Equal spacings repeat
the default mesh bit for bit, `MappedSpacing(identity)` repeats it to 1e-10, and a step allocates
nothing.

**3D (MAC2).** [test/test_3d.jl](test/test_3d.jl). Five 2D flows extruded along z, the cavity, the
Taylor–Green vortex periodic and between free-slip walls, and Couette and Poiseuille flows on
clustered cells, repeat MAC2 in 2D with each of the four time schemes, to within 1e-12 of the
velocity scale, with w zero. The Arnold–Beltrami–Childress flow in a periodic box (Re = 100) and the
transient manufactured solution between no-slip walls (Re = 10) converge at second order, to t = 0.5
by RK3-CN at its default step (max-norm errors on n³ cells, n = 8, 16, 32;
[studies/three_d_mms.jl](studies/three_d_mms.jl)):

| Flow | u | orders | p | orders |
|---|---|---|---|---|
| Beltrami, RK3-CN | 4.17e-4, 1.12e-4, 2.86e-5 | 1.89, 1.97 | 1.40e-1, 3.75e-2, 9.47e-3 | 1.90, 1.98 |
| Beltrami, RK3 | 4.17e-4, 1.12e-4, 2.86e-5 | 1.89, 1.97 | 1.40e-1, 3.75e-2, 9.47e-3 | 1.90, 1.98 |
| manufactured, uniform cells | 0.868, 0.215, 0.0537 | 2.02, 2.00 | 4.18, 0.945, 0.224 | 2.14, 2.07 |
| manufactured, clustered cells (β = 1.2) | 1.95, 0.407, 0.102 | 2.26, 1.99 | 12.6, 3.78, 0.915 | 1.73, 2.05 |
| manufactured, 2:1:1.5 box, 2n × n × 3n/2 cells | 0.741, 0.163, 0.0406 | 2.19, 2.00 | 2.65, 0.670, 0.167 | 1.98, 2.00 |
| eddy viscosity, uniform cells | 0.771, 0.198, 0.0502 | 1.96, 1.98 | 6.10, 1.32, 0.323 | 2.20, 2.04 |
| eddy viscosity, clustered cells | 1.29, 0.346, 0.0868 | 1.90, 1.99 | 15.0, 4.48, 1.08 | 1.74, 2.06 |

The last two rows add a prescribed eddy viscosity, from 0.1 to 0.3 against ν = 0.1 and varying along
every direction, through the stress of large-eddy simulation, the force adjusted so that the
solution stays exact. With no eddy viscosity the stress is ν∇²u to rounding. The models are checked
against their definitions: they vanish where the velocity gradient does, WALE's and Vreman's in pure
shear too; WALE's matches the form of S^d:S^d in the invariants of S and Ω that Silvis, Remmerswaal
& Verstappen (2017) give, and Vreman's his matrix form of B_β; and all three are unchanged by a
rotation of the axes. In a cavity at Re = 5000 every model's eddy viscosity is finite and not
negative, and the dynamic model averaged along z (along x and z in the channel) takes one
coefficient along each line in z (each plane). The solves invert the box's Laplacian to rounding
between walls and across periodic sides, and a step allocates nothing.

The studies behind these numbers run from the `studies` environment:

```bash
julia --project=studies -e 'using Pkg; Pkg.instantiate()'   # once
julia --project=studies studies/mms.jl                # manufactured-solution orders in space and time, MAC2 (also on rectangles) and MAC4
julia --project=studies studies/dgsem_mms.jl          # the DGSEM: its operators' orders, orders in h and in p, the time schemes' orders, rectangles
julia --project=studies studies/temporal_order.jl     # temporal order on the cavity (Euler, AB2, RK3, RK3-CN)
julia --project=studies studies/convergence.jl        # spatial self-convergence on the cavity (~2nd order)
julia --project=studies studies/stokes_eigenvalue.jl  # slowest Stokes decay rate, MAC2 and MAC4 vs 52.3447, and on a 2:1 rectangle (MAC2, DGSEM)
julia --project=studies studies/mms_stability.jl      # Re at which the steady manufactured flow loses stability, square and 2:1
julia --project=studies studies/scalar_mms.jl         # transported scalars: orders in space through every kind of side and in time, a front's bounds
julia --project=studies studies/buoyancy_mms.jl       # buoyancy: orders of coupled manufactured solutions in space (pressure too) and in time
julia --project=studies studies/viscosity_mms.jl      # variable viscosity, MAC2 and the DGSEM (argument mac2 or dgsem for one): orders in space through every kind of side (pressure too) and in time
julia --project=studies studies/density_mms.jl        # variable density, MAC2 and the DGSEM (argument mac2 or dgsem for one): orders in space through every kind of side (pressure too), carried by the flow, and in time
julia --project=studies studies/kepsilon_mms.jl       # the k-ε models: orders in space (velocity, pressure, k and ε; the low-Reynolds-number models uniform and clustered) and in time
julia --project=studies studies/komega_sa_mms.jl      # the k-ω models and Spalart–Allmaras: orders in space (velocity, pressure and the fields; about 5 minutes)
julia --project=studies studies/phase_field_mms.jl           # phase fields: orders in space (velocity, pressure and φ, between walls and periodic; about a minute)
julia --project=studies studies/two_fluids_mms.jl            # two fluids: orders in space (velocity, pressure and φ, densities 10:1, between walls and periodic; about a minute)
julia --project=studies studies/vof_curvature.jl             # volumes of fluid: the height functions' curvature on circles of radius 2 to 40 cells, from three columns and from five (a few seconds)
julia --project=studies studies/buoyant_turbulence_mms.jl   # every turbulence model with a buoyant scalar: orders in space (velocity, pressure, the fields and the scalar; about 3 minutes)
julia --project=studies studies/stretched_mms.jl      # stretched grids, MAC2 and the DGSEM (argument mac2 or dgsem for one): orders in space through every kind of side (pressure, a scalar, TVD limiters, variable viscosity and density too) and in time, a thin layer, the cavity at Re = 1000
julia --project=studies studies/three_d_mms.jl       # MAC2 in 3D: orders on the Beltrami flow, the manufactured solution (uniform and clustered cells, a box) and with an eddy viscosity (several minutes)
```

## Performance

The pressure solve is a direct cosine transform, so the cost of a run is set by how many steps
it takes. Each scheme has a default step (`stable_dt`); where it is not positive and finite, as
for RK3-CN when the velocity scale is zero, `simulate` asks for `dt`. RK3-CN takes the viscous
terms implicitly and its step is limited by the CFL condition alone, with safety factors measured
on the cavity; one of its steps costs five (van Leer) to seven (central) AB2 steps. AB2's default
is half its viscous limit h²/8ν at low Re, close to where it really goes unstable, but at
Re = 1000 it is a conservative `dt = 5e-4`, at least 6 times (N = 128) to 48 times (N = 32) below
the limit measured with van Leer. Wall time to a steady state at the default steps:

| Case | AB2 | RK3 | RK3-CN |
|---|---|---|---|
| Re = 100, central, N = 64 | 0.8 s | 1.3× faster | 2.0× faster |
| Re = 100, central, N = 128 | 12.3 s | 1.2× faster | 3.9× faster |
| Re = 1000, van Leer, N = 64 | 14.5 s | 3.7× faster | 4.2× faster |
| Re = 1000, van Leer, N = 128 | 61.1 s | 1.8× faster | 2.1× faster |

All three schemes reach the same steady solution. At Re = 100 the gain is real, and RK3-CN's
grows with N because its step scales with h while AB2's and RK3's scale with h². At Re = 1000 it
comes from AB2's cautious default: tuned by hand to about 1.5 times inside its measured limit,
AB2 reaches the steady state two to three times faster than RK3-CN on these grids. That limit
shrinks like h^1.5 and has no safe closed form, so at high Re RK3-CN's advantage is a safe step
that needs no tuning, plus its accuracy in time.

MAC4's pressure and viscous solves are direct too: fast diagonalization takes four N × N matrix
products, which on four BLAS threads cost 1.1–1.2 times MAC2's cosine-transform solve at
N = 128–256 (about four times on one thread). A MAC4 step costs 2.3–2.7 MAC2 steps with RK3-CN
(2.8–4.6 with RK3; N = 32–256, four BLAS threads), and its default step is 0.6 times MAC2's, so a
unit of simulated time costs about four times as much on the same grid. The accuracy more than
pays for it: on the cavity at Re = 1000, MAC4 at N = 128 reaches the steady state in 70 s, against
371 s for MAC2 with van Leer at N = 256, with a centreline error 7.5 times smaller.

The timings and stability margins come from the `studies` environment:

```bash
julia --project=studies studies/time_schemes.jl    # wall time to steady state per time scheme
julia --project=studies studies/rk3_stability.jl   # stability margin of the RK3 / RK3-CN steps, MAC2 and MAC4
julia --project=studies studies/dgsem_stability.jl # stability margins of the DGSEM's default steps
```

**Multithreading.** With several threads, `julia -t 4` or `JULIA_NUM_THREADS=4`, MAC2 spreads the
loops of its kernels over them, a block of columns or of entries to each thread, and so do the fast
transforms of its pressure and viscous solves, a block of lines to each
([src/threads.jl](src/threads.jl)). Each entry is computed as on one thread, and the sums and
largest values are taken on one, so a run gives the same bits on any number of threads. Loops over
fewer than 131 072 entries (362² cells) stay on one thread, where the threads would cost more than
they save (on an Apple M3 a lower threshold made steps on 128² to 256² cells slower on several
threads than on one), and `IncompressibleCFD.threading(false)` keeps every loop on one thread
(`threading(true)` brings the threads back). On one thread a step of MAC2 allocates nothing; on
several, each loop that spreads allocates its tasks, a few hundred bytes. Threads pay only while
they have cores to themselves: when other programs keep the cores busy, each loop waits for its
threads, and a run can take longer than on one thread.

The rest still runs on one thread: the scalars' transport, the turbulence models, a variable
viscosity, the volume fraction's and the level set's advection, the bodies' and the solid blocks'
corrections, MAC2 in 3D but for its time schemes' updates, MAC4 (whose matrix products use BLAS's
own threads) and the DGSEM.

A BenchmarkTools suite in [benchmark/](benchmark/) times MAC2's kernels on the cavity's flow at
Re = 1000 on 128² and 512² cells, and one step of each kind of run: the time schemes, stretched
cells, a scalar with buoyancy, a turbulence model, a volume of fluid, an immersed body, MAC2 in 3D
alone and with the dynamic model, MAC4 and the DGSEM. [benchmark/run.jl](benchmark/run.jl) runs it,
saves the medians and compares them with an earlier run's; CI runs each benchmark once, so that
the suite keeps working:

```bash
julia --project=benchmark -e 'using Pkg; Pkg.instantiate()'   # once
julia --project=benchmark benchmark/run.jl          # the medians in benchmark/results.json
julia --project=benchmark benchmark/run.jl new.json benchmark/results.json   # and their ratios to an earlier run's
julia -t 4 --project=benchmark benchmark/run.jl     # on four threads
```

## Architecture

The code separates what is solved, how space is discretized, and how time advances:

| Role | Abstract type | Available | Where |
|---|---|---|---|
| Problem | `Problem` | `LidDrivenCavity`, `BackwardFacingStep`, `DipoleWallCollision`, `ManufacturedSolution`, and with exact solutions `TaylorGreenVortex`, `CouetteFlow`, `PoiseuilleFlow`, `KovasznayFlow`, `StokesSecondProblem`; driven by buoyancy, `DifferentiallyHeatedCavity`, `RayleighBenard`; with two fluids, `StaticDrop`, `CapillaryWave`, `RisingBubble`, `RayleighTaylor`, `DamBreak`; with an immersed body, `CylinderInChannel` | [src/problems.jl](src/problems.jl), [src/buoyant_flows.jl](src/buoyant_flows.jl), [src/phase_field.jl](src/phase_field.jl), [src/two_fluids.jl](src/two_fluids.jl), [src/volume_of_fluid.jl](src/volume_of_fluid.jl), [src/bodies.jl](src/bodies.jl) |
| Boundary condition | `BoundaryCondition` | `NoSlip`, `FreeSlip`, `Periodic`, `Inflow`, `Outflow`, one per side | [src/boundary_conditions.jl](src/boundary_conditions.jl) |
| Transported scalar | `Scalar`, its conditions `ScalarCondition` | `Dirichlet` and `Neumann`, or `Periodic` where the flow is, one per side; a `Buoyancy`, through which it pushes the flow; a `CahnHilliard`, which makes it a phase field (`PhaseField`), or a `VolumeTracking`, which makes it a volume fraction (`VolumeOfFluid`, `PLIC()`) or a conservative level set (`ConservativeLevelSet`, `LevelSet()`), either with `TwoFluids` of their own densities and viscosities; `WithScalars` adds scalars to any problem | [src/scalars.jl](src/scalars.jl) |
| Viscosity model | `ViscosityModel` | `PrescribedViscosity`, `PowerLaw`, `Bingham`, `Carreau`; `WithViscosity` gives any problem one | [src/viscosity.jl](src/viscosity.jl) |
| Density model | `DensityModel` | `PrescribedDensity`, `ScalarDensity`; `WithDensity` gives any problem one; a phase field's or a volume fraction's `TwoFluids` gives the density and viscosity of its own | [src/density.jl](src/density.jl), [src/two_fluids.jl](src/two_fluids.jl) |
| Spatial discretization | `Discretization` | `MAC2`: second-order staggered finite volumes, any rectangle, uniform or stretched cells; `MAC4`: fourth-order staggered finite differences, unit square; `DGSEM`: discontinuous Galerkin spectral elements of any degree, any rectangle | [src/mac/](src/mac/), [src/dgsem/](src/dgsem/) |
| Time scheme | `TimeScheme` | `Euler`, `AB2`, `RK3`, `RK3CN` | [src/timestepping.jl](src/timestepping.jl) |

`simulate(problem, discretization, timescheme; tol, maxit, dt, tend, callback)` runs any combination. The
time schemes, the driver and the verification helpers call only the methods declared in
[src/interface.jl](src/interface.jl), so a discretization that implements them works with every
problem and time scheme without touching either.

Every step, or every Runge–Kutta substep, follows the same incremental-projection pattern:

```
step's start       advect_interface!(half = 1)                   (a volume fraction, once per step: the first half)
explicit terms     convection!, laplacian!, add_forcing!         at the (sub)step's start time
                   stress_divergence!                            (a variable viscosity)
                   update_density!, divide_by_density!           (a variable density: the viscous term over ρ)
                   add_buoyancy!                                 (scalars with a buoyancy)
                   add_capillary_force!, phase_field_terms!      (phase fields; volume fractions the force only)
                   scalar_convection!, scalar_laplacian!, add_scalar_sources!   (scalars)
predictor          u += dt·(explicit terms); each scalar c += dt·(its explicit terms), then
                   implicit_scalar_diffusion! (RK3CN), implicit_phase_field! (phase fields)
                   and apply_scalar_bc! at the end time;
                   add_pressure_gradient!(-dt) with the old pressure, or with a variable density
                   update_density! at the end time and add_pressure_acceleration!(-dt) with the
                   pressure extrapolated
implicit viscosity implicit_viscous!                             RK3CN only, at the end time
projection         apply_bc!, project!, update_pressure!         at the end time
                   settle_pressure!                              (a variable density, the run's first projection;
                                                                  with a volume fraction, every projection)
step's end         advect_interface!(half = 2)                   (a volume fraction, once per step: the second half)
```

The pressure a step leaves is its mean over its last (sub)step. After each step `simulate` puts in
the state the pressure, and MAC2's bodies' forces, extrapolated to the step's end from the last two
steps', and gives the next step back the scheme's own, which the pattern above takes (`pressure_lag`
in [src/timestepping.jl](src/timestepping.jl), [src/driver.jl](src/driver.jl); see [the pressure in
time](#verification)).

MAC2, MAC4 and the DGSEM take their direct solves from one solver layer,
[src/mac/solvers.jl](src/mac/solvers.jl). Their pressure and viscous operators are separable,
L = A_x ⊗ I + I ⊗ A_y, so each 1D operator is diagonalized once, and a solve transforms, divides by
the eigenvalues and transforms back (fast diagonalization, `FastDiag`). A 1D operator is
diagonalized either by the FFTW transform that matches where its unknowns sit and how its two ends
close (`FFTLine`: Neumann, Dirichlet or periodic, on cell centres or on faces) or by a dense
eigendecomposition (`DenseLine`, for any operator with real eigenvalues). MAC2's lines close as
the sides' conditions say: its pressure is Neumann at a wall or an inflow, Dirichlet at an outflow
and periodic across periodic sides, and each velocity component closes likewise. Between the
cavity's walls these are the cosine (pressure) and sine (viscous) transforms. Along a stretched
direction MAC2's lines are dense: each second difference is symmetric once its rows are weighted
by the widths of their control volumes, so `DenseLine(A, ω)` diagonalizes the symmetrized
operator, whose eigenvalues are real by construction. MAC4 runs on dense lines of its
fourth-order operators.

Conventions a discretization must respect:

- The velocity is a `Tuple` of component arrays (`velocity(state)`), updated by broadcasting, so
  any array layout works: faces with ghost cells for MAC2, faces with the wall values for MAC4,
  nodes element by element for the DGSEM.
- Operators return time derivatives (any mass matrix already inverted) and take boundary data at
  the time `t` they receive. Boundary conditions may be imposed strongly in `apply_bc!` (MAC2) or
  weakly inside the operators, with `apply_bc!` a no-op.
- `velocity(state)` returns the state's own arrays (or views), never copies, because the time
  schemes update them in place; `simulate` checks this.
- `workspace` allocates everything up front; the time loop itself allocates nothing.
- A prescribed initial velocity is projected once before the first step.
- RK3CN's first step starts from the pressure that balances the initial state: an Euler step from
  it, projected, whose velocity is then discarded (`initial_pressure!`). From the pressure zero,
  its implicit viscous solve, which comes before the projection, would turn a force that the
  pressure balances, such as the weight of a fluid at rest, into a flow next to no-slip walls.
- A steady run stops when the change of the first velocity component per unit time falls below
  `tol`, and that of every scalar too, and never before the problem's `ramp_time`.
- A new problem subtypes `Problem` and defines `viscosity(pb)`, `velocity_scale(pb)` (used for the
  default step) and, with the cavity's walls, `lid_speed(pb, t)`, plus, if it has them, `domain`
  (`(Lx, Ly)`, when not the unit square), `boundary_conditions` (when not the cavity's walls),
  `forcing` / `has_forcing`, `initial_velocity` / `has_initial_velocity` and `exact_solution` /
  `has_exact_solution`. Outside the package, extend them by their qualified names, as in
  `IncompressibleCFD.domain(pb::MyProblem) = (2.0, 1.0)`: an unqualified definition creates a new
  function that the solver never calls, and for the optional methods nothing would complain (the
  run would use the unit square, or no forcing).
- The problem owns the domain and the discretization the resolution. A discretization that covers
  more than the unit square says so with `supports_domain` (MAC2 and the DGSEM: any rectangle); for
  the others `simulate` refuses any other domain instead of solving on the unit square. A problem in
  3D subtypes `Problem3D`, its domain `(Lx, Ly, Lz)`, and takes the positions as `(x, y, z)`; only a
  discretization with `supports_3d` (MAC2) solves it.
- The problem owns its boundary conditions too: `boundary_conditions(pb)` gives one per side
  (`south`, `east`, `north`, `west`), by default the cavity's walls (`NoSlip`, at rest except the
  north wall sliding at `lid_speed(pb, t)`). A discretization that imposes other conditions says so
  with `supports_boundary_conditions` (MAC2 and the DGSEM: every condition, but MAC2 with
  `psolver = :cg` only walls and inflows, as its conjugate-gradient operator has a Neumann end on
  every side); for the others
  `simulate` refuses them instead of running with the cavity's walls. `boundary_conditions(pb)` is
  called every step, so the type of what it returns must follow from the problem's type, or the
  time loop allocates. A problem that offers a choice between kinds of side makes the choice a
  type parameter, as `TaylorGreenVortex(periodic = true)` does.
- Transported scalars are optional. A discretization that transports them says so with
  `supports_scalars` (MAC2); for the others `simulate` refuses a problem with scalars instead of
  ignoring them. `scalar_fields(state)` returns the state's scalar arrays, named and ordered as in
  `scalars(pb)`, and the scalar methods mirror the velocity's, one array or coefficient per scalar.
- Buoyancy is optional in turn. A discretization that applies it says so with `supports_buoyancy`
  (MAC2); for the others `simulate` refuses a problem whose scalars have one. The time schemes call
  `add_buoyancy!` with the other explicit terms, from the scalars at the (sub)step's start.
- Phase fields are optional too. A discretization that carries them says so with
  `supports_phase_field` (MAC2); for the others `simulate` refuses a problem with one.
  `phase_field_terms!` gives the part of the Cahn–Hilliard term that is not linear, M∇²(λφ³/ε²),
  and ∇⁴φ, returning the first's largest diffusivity; `implicit_phase_field!` solves
  (I − h(a − Mλ/ε²)∇² + hMλ∇⁴)φ = φ for the rest; and `add_capillary_force!` adds μ∇φ to the
  velocity's explicit terms. RK3CN takes the first part less 1.2 times its largest diffusivity
  explicitly, in a predictor–corrector, and the rest implicitly; the other schemes take the first
  part explicitly and the rest by backward Euler.
- Volumes of fluid are optional too. A discretization that tracks them says so with
  `supports_volume_of_fluid` (MAC2); for the others `simulate` refuses a problem with a volume
  fraction. `advect_interface!` advects it by half a step, at each step's start with the velocity
  there (`half = 1`) and at its end with the new velocity (`half = 2`), so the flow's terms over
  every substep take it halfway through the step; the scalars' terms leave it alone, and
  `add_capillary_force!` adds its surface tension σκ∇c. With two densities every projection is
  settled, `settle_pressure!` taking the tolerance `rtol`.
- A variable viscosity is optional too. A discretization that applies it says so with
  `supports_variable_viscosity` (MAC2 and the DGSEM); otherwise `simulate` refuses a problem with a
  `viscosity_model`. `stress_divergence!` gives ∇·[2ν S(u)] and returns the largest ν. The explicit
  schemes take it in place of ν∇²u; RK3CN takes ν₀∇²u implicitly through `implicit_viscous!`, ν₀
  being 1.2 times that largest ν, and the rest explicitly, solving twice per substep (a predictor
  and a corrector). Its pressure update then corrects for the Crank–Nicolson half with the stress's
  own coefficient on a gradient, 2ν where the pressure lives, through `update_pressure_variable!`.
- A variable density is optional as well. A discretization that applies it says so with
  `supports_variable_density` (MAC2 and the DGSEM); otherwise `simulate` refuses a problem with a
  `density_model`. `update_density!` takes the density at time t from the model and the scalars,
  keeping the one before; the time schemes call it at each (sub)step's start and end. The viscous
  term takes the variable viscosity's path and `divide_by_density!` divides it by ρ. The pressure
  term (1/ρ)∇p is split as Dodd & Ferrante (2014) do: `add_pressure_acceleration!` adds (1/ρ)∇p̂,
  p̂ extrapolated in time, `project!` stays the projection with a constant coefficient,
  `update_pressure!` adds ρ0 φ, ρ0 being the least density, and after the run's first projection
  `settle_pressure!` makes it the projection with the coefficient 1/ρ. RK3CN's
  `update_pressure_variable!` adds ρ0 (φ − (θ/2)∇·u*), θ being the viscous term's coefficient on a
  gradient where the pressure lives, ν/ρ (2ν/ρ with a viscosity model).
- A turbulence model is optional too. A discretization that carries one says so with
  `supports_turbulence` (MAC2); for the others `simulate` refuses a problem whose
  `viscosity_model` is a `TurbulenceModel`. The model is a viscosity model, so the momentum takes
  its eddy viscosity through `stress_divergence!`, from the model's fields in the state. After each
  step of the flow `simulate` calls `advance_turbulence!`, which advances the fields from t − dt to
  t with the new velocity and returns their residual, and a steady run waits for it too.

## Adding a discretization

The steps below are what any new discretization goes through. Two complete examples follow them:
[src/mac/mac4.jl](src/mac/mac4.jl) shares MAC2's state layout and solver layer but has its own
operators, and the DGSEM ([src/dgsem/](src/dgsem/)) has a layout of its own, nodes element by
element, and takes only `DenseLine` and `FastDiag` from the solver layer.

1. Put the new code in its own folder, include its files in
   [src/IncompressibleCFD.jl](src/IncompressibleCFD.jl) after the `mac/` block, and export the new
   type.
2. Define a discretization type, a state type and a workspace type:

   ```julia
   struct MyScheme <: Discretization         # mesh, resolution, operators, solver settings
       n::Int
   end
   struct MyState{A}                         # anything; the time schemes use only velocity/pressure
       U::A; V::A; P::A
   end
   IncompressibleCFD.velocity(s::MyState) = (s.U, s.V)
   IncompressibleCFD.pressure(s::MyState) = s.P
   ```

3. Implement the interface. A missing method fails with an error naming it. Only `d` needs a
   type (as in `IncompressibleCFD.convection!(C, d::MyScheme, ws, st, pb, t)`); the other
   arguments may be left untyped. The problem data comes from `domain(pb)`,
   `boundary_conditions(pb)`, `lid_speed(pb, t)`, `viscosity(pb)`, `velocity_scale(pb)`,
   `forcing(pb, x, y, t)`, `initial_velocity(pb, x, y)` and `exact_solution(pb, x, y, t)`. Code
   included from `src/IncompressibleCFD.jl` sees all these names directly; code outside the
   package (a prototype script, say) writes them as `IncompressibleCFD.name`, which is also how
   the snippet above extends `velocity` and `pressure`.

   | Method | Must | MAC2 | DGSEM ([src/dgsem/](src/dgsem/)) |
   |---|---|---|---|
   | `workspace(d, pb, ts)` | allocate buffers and solvers once | pressure solver, Helmholtz solver for RK3CN, increment φ | φ and ∇·u* at the pressure nodes; the solvers of the projection and the viscous step, by fast diagonalization |
   | `initial_state(d, pb)` | velocity from `initial_velocity(pb, x, y)`, pressure 0 | values on faces | values at the LGL nodes |
   | `apply_bc!(d, st, pb, t)` | impose the boundary data at `t`, each side from `boundary_conditions(pb)` | the known faces on the sides, the ghost cells, and the copies across periodic sides | nothing: the sides enter weakly, through the fluxes and Nitsche's terms |
   | `convection!(C, d, ws, st, pb, t)` | C = ∇·(u⊗u) | flux form, central / blend / TVD face values | skew-symmetric form, central and local Lax–Friedrichs face fluxes; on a side the exterior state mirrored about a wall's velocity, an inflow's data, or an outflow's interior |
   | `laplacian!(L, d, ws, st, pb, t)` | L = ∇²u | five-point stencil | SIPG with the penalty (p + 1)²/h, the velocities of walls and inflows by Nitsche's terms |
   | `add_forcing!(F, d, ws, pb, t)` | F += body force at `t` | at face centres | at the nodes |
   | `add_pressure_gradient!(d, st, c)` | u += c∇p | differences across faces | the pressure (degree p − 1) differentiated at the velocity nodes, central flux between elements |
   | `project!(d, ws, st, dt, pb, t)` | make u divergence-free, keep φ and ∇·u* | Poisson solve by fast transforms matched to the sides (or CG, with walls and inflows) | direct solve, by fast diagonalization, of the divergence of the gradient, which leaves the velocity divergence-free to rounding |
   | `update_pressure!(d, ws, st, nu_cn)` | p += φ − (nu_cn/2)∇·u*, or ρ0 times that with a variable density | pointwise | pointwise at the pressure nodes |
   | `implicit_viscous!(d, ws, st, c, pb, t)` | u ← (I − cL)⁻¹u, boundary data at `t`; RK3CN uses three values of c per step | direct solve by fast transforms matched to the sides | direct solve of the SIPG Helmholtz problem by fast diagonalization, for any c |
   | `stable_dt(d, pb, ts)` | default step for the time scheme | CFL and viscous limits, measured safety factors | from the spectral radii of the 1D convection and SIPG operators, with measured safety factors |
   | `centerlines(d, st)` | u along x = Lx/2 and v along y = Ly/2, at increasing points strictly inside the domain | face values | traces averaged on element faces or interpolated, wall nodes left out |
   | `max_divergence(d, ws, st)` | largest discrete divergence | per cell | at the pressure nodes, the normal velocity's jumps across faces included |
   | `velocity_error`, `pressure_error` | max error against `exact_solution` | faces and cell centres | at the velocity and pressure nodes, the pressure's mean by Gauss quadrature |
   | `supports_domain(d, Lx, Ly)` | optional: true for the domains `[0, Lx] × [0, Ly]` it handles; without it, the unit square only | any rectangle: the grid is built from `domain(pb)` | any rectangle: the mesh is built from `domain(pb)`, its 1D operators scaled to the lengths |
   | `supports_3d(d)` | optional: true if it solves problems in 3D (`is3d(pb)`, a domain `(Lx, Ly, Lz)` and six sides); without it, they are refused | `MAC2(Nx, Ny, Nz)`: every interface method on the box, the velocity a tuple `(U, V, W)` | refused |
   | `supports_boundary_conditions(d, pb)` | optional: true if it imposes `boundary_conditions(pb)`; without it, the cavity's walls only | every condition; with `psolver = :cg`, walls and inflows | every condition |
   | `supports_scalars(d, pb)` and the scalar methods | optional, for transported scalars: `scalar_fields(st)`, `apply_scalar_bc!`, `scalar_convection!` (∇·(uc)), `scalar_laplacian!`, `add_scalar_sources!`, `implicit_scalar_diffusion!` and `scalar_error`, each mirroring the velocity's; without them, problems with scalars are refused | cell centres with a ghost layer, fluxes through the velocity's faces, implicit diffusion by fast transforms | the velocity nodes, each scalar with lines ending as its conditions say; carried with an upwind flux by the velocity made continuous across the faces and divergence-free at the nodes; SIPG diffusion, implicit by fast diagonalization |
   | `supports_buoyancy(d, pb)` and `add_buoyancy!(F, d, ws, st, pb, t)` | optional, for scalars that push the flow: F += −β(c − c₀)g of every such scalar; without them, problems whose scalars have a buoyancy are refused | at the faces, the mean of the two cells either side | at the nodes, where the scalars are |
   | `supports_phase_field(d, pb)`, `phase_field_terms!(N, B, d, ws, st, pb, t)`, `implicit_phase_field!(d, ws, st, h, a, pb, t)` and `add_capillary_force!(F, d, ws, st, pb, t)` | optional, for phase fields: N = M∇²(λφ³/ε²), returning its largest diffusivity, and B = ∇⁴φ; φ ← (I − h(a − Mλ/ε²)∇² + hMλ∇⁴)⁻¹φ; F += μ∇φ; without them, problems with a phase field are refused | the five-point Laplacian twice, the implicit part one solve by fast transforms; the force on the faces, μ the mean of the two cells either side | refused |
   | `supports_volume_of_fluid(d, pb)` and `advect_interface!(d, ws, st, pb, dt, half)` | optional, for a volume fraction: c advected over dt/2 with the state's velocity, at the step's start (`half = 1`) and end (`half = 2`); its surface tension through `add_capillary_force!`; without them, problems with a volume fraction are refused | PLIC segments with the mixed Youngs-centred normal, Weymouth & Yue's split sweeps, x then y and y then x; height-function curvature and balanced-force tension at the faces; a level set in flux form by SSP Runge–Kutta, reinitialized, its curvature from the inverted profile | refused |
   | `supports_bodies(d, pb)` | optional: true if it immerses `bodies(pb)`; without it, problems with bodies are refused | forcing points next to the surfaces, tied to them by interpolation along the normals, their forces found with the pressure in the projection (`project!`, `add_pressure_gradient!` and `update_pressure!` carry them) | refused |
   | `multipliers(st)` | optional: the state's arrays that a step finds as it finds the pressure, as multipliers of its constraints, which `simulate` extrapolates to the step's end; without it, the pressure alone | the pressure and the immersed bodies' forces | the pressure |
   | `supports_variable_viscosity(d, pb)`, `stress_divergence!(S, d, ws, st, pb, t)` and `update_pressure_variable!(d, ws, st, pb)` | optional, for a `viscosity_model(pb)`: S = ∇·[2ν S(u)] with ν from the model, returning the largest ν; RK3CN's p += ρ0(φ − (θ/2)∇·u*), θ = 2ν/ρ where p lives (ρ = ρ0 = 1 without a density); without them, problems with a model are refused | normal stresses at the cell centres, shear stresses at the nodes, each with the model's viscosity there; θ at the cell centres | the velocity's gradients with central fluxes, the stresses at the nodes with the model's viscosity there, their divergence with central fluxes and a penalty (its interior-penalty Laplacian where ν is constant, plus ν∇(∇·u)); θ at the pressure nodes, ν projected there |
   | `supports_turbulence(d, pb)`, `advance_turbulence!(d, ws, st, pb, t, dt)` and `turbulence_error(d, st, pb, t)` | optional, for a `TurbulenceModel`, which is also a viscosity model and so needs the variable viscosity's methods: the model's fields advanced from t − dt to t after the flow's step, returning their residual U max\|Δf\|/(dt max\|f\|); their max errors against exact fields; without them, problems with a turbulence model are refused | k and ε at the cell centres with a ghost layer, explicit in substeps but for their point-implicit destruction, wall functions on no-slip walls; the low-Reynolds-number models' diffusion across y implicit | refused |
   | `supports_variable_density(d, pb)`, `update_density!(d, ws, st, pb, t)`, `divide_by_density!(F, d, ws, st)`, `add_pressure_acceleration!(d, ws, st, c)`, `settle_pressure!(d, ws, st, dt, pb, t; rtol)` and `update_pressure_variable!(d, ws, st, pb)` | optional, for a `density_model(pb)`: the density at t, keeping the one before, returning the least; F ./= ρ; u += c(1/ρ)∇p with the pressure term's density; the run's first projection, and with a volume fraction every one, repeated until it is the one with the coefficient 1/ρ, to the relative tolerance `rtol`; RK3CN's p += ρ0(φ − (θ/2)∇·u*), θ = ν/ρ where p lives (2ν/ρ with a viscosity model); without them, problems with a model are refused | ρ at the cell centres, a face taking the mean of the two cells either side, and the pressure term the mean of the (sub)step's start and end | ρ at the velocity nodes, where the scalars are, the pressure term the mean of the (sub)step's start and end; the first projection settled by repetitions |

4. Verify it with the same calls used for MAC2, and add them to `test/` the way
   [test/test_interface.jl](test/test_interface.jl) does ([test/test_dgsem.jl](test/test_dgsem.jl)
   does it for the DGSEM):

   ```julia
   mms_convergence(K -> DGSEM(K, 3), (4, 8, 16))             # observed orders against the exact solution
   mms_temporal_order(DGSEM(8, 3), RK3())                    # the orders in time, velocity and pressure
   simulate(LidDrivenCavity(Re = 1000.0), DGSEM(16, 4), RK3CN(); tol = 1e-6)
   ```

   The last run can be scored against Botella & Peyret with the data and helpers in
   [examples/lid_driven_cavity/](examples/lid_driven_cavity/); `dg_centreline_errors` evaluates a
   DGSEM solution's polynomials at the reference points.

Points specific to the DGSEM:

- **The pressure is one degree below the velocity.** With both of degree p the pair is not
  inf-sup stable: solved directly, the Stokes problem with central fluxes did not converge at
  p = 1, and at p = 3 the velocity's order fell from 3.8 to 2.9 under refinement while the
  pressure converged at about first order. With the pressure of degree p − 1, at the Gauss nodes,
  the velocity converges at p + 1.
- **The projection is exact.** The divergence, with central fluxes and the sides' normal velocity,
  is minus the adjoint of the gradient in the quadrature weights, an outflow's p = 0 entering the
  gradient as a wall's or an inflow's velocity enters the divergence. The pressure
  equation's operator, the divergence of the gradient, is then symmetric, and a sum of 1D
  operators along x and y as MAC2's is, so fast diagonalization solves it directly. The projected
  velocity is divergence-free to rounding, the normal velocity's jumps across element faces
  included, as on the staggered grids, and the time schemes run unchanged. A projection that
  solves an interior-penalty Poisson problem instead needs the divergence and continuity
  penalties of Fehn, Wall & Kronbichler (2017, 2018) to stay stable at small steps.
- **Convection is skew-symmetric**, ½[∇·(u ⊗ u) + (u·∇)u] with central face values, so it neither
  creates nor destroys kinetic energy whatever the velocity's divergence between the pressure's
  nodes, and a local Lax–Friedrichs term on the faces only dissipates. A split form that conserves
  energy only where ∇·u = 0 at the velocity nodes, which the projection does not give, let coarse
  manufactured flows oscillate for good where this one settles.
- **The sides enter weakly**, with their data at the time each operator is taken. The symmetric
  interior penalty Laplacian (penalty (p + 1)²/h, definite up to p = 10 at least) imposes the
  velocity of a wall or an inflow by Nitsche's terms, and leaves free the velocity a side does
  not set (the tangential one on a free-slip wall, both on an outflow). The convective flux sees
  an exterior state: the interior mirrored about a wall's velocity, the interior itself on an
  outflow, and an inflow's data, the upwind state of the flow coming in. Mirrored there too, as
  Fehn, Wall & Kronbichler (2017) mirror every side with a given velocity, the inflow's
  Lax–Friedrichs penalty would double: with a uniform flow entering through one side, the
  spectral radius of the convection's Jacobian was then 2.9 to 4.1 times the periodic one along
  the flow for p = 2 to 6, beyond the default step's, against 0.7 to 1.06 times with the data,
  and Kovasznay's flow diverged at the default step (p = 4). Periodic sides join the last
  element to the first through an ordinary face. On a coarse mesh the velocity on a wall can
  differ from the wall's: at Re = 1000 on 8 × 8 elements of degree 4, the lid moves at 1.089 at
  x = 0.5.
- **The default steps** come from the spectral radii of the 1D convection and SIPG operators,
  which grow like (p + 1)²/h and (p + 1)⁴/h², times safety factors measured on the cavity
  ([studies/dgsem_stability.jl](studies/dgsem_stability.jl)).
- **Each direction has its own lines.** On a rectangle the mesh's lines along x and along y have
  their own lengths and element counts, so the elements are Lx/Kx by Ly/Ky, each line's penalty
  takes its own h, and the default step adds the two directions' spectral radii. A line's ends
  follow the conditions: a velocity component given on a side (a wall's normal velocity, a
  wall's or an inflow's tangential one) ends as Dirichlet, one left free as Neumann, and a
  periodic pair of sides as periodic. So u and v each have a line along x and one along y, which
  differ where u and v end differently, and the pressure's operators take the lines of the
  velocity normal to each side. Lines that would be equal are one: on the cavity, one line along x
  and one along y serve all four, and a single line on the unit square with K × K elements.
- **Scalars ride on a reconstructed velocity.** The state's velocity is divergence-free against the
  pressures of degree p − 1, not at its own nodes, where its divergence is not small on coarse
  meshes (0.5 on the manufactured flow on 2 × 2 elements of degree 3). Carried by it, a uniform
  scalar would drift, or the scalar would not be conserved, or it would grow: that flow's steady
  velocity gave the scalar's operator an eigenvalue at +2.9. The scalars are carried instead by a
  reconstruction, after Bastian & Rivière (2003): each velocity component made continuous across
  the faces it crosses, at the normal velocity the projection's divergence takes there, and
  projected along them to degree p − 1, which leaves its divergence zero at every node.
  Convection, ½[∇·(uc) + u·∇c] − ½c∇·u with an upwind flux, then keeps a uniform scalar uniform
  and conserves the scalar but for what crosses the sides.
- **The lid corners are singular.** The manufactured solution measures the orders. On the cavity
  at Re = 1000 the centreline errors fall algebraically once the boundary layers are resolved
  ([examples/lid_driven_cavity/](examples/lid_driven_cavity/)).

Useful references: Kopriva, *Implementing Spectral Methods for Partial Differential Equations*
(2009); Hesthaven & Warburton, *Nodal Discontinuous Galerkin Methods* (2008).

## Layout

| Path | Role |
|------|------|
| [src/IncompressibleCFD.jl](src/IncompressibleCFD.jl) | module: includes and exports |
| [src/interface.jl](src/interface.jl) | `Problem` / `Discretization` / `TimeScheme` and the interface contract |
| [src/problems.jl](src/problems.jl) | `LidDrivenCavity`, `BackwardFacingStep`, `DipoleWallCollision`, the flows with exact solutions, `ManufacturedSolution`, the problem contract (domain, data) |
| [src/problems3.jl](src/problems3.jl) | problems in 3D: `Problem3D`, `LidDrivenCavity3D`, `BeltramiFlow`, `ManufacturedSolution3D`, `TurbulentChannel3D`, `Extruded` |
| [src/les.jl](src/les.jl) | large-eddy simulation: `LESModel`, `Smagorinsky`, `WALE`, `Vreman`, `DynamicSmagorinsky` |
| [src/boundary_conditions.jl](src/boundary_conditions.jl) | the boundary conditions, one per side, and the cavity's walls as every problem's default |
| [src/solids.jl](src/solids.jl) | solid blocks: `SolidBlock`, `WithSolids`, `solids` |
| [src/bodies.jl](src/bodies.jl) | immersed bodies: `ImmersedBody`, `Cylinder` (its signed distance, nearest surface point and velocity), `WithBodies`, `bodies`, `CylinderInChannel` |
| [src/scalars.jl](src/scalars.jl) | transported scalars: `Scalar` (with its turbulent Prandtl number), their conditions (`Dirichlet`, `Neumann`), `Buoyancy`, `WithScalars`, `manufactured_scalar`, `manufactured_buoyancy` |
| [src/buoyant_flows.jl](src/buoyant_flows.jl) | natural convection in free-fall units: `DifferentiallyHeatedCavity`, `RayleighBenard` |
| [src/viscosity.jl](src/viscosity.jl) | variable viscosity: the models (`PrescribedViscosity`, `PowerLaw`, `Bingham`, `Carreau`), `WithViscosity`, `manufactured_viscosity` |
| [src/density.jl](src/density.jl) | variable density: the models (`PrescribedDensity`, `ScalarDensity`), `WithDensity`, `manufactured_density` |
| [src/phase_field.jl](src/phase_field.jl) | phase fields: `PhaseField`, `StaticDrop`, `CapillaryWave`, `manufactured_phase_field` |
| [src/two_fluids.jl](src/two_fluids.jl) | two fluids of their own densities and viscosities: their models from a phase field's or a volume fraction's `TwoFluids`, `RisingBubble`, `RayleighTaylor`, the manufactured phase field's force with them |
| [src/volume_of_fluid.jl](src/volume_of_fluid.jl) | volumes of fluid: `VolumeOfFluid`, the initial shape, what a volume fraction refuses, `DamBreak` |
| [src/level_set.jl](src/level_set.jl) | conservative level sets: `ConservativeLevelSet` |
| [src/turbulence.jl](src/turbulence.jl) | turbulence models: `TurbulenceModel`, `KEpsilon` and its wall functions, the low-Reynolds-number `LaunderSharmaKEpsilon` and `ChienKEpsilon`, `TurbulentChannel`, `TurbulentBackwardStep`, `manufactured_turbulence` |
| [src/timestepping.jl](src/timestepping.jl) | `Euler` / `AB2` / `RK3` / `RK3CN`, written against the interface |
| [src/driver.jl](src/driver.jl) | `simulate` (with its `callback`), `solve_cavity` |
| [src/verification.jl](src/verification.jl) | `mms_convergence`, `mms_temporal_order` |
| [src/threads.jl](src/threads.jl) | multithreading: loops spread over Julia's threads, `threading` |
| [src/mac/mac2.jl](src/mac/mac2.jl) | `MAC2`: the interface on the staggered grid, and the methods it shares with `MAC4` |
| [src/mac/grid.jl](src/mac/grid.jl) | MAC grid on a rectangle (`Grid`), its cells uniform or stretched along each direction (the spacings, and the axes that hold the faces, cell centres, widths and gaps), how each side ends it (closed, open or wrapped around), `Params`, `Fields` (the state and its grid) |
| [src/mac/solids.jl](src/mac/solids.jl) | solid blocks on the MAC grid: their cells and faces, the ghosts that make their sides walls, the capacitance-matrix correction of the pressure solve, the k-ε fields' ghosts inside them, and what MAC2 takes along with them |
| [src/mac/bodies.jl](src/mac/bodies.jl) | immersed bodies on the MAC grid: the forcing points and their ties to the surfaces, the capacitance matrix of their forces and its pseudo-inverse, the projection that holds them, the forces in the momentum, `body_force` |
| [src/mac/boundary.jl](src/mac/boundary.jl) | each side's condition on the grid: which faces are unknowns, where stencils find values beyond the arrays, and `apply_bc!` (known faces, ghost cells, periodic copies) |
| [src/mac/convection.jl](src/mac/convection.jl) | convective fluxes (central / blend / TVD limiters) |
| [src/mac/diffusion.jl](src/mac/diffusion.jl) | viscous Laplacian, on uniform and on stretched cells |
| [src/mac/stress.jl](src/mac/stress.jl) | the viscous stress with a variable viscosity: strain rates and viscosities at the cells and nodes, ∇·[2ν S(u)] at the faces |
| [src/mac/density.jl](src/mac/density.jl) | a variable density on the MAC grid: at the cells and faces, the viscous term over it, and the pressure term's gradient over it |
| [src/mac/phase_field.jl](src/mac/phase_field.jl) | MAC2's phase fields: the chemical potential, the Cahn–Hilliard terms, the implicit biharmonic solve, the capillary force |
| [src/mac/two_fluids.jl](src/mac/two_fluids.jl) | MAC2's two fluids: the viscosity from φ or c, the largest μ/ρ of the faces, the mass flux's term J·∇u |
| [src/mac/plic.jl](src/mac/plic.jl) | the PLIC interface in one cell: its area and intercept in closed form, the area in a box, the segment's ends, the mixed Youngs-centred normal |
| [src/mac/volume_of_fluid.jl](src/mac/volume_of_fluid.jl) | MAC2's volumes of fluid: the ghosts, Weymouth & Yue's sweeps, the height-function curvature, the balanced-force surface tension, the smoothed density, the initial fractions, `interface_segments`, `interface_curvature`, `advect_fraction` |
| [src/mac/level_set.jl](src/mac/level_set.jl) | MAC2's conservative level sets: the profile, the flux-form advection, the reinitialization, the curvature from the inverted profile, the 0.5-contour |
| [src/mac/pressure.jl](src/mac/pressure.jl) | divergence, Poisson operator, CG, projection |
| [src/mac/solvers.jl](src/mac/solvers.jl) | the solver layer: 1D line solvers (`FFTLine` for each pair of boundary conditions, `DenseLine`, symmetrized by weights on a stretched axis), the line of an axis of the grid (`solver_line`), and fast diagonalization (`FastDiag`) |
| [src/mac/poisson_fft.jl](src/mac/poisson_fft.jl) | direct pressure solve on the solver layer, its lines closed as the sides say (the default) |
| [src/mac/helmholtz.jl](src/mac/helmholtz.jl) | direct solve of the implicit viscous step on the solver layer, its lines closed as the sides say |
| [src/mac/scalar_transport.jl](src/mac/scalar_transport.jl) | MAC2's transported scalars: ghost cells from each side's condition, convective fluxes, Laplacian, the turbulent diffusion ∇·[(κ + ν_t/σ_t)∇c], sources, implicit diffusion on the solver layer, buoyancy at the faces, `wall_gradient` |
| [src/mac/turbulence.jl](src/mac/turbulence.jl) | MAC2's k-ε models: k and ε at the cell centres, the eddy and wall viscosities, their substeps, the wall cells' production and ε, `wall_shear_stress`; the low-Reynolds-number models' ghosts at a wall, y⁺, near-wall terms and implicit diffusion across y; the buoyancy's production of k, for the k-ω models too |
| [src/mac/stepsize.jl](src/mac/stepsize.jl) | default time steps on the MAC grid, from its narrowest cells |
| [src/mac/grid3.jl](src/mac/grid3.jl) | MAC grid on a box (`Grid3`), its fields (`Fields3`) and where their faces lie |
| [src/mac/boundary3.jl](src/mac/boundary3.jl) | each side's condition on the box: `apply_bc!` (known faces, ghost cells, periodic copies) |
| [src/mac/operators3.jl](src/mac/operators3.jl) | convection, the Laplacian (uniform and stretched cells), divergence and pressure gradient on the box |
| [src/mac/solvers3.jl](src/mac/solvers3.jl) | the direct pressure and implicit viscous solves on the box, by fast diagonalization of its three lines, and the projection |
| [src/mac/stress3.jl](src/mac/stress3.jl) | the eddy viscosity at the cells from the velocity gradient, the dynamic model's test filter and coefficients, and the stress ∇·[2(ν + ν_t)S] with its shear stresses at the edges |
| [src/mac/mac2_3d.jl](src/mac/mac2_3d.jl) | `MAC2` in 3D: the interface on the box, its default steps, centrelines and errors |
| [src/mac/mac4.jl](src/mac/mac4.jl) | `MAC4`: fourth-order operators, wall closures, fast-diagonalization pressure and viscous solves |
| [src/mac/stencils.jl](src/mac/stencils.jl) | Fornberg finite-difference weights, 1D operators with wall closures |
| [src/dgsem/basis.jl](src/dgsem/basis.jl) | DGSEM: LGL and Gauss nodes and weights, differentiation and interpolation |
| [src/dgsem/line.jl](src/dgsem/line.jl) | DGSEM: the 1D operators along a line of elements, of equal sizes or not, with Dirichlet, Neumann or periodic ends (interpolation of the pressure, gradient, divergence, interior-penalty Laplacian, the derivative with central fluxes) and their spectral radii |
| [src/dgsem/dgsem.jl](src/dgsem/dgsem.jl) | DGSEM: type (its elements' spacings), mesh (its lines ending as the boundary conditions say), state, workspace with the sides' data, problem data, default steps, centrelines and `point_value` |
| [src/dgsem/operators.jl](src/dgsem/operators.jl) | DGSEM: the sides' data, convection, viscous terms and solves, pressure gradient and projection |
| [src/dgsem/scalars.jl](src/dgsem/scalars.jl) | DGSEM: transported scalars (their sides' data, the velocity that carries them, upwind convection, SIPG diffusion and its implicit solve, sources), buoyancy at the nodes, `wall_gradient` |
| [src/dgsem/properties.jl](src/dgsem/properties.jl) | DGSEM: a variable viscosity (the stress from the velocity's gradients with central fluxes and a penalty) and a variable density (at the nodes, the pressure term's split, the settled first projection) |
| [examples/](examples/) | example flows, a folder each: README, scripts, reference data, CI check |
| [studies/](studies/) | convergence, stability and cost studies of the discretizations |
| [benchmark/](benchmark/) | the BenchmarkTools suite and the script that runs it and compares two runs |
| [test/](test/) | the test suite, which also runs every example's check |
| [ROADMAP.md](ROADMAP.md) | the plan, step by step |
| [CHANGELOG.md](CHANGELOG.md) | the releases and their changes, how versions are numbered and released |
| [.github/workflows/](.github/workflows/) | CI (tests, coverage and a run of each benchmark) and the release workflow |
| [codecov.yml](codecov.yml) | coverage checks on pull requests |

## Tests

```bash
julia --project -e 'using Pkg; Pkg.test()'
```

`Pkg.test` builds the test environment each time. To rerun faster, set the environment up once
(as CI does) and run the suite directly:

```bash
julia --project=test -e 'using Pkg; Pkg.develop(PackageSpec(path=pwd())); Pkg.instantiate()'   # once
julia --project=test test/runtests.jl
```

The summary gives each file's time and those of its test sets. `TEST_GROUP=1`, `2` or `3` runs one
of the three groups that CI runs as parallel jobs on Linux, and `THOROUGH=1` adds the long
validations, as CI's jobs without coverage do on pushes to master, weekly and on demand: the
backward-facing step on the DGSEM, on 960 × 32 cells and with Erturk's inlet channel.

```bash
TEST_GROUP=1 julia --project=test test/runtests.jl     # one group: the scalars, buoyancy and turbulence
THOROUGH=1 julia --project=test test/runtests.jl       # every group and the long validations
```

CI runs the suite on two threads on Linux and on one on macOS, and
[test/test_threads.jl](test/test_threads.jl) checks that runs on the threads give the bits of runs
on one.

Unit tests cover the solver layer (each fast line solver against the operator assembled from its
closures, and every pair of lines, fast or dense, inverting the 2D Poisson and Helmholtz operators
to rounding), the pressure solves (CG and DCT), the Helmholtz solve, convection schemes and
limiters, time-stepping coefficients, temporal order and a fluid at rest under gravity staying at
rest with every scheme, full cavity solves, the interface (`simulate` against `solve_cavity`,
method ambiguities, manufactured-solution orders in space and time), rectangles (MAC2's solvers inverting its operators with Δx ≠ Δy, every operator and whole
runs commuting with the exchange of x and y, second order on 2:1 rectangles in both orientations,
diagnostics reading every face and cell, default steps following the cells, other discretizations
refusing other domains), boundary conditions (each discretization refusing those it does not
impose; MAC2 setting walls, periodic sides, inflow and outflow face by face, its direct solves and
projection under ten combinations of sides, its operators commuting with translations on periodic
grids and with the exchange of x and y under every combination, steps that allocate nothing, the
exact solutions solving Navier–Stokes and meeting their sides' conditions, and second order on
manufactured flows through each kind of side), transported scalars (their declaration and its
checks, MAC2's ghost cells, fluxes and implicit diffusion solve operator by operator, the TVD
schemes keeping a front within its bounds, the flow unchanged by its scalars, steps that allocate
nothing, conservation, steady runs waiting for the scalars, the default step, and second order
through every kind of side), buoyancy (its declaration and checks, the force at
every kind of face exact for a linear scalar, `wall_gradient` against a linear field, the conduction
state staying at rest under AB2, RK3 and RK3-CN, steps that allocate nothing, second order on
coupled manufactured solutions through every kind of side, and the time schemes' orders in the
velocity and the scalar), variable
viscosity (the models and their bounds, problems carrying a model through `WithScalars` and the
manufactured wrappers, other discretizations refusing it, MAC2's stress equal to ν∇²u where ν is
constant and exact for a simple shear whatever the fluid, steps that allocate nothing, a constant
model reaching the Newtonian steady state, second order with a prescribed and a Carreau viscosity
through each kind of side, and the time schemes' orders), variable density (the models, problems
carrying one through the other wrappers, other discretizations refusing it, the manufactured force
balancing the equations with the density, the first projection settling to the one with the
coefficient 1/ρ under ten combinations of sides, a uniform density repeating the constant
density's flow at ν/ρ, a stratified fluid staying at rest, a simple shear exact for any density,
steps that allocate nothing, second order through each kind of side with the density prescribed,
travelling or carried by the flow, and the time schemes' orders), turbulence (the k-ε model's
constants, wall functions and conditions, the corners' ghosts, problems carrying it, other
discretizations refusing it, MAC2's viscosity at the cells, nodes and walls and the wall's shear
stress, the cells next to the walls taking the log law's ε, the decay of homogeneous turbulence at
first order in time, second order on a manufactured solution, and steps that allocate nothing; the
low-Reynolds-number models' constants, damping functions and conditions, their ghosts at a wall,
implicit diffusion across y and Chien's y⁺, their laminarizing in a cavity at Re = 100, and second
order on manufactured solutions on uniform and clustered grids; with a buoyant scalar, its
turbulent diffusion against the Laplacian and a cell computed by hand, the buoyancy's production
of k and C3 along, across and at 45° to gravity, steps that allocate nothing, and second order on
manufactured solutions with every model),
stretched grids (the spacings
and what they refuse, the dense lines of a stretched axis agreeing with the fast ones on uniform
cells and diagonalizing its second differences, MAC2's solvers inverting its operators under
every combination of sides, a map of equal widths repeating the uniform runs, central convection
conserving kinetic energy, a simple shear and a stratified fluid at rest left undisturbed, steps
that allocate nothing, second order through each kind of side, and clustered cells resolving a
thin layer; the DGSEM's elements spaced alike, its 1D operators on unequal elements, order p + 1
and clustered elements resolving a thin layer), a callback seeing every step,
MAC4 (stencil weights, exactness of its operators up to the walls, its direct solves and
divergence-free projection, fourth-order convergence, temporal orders with time-dependent forcing
and with a ramped lid), the DGSEM (its bases, its 1D operators' adjointness and exactness
with every kind of end, convection conserving kinetic energy and, with an inflow, staying within
the default step, the viscous solve and the projection inverting their operators under ten
combinations of sides, its operators commuting with translations and with the exchange of x and
y, steps that allocate nothing, runs equal to their transposes, point evaluation, and its orders
in space and time, on the unit square, on rectangles and through each kind of side), solid
blocks (the blocks and the problems that carry them, their cells, faces and ghosts on uniform and
clustered grids, what MAC2 refuses along with them, a channel beside a block repeating the channel
without it to rounding after a projection and after steps, laminar and with the k-ε model, and
steps that allocate nothing), and immersed bodies (the bodies and the problems that carry them, what
MAC2 refuses along with them, the forcing points, the projection divergence-free and unchanged by
a second one, second order around a cylinder at rest and turning, the steady state the same with
every time scheme, and steps that allocate nothing).
The suite then runs every example's check, `examples/<case>/test.jl`: for the cavity, Ghia et al.
at Re = 100 (MAC2, MAC4 and the DGSEM) and, against Botella & Peyret at Re = 1000, an accuracy and
convergence-order gate for MAC2 and accuracy checks for MAC4 and the DGSEM; for the flows with exact solutions,
their orders of convergence with MAC2 and the DGSEM and three exact properties (steady Couette
flow, the periodic Poiseuille profile's offset, the free-slip vortex as a quarter of the periodic
one); for the backward-facing step, Re = 800 with MAC2 on 480 × 16 cells (and with `THOROUGH=1` on
960 × 32 cells, with Erturk's inlet channel on 640 × 16 and with the DGSEM on 30 × 4 elements of
degree 4); for the flows driven by
buoyancy, coarse versions of their studies (16 or 32 cells across, or 16 × 128 for the tall cavity's
start); for the non-Newtonian cavity, Bingham plastics against Syrakos et al. and power-law fluids
against Li et al. and Neofytou on 32 × 32 and 64 × 64 cells; for the turbulent channel, Re_τ = 1000
on 4 × 20 cells against Lee & Moser's DNS, the log law and Dean's correlation, and Re_τ = 178 with
each low-Reynolds-number model on 4 × 64 cells against Moser, Kim & Mansour's; for the turbulent
backward-facing step, the coarsest of its grids, 134 × 30 cells, against Driver & Seegmiller's
measurements; for the turbulent tall cavity, its helpers on known fields and the first 100 time
units on 16 × 128 cells with Launder & Sharma's model and SST, which keep the cavity's symmetry
about its centre to rounding; for the cylinder in a channel, its helpers on known fields and case 1
on 20 cells across the cylinder against FEATFLOW's values; for the cavity's Hopf bifurcation, the
oscillation's rate and frequency on known signals and a run at Re = 1000 on 32 × 32 cells
continued from another's state; for the dipole–wall collision, its helpers on known series, the
dipole's energy and enstrophy at the start, and Re = 625 on 128 × 128 cells past the enstrophy's
first maximum. CI runs it on Julia LTS and stable: on Linux in a job for each group, and on macOS,
whose runners are scarce, in one job for each version. The three jobs on Linux with Julia stable
upload the coverage of `src/` to Codecov, whose project and patch checks
([codecov.yml](codecov.yml)) report on pull requests once all three have.
