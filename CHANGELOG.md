# Changelog

All notable changes to IncompressibleCFD.jl are listed here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow
[Semantic Versioning](https://semver.org/spec/v2.0.0.html). Before 1.0, each phase of the
[roadmap](ROADMAP.md) is released as a new minor version once all its steps have merged, since any
step may change the API, and fixes between releases as patch versions.

Each pull request adds its changes under Unreleased. A release is a pull request that sets the new
version in Project.toml and moves those entries under a heading for it, with the date. Once it is
merged and CI passes on master, the Release workflow tags the commit and publishes the section as
the release notes.

## [Unreleased]

### Added

- The DGSEM takes a variable viscosity and a variable density, as MAC2 does. The stress is built
  from the velocity's gradients with central fluxes and a penalty weighted by the viscosity, which
  makes it the interior-penalty viscous term where ν is constant, so that RK3-CN keeps its fast
  implicit solve; the density lives at the velocity nodes, with MAC2's split of the pressure term
  and a settled first projection. On MAC2's manufactured solutions through every kind of side the
  velocity converges at about order p + 1, and the time schemes keep their orders.
  `studies/viscosity_mms.jl` and `studies/density_mms.jl` run the DGSEM's part with the argument
  `dgsem` (MAC2's with `mac2`).
- The DGSEM's elements may have unequal sizes: `DGSEM(Kx, Ky, p; x, y)` takes MAC2's spacings
  (`ClusteredSpacing`, `MappedSpacing`), so elements can cluster toward walls. Each element has its
  own Jacobian, and the interior penalty between neighbours of sizes h₁ and h₂ is
  (p + 1)²(1/h₁ + 1/h₂)/2. On equal elements the arithmetic is unchanged bit for bit. On MAC2's
  manufactured solutions through every kind of side the velocity converges at about order p + 1,
  with scalars and a variable viscosity and density too; `studies/stretched_mms.jl` runs the
  DGSEM's part with the argument `dgsem` (MAC2's with `mac2`).

### Changed

- `simulate` leaves the pressure at the state's time, second order in time with AB2, RK3 and RK3-CN,
  where it was first order whatever the scheme: the pressure a (sub)step finds balances its explicit
  terms, which stand for their mean over it, so it stands for the pressure's mean over it, centred
  before the step's end. After each step `simulate` extrapolates it, and MAC2's bodies' forces, to
  the step's end from the last two steps', and starts the next step from the scheme's own, so
  velocities and scalars are unchanged bit for bit. On the transient manufactured solution the
  pressure's order in time is now 2.00, 2.01 and 2.01 with AB2, RK3 and RK3-CN on MAC2, and 1.96 to
  2.06 on MAC4, the DGSEM and stretched cells and with buoyancy and a variable viscosity or density;
  Euler's stays first order. `mms_temporal_order` also gives the pressure's errors and orders (`ep`,
  `order_p`), and a discretization lists the arrays to extrapolate by extending `multipliers(st)`
  (the pressure by default). The examples' pressures and the cylinder's forces from transient
  runs change in their last digits, and the exact solutions' DGSEM study takes MAC2's steps, where
  it took a quarter of them to keep the error from time out of its pressure.

## [0.9.0] - 2026-12-26

Geometry, high Reynolds numbers, performance and 3D (the roadmap's Phase 6, steps 20 to 23) on
MAC2: bodies immersed in the grid by a sharp-interface immersed boundary method, at rest or turning,
validated on a cylinder in a fluid turning rigidly, an exact solution, and on Schäfer & Turek's
cylinder in a channel; two 2D benchmarks at high Reynolds numbers, Clercx & Bruneau's dipole–wall
collision up to Re = 5000 and the lid-driven cavity's Hopf bifurcation, its critical Reynolds
number within 0.03% of Auteri, Parolini & Quartapelle's; multithreading, a run giving the same bits
on any number of threads, with a BenchmarkTools suite; and MAC2 in 3D with large-eddy simulation by
the Smagorinsky, WALE, Vreman and dynamic Smagorinsky models, converging at second order on the
Arnold–Beltrami–Childress flow and manufactured solutions and validated on the turbulent channel at
Re_τ = 180 and the cubic lid-driven cavity at Re = 12 000. MAC4 and the DGSEM refuse immersed bodies
and problems in 3D.

### Added

- Immersed bodies (roadmap step 20): bodies whose surfaces need not follow the grid,
  `Cylinder(center, radius; rotation)`, an `ImmersedBody` at rest or turning about its centre.
  `WithBodies(pb, bodies...)` gives any problem bodies, and a problem lists its own by extending
  `bodies(pb)`; the other features' wrappers keep them. MAC2 immerses them by a sharp-interface
  immersed boundary method: each velocity point next to a surface is tied to the surface's velocity
  and to the flow further out along the normal by linear interpolation, and the forces that hold
  these points are found with the pressure in one projection, from the capacitance matrix of the
  points, factorized at the start. The velocity stays divergence-free to rounding, and a steady
  state does not depend on the step or the time scheme. `body_force(state, pb, n)` gives the force
  of the fluid on the n-th body. MAC2 immerses bodies in uniform grids with the direct pressure
  solver and every time scheme, without solid blocks, scalars, a variable viscosity or density, or
  a turbulence model; MAC4 and the DGSEM refuse them (`supports_bodies` in the interface). Runs
  without bodies are unchanged, bit for bit.
- Around a cylinder at rest or turning in a fluid that turns rigidly far from it, an exact
  solution, MAC2 converges at second order in the velocity (3.27e-5 on 512² cells) and in the
  torque on the cylinder (within 0.012% there;
  [studies/turning_cylinder.jl](studies/turning_cylinder.jl)).
- `CylinderInChannel(; case)`: Schäfer & Turek's (1996) flow past a cylinder in a channel, its
  cases 1 (steady, Re = 20), 2 (periodic, Re = 100) and 3 (the inflow rising and falling over
  0 ≤ t ≤ 8).
- The cylinder in a channel example, against FEATFLOW's reference values on 20, 40 and 80 cells
  across the cylinder: case 1's drag within 1.39%, 0.47% and 0.12%, its lift within 1.6% and Δp
  within 0.54% from 40 cells on; on 80 cells, case 2's Strouhal number within 0.01%, its drag's
  extremes within 0.3% and its lift's within 2.3%, and case 3's largest drag within 0.44%, its
  largest lift within 3.2% and Δp at t = 8 within 0.6%.
- `DipoleWallCollision(; Re)`: Clercx & Bruneau's (2006) vortex dipole driven against a no-slip
  wall, two shielded monopoles in the square [0, 2]² whose walls are at rest, for Re = 625 to 5000
  (roadmap step 21).
- The dipole–wall collision example: the times and values of the enstrophy's first two maxima
  against Clercx & Bruneau's at Re = 625, 1250, 2500 and 5000, on up to 2048² cells: at Re = 625
  they converge at second order, their extrapolation within 0.03% of Clercx & Bruneau's; at
  Re = 1250 they converge too, at orders 2.4 and 2.8, their extrapolation within 0.1%; at Re = 2500
  the first maximum converges too, within 0.1%, and the second is 1.0% below theirs on 2048² cells;
  at Re = 5000, 2048² cells give the first 2.5% and the second 3.7% above theirs.
- The cavity's Hopf bifurcation example (roadmap step 21): where the lid-driven cavity's steady flow
  loses its stability to an oscillation, from the rate at which the oscillation decays below it, on
  256² and 512² cells: the critical Reynolds number 8228 and 8073, extrapolated at second order to
  8020.9, within 0.03% of Auteri, Parolini & Quartapelle's (2002), and the angular frequency there
  to 2.827, 0.12% below King et al.'s (2026).
- MAC2 in 3D (roadmap step 23): `MAC2(Nx, Ny, Nz)` (`MAC2(N)` for N³ cells) covers a problem's
  box `Lx × Ly × Lz` with cells uniform or stretched along each direction (`ClusteredSpacing` also
  clusters toward `:back` and `:front`). A problem in 3D subtypes `Problem3D`: its domain is
  `(Lx, Ly, Lz)`, its data take `(x, y, z)` and give `(u, v, w)`, and it names six sides, `west`,
  `east`, `south`, `north`, `back` and `front`, each `NoSlip` (a wall moving along itself at
  `(s1, s2, t) -> (a, b)`), `FreeSlip` or `Periodic`. MAC2's operators are the 2D ones along each
  direction, central convection and the seven-point Laplacian, its pressure and RK3-CN's implicit
  viscous step are solved directly by fast diagonalization of the box's three lines, and every time
  scheme runs; the state's velocity is `(U, V, W)`. `supports_3d(d)` in the interface says which
  discretizations solve problems in 3D: MAC2, while MAC4 and the DGSEM refuse them. In 3D MAC2
  convects centrally, solves for the pressure directly, and refuses scalars, a variable density,
  solid blocks, bodies and RANS models.
- Problems in 3D: `LidDrivenCavity3D(; Re, ulid, tramp, Lx, Ly, Lz, regularized)`, the cavity whose
  lid slides along x, uniformly or slowing to rest at its edges as the regularized lid of
  Bouffanais, Deville & Leriche (2007); `BeltramiFlow`, the Arnold–Beltrami–Childress flow, an exact
  solution in a periodic box; `ManufacturedSolution3D`, a manufactured solution between no-slip
  walls, steady or transient; `TurbulentChannel3D(; Re_τ, Lx, Lz, amplitude)`, the channel in wall
  units, from the 1/7 power law with eddies that set off the turbulence; and `Extruded(pb; Lz)`, a
  2D problem extended along z.
- Large-eddy simulation: an `LESModel` given to a problem in 3D by `WithViscosity` adds the eddy
  viscosity ν_t, at the cell centres from the whole velocity gradient, Δ the cube root of the cell's
  volume. `Smagorinsky(; constant = 0.18, damping)`, `WALE(; constant = 0.586)` (Ducros, Nicoud &
  Poinsot 1998), `Vreman(; constant = 0.07)` (Vreman 2004) and `DynamicSmagorinsky(; average,
  max_coefficient = 0.18^2)`, its coefficient from a test filter twice as wide as Bouffanais,
  Deville & Leriche write it, averaged along the directions named and clipped. MAC2 takes the
  stress ∇·[2(ν + ν_t)S] with its shear stresses at the cells' edges, through the variable
  viscosity's predictor–corrector with RK3-CN. A model of large eddies given to a problem in 2D is
  refused.
- MAC2 in 3D repeats MAC2 in 2D to rounding on 2D flows extruded along z, and converges at second
  order on the Beltrami flow and the manufactured solution, on uniform and clustered cells, on a
  2:1:1.5 box and with a variable eddy viscosity: from 16³ to 32³ cells at orders 1.97 to 2.00 in
  the velocity and 2.00 to 2.07 in the pressure ([studies/three_d_mms.jl](studies/three_d_mms.jl)).
- The large-eddy simulation of the channel example, at Re_τ = 178.12 against Moser, Kim & Mansour's
  (1999) DNS: on 32 × 48 × 32 cells WALE, Vreman's model and the dynamic model put the bulk velocity
  8% to 11% above the DNS's and the peak of k⁺ 26% to 34% above it, without a model the bulk
  velocity is 4.3% below, and Smagorinsky's model, whose eddy viscosity does not vanish at the
  walls, carries 36% of their shear stress. On 64 × 48 × 64 cells the bulk velocity is 1.1% below
  the DNS's without a model and 7.4% above with the dynamic model.
- The cubic cavity example, at Re = 12 000 against Leriche & Gavrilakis's (2000) DNS and Bouffanais,
  Deville & Leriche's (2007) large-eddy simulations, the cells clustered toward the walls: averaged
  over t = 200 to 600 h/U₀, on 48³ cells with the dynamic model the kinetic energy 4.7% below the
  DNS's and the fluctuations' 8.0% above, and on 32³ cells, without a model and with each, the
  kinetic energy 5.6% to 9.5% below. The cells next to the walls set the energy more than the model:
  with the first ones three times as wide, it comes out 21% below on 48³ cells.
- Multithreading (roadmap step 22): with several threads (`julia -t 4`), MAC2's kernels and the fast
  transforms of its solves spread over them, and a run gives the same bits on any number of threads;
  `IncompressibleCFD.threading(false)` keeps a run on one. Loops over fewer than 131 072 entries
  stay on one thread, where the threads would cost more than they save. CI runs the tests on two
  threads on Linux and on one on macOS.
- A BenchmarkTools suite in `benchmark/`: MAC2's kernels and one step of each kind of run, in 3D
  too, with a script that compares a run with an earlier one, and a CI job that runs each benchmark
  once.

## [0.8.0] - 2026-12-23

Two-phase flow (the roadmap's Phase 5, steps 16 to 19) on MAC2: two immiscible fluids with surface
tension, told apart by a Cahn–Hilliard phase field, by a volume of fluid whose interface is
reconstructed in each cell, or by a conservative level set, each fluid with its own density and
viscosity, at density ratios up to 1000. Against manufactured solutions MAC2 converges at second
order with a phase field, with equal densities and with a density ratio of 10; the volume of fluid
and the level set keep each fluid's volume to rounding. The models are validated on a drop at rest
against Laplace's law, a capillary wave against Prosperetti's solution, both of Hysing et al.'s
rising bubbles against the FEATFLOW groups' benchmark, a single-mode Rayleigh–Taylor instability
against linear theory, Rider & Kothe's single vortex and Zalesak's slotted disk, and
Martin & Moyce's collapsing water column. MAC4 and the DGSEM refuse phase fields, volumes of fluid
and level sets.

### Added

- Phase fields (roadmap step 16): two immiscible fluids of the same density and viscosity, told
  apart by a scalar φ that obeys the Cahn–Hilliard equation, `PhaseField(; mobility, width,
  tension)`, a `Scalar` with a `CahnHilliard`. The surface tension pushes the flow through the
  capillary force μ∇φ, μ being the chemical potential (`chemical_potential(state, pb, name)`).
  MAC2 takes ∇⁴φ as the five-point Laplacian twice; RK3-CN takes the φ³ term in a
  predictor–corrector and the rest by Crank–Nicolson with one fast biharmonic solve per substep,
  second order in time, and Euler, AB2 and RK3 take it to first order. At rest the capillary force
  is a discrete gradient, so a drop at rest stays at rest to rounding. The default step keeps
  within the capillary waves' limit. MAC4 and the DGSEM refuse phase fields
  (`supports_phase_field`, `phase_field_terms!`, `implicit_phase_field!` and
  `add_capillary_force!` in the interface). Runs without one are unchanged, bit for bit.
- `StaticDrop(; R, L, viscosity, tension, width, mobility, periodic)` and `CapillaryWave(; λ, H,
  amplitude, viscosity, tension, width, mobility)`: a circular drop at rest, and a small wave on the
  interface between two layers.
- `manufactured_phase_field(pb)`: a manufactured phase field for a problem with an exact velocity.
  MAC2 converges at second order in velocity, pressure and φ (orders 2.00 to 2.02 from N = 64 to
  128).
- The static drop example: the pressure jump converges to Laplace's σ/R at second order (within
  2.71%, 0.571% and 0.107% on 32, 64 and 128 cells), and the drop at rest has no spurious currents but
  rounding.
- The capillary wave example, against Prosperetti's (1981) solution: with the interface two cells
  wide the amplitude is within 0.32, 0.17, 0.053 and 0.0072 of the initial amplitude on 32, 64, 128
  and 256 cells, the error mostly the interface's width.
- Two fluids of their own densities and viscosities (roadmap step 17): `TwoFluids(; densities,
  viscosities)`, given to a phase field (`PhaseField(...; fluids)`), makes the density and the
  viscosity linear in φ, and the momentum carries Dong & Shen's (2012) mass flux J·∇u. MAC2 keeps
  the variable density's constant-coefficient pressure equation and its fast solves; RK3-CN takes
  1.2 times the largest μ/ρ implicitly, and the default step's capillary limit uses the fluids'
  densities. A phase field with `TwoFluids` is the problem's only density and viscosity model.
- `RisingBubble(; case, width, mobility)`: both cases of Hysing et al.'s (2009) rising bubble, and
  `RayleighTaylor(; atwood, reynolds, amplitude, tension, width, mobility)`: a single-mode
  Rayleigh–Taylor instability.
- `manufactured_phase_field(pb; fluids)`: the manufactured phase field with two fluids. MAC2
  converges at second order in velocity, pressure and φ (orders 1.99 to 2.03 from N = 64 to 128,
  densities 10:1).
- The rising bubble example, both cases of Hysing et al. (2009) against the FEATFLOW groups' data
  and Aland & Voigt's (2012) diffuse interface: case 1 on 256 × 512 cells within 1.5% of TP2D's
  benchmark quantities, and case 2, density ratio 1000, in agreement up to t = 2.
- The Rayleigh–Taylor example: a small wave's growth rate within 0.7% of the linear theory of the
  interface's diffuse profile, nearing a sharp interface's as the interface thins, and the
  instability at Re = 3000 converging on three grids.
- Volumes of fluid (roadmap step 18): `VolumeOfFluid(; shape, tension, fluids, bcs, smoothing)`, a
  `Scalar` with a `VolumeTracking`, tells two immiscible fluids apart by the fraction c of each cell
  that one of them fills, its interface sharp. MAC2 reconstructs the interface in each cell as a
  straight segment (PLIC) with the mixed Youngs-centred normal and advects it by Weymouth & Yue's
  (2010) direction-split geometric sweeps, half a step at each step's start and end, which keep c
  within [0, 1] and each fluid's volume to rounding. The surface tension is balanced-force
  (Francois et al. 2006), with the curvature from height functions (Popinet 2009), so a drop comes
  to rest to rounding. With `TwoFluids` the density follows c smoothed over the 3 × 3 cells around
  each cell, the viscosity is harmonic in c, and every projection is settled by conjugate gradients
  preconditioned by the fast pressure solve, which together carry the bubble of density ratio
  1000. MAC2 tracks a volume fraction on uniform square cells, between walls and across periodic
  sides; MAC4 and the DGSEM refuse it (`supports_volume_of_fluid` and `advect_interface!` in the
  interface, and `settle_pressure!` takes a tolerance `rtol`). Runs without one are unchanged, bit
  for bit.
- `DamBreak(; length, height, a, g, ρ, μ, σ)`: Martin & Moyce's (1952) collapsing water column;
  `StaticDrop` and `RisingBubble` take `vof = true`; `interface_segments(state, pb)`,
  `interface_curvature(state, pb)` and `advect_fraction(shape, ψ; N, tend, steps)`, which advects a
  volume fraction alone in the velocity of a stream function.
- The interface advection example: on Rider & Kothe's (1998) single vortex and Zalesak's slotted
  disk each fluid's volume is kept to rounding, the vortex's interface comes back within 0.087,
  0.019 and 0.0061 of the circle on 64, 128 and 256 cells, and Zalesak's disk within 1.0 to 1.7
  cells of its shape after a turn, at the slot's corners.
- The static drop and the rising bubbles with a volume fraction. The drop's pressure jump is within
  0.781%, 0.189% and 0.0467% of Laplace's σ/R on 32, 64 and 128 cells, converging at second order,
  and the drop comes to rest to rounding, with densities 1 and 0.1 too. Both bubbles are nearer the
  FEATFLOW groups' than with the phase field: case 1 on 256 × 512 cells within 0.13% of TP2D's
  benchmark quantities, and case 2, density ratio 1000, its first peak 0.7% below TP2D's and its
  centre of mass at t = 3 0.29% above, with the second peak of the rise velocity on every grid.
- The dam break example, against Martin & Moyce (1952), water and air on 80 × 40 to 320 × 160
  cells: the residual column within 0.019 of their heights at every time they give, and the front
  ahead of theirs by 0.27 in their time where their records were normalized, of the size of the
  uncertainty in their time origin, and by 0.11 to 0.21 later.
- Conservative level sets (roadmap step 19): `ConservativeLevelSet(; shape, tension, fluids, bcs,
  width)`, a `Scalar` whose `VolumeTracking` has `method = LevelSet(; width)` (a volume fraction's
  is `PLIC()`), tells the fluids apart by Olsson & Kreiss's (2005) profile ψ = ½(1 + tanh(d/(2ε)))
  of the signed distance, ε = h by default. MAC2 carries ψ in flux form by van Leer's fluxes and
  Shu & Osher's three-stage Runge–Kutta scheme, which keep each fluid's volume to rounding and ψ
  within [0, 1], and after each half-step reinitializes it by Olsson & Kreiss's compression and
  diffusion over half the distance the fluids moved, the normals from ψ smoothed twice. The
  curvature comes from the profile inverted to the signed distance, at second order, and the
  surface tension, the density and the viscosity are a volume fraction's, the density without
  smoothing. `StaticDrop`, `RisingBubble` and `DamBreak` take `level_set = true`, `advect_fraction`
  takes `method`, and `interface_segments` and `interface_curvature` give a level set's
  0.5-contour and curvature. Runs without one, volumes of fluid among them, are unchanged, bit for
  bit.
- The interface advection, static drop, rising bubble and dam break examples with a level set. The
  drop's pressure jump is within 0.126%, 0.0124% and 0.0032% of σ/R on 32, 64 and 128 cells, 6 to
  15 times nearer than the volume fraction's, but its currents, falling fourfold per refinement, do
  not vanish. The single vortex comes back within 0.147, 0.0457 and 0.0174 of the circle on 64, 128
  and 256 cells, 1.7 to 2.8 times the volume fraction's error. The bubbles near TP2D's more slowly:
  on 256 × 512 cells case 1 is within 0.21% of its benchmark quantities and case 2 has its first
  peak 1.1% below and its centre of mass at t = 3 0.17% below. The dam break's residual column is
  within 0.019 of Martin & Moyce's, as the volume fraction's is.

### Changed

- The first projection of a run with a variable density now settles by conjugate gradients
  preconditioned by the fast pressure solve, in about 35 iterations at a density ratio of 10 and
  350 at 1000, where repeating it would take some 25 000 at 1000; with the conjugate-gradient
  pressure solver it is still repeated. Runs of a variable density agree with the earlier ones to
  rounding rather than bit for bit.

## [0.7.0] - 2026-12-23

RANS turbulence (the roadmap's Phase 4, steps 11 to 15) on MAC2: the standard k-ε model with wall
functions, the low-Reynolds-number k-ε models of Launder & Sharma and Chien, Wilcox's k-ω, Menter's
SST and Spalart–Allmaras, their eddy viscosity entering the momentum through the variable
viscosity's stress; solid blocks of wall inside the domain; and in a turbulent flow, scalars that
diffuse with the eddy viscosity, a buoyant one feeding the k-ε and k-ω models or damping them.
Against manufactured solutions MAC2 converges at second order with every model. The models are
validated on fully developed channel flow against DNS, Driver & Seegmiller's backward-facing step,
the self-similar plane mixing layer and plane jet, and Betts & Bokhari's tall cavity heated from
the side. MAC4 and the DGSEM refuse turbulence models and solid blocks.

### Added

- The standard k-ε model with wall functions (roadmap step 11): `KEpsilon()` (Launder & Spalding
  1974), a `TurbulenceModel`. It is a viscosity model, so any problem takes one through
  `WithViscosity`, and its eddy viscosity ν_t = Cμk²/ε joins the fluid's in the stress. MAC2
  carries k and ε at the cell centres and advances them after each step of the flow: convected by
  the model's scheme (van Leer's by default), diffused and produced explicitly in substeps, and
  destroyed point-implicitly. A steady run waits for them too. Wall functions put the cells next to
  a no-slip wall in the log layer, where the wall's shear stress, k's production and ε are the log
  law's. The constants, the fields' conditions, initial values, sources and exact solutions are
  keywords. MAC4 and the DGSEM refuse a turbulence model (`supports_turbulence`,
  `advance_turbulence!` and `turbulence_error` in the interface). Runs without one are unchanged,
  bit for bit.
- `TurbulentChannel(; Re_τ, L, model)`: fully developed flow between parallel walls, in wall units;
  and `wall_shear_stress(state, pb, side)`.
- `manufactured_turbulence(pb)`: a manufactured solution for the k-ε model, after Eça and
  co-workers', for any problem with an exact solution. Against it MAC2 converges at second order in
  velocity, pressure, k and ε (orders 2.00, 2.00, 2.21 and 2.12 from N = 64 to 128).
  `mms_convergence` reports the errors and orders of k and ε as `et` and `order_t`.
- The turbulent channel example, against Lee & Moser's (2015) DNS at Re_τ ≈ 1000, 2000 and 5200,
  the log law and Dean's (1978) correlation. The bulk velocity is 2.0% to 2.9% above the DNS's and
  hardly depends on where the first cells lie (y⁺ = 30 to 100), and the profile is within 3.7% of
  the DNS's.
- The low-Reynolds-number k-ε models (roadmap step 12): `LaunderSharmaKEpsilon()` (Launder &
  Sharma 1974) and `ChienKEpsilon()` (Chien 1982, as NASA's Turbulence Modeling Resource specifies
  it). They resolve the viscous sublayer on grids clustered at the walls instead of bridging it
  with wall functions, carrying k and ε̃ (zero on a no-slip wall by default) with their damping
  functions and near-wall terms. MAC2 puts their ghosts beyond a wall on the parabola through the
  wall and the two cells nearest, and takes their diffusion across y implicitly, a tridiagonal
  solve along each column, so fine cells at the walls cost no extra substeps. Runs with the
  standard model are unchanged, bit for bit.
- `manufactured_turbulence(pb; model)` takes either low-Reynolds-number model on a channel, by
  default Poiseuille flow, with k and ε̃ vanishing on the walls. MAC2 converges at second order in
  velocity, pressure, k and ε̃ on uniform grids and on grids clustered at the walls (orders 1.89 to
  2.02 from N = 64 to 128). The standard model's manufactured sources now take ∇ν_t by differences,
  as the force does; its errors are unchanged to four digits.
- The turbulent channel example also runs the low-Reynolds-number models at Re_τ ≈ 180 to 590,
  against the DNS of Moser, Kim & Mansour (1999) and Lee & Moser (2015), on 4 × 64 to 4 × 256 cells.
  The bulk velocity is 3.1% to 4.3% above the DNS's with Chien's model, which converges at second
  order with the grid, and 5.2% to 7.4% with Launder and Sharma's, which needs finer cells. Chien's
  peak of k⁺ is within 5% of the DNS's, Launder and Sharma's about a third low.
- Solid blocks (roadmap step 13): `SolidBlock((x0, x1), (y0, y1))`, a rectangle of no-slip wall
  inside the domain or against its sides, which `WithSolids(pb, blocks...)` adds to any problem
  and a problem lists by extending `solids(pb)`. MAC2 takes blocks on its grid lines: the faces of
  their cells carry no velocity but for ghosts that make their sides walls, and the pressure keeps
  the rectangle's fast transforms, corrected for the blocks by the capacitance-matrix method. It
  takes them with the explicit schemes, the FFT pressure solver and an outflow, without scalars or
  a variable density, and with a constant viscosity or the k-ε model with wall functions, whose
  fields have no flux through the blocks and whose wall functions line their sides. A channel
  beside a block is the channel without it to rounding, laminar and with the k-ε model. MAC4 and
  the DGSEM refuse blocks (`supports_solids` in the interface). Runs without blocks are unchanged,
  bit for bit.
- `BackwardFacingStep(; inlet)`: an inlet channel ahead of the step, its floor a solid block, as in
  Erturk's (2008) configuration, which the backward-facing step example now runs too: extrapolated
  from N = 16 to 64, the lower eddy's reattachment is Erturk's to the digits he gives and the upper
  eddy's points are 2.4% and 0.3% from his.
- `TurbulentBackwardStep(; Re, upstream, downstream, Tu, ratio, model)`: Driver & Seegmiller's
  (1985) backward-facing step, the step a solid block and the channel's boundary layers grown from
  a uniform inflow to the experiment's Re_θ ≈ 5000 ahead of the step; and
  `wall_shear_stress(state, pb, n, side)` along a side of the n-th block.
- The turbulent backward-facing step example, against Driver & Seegmiller's measurements as NASA's
  Turbulence Modeling Resource gives them. On three grids, to 528 × 120 cells, the boundary layer
  ahead of the step is the experiment's (Re_θ within 1.4% of 5000, C_f within 5%, the velocity
  within 0.042), and the reattachment falls 13.5% to 22% short of the measured 6.26, as the
  standard model's is known to, moving with the height of the cells along the step's top. From
  x/H = 4 on, the shear layer's peak shear stress is 7% to 31% above the measured.
- The k-ω models and Spalart–Allmaras (roadmap step 14): `KOmega()` (Wilcox 2006), `KOmegaSST()`
  (Menter 1994) and `SpalartAllmaras()` (Spalart & Allmaras 1992), as NASA's Turbulence Modeling
  Resource specifies them. Like the low-Reynolds-number k-ε models they resolve the viscous
  sublayer, and MAC2 takes them the same way: k and ν̃ vanish on a no-slip wall, with their ghosts
  on the parabola through the wall's value and the two cells nearest, and the diffusion across y
  is implicit. The k-ω models hold ω at its sublayer value 6ν/(βy²) in the cells next to a no-slip
  wall (`wall_treatment`). SST's blending functions and Spalart–Allmaras's terms read the distance
  from each cell's centre to the nearest no-slip side or block side. Runs with the k-ε models are
  unchanged, bit for bit.
- `manufactured_turbulence(pb; model)` takes the k-ω models and Spalart–Allmaras too, by default
  on the generic manufactured flow at Re = 100, with smooth positive fields and a manufactured wall
  distance. MAC2 converges at second order in velocity, pressure and the fields: from N = 32 to 64
  at the orders 1.97 and 2.01 in velocity and pressure with the k-ω models, 2.04 and 2.10 in k, and
  2.05 and 2.07 in ω, and with Spalart–Allmaras at 1.96, 1.82 and 2.12 in ν̃ (2.00, 1.99 and 2.05
  from 64 to 128).
- Solid blocks take the k-ω models and Spalart–Allmaras: a block's side is to their fields what a
  no-slip side of the domain is, and a channel beside a block is the channel without it to 1e-12
  with every turbulence model. `TurbulentBackwardStep(; model)` takes them too, but the step
  example does not run them: on grids fine enough at the walls for them, MAC2's explicit viscous
  terms with blocks would need over two million steps.
- The turbulent channel example also runs the k-ω models and Spalart–Allmaras at Re_τ ≈ 180 to
  590. On 4 × 256 cells Spalart–Allmaras's bulk velocity is within 1.1% of the DNS's at every
  Re_τ. k-ω's and SST's is 3.4% and 3.3% low at Re_τ = 178 and within 0.6% and 1.2% at the higher
  Re_τ. The k-ω models converge only at first order with the grid, since ω's sublayer profile is
  singular at the wall: extrapolated, their bulk velocity at Re_τ = 392 lies 0.9% and 1.9% below
  the DNS's. Their peaks of k⁺ are 41% to 44% low.
- The free shear flows example: the self-similar plane mixing layer and plane jet with the k-ε
  model, Wilcox's k-ω, SST and Spalart–Allmaras, their similarity equations solved directly as NASA
  TM 110446 poses them, against the measured spreading rates it recommends and its own solutions.
  The k-ε model's and Spalart–Allmaras's rates are the TM's within 0.4%, and SST's lie 1.1% and
  1.5% below. Every model spreads the mixing layer too slowly (Spalart–Allmaras by 5.6%, within the
  measurement's 10%, the k-ε model and SST by 14%, k-ω by 42%). The k-ε model and SST spread the
  jet within 0.3% of the measured range, k-ω 1.9% below it and Spalart–Allmaras 31% too fast.
  Wilcox's k-ω still depends on the free streams' ω.
- Turbulent natural convection (roadmap step 15). In a turbulent flow a scalar diffuses with
  κ + ν_t/σ_t, σ_t being its turbulent Prandtl number (`Scalar(...; turbulent_prandtl)`, 0.9 by
  default), and a buoyant scalar's stratification produces k at the rate G = ν_t B,
  B = −b·∇c/σ_t, or destroys it where the fluid is stably stratified. The k-ε models add
  C1 C3 (ε/k) G to ε's equation, with C3 = tanh(|u_b|/|u_⊥|), and the k-ω models the term this
  becomes in ω's; Spalart–Allmaras has no buoyancy term. MAC2 takes the variable diffusivity as it
  takes a variable viscosity, RK3-CN taking a constant part of it implicitly in a
  predictor–corrector (`scalar_diffusion!` in the interface). Turbulent runs without scalars and
  laminar runs with them are unchanged, bit for bit.
- `DifferentiallyHeatedCavity(; ends = :conducting)`: the floor and the ceiling held at
  θ = 1/2 − x, falling linearly from the hot wall to the cold one.
- `manufactured_turbulence(; model, buoyancy, diffusivity, turbulent_prandtl)`: with a buoyancy, a
  buoyant manufactured scalar for every turbulence model, on the channel at Re = 100. MAC2
  converges at second order in velocity, pressure, the fields and the scalar (orders 1.92 to 2.37
  from N = 64 to 128).
- The turbulent tall cavity example: Betts & Bokhari's (2000) experiment, ERCOFTAC case 79, at
  Ra = 0.86 × 10⁶ and 1.43 × 10⁶ with Launder & Sharma's and Chien's models, k-ω, SST and
  Spalart–Allmaras, against the measured profiles of v and θ, which the script downloads (the
  database is licensed CC BY-NC-SA 4.0). On 32 × 256 cells every model settles; at mid-height
  Launder & Sharma's model puts the peaks of v a third below the measured and Chien's 16% and 22%
  below, k-ω 12% above, SST 22% and 20% and Spalart–Allmaras 47% and 42%, all but Chien's within
  10.4% of the larger peaks near the ends; SST and Spalart–Allmaras follow the stratification near
  the ends within 0.023 in θ but stratify the isothermal core.

### Changed

- CI runs the test suite on macOS in one job per Julia version, two jobs where there were six, and
  in its three parallel groups on Linux only. macOS runners are scarce: with a job per group the
  runs waited for them, and GitHub often cancelled one before it started, which failed the run and
  kept a release untagged until the job was run again.
- CI's jobs that measure coverage no longer run the long validations, which coverage slows several
  times over: on pushes to master group 3's coverage job took 35 minutes with them, and the release
  waited for it. The other jobs still run them, on both Julia versions.

### Fixed

- The k-ε model's eddy viscosity is zero at a ghost cell whose ε is not positive, as where an inflow
  meets a wall with wall functions and the wall cell's ε exceeds twice the inflow's. ε was taken as
  the smallest positive number there, which made ν_t astronomically large and the run fail.

## [0.6.0] - 2026-12-18

The discontinuous Galerkin spectral element method (the roadmap's DGSEM phase, D1 to D4):
`DGSEM(Kx, Ky, p)` solves the flows on a rectangle of Kx × Ky elements with a velocity of degree
p, under every time scheme, with every boundary condition MAC2 imposes, transported scalars and
buoyancy. Against manufactured solutions the velocity's and the scalars' errors fall at order
p + 1 with the elements' size, and the velocity's exponentially with p. It is validated on the
benchmarks MAC2 is: the lid-driven cavity, the backward-facing step and the four buoyancy
examples. It does not yet take a variable viscosity or density, or elements of unequal sizes.

### Added

- The DGSEM's operators (DGSEM phase, D1): `DGSEM(K, p)` solves the cavity's flows on K × K square
  elements, the velocity of degree p at the Legendre–Gauss–Lobatto nodes and the pressure of
  degree p − 1 at the Gauss nodes (equal degrees are not inf-sup stable). Convection is
  skew-symmetric with a local Lax–Friedrichs flux, the viscous term is the symmetric interior
  penalty Laplacian, and the walls enter weakly. The projection inverts the divergence of the
  discrete gradient, so the velocity is divergence-free to rounding; it and RK3CN's viscous
  step are direct solves by fast diagonalization. Every time scheme runs on it, with default steps
  from the spectral radii of its operators and safety factors measured on the cavity. Against the
  generic manufactured solution the velocity's error falls at order p + 1 or faster with the
  elements' size (5.43 at p = 4, from 16 × 16 elements to 32 × 32) and exponentially with p (3.0e-6
  on 4 × 4 elements of degree 8), and the time schemes keep their orders. On the cavity at
  Re = 1000, 8 × 8 elements of degree 8 come within 1.5e-3 (u) and 1.6e-3 (v) of Botella &
  Peyret's centrelines. The DGSEM imposes the cavity's walls, without scalars or a variable
  viscosity or density. `studies/dgsem_mms.jl` and `studies/dgsem_stability.jl` run the
  verification and the stability margins.
- `IncompressibleCFD.point_value(st, A, x, y)` evaluates a DGSEM velocity component's polynomial
  anywhere in the domain of the state `st`. The cavity example scores DGSEM solutions with it, and
  its CI check runs the DGSEM against Ghia et al. at Re = 100 and against Botella & Peyret at
  Re = 1000.
- Rectangles for the DGSEM (DGSEM phase, D2): `DGSEM(Kx, Ky, p)` covers the problem's domain,
  `[0, Lx] × [0, Ly]`, with Kx × Ky elements of Lx/Kx by Ly/Ky, which need not be square, and
  `DGSEM(K, p)` is `DGSEM(K, K, p)`. Against the generic manufactured solution on 2 × 1 and 1 × 2,
  with square elements and with elements of aspect ratio 2, the velocity's error falls at order
  p + 1 or faster (5.00 to 6.44 at p = 4, from 8 to 16 elements along the short side), and runs
  with x and y exchanged are each other's transposes to rounding. On the unit square the runs are
  unchanged bit for bit. `studies/dgsem_mms.jl` runs the rectangles, and
  `studies/stokes_eigenvalue.jl` the DGSEM's slowest Stokes decay rate.
- Boundary conditions per side for the DGSEM (DGSEM phase, D3): the DGSEM imposes every condition
  MAC2 does, on each side: no-slip walls moving along themselves in time, free-slip walls,
  periodic sides, inflows of any velocity in time, and outflows. Each enters weakly, with its data
  at the time each operator is taken: the Laplacian's Nitsche terms impose a given velocity, the
  divergence a given normal velocity and the gradient an outflow's p = 0, so the projection stays
  exact, and the convective flux sees a wall's mirror image, an outflow's interior or an inflow's
  data. Through each kind of side the velocity's error falls at order p + 1 (4.40 to 4.97 at
  p = 3, from 4 × 4 elements to 16 × 16). The flows with exact solutions converge at order p + 1 in
  velocity and about p in pressure, with no corner singularity where an inflow meets another side,
  and both Poiseuille flows are reproduced to rounding. On 60 × 4 elements of degree 8 the
  backward-facing step at Re = 800 has Gartling's reattachment points, lower eddy's ψ and
  vorticities to the digits he gives. With the cavity's walls the runs are unchanged bit for bit.
  The examples of the exact solutions and the backward-facing step run the DGSEM, and their CI
  checks with it.
- Scalars and buoyancy for the DGSEM (DGSEM phase, D4): the DGSEM transports scalars, with every
  condition MAC2 gives one, and lets them push the flow through `Buoyancy`. Each scalar is of degree
  p at the velocity nodes. A reconstruction of the velocity, continuous across the faces and
  divergence-free at every node, carries it with an upwind flux, so a uniform scalar stays uniform
  and the scalar is conserved but for what crosses the sides. Its diffusion is the interior penalty
  Laplacian, implicit under RK3CN, and the buoyancy acts exactly at the nodes. Against the
  manufactured scalars the scalar's error falls at order p + 1 (3.96 to 4.21 at p = 3, from 4 × 4
  elements to 8 × 8), and against the coupled manufactured solutions the velocity's and the scalar's
  do too (3.93 and 3.98); the time schemes keep their orders. `wall_gradient` gives the DGSEM's
  normal derivative at the nodes along a side, and the fluxes through a closed box's walls add up to
  the rate of change of the scalar's total. The four buoyancy examples validate the DGSEM against
  MAC2's references: on 16 × 16 elements of degree 8 the differentially heated cavity at Ra = 10⁶
  has Hortmann et al.'s Nusselt numbers to four or five digits and Le Quéré's ψ to the digits he
  gives, on 2 × 1 elements of degree 7 the onset of Rayleigh–Bénard convection is within 0.001 of
  1707.762, and on 4 × 32 elements of degree 8 the tall cavity oscillates with Xin & Le Quéré's
  period to 0.015% and their amplitudes to 1.5%. Their CI checks run the DGSEM, and
  `examples/dgsem.jl` holds the helpers that score its solutions. Runs without scalars, and MAC2's
  with them, are unchanged bit for bit.

### Changed

- CI runs the test suite in three groups, as parallel jobs: on one machine the longest takes 6
  minutes, where the whole suite took 14.5. Most of the time is compilation, which each job repeats,
  so the files that run the same code share a group. `TEST_GROUP=1`, `2` or `3` runs one group, and
  without it every group runs; the summary gives each file's time and those of its test sets.
  Pushes to master, a weekly run and manual runs add the long validations (`THOROUGH=1`), so a
  release is tagged only once they pass: the backward-facing step on the DGSEM, which pull requests
  no longer run, and on 960 × 32 cells, which no CI job ran before. The DGSEM's allocation tests
  take every problem and mixture of sides under RK3CN and the other schemes on one configuration,
  and the scalars' time-order tests, which those with buoyancy repeat, are gone.

### Fixed

- RK3CN no longer diverges when both the viscosity and the density vary, as it did at its default
  step from 64 × 64 cells on: a Carreau fluid or a steady ν(x, y), each varying tenfold, in a fluid
  whose density varied by as little as ±10%. Its pressure update corrects for the Crank–Nicolson
  half of the viscous term with that term's own coefficient on a gradient where the pressure
  lives, 2ν/ρ for the stress and ν/ρ for a constant ν over a variable density, through a new
  interface method, `update_pressure_variable!`. It took the viscosity solved for implicitly, 1.2
  times the largest ν/ρ, and so passed up to twice an error of the pressure on to the next step's
  extrapolated pressure, where it grew.
- RK3CN keeps a fluid at rest under a body force at rest, as the explicit schemes do: a fluid
  stratified under gravity, or a layer heated from below in its conduction state. Its first step
  now starts from the pressure that balances the initial state, found by a projected Euler step.
  From the pressure zero, its implicit viscous solve set such a fluid moving next to no-slip walls
  (by 2 × 10⁻⁴ after one step on 32 × 32 cells, 10⁻³ in a Rayleigh–Bénard box), the motion then
  decaying on the viscous time scale. That first step also dominated RK3CN's time error on the
  manufactured flows that change in time: at its default step its velocity error is now 9 to 16
  times smaller on 32 × 32 cells (1.1 to 1.4 times with a variable density). With it gone, the
  third-order part of RK3CN's error shows at the default steps of coarse grids, where its measured
  order now exceeds 2 (2.55 on 16 × 16 cells, 2.02 on 32 × 32).
- Euler and AB2 no longer limit the step of a scalar convected by a TVD limiter to 2κ/U² and
  κ/U², which central convection needs and a limiter does not: without diffusion such a scalar had
  no default step, and `simulate` asked for `dt`. Its step is now the velocity's, unless its
  diffusion needs a smaller one, and at it the limiter keeps the scalar within its bounds. With
  central differences or a blend, the error now says that a limiter, or RK3 and RK3CN, give one.

## [0.5.0] - 2026-12-14

Variable properties and stretched grids (roadmap phase 3, steps 8 to 10): a viscosity that varies
in space, in time and with the rate of strain, validated on Bingham plastics and power-law fluids
in the lid-driven cavity; a variable density, prescribed or carried by the flow, with a pressure
equation that keeps its constant coefficient; and stretched grids, cells clustered toward the
sides or laid out by a map. Each is verified at second order in velocity against manufactured
solutions through every kind of side.

### Added

- Variable viscosity (roadmap step 8): `WithViscosity(pb, model)` gives any problem a viscosity that
  varies with position, time and the strain rate γ̇ = √(2 S:S), the viscous term becoming
  ∇·[2ν S(u)]. The models are `PrescribedViscosity(f; bounds)`, `PowerLaw(; consistency, index,
  bounds)`, `Bingham(; viscosity, yield_stress, regularization)` (Papanastasiou's regularization)
  and `Carreau(; zero_shear, infinite_shear, time, index)`; a `ViscosityModel` of one's own is
  called as `model(x, y, t, γ̇)` and gives its bounds with `viscosity_bounds`. MAC2 takes the normal
  stresses at the cell centres and the shear stress at the nodes, each with the model's viscosity
  there (`supports_variable_viscosity` and `stress_divergence!` in the interface). Euler, AB2 and
  RK3 take the stress explicitly, with a default step from the model's bounds; RK3CN takes 1.2
  times the largest viscosity implicitly by the same fast solves and the rest explicitly, in a
  predictor–corrector. Runs without a model are unchanged, bit for bit. MAC4 and the DGSEM refuse a
  variable viscosity.
- `manufactured_viscosity(pb; viscosity, a)`: a manufactured solution with a variable viscosity for
  any problem with an exact solution, by default ν(1 + a sin(2πx/Lx + 0.3) cos(2πy/Ly + 0.7)).
  Against it MAC2 converges at second order in velocity through every kind of side, with a
  prescribed viscosity and with a Carreau fluid, and in pressure too except in the corners where an
  inflow meets another side, as with a constant viscosity; the time schemes keep their orders.
  `studies/viscosity_mms.jl` runs the study.
- `examples/non_newtonian_cavity/`: Bingham plastics in the lid-driven cavity against Syrakos,
  Georgiou & Alexandrou, in creeping flow at Bn = 2 (2013) and at Re = 1000, Bn = 10 (2014), and
  power-law fluids at Re = 100 and 500 against Neofytou (2005) and Li et al. (2014). At Re = 1000
  the centreline on 256 × 256 cells is within 6.4e-4 of Syrakos et al.'s 2048 × 2048 solution,
  closer than their own 512 × 512 one; the power-law vortex centres are within 0.0065 of
  Neofytou's and 0.0039 of Li et al.'s. The CI check runs both Bingham cases on 32 × 32 cells and
  the power laws at Re = 100 on 32 × 32 and 64 × 64.
- Variable density (roadmap step 9): `WithDensity(pb, model)` gives any problem a density that
  varies in space and time, the momentum equation becoming ∂u/∂t + u·∇u = (1/ρ)(−∇p +
  ∇·[2ν S(u)]) + f, with ρ relative to the reference density by which p and ν are divided. The
  models are `PrescribedDensity(f; bounds)`, f(x, y, t), and `ScalarDensity(f; bounds)`, f of the
  transported scalars, so that the flow carries the density: with `ScalarDensity(c -> c.ρ)` and no
  diffusivity, the scalar ρ obeys the mass balance ∂ρ/∂t + u·∇ρ = 0. MAC2 keeps its
  constant-coefficient pressure solve, splitting the pressure term as Dodd & Ferrante (2014) do:
  the predictor takes (1/ρ)∇p̂, p̂ extrapolated by the same (sub)step's increment in the previous
  step, and the projection the rest. The pressure term's density is the mean of the (sub)step's
  start and end ones, and the first projection of a run is repeated until it is the projection
  with the coefficient 1/ρ. The viscous term is divided by ρ. Euler stays first order in time and
  the other schemes are second order, RK3 included. Runs without a density are unchanged, bit for
  bit. MAC4 and the DGSEM refuse a variable density (`supports_variable_density`, with
  `update_density!`, `divide_by_density!`, `add_pressure_acceleration!` and `settle_pressure!`, in
  the interface).
- `manufactured_density(pb; density, a, transient)`: a manufactured solution with a variable
  density for any problem with an exact solution, its force f/ρ + (1 − 1/ρ) Du/Dt keeping the
  solution exact; by default ρ = 1 + a sin(2πx/Lx + 0.5 + ωt) cos(2πy/Ly + 0.9), with ω = 1 if
  `transient`. Against it MAC2 converges at second order in velocity through every kind of side,
  the density at rest, travelling, or carried by the flow as a scalar, and in pressure too except
  in the corners where an inflow meets another side, as with a constant density. In time Euler is
  first order and AB2 second, and RK3 and RK3CN fall toward second order. `studies/density_mms.jl`
  runs the study. `manufactured_viscosity` now refuses a problem with a density: with both,
  `manufactured_density` takes `manufactured_viscosity`'s problem.
- Stretched grids (roadmap step 10): `MAC2(Nx, Ny; x, y)` spaces the cells along each direction by
  a `Spacing`: `UniformSpacing()`, the default; `ClusteredSpacing(β; toward = :both)`, clustered
  by a hyperbolic tangent of strength β toward both ends of the direction or toward one side
  (`:west`, `:east`, `:south` or `:north`); or `MappedSpacing(s)`, the faces at L s((i − 1)/N) for
  an increasing map s of [0, 1] onto itself. MAC2's kernels take each control volume's own widths.
  The velocity that carries the flux through a side of a face's control volume is the mean of the
  two cells' velocities weighted by their widths, so central convection still conserves kinetic
  energy. Along a stretched direction the direct solves take the dense branch of the solver layer,
  `DenseLine(A, ω)` diagonalizing each second difference symmetrized by its control volumes'
  widths; along a uniform one they keep the fast transforms. The default step follows the
  narrowest cells, and the centreline profiles interpolate where the middle of the domain is not a
  face. Runs on uniform grids are unchanged, bit for bit. `psolver = :cg` takes uniform cells
  only, and MAC4 and the DGSEM keep uniform cells.
- Against manufactured solutions MAC2 converges at second order on stretched grids, in velocity
  through every kind of side and in pressure too except in the corners where an inflow meets
  another side, as on uniform cells; with a transported scalar, a variable viscosity and a variable
  density too, and the time schemes keep their orders. `studies/stretched_mms.jl` runs the study,
  with Stokes' second problem and the lid-driven cavity at Re = 1000 on clustered cells.

### Changed

- `Grid(Nx, Ny, Lx, Ly, ends; x, y)` takes the spacings and holds an axis per direction, `xaxis`
  and `yaxis` (a `UniformAxis`, or a `StretchedAxis` with the faces, cell centres, widths and the
  gaps across the faces); its `dx` and `dy` are NaN along a stretched direction.
  `cell_centres(grid)` and `cell_faces(grid)` give the positions along each direction.

### Fixed

- V's ghost values beyond a closed west or east side in the south and north rows are set again
  after an inflow on the south or north side, which used to leave them stale. Nothing read them
  before the variable viscosity's corner shear rates.

## [0.4.0] - 2026-12-10

Scalars and heat transfer (roadmap phase 2, steps 6 and 7): transported scalars, verified at
second order through every kind of side, and Boussinesq buoyancy, validated on natural convection
in a cavity heated from the side up to Ra = 10⁸, Rayleigh–Bénard convection, mixed convection in
a lid-driven cavity and the oscillating 8:1 tall cavity.

### Added

- Transported scalars (roadmap step 6): `Scalar(; diffusivity, bcs, source, initial, exact)`, with
  a condition per side, `Dirichlet` (the value), `Neumann` (the outward normal derivative) or
  `Periodic` where the flow is periodic. A problem declares its scalars with `scalars(pb)`, or
  `WithScalars(pb, (; T = ...))` adds them to any problem. MAC2 transports any number of them,
  convected in flux form with its velocity's scheme or its own (`MAC2(...; scalar_scheme)`), the
  TVD limiters keeping a front within its bounds, and diffused explicitly or, with RK3CN,
  implicitly by fast transforms. The flow is unchanged by them, bit for bit; the default step
  accounts for each one's diffusivity, and a steady run waits for them too. MAC4 and the DGSEM
  refuse problems with scalars.
- `manufactured_scalar(pb; diffusivity, sides)`: a manufactured scalar for any problem with an
  exact velocity, with Dirichlet, Neumann or periodic sides. Against it MAC2 converges at second
  order through every kind of side, with central and with TVD convection, and the time schemes
  keep their orders. `mms_convergence` and `mms_temporal_order` report each scalar's errors and
  orders (`ec`, `order_c`); `studies/scalar_mms.jl` runs the study.
- Boussinesq buoyancy (roadmap step 7): a `Scalar` with `buoyancy = Buoyancy(; expansion,
  gravity, reference)` pushes the flow with the body force −β(c − c₀)g. MAC2 applies it at each
  velocity face from the two cells either side, with the other explicit terms
  (`supports_buoyancy` and `add_buoyancy!` in the interface); MAC4 and the DGSEM refuse it. A
  scalar without a buoyancy stays passive, the flow unchanged by it bit for bit.
- `DifferentiallyHeatedCavity(; Ra, Pr, H)` and `RayleighBenard(; Ra, Pr, L, periodic,
  perturbation)`: natural convection in free-fall units, in a cavity heated from the side (`H`
  times as tall as it is wide) and in a layer heated from below, periodic or boxed in by
  insulated walls. Their velocity scales, for the default step, bound |u| + |v| over a run from
  rest, and the cavity's grows with its height as H^(2/3).
- `wall_gradient(state, name, side)`: a scalar's derivative along a side's outward normal, as the
  diffusive flux through the side takes it, for local Nusselt numbers.
- `manufactured_buoyancy(pb; buoyancy, kw...)`: a coupled manufactured solution, an exact flow
  carrying a manufactured scalar that pushes it. Against it MAC2 converges at second order through
  every kind of side, and the time schemes keep their orders; `studies/buoyancy_mms.jl` runs the
  study.
- `simulate(...; callback)`: called as `callback(state, t, it)` after every step, to record a
  run's history.
- `examples/differentially_heated_cavity/`: natural convection in a square cavity heated from the
  side at Ra = 10³–10⁸, against de Vahl Davis (1983), Hortmann, Perić & Scheuerer (1990) and Le
  Quéré (1991). Extrapolated from three grids, the mean Nusselt numbers agree with Hortmann et al.'s
  to 0.003% at Ra = 10⁴–10⁶, ψ and Nu with Le Quéré's to the digits he gives at 10⁷, and Nu and the
  velocity maxima with his to 0.08% at 10⁸. The CI check runs Ra = 10³–10⁵ on 32 × 32 cells.
- `examples/rayleigh_benard/`: the onset of convection between rigid plates, whose critical Ra
  converges at second order to 1707.760 (linear theory: 1707.762), and Ouertatani et al.'s (2008)
  box heated from below at Ra = 10⁴–10⁶, its Nusselt numbers within 0.07% of theirs. The CI check
  runs the onset on 16 and 32 cells and the box at Ra = 10⁴ on 32.
- `examples/mixed_convection/`: Iwatsu, Hyun & Kuwahara's (1993) lid-driven cavity with a hot lid
  over a cold floor at Re = 100–1000 and Gr = 10²–10⁶; the lid's Nusselt number is within 1.2% of
  Sharif's (2007) in five of his six cases. The CI check runs Re = 100 on 32 cells.
- `examples/tall_cavity/`: the 8:1 cavity of Christon, Gresho & Sutton (2002) at Ra = 3.4 × 10⁵,
  steady on 32 × 256 cells and damped on 64 × 512, periodic on 128 × 1024 with a period of 3.418
  (Xin & Le Quéré: 3.4115). The CI check runs its first 20 time units on 16 × 128 cells.

### Changed

- Releases come once per roadmap phase, when all its steps have merged: 0.4.0 after steps 6
  and 7.
- The examples share their helpers in `examples/common.jl`: bilinear interpolation from any field
  of the MAC grid, extrema of profiles and fields, the stream function, the vorticity and
  Richardson extrapolation, moved there from the lid-driven cavity's and the backward-facing
  step's helpers.

## [0.3.0] - 2026-12-09

The laminar backward-facing step (roadmap step 5): Gartling's (1990) step at Re = 800, validated
by a grid-convergence study, and a fix for the outflow instability it exposed.

### Added

- `BackwardFacingStep` problem: Gartling's (1990) backward-facing step at Re = 800, the standard
  test of an outflow condition. Extrapolated from grids of 32 to 128 cells across the channel, the
  steady flow's separation and reattachment points are within 1% of the values reported by
  Gartling (1990), Gresho et al. (1993), Keskar & Lyn (1999) and Grigoriev & Dargush (1999), and
  its eddy-centre stream functions within 2e-4.
- `examples/backward_facing_step/`: the grid-convergence study, profiles against Erturk (2008),
  outlet-position sensitivity, and a CI check at N = 16 (480 × 16 cells, about 10 s).

### Fixed

- An outflow where the flow leaving is not yet fully developed no longer lets a checkerboard grow
  there until the run diverges (at Re = 800 behind a backward-facing step, within 15 time units).
  MAC2's convective fluxes now continue the velocity normal to an outflow linearly beyond it, where
  they took its mirror image, so the control volume of a face on the outflow balances mass as the
  cells inside do. Results with walls, inflows and periodic sides are unchanged bit for bit.

## [0.2.0] - 2026-12-08

Boundary conditions per side (roadmap step 4): each side of the domain takes its own condition,
which MAC2 imposes, verified against seven flows with exact solutions. Requires Julia 1.10 or
later.

### Added

- Boundary conditions per side. A problem gives one for each side with `boundary_conditions(pb)`:
  - `NoSlip`: a wall, moving along itself, in time too;
  - `FreeSlip`;
  - `Periodic`;
  - `Inflow`, with any velocity profile;
  - `Outflow`.

  MAC2 imposes them all, except that its conjugate-gradient pressure solver (`psolver = :cg`)
  takes walls and inflows only. MAC4 and the DGSEM refuse any but the cavity's walls.
- Problems with exact solutions:
  - `TaylorGreenVortex`, with free-slip walls or periodic;
  - `CouetteFlow`;
  - `PoiseuilleFlow`, periodic with a body force, or between an inflow and an outflow;
  - `KovasznayFlow`;
  - `StokesSecondProblem`.
- The example `examples/exact_solutions/`: MAC2's convergence to each of these flows, with a CI
  check.

### Changed

- MAC2's grid records how each side ends it: closed, open at an outflow, or wrapped around a
  periodic pair. From that come its unknowns, its stencils beyond the arrays and the solver
  layer's lines. With the cavity's walls the kernels repeat the earlier arithmetic, so the
  cavity's results are unchanged bit for bit.

## [0.1.0] - 2026-12-07

First release: the lid-driven cavity, verified and validated, behind an interface that separates
problems, spatial discretizations and time schemes (roadmap steps 1–3). Requires Julia 1.10 or
later.

### Added

- `simulate(problem, discretization, timescheme)`, with `solve_cavity` as a shorthand for the
  cavity: steady runs to a residual tolerance, or transient runs that end exactly at `tend`.
- Problems on any rectangle `[0, Lx] × [0, Ly]`: `LidDrivenCavity`, with an optional smooth lid
  ramp-up, and `ManufacturedSolution`, steady or transient, symmetric or generic.
- `MAC2`: second-order staggered finite volumes with `Nx × Ny` cells; central, blended (`Blend`) or
  TVD-limited convection (`VanLeer`, `Koren`, `Minmod`, `Superbee`, `MC`); the pressure by a fast
  cosine transform, or by conjugate gradients (`psolver = :cg`).
- `MAC4`: fourth-order staggered finite differences on the unit square, with its pressure and
  viscous systems solved by fast diagonalization.
- `DGSEM(K, p)`: the skeleton of a nodal discontinuous Galerkin discretization (basis, state,
  problem data); its operators are still to be written.
- Time schemes `Euler`, `AB2`, `RK3` and `RK3CN` (Crank–Nicolson viscosity), each with a default
  step.
- One solver layer for the exact pressure and viscous solves, by fast diagonalization with FFTW
  transforms or dense eigendecompositions (`src/mac/solvers.jl`).
- Verification helpers `mms_convergence` and `mms_temporal_order`.
- The lid-driven cavity example, validated against Ghia, Ghia & Shin (1982) at Re = 100 and
  Botella & Peyret (1998) at Re = 1000, with its reference data and a CI check; numerical studies
  in `studies/`.

[Unreleased]: https://github.com/Yuvraj2710/IncompressibleCFD/compare/v0.9.0...HEAD
[0.9.0]: https://github.com/Yuvraj2710/IncompressibleCFD/compare/v0.8.0...v0.9.0
[0.8.0]: https://github.com/Yuvraj2710/IncompressibleCFD/compare/v0.7.0...v0.8.0
[0.7.0]: https://github.com/Yuvraj2710/IncompressibleCFD/compare/v0.6.0...v0.7.0
[0.6.0]: https://github.com/Yuvraj2710/IncompressibleCFD/compare/v0.5.0...v0.6.0
[0.5.0]: https://github.com/Yuvraj2710/IncompressibleCFD/compare/v0.4.0...v0.5.0
[0.4.0]: https://github.com/Yuvraj2710/IncompressibleCFD/compare/v0.3.0...v0.4.0
[0.3.0]: https://github.com/Yuvraj2710/IncompressibleCFD/compare/v0.2.0...v0.3.0
[0.2.0]: https://github.com/Yuvraj2710/IncompressibleCFD/compare/v0.1.0...v0.2.0
[0.1.0]: https://github.com/Yuvraj2710/IncompressibleCFD/releases/tag/v0.1.0
