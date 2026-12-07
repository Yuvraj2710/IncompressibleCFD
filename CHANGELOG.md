# Changelog

All notable changes to IncompressibleCFD.jl are listed here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow
[Semantic Versioning](https://semver.org/spec/v2.0.0.html). Before 1.0, each step of the
[roadmap](ROADMAP.md) is released as a new minor version, since any step may change the API, and
fixes between steps as patch versions.

Each pull request adds its changes under Unreleased. A release is a pull request that sets the new
version in Project.toml and moves those entries under a heading for it, with the date. Once it is
merged and CI passes on master, the Release workflow tags the commit and publishes the section as
the release notes.

## [Unreleased]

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

[Unreleased]: https://github.com/Yuvraj2710/IncompressibleCFD/compare/v0.1.0...HEAD
[0.1.0]: https://github.com/Yuvraj2710/IncompressibleCFD/releases/tag/v0.1.0
