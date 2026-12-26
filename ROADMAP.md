# Roadmap

IncompressibleCFD.jl is growing from a validated lid-driven cavity solver into a framework for
incompressible flow in 2D and 3D: general domains and boundary conditions, heat transfer, turbulence
models (RANS first, LES later) and multiphase models. Every model ships as an example with
**verification** (an exact or manufactured solution, and the observed order of accuracy) and
**validation** (agreement with published benchmark data).

Each numbered step below is one pull request with its tests. Steps move to [Done](#done) as they
merge, and each phase is released as a new minor version once all its steps have merged
([CHANGELOG.md](CHANGELOG.md)).

## Principles

- **Verified and validated.** A model is finished when it reaches its design order on an exact or
  manufactured solution and matches a published benchmark. Reference data lives in the repository
  with its source; data whose licence forbids that is downloaded by the script instead.
- **Examples first.** Each case is a folder `examples/<case>/` with scripts, its reference data
  and a short README. A coarse version, `test.jl`, runs in CI in seconds; the full study is run by
  hand.
- **Structured grids.** 2D staggered Cartesian grids, uniform or stretched. Bodies come through
  immersed boundaries rather than unstructured meshes, and 3D comes once the 2D framework is
  complete. This keeps the exact fast solvers (FFT and fast diagonalization).
- **MAC2 first.** New physics is implemented in MAC2, and in MAC4 where fourth order pays off.
  New interface methods are optional and fail with an error naming the missing feature, so the
  DGSEM discretization keeps working against the current contract.

## Done

- Lid-driven cavity with three discretizations: MAC2 (central or TVD convection), MAC4 (fourth
  order), DGSEM (spectral elements of any degree).
- Time schemes Euler, AB2, RK3 and RK3-CN; exact pressure and viscous solves by fast cosine/sine
  transforms (MAC2) and fast diagonalization (MAC4, DGSEM).
- Verification: manufactured solutions (second and fourth order in space, temporal orders), the
  slowest Stokes eigenvalue.
- Validation: Ghia, Ghia & Shin (1982) at Re = 100; Botella & Peyret (1998) at Re = 1000.
- Step 1, examples layout: [examples/](examples/) with one folder per case (README, scripts,
  reference data, CI check), found and run by the test suite; a gallery in the README. The
  lid-driven cavity is the first; the convergence, stability and cost studies of the numerics
  are in [studies/](studies/).
- Step 2, rectangular domains: a problem is posed on [0, Lx] × [0, Ly] (`domain(pb)`) and
  `MAC2(Nx, Ny)` covers it with cells of Δx × Δy, square or not; the kernels and the fast solvers
  take both spacings, and on square grids they repeat the earlier arithmetic bit for bit. Verified
  by manufactured solutions on 2:1 rectangles in both orientations (second order with square and
  with 2:1 cells), by the slowest Stokes decay rate of the 2:1 rectangle (second order towards a
  Rayleigh–Ritz value), and by exchanging x and y, which, with the walls at rest, maps every
  operator and whole runs to their transposes to rounding. MAC4 and the DGSEM keep the unit square
  (`supports_domain`).
- Step 3, solver layer: [src/mac/solvers.jl](src/mac/solvers.jl). A line solver diagonalizes a 1D
  operator once: `FFTLine` with the FFTW transform that matches where the unknowns sit (cell
  centres or faces) and how each end closes (Neumann, Dirichlet, periodic), nine cases tabulated
  in the file; `DenseLine` with a dense eigendecomposition, for any operator with real eigenvalues.
  `FastDiag` combines two lines, fast or dense, into exact Poisson and Helmholtz solves (fast
  diagonalization). MAC2's cosine and sine transforms and MAC4's dense solves now run on it, MAC2
  bit for bit as before and MAC4 to rounding. Verified: each line reproduces its operator assembled
  from the closures, and all 100 pairs of lines, in the four fast and dense mixes, invert L and
  I − cL to rounding, singular pairs included.
- Step 4, boundary conditions per side: a problem gives one per side, `boundary_conditions(pb)`,
  from `NoSlip` (a wall moving along itself, in time too), `FreeSlip`, `Periodic`, `Inflow` and
  `Outflow`.
  - **How MAC2 imposes them.** Each side ends MAC2's grid as closed, open (an outflow, whose
    normal faces are unknowns) or wrapped around (periodic). From that come the unknown faces,
    where the stencils read beyond the arrays, and how the solver layer's lines close. With the
    cavity's walls the kernels repeat the earlier arithmetic bit for bit.
  - **Verification.** Seven exact solutions in [examples/exact_solutions/](examples/exact_solutions/):
    the Taylor–Green vortex (periodic and with free-slip walls), Couette, Poiseuille (periodic, and
    inflow with outflow), Kovasznay at Re = 40 and Stokes' second problem. Also manufactured flows
    through each kind of side. All converge at second order, except the pressure within a few cells
    of the corners where an inflow meets another side, which is first order (see the notes below).
  - **Other discretizations.** MAC4 and the DGSEM refuse any but the cavity's walls.
- Step 5, laminar backward-facing step (Gartling 1990, Re = 800):
  [examples/backward_facing_step/](examples/backward_facing_step/). The outflow condition was the
  main test: an instability in the convective fluxes' mirror closure at the outflow was found and
  fixed (they now continue the velocity linearly beyond it; the viscous fluxes keep the mirror).
  - **Validation.** On grids of 16 to 128 cells across the channel, the separation and
    reattachment points (x₁, x₂, x₃) and the eddy-centre stream functions converge at observed
    orders of 1.6 to 3.7. Extrapolated, x₁ and x₃ are within 0.25% of Gartling's (1990) and x₂ is
    0.5% short, where Gresho et al. (1993), Keskar & Lyn (1999) and Grigoriev & Dargush (1999)
    agree with Gartling's to 0.2%. The vorticity at the eddy centres converges to values 1% and
    13% smaller than Gartling's; it changes steeply across each eddy, and at his reported centres
    ours is within 0.3% of his. Profiles are compared against Erturk (2008), who uses an inlet
    channel that makes his eddies about 3% shorter; Gartling's own profile table is in his
    paywalled paper.
  - **Outlet sensitivity.** Moving the outflow from x = 40 to x = 15 changes the velocity upstream
    of x = 10 by at most 3e-6, and the eddy diagnostics not at all in the digits shown. L = 30 is
    more than sufficient.
- Step 6, transported scalars: `Scalar` (diffusivity, source, initial value, exact solution) with
  a condition per side, `Dirichlet`, `Neumann`, or `Periodic` where the flow is; a problem declares
  them with `scalars(pb)`, or `WithScalars` adds them to any problem.
  - **How MAC2 transports them.** At the cell centres, with a ghost layer that carries each side's
    condition. Convected in flux form through the velocity's faces by any convection scheme
    (`scalar_scheme`), the limiters taking the ghosts as their far neighbours, so they stay second
    order up to every side. Diffused by the five-point Laplacian, implicitly with RK3-CN (a direct
    solve per scalar on the solver layer). The scalars are passive: the flow is unchanged by them
    bit for bit, and runs without them repeat the earlier arithmetic bit for bit.
  - **Verification.** Manufactured scalars carried by exact flows through every kind of side
    converge at second order with central and van Leer convection (orders 1.96 to 2.36 from
    N = 64 to 128), and the time schemes keep their orders (Euler 1.05, AB2 2.00, RK3 3.11,
    RK3-CN 2.00). A front between 0 and 1 stays within its bounds to 6e-14 with every limiter.
  - **Other discretizations.** MAC4 and the DGSEM refuse problems with scalars
    (`supports_scalars`).
- Step 7, Boussinesq buoyancy: a scalar with a `Buoyancy` (expansion β, gravity g, reference c₀)
  pushes the flow with the body force −β(c − c₀)g; `DifferentiallyHeatedCavity` and
  `RayleighBenard` set up natural convection in free-fall units, and `wall_gradient` gives local
  Nusselt numbers.
  - **How MAC2 applies it.** At each velocity face, from the mean of the two cells either side,
    with the other explicit terms at each (sub)step's start. The force is exact for a linear
    scalar, so a layer heated from below stays at rest in its conduction state, the pressure taking
    up its buoyancy to within 1e-10.
  - **Verification.** Coupled manufactured solutions, an exact flow carrying a manufactured scalar
    that pushes it, converge at second order in both through every kind of side (orders 1.96 to
    2.00 from N = 64 to 128), the pressure too at a steady state, and the time schemes keep their
    orders (velocity and scalar: Euler 1.05 and 1.05, AB2 2.00 and 2.00, RK3 3.03 and 3.11, RK3-CN
    2.44 and 2.00; its velocity 2.06 on 32 × 32 cells).
  - **Validation.** Four examples, each extrapolated from three grids where the flow is steady:
    - [examples/differentially_heated_cavity/](examples/differentially_heated_cavity/): de Vahl
      Davis (1983) at Ra = 10³–10⁶ and Le Quéré (1991) up to 10⁸. The mean Nusselt numbers agree
      with Hortmann et al.'s (1990) to 0.003% at Ra = 10⁴–10⁶ and with Le Quéré's to 0.01% at
      10⁶–10⁸, ψ with his to 0.02% at 10⁶ and 10⁷, and the velocity maxima to 0.08% at 10⁸, though
      there the observed orders range from 0.51 to 3.28.
    - [examples/rayleigh_benard/](examples/rayleigh_benard/): the onset between rigid plates
      converges at second order to Ra_c = 1707.760 (linear theory: 1707.762); in Ouertatani et
      al.'s (2008) box at Ra = 10⁴–10⁶ the Nusselt numbers are within 0.07% of theirs and the
      velocity maxima within 0.33%.
    - [examples/mixed_convection/](examples/mixed_convection/): Iwatsu, Hyun & Kuwahara's (1993)
      lid-driven cavity with a hot lid over a cold floor. The lid's Nusselt number is within 1.2%
      of Sharif's (2007) in five of his six cases (1.7% below in the sixth) and within 2.4% of
      Abu-Nada & Chamkha's (2010); at Gr ≤ 10⁴ Iwatsu et al.'s own values lie 3% to 8% below all
      three.
    - [examples/tall_cavity/](examples/tall_cavity/): the 8:1 cavity at Ra = 3.4 × 10⁵ (Christon,
      Gresho & Sutton 2002). Steady on 32 × 256 cells and damped on 64 × 512, it oscillates on
      128 × 1024 with a period of 3.4180 against Xin & Le Quéré's 3.4115. The means of θ₁ and Nu
      are within 0.14% of theirs, and the amplitudes 14% to 16% smaller but in the same proportions
      (to 1.4%): this close to the bifurcation the amplitude converges slowly with the grid. The
      symmetry-breaking mode grows from rounding error to 1.5e-12 and then decays. ΔP₁₄'s mean has
      the opposite sign to the published reference's, as it has in the preprint of Gresho &
      Sutton's own contribution.
  - **Other discretizations.** MAC4 and the DGSEM refuse buoyancy, as they refuse scalars.
- Step 8, variable viscosity: `WithViscosity(pb, model)` gives any problem a viscosity that varies
  with position, time and the rate of strain, from `PrescribedViscosity`, `PowerLaw`, `Bingham`
  (Papanastasiou's regularization), `Carreau` or a `ViscosityModel` of one's own; the viscous term
  becomes ∇·[2ν S(u)].
  - **How MAC2 applies it.** The normal stresses at the cell centres and the shear stress at the
    nodes, each with the model's viscosity there. Euler, AB2 and RK3 take the stress explicitly,
    with a default step from the model's bounds. RK3-CN takes 1.2 times the largest viscosity
    implicitly, by the same fast solves as a constant one, and the rest explicitly in a
    predictor–corrector (see the notes below). Runs without a model repeat the earlier arithmetic
    bit for bit.
  - **Verification.** `manufactured_viscosity` keeps any exact solution exact in a fluid of
    variable viscosity. With a prescribed ν(x, y) varying by ±50% and with a Carreau fluid whose
    viscosity varies tenfold, MAC2 converges at second order in velocity through every kind of
    side (orders 1.91 to 2.03 from N = 64 to 128; 3.23 for the periodic Taylor–Green vortex in the
    Carreau fluid). The pressure converges at second order too, except in the corners where an
    inflow meets another side, where it is first order as with a constant viscosity. The time
    schemes keep their orders (Euler 1.05, AB2 2.00, RK3 3.04, RK3-CN 2.30; 2.05 on 32 × 32 cells).
  - **Validation.** [examples/non_newtonian_cavity/](examples/non_newtonian_cavity/):
    - Bingham plastics against Syrakos, Georgiou & Alexandrou. In creeping flow at Bn = 2 (2013),
      our centreline is within 9.7 × 10⁻⁴ of theirs on 256², and the two extrapolations within
      4.6 × 10⁻⁴. At Re = 1000, Bn = 10 (2014), it is within 6.4 × 10⁻⁴ of their 2048² solution on
      256², closer than their own 512² solution, and the mean |u| and |v| are within 0.16% and
      0.31% of theirs.
    - Power-law fluids at Re = 100 and 500, n = 0.5 to 1.5, against Neofytou (2005) and Li et al.
      (2014). On 256² the vortex centres are within 0.0065 of Neofytou's and 0.0039 of Li et al.'s,
      about as far as those two lie apart, and ψ is 1.2% to 2.2% stronger than Li et al.'s, the
      Newtonian case included. The most shear-thinning fluid, n = 0.5, converges slowly at
      Re = 500 (order 0.9 in ψ).
  - **Other discretizations.** MAC4 and the DGSEM refuse a variable viscosity
    (`supports_variable_viscosity`).
- Step 9, variable density: `WithDensity(pb, model)` gives any problem a density that varies in
  space and time, prescribed (`PrescribedDensity`) or a function of the transported scalars
  (`ScalarDensity`), so that the flow carries it; the momentum equation becomes
  ∂u/∂t + u·∇u = (1/ρ)(−∇p + ∇·[2ν S(u)]) + f.
  - **How MAC2 applies it.** The density lives at the cell centres, and a face takes the mean of
    the two cells either side. The viscous term is divided by the density at its own time and
    takes the variable viscosity's path even with a constant ν. The pressure term (1/ρ)∇p is split
    as Dodd & Ferrante (2014) do, so that the pressure equation keeps its constant coefficient and
    its fast solves: the predictor takes (1/ρ)∇p̂, p̂ extrapolated in time, and the projection the
    rest. The pressure term's density is the mean of the (sub)step's start and end densities, and
    the run's first projection is repeated until it is the projection with the coefficient 1/ρ
    (see the notes below). Euler stays first order in time and the other schemes are second order,
    RK3 losing its third. Runs without a density repeat the earlier arithmetic bit for bit.
  - **Verification.** `manufactured_density` keeps any exact solution exact in a fluid of variable
    density. With a density varying threefold, at rest or travelling across the domain, MAC2
    converges at second order in velocity through every kind of side (orders 1.91 to 2.00 from
    N = 64 to 128). The pressure does too (1.94 to 2.01), except in the corners where an inflow
    meets another side, where it is first order as with a constant density. With the density
    carried by the flow as a scalar without diffusion, the velocity, pressure and density converge
    at second order (2.00, 2.00 and 1.94). In time Euler is first order (1.06) and AB2 second
    (2.00), and RK3 and RK3-CN fall toward second order (2.05 and 2.51 on the smallest steps). A
    uniform density repeats the constant density's flow at ν/ρ, a fluid stratified in height stays
    at rest under gravity, and a simple shear is exact whatever the density.
  - **Other discretizations.** MAC4 and the DGSEM refuse a variable density
    (`supports_variable_density`).
- Step 10, stretched grids: `MAC2(Nx, Ny; x, y)` spaces the cells along each direction uniformly
  (`UniformSpacing`, the default), clustered toward one side or both by a hyperbolic tangent
  (`ClusteredSpacing(β; toward)`), or by a map of one's own (`MappedSpacing(s)`).
  - **How MAC2 applies it.** Each direction of the grid is an axis that holds its faces, cell
    centres, widths and the gaps across its faces, and every kernel takes each control volume's
    own widths. The velocity that carries the flux through a side of a face's control volume is
    the two cells' mean weighted by their widths, so central convection still conserves kinetic
    energy (see the notes below). Along a stretched direction the pressure, viscous and scalar
    solves take the dense branch of the solver layer, each second difference symmetrized by the
    widths of its control volumes; along a uniform one they keep the fast transforms. The default
    step follows the narrowest cells. Uniform grids repeat the earlier arithmetic bit for bit, and
    the conjugate-gradient pressure solver takes uniform cells only.
  - **Verification.** [studies/stretched_mms.jl](studies/stretched_mms.jl). On cells clustered
    toward both ends of each direction (β = 1.5), toward one side (β = 2), or laid out by maps (a
    cubic, and a geometric progression), MAC2 converges at second order in velocity through every
    kind of side (orders 1.84 to 2.09 from N = 64 to 128), and in pressure too (1.88 to 2.06),
    except in the corners where an inflow meets another side, as on uniform cells. So do a
    transported scalar diffused through the dense lines (2.00 to 2.09) and the flow of a fluid with
    a variable viscosity or density (velocity 1.99 to 2.09), and the time schemes keep their orders
    (Euler 1.06, AB2 2.00, RK3 2.99, RK3-CN 2.47). Cells of equal width laid out by a map repeat
    the uniform runs to rounding, central convection conserves kinetic energy to rounding, and a
    simple shear and a fluid stratified at rest stay exact.
  - **What clustering buys.** In Stokes' second problem, cells clustered toward the oscillating
    wall (β = 2) are 13.6 to 14.9 times as accurate as uniform ones at Re = 10, and 30 to 45 times
    at Re = 100. In the lid-driven cavity at Re = 1000 on 64 × 64 cells, β = 1.5 makes the
    centreline errors against Botella & Peyret 2.7 and 3.6 times smaller (u and v), in 3.5 times
    as many steps: the default step follows the narrowest cells.
  - **Other discretizations.** MAC4 and the DGSEM keep uniform cells.
- D1, DGSEM core operators: `DGSEM(K, p)` runs the cavity's flows with every time scheme, on K × K
  square elements, the velocity of degree p at the LGL nodes and the pressure of degree p − 1 at
  the Gauss nodes (equal degrees are not inf-sup stable).
  - **How it works.** Each linear operator is a 1D operator along x plus one along y
    ([src/dgsem/line.jl](src/dgsem/line.jl)). Convection is skew-symmetric with a local
    Lax–Friedrichs flux, the viscous term is the symmetric interior penalty Laplacian (penalty
    (p + 1)²/h), and the walls enter weakly. The divergence is minus the adjoint of the gradient,
    so the projection's operator is symmetric and separable, and fast diagonalization solves it
    exactly, leaving the velocity divergence-free to rounding; RK3-CN's viscous step is solved the
    same way. The default steps come from the 1D operators' spectral radii, with safety factors
    measured on the cavity that keep margins of at least 1.4
    ([studies/dgsem_stability.jl](studies/dgsem_stability.jl)).
  - **Verification.** [studies/dgsem_mms.jl](studies/dgsem_mms.jl). Against the generic
    manufactured solution (Re = 10) the velocity converges at order p + 1 or a little faster
    (3.28, 4.45 and 5.43 for p = 2, 3 and 4, from K = 16 to 32), the pressure at p + 1 (3.01, 3.98,
    4.98), and on 4 × 4 elements the velocity error falls exponentially with p, to 2.98e-6 at
    p = 8. The time schemes keep their orders (Euler 1.06, AB2 2.00, RK3 3.03, RK3-CN 1.99).
    Convection conserves the kinetic energy of continuous fields to rounding, the projection
    leaves a divergence at rounding, and runs with x and y exchanged are each other's transposes
    to rounding.
  - **Validation.** At Re = 100, 8 × 8 elements of degree 6 deviate from Ghia et al.'s table by
    5.02e-3 (u) and 9.24e-3 (v), MAC4's deviations on 64 × 64 cells to 4e-5: the table's own error.
    At Re = 1000, 8 × 8 elements of degree 7 (64 nodes a side) come within 2.50e-3 and 2.20e-3 of
    Botella & Peyret's centrelines, closer than MAC4 on 64 × 64 cells, and of degree 8 within
    1.54e-3 and 1.63e-3. On coarser meshes the largest errors are the velocities on the walls,
    imposed weakly.
  - **Other features.** The DGSEM covers the unit square with the cavity's walls, without scalars
    or a variable viscosity or density, until D2 to D4.
- D2, DGSEM on rectangles: `DGSEM(Kx, Ky, p)` covers the problem's domain, `[0, Lx] × [0, Ly]`,
  with Kx × Ky elements of Lx/Kx by Ly/Ky, square or not; `DGSEM(K, p)` is `DGSEM(K, K, p)`.
  - **How it works.** Each 1D line has its own length and element count: its weights scale with
    the length, its gradient, divergence and convective spectral radius inversely, and its
    Laplacian, with the penalty (p + 1)²/h of its own h, inversely with the length squared. The
    mesh, a line along x and one along y, is built from `domain(pb)`; the state carries it, and
    the workspace too, for the methods that get no state. The default step adds the two lines'
    spectral radii. On the unit square the runs repeat D1's bit for bit.
  - **Verification.** [studies/dgsem_mms.jl](studies/dgsem_mms.jl). Against the generic
    manufactured solution (Re = 10) on 2 × 1 and 1 × 2, with square elements and with elements of
    aspect ratio 2, the velocity converges at order p + 1 or faster (from 8 to 16 elements along
    the short side: 3.09–3.25 at p = 2, 4.01–4.78 at p = 3, 5.00–6.44 at p = 4) and the pressure at
    about p + 1 (2.93–4.06, 3.73–4.25, 4.79–5.05). Runs on 2 × 1 and on 1 × 2 with x and y
    exchanged are each other's transposes to rounding, with equal steps, under every time scheme.
    The slowest Stokes decay rate converges to the Rayleigh–Ritz value with p, with the same
    errors on 2 × 1 and 1 × 2 ([studies/stokes_eigenvalue.jl](studies/stokes_eigenvalue.jl)).
  - **Other features.** The DGSEM imposes the cavity's walls only, without scalars or a variable
    viscosity or density, until D3 and D4.
- D3, DGSEM boundary conditions per side: the DGSEM imposes every condition MAC2 does, on each
  side: no-slip walls moving along themselves in time, free-slip walls, periodic sides, inflows of
  any velocity in time, and outflows.
  - **How it works.** Each 1D line ends as the conditions say ([src/dgsem/line.jl](src/dgsem/line.jl)):
    Dirichlet where a side gives the velocity component (a wall's normal velocity, a wall's or an
    inflow's tangential one), Neumann where it leaves it free (the tangential velocity on a
    free-slip wall, both on an outflow), and periodic across periodic sides, through a face that
    joins the last element to the first. u and v each have a line along x and one along y, and the
    pressure's operators take those of the normal velocity: an outflow's p = 0 enters the gradient
    as a given normal velocity enters the divergence, so the divergence stays minus the gradient's
    adjoint and the projection exact. The sides' data enter at the time each operator is taken,
    through the Laplacian's Nitsche terms, the divergence, and the convective flux's exterior
    state, which mirrors the interior about a wall's velocity, repeats it on an outflow, and is an
    inflow's data. Mirrored there too, as Fehn, Wall & Kronbichler (2017) mirror every side with a
    given velocity, the inflow's Lax–Friedrichs penalty doubles: the convection's spectral radius
    then exceeded the default step's, and Kovasznay's flow diverged at it. With the cavity's walls
    the runs repeat D2's bit for bit.
  - **Verification.** [test/test_boundary_conditions.jl](test/test_boundary_conditions.jl),
    [test/test_dgsem.jl](test/test_dgsem.jl) and [examples/exact_solutions/](examples/exact_solutions/).
    The 1D operators stay adjoint and exact with every kind of end. Under the ten combinations of
    sides MAC2 is tested on, the viscous solve and the projection invert their operators to
    rounding, every operator commutes with translations on a periodic mesh and with the exchange
    of x and y, and a step allocates nothing. On manufactured flows through each kind of side
    (p = 3, K = 4 to 16), the velocity converges at 4.40–4.97 and the pressure at 3.44–4.36. The
    seven flows with exact solutions converge at order p + 1 in velocity and about p in pressure
    (degree 3 and 4), with no corner singularity where an inflow meets another side, and both
    Poiseuille flows are reproduced to rounding.
  - **Validation.** [examples/backward_facing_step/](examples/backward_facing_step/). At Re = 800
    on 60 × 4 elements of degree 8, the reattachment points (6.0992, 10.4792), the lower eddy's ψ
    (−0.03420) and the vorticity at Gartling's eddy centres (−2.2831, 1.3219) are his to the digits
    he gives, and the separation point (4.8575) is 0.16% long, between Keskar & Lyn's and Gresho et
    al.'s. The mass through every face between elements is the inflow's to rounding.
  - **Other features.** The DGSEM has no scalars or a variable viscosity or density, until D4 and
    later.
- D4, DGSEM scalars and buoyancy: the DGSEM transports scalars, with every condition MAC2 gives
  one (Dirichlet and Neumann data in time on any side, and periodic sides) and every time scheme,
  and lets them push the flow.
  - **How it works.** [src/dgsem/scalars.jl](src/dgsem/scalars.jl). Each scalar is of degree p at
    the velocity nodes, with lines of its own that end as its conditions say. The state's velocity
    is divergence-free against the pressures of degree p − 1 but not at its own nodes: carried by
    it, a uniform scalar would drift, or the scalar would not be conserved, or it would grow (on the
    manufactured flow's steady velocity the scalar's operator had an eigenvalue at +2.9). The
    scalars ride instead on a reconstruction after Bastian & Rivière (2003): each component made
    continuous across the faces it crosses, at the normal velocity the projection's divergence takes
    there, and projected along the faces to degree p − 1, which leaves the divergence zero at every
    node. Convection is ½[∇·(uc) + u·∇c] − ½c∇·u with an upwind flux, so a uniform scalar stays
    uniform and the scalar is conserved but for what crosses the sides. Diffusion is the velocity's
    SIPG Laplacian along the scalar's lines, a Dirichlet value entering by Nitsche's terms and a
    Neumann derivative as the flux through the side, and RK3-CN takes it implicitly by fast
    diagonalization. The buoyancy acts at the nodes, where the scalars are, exactly. Each scalar's
    default step is the velocity's with its diffusivity and its own lines. `wall_gradient` gives the
    normal derivative at the nodes along a side, the flux the Laplacian takes there, so the fluxes
    through a closed box's walls add up to the rate of change of the scalar's total. Runs without
    scalars, and MAC2's with them, repeat D3's bit for bit.
  - **Verification.** [test/test_scalars.jl](test/test_scalars.jl) and
    [test/test_buoyancy.jl](test/test_buoyancy.jl). At p = 3 from 4 × 4 elements to 8 × 8, the
    scalar converges at order p + 1 against the manufactured scalars, with Dirichlet and Neumann
    sides, an inflow and an outflow, and periodic sides (3.96–4.21), and against the coupled
    manufactured solutions the velocity at 3.93, the scalar at 3.98 and the pressure at 3.53. With a
    source varying in time the time schemes keep their orders on the scalar (Euler 1.05, AB2 2.00,
    RK3 3.04, RK3-CN 2.02) and on the coupled flow. Under every kind of side the Laplacian is exact
    on linear fields, the implicit solve inverts I − c∇² to rounding, the carrying velocity is
    continuous across faces and divergence-free at every node, convection keeps a uniform scalar
    uniform, carries a linear field exactly in a uniform flow and conserves the scalar, and runs
    with x and y exchanged are each other's transposes. A passive scalar leaves the flow unchanged
    bit for bit, the conduction state stays at rest to 3e-16, and a step allocates nothing.
  - **Validation.** The four buoyancy examples, against MAC2's references and extrapolations. In the
    [differentially heated cavity](examples/differentially_heated_cavity/) at Ra = 10³ to 10⁶,
    degree 8 gives MAC2's extrapolations to 0.005% in ψ, u_max, Nu and Nu_max, Hortmann et al.'s
    Nusselt numbers to four or five digits, and at 10⁶ on 16 × 16 elements Le Quéré's ψ to the
    digits he gives. In [Rayleigh–Bénard convection](examples/rayleigh_benard/) the critical Ra is
    within 0.001 of 1707.762 on 2 × 1 elements of degree 7 and 8, and in the box at Ra = 10⁴ to 10⁶,
    8 × 8 elements of degree 8 give MAC2's extrapolated mean Nusselt numbers and velocity maxima to
    0.01%. In [mixed convection](examples/mixed_convection/) the lid's Nusselt number on 8 × 8
    elements of degree 8 is MAC2's extrapolation to 0.07%, and to 0.15% where that is least certain
    (Re = 1000, Gr = 10⁶). In the [tall cavity](examples/tall_cavity/), 4 × 32 elements of degree 8
    oscillate with Xin & Le Quéré's period to 0.015% (3.4120 against 3.4115), their means to 0.18%
    and their amplitudes to 1.5%, where MAC2's amplitudes on 128 × 1024 cells are 14% to 16%
    smaller.
  - **Other features.** The DGSEM has no variable viscosity or density, and its elements are all
    of one size, until later.
- Step 11, standard k-ε with wall functions: `KEpsilon()` (Launder & Spalding 1974), a
  `TurbulenceModel` and so a viscosity model, which any problem takes through `WithViscosity`;
  `TurbulentChannel(Re_τ = ...)` sets up fully developed channel flow in wall units, and
  `manufactured_turbulence(pb)` a manufactured solution.
  - **How MAC2 applies it.** [src/mac/turbulence.jl](src/mac/turbulence.jl). k and ε sit at the
    cell centres with a ghost layer, as the scalars do, the corner ghosts extrapolated linearly
    (or copied across a periodic side) so that every node has four cells around it. The eddy
    viscosity enters the momentum through the variable viscosity's stress and RK3CN's
    predictor–corrector: ν + ν_t at the cells, the mean of four cells at the nodes, and at a no-slip
    wall's nodes the wall's viscosity νκy*/ln(Ey*), y* = Cμ^(1/4)√k y_p/ν, which with the
    velocity's mirror ghosts makes the wall's shear stress the log law's (ν below y_lam = 11.53).
    After each step of the flow, k and ε take a step of their own with the new velocity: their
    convection by the model's scheme (van Leer's by default), diffusion with ν + ν_t/σ and
    production ν_t γ̇² explicit, in as many substeps as these need, and their destruction
    point-implicit, which keeps them positive. The cells next to a wall take the log law's
    production τ_w u*/(κy_p), from the shear stress the momentum sees at their wall nodes, and
    ε = u*³/(κy_p); k has no flux through the wall. The fields lag the flow by a step and are first
    order in time, but their update keeps the discrete steady state whatever the step, and a steady
    run waits for them too. Runs without a turbulence model repeat the earlier arithmetic bit for
    bit.
  - **Verification.** [test/test_turbulence.jl](test/test_turbulence.jl). On the manufactured
    solution, the generic manufactured flow at Re = 100 with ν_t ≈ ν and a production of about ε/8,
    run from the exact state to t = 0.5, MAC2 converges at second order in velocity, pressure, k and
    ε (orders 2.00, 2.00, 2.21 and 2.12 from N = 64 to 128). With the fluid at rest, k and ε follow
    the decay of homogeneous turbulence at first order in time (0.97 and 1.005 on the smallest
    steps). The wall functions give the log law's shear stress above y_lam and the viscous one below
    it, continuously, and make the production in a wall cell its ε in equilibrium. A step allocates
    nothing.
  - **Validation.** [examples/turbulent_channel/](examples/turbulent_channel/). At Re_τ = 1000, 2000
    and 5200, with the first cells at y⁺ ≈ 30, 50 and 100, the bulk velocity is 2.0% to 2.9% above
    Lee & Moser's DNS (C_f 4% to 6% low) and changes by at most 0.27% with y⁺_p. Against Dean's
    correlation it goes from 4.6% above to 1.0% below as Re_τ rises, as the correlation goes from
    1.7% below the DNS to 3.1% above. The first cells sit on the log law (within 0.2% to 1.6%), and the
    profile is within 3.7% of the DNS from the wall to the centreline, above it by about as much as
    the log law of κ = 0.41 and E = 9.8 lies above the DNS's (0.27 to 0.46 at y⁺ = 30 to 100).
  - **Other discretizations.** MAC4 and the DGSEM refuse turbulence models (`supports_turbulence`),
    and MAC2 refuses one in a fluid of variable density.
- Step 12, low-Reynolds-number k-ε: `LaunderSharmaKEpsilon()` (Launder & Sharma 1974, as
  OpenFOAM's LaunderSharmaKE takes it) and `ChienKEpsilon()` (Chien 1982, as the NASA Turbulence
  Modeling Resource specifies it), which resolve the viscous sublayer on grids clustered at the
  walls; `manufactured_turbulence(; model)` gives either a manufactured solution on a channel.
  - **How MAC2 applies them.** [src/mac/turbulence.jl](src/mac/turbulence.jl). The models carry k
    and ε̃, by default zero on a no-slip wall, with ν_t = Cμ fμ k²/ε̃ (Launder and Sharma's fμ a
    function of Re_t = k²/(νε̃), Chien's of y⁺ = u_τ d/ν) and the extra terms D in k's equation and
    E in ε̃'s: D taken point-implicitly as a rate D/k, Chien's E as a rate of ε̃'s destruction, and
    Launder and Sharma's E = 2νν_t|∇∇u|² explicitly. Beyond a wall the ghosts of k and ε̃ lie on the
    parabola through the wall's value and the two cells nearest, exact for the y² at which k
    vanishes. The mirror image would make the diffusive flux through the wall 2νk/Δy instead of
    zero, an error of order one that left the first cells' k at about 60% of its value. ν_t's ghost
    is the mirror image of the cell's through ν_t on the side, zero on a wall. Chien's u_τ comes
    from the parabola through the velocity at the three cells nearest the wall, second order where a
    fit through the wall's own value is first order. The diffusion of k and ε̃ across y is implicit,
    with their destruction, a tridiagonal solve along each column (cyclic across periodic sides),
    so the cells' Δy² at the walls no longer sets the substeps: a channel on 4 × 128 cells settled
    in 6.5 s instead of 155 s, to the same digits.
  - **Verification.** [test/test_turbulence.jl](test/test_turbulence.jl). The manufactured solution
    for these models is Poiseuille flow at Re = 100 with k and ε̃ as sin²(πy) times a cosine along
    x, vanishing on the walls. MAC2 converges at second order in velocity, pressure, k and ε̃, on
    uniform grids and on grids clustered at the walls (orders 1.89 to 2.02 from N = 64 to 128). The
    implicit diffusion satisfies the explicit differences with the ghosts to rounding, Chien's y⁺ is
    exact in a laminar channel, and in a cavity at Re = 100 both models' turbulence dies away,
    leaving the laminar flow. A step allocates nothing.
  - **Validation.** [examples/turbulent_channel/](examples/turbulent_channel/). At Re_τ = 178, 392,
    543 and 587, on 4 × 256 cells clustered at the walls (the first centres at y⁺ = 0.05 to 0.16),
    the profiles follow the DNS through the viscous sublayer (within 0.11% below y⁺ = 1). Both models
    over-predict the bulk velocity, Chien's by 3.1% to 4.3% and Launder and Sharma's by 5.2% to 7.4%
    (C_f 6% to 8% and 10% to 13% low), the less the higher Re_τ; the profiles deviate most in the
    outer layer. Chien's peak of k⁺ is 3.9% to 4.8% below the DNS's and Launder and Sharma's 31% to
    33%, both further from the wall (y⁺ = 21 to 25 against 15 to 18). Chien's model converges at
    second order with the grid (0.12% to 0.22% from 128 to 256 cells). Launder and Sharma's needs
    finer cells (0.8% to 1.8%), and it also has the laminar solution, k = 0, to which a run with a
    step four times as long fell at Re_τ = 587.

- Step 13, turbulent backward-facing step (Driver & Seegmiller 1985, a NASA Turbulence Modeling
  Resource validation case), with solid blocks: `SolidBlock((x0, x1), (y0, y1))`, a rectangle of
  no-slip wall inside the domain or against its sides, which `WithSolids(pb, blocks...)` adds to
  any problem and a problem lists by extending `solids(pb)`. `TurbulentBackwardStep()` sets up the
  step, a block, with the channel's boundary layers grown from a uniform inflow 100 step heights
  ahead of it; `BackwardFacingStep(inlet = ...)` puts Erturk's (2008) inlet channel ahead of the
  laminar step.
  - **How MAC2 applies them.** [src/mac/solids.jl](src/mac/solids.jl). A block covers the cells
    between the grid lines at its edges. The faces of its cells carry no velocity, but for those
    next to a fluid face across its sides: ghosts whose velocity is the image of that face's,
    scaled by the two cells' widths so that it vanishes on the side, the mirror image of a ghost
    beyond a no-slip side of the domain. Where a block meets a wall or an inflow, the ghosts on that
    side next to the fluid's faces take the image too, which the shear rate at the node between
    them reads; beyond an outflow or a periodic side the block continues. The pressure solves the
    rectangle's problem by its fast transforms and corrects it for no flux through the blocks'
    sides by the capacitance-matrix method: a dense system with an unknown per face on the sides
    and one per block, which fixes the pressure inside it, factorized once, so that a projection
    takes two fast solves. The rectangle's problem must be regular, so the domain needs an outflow.
    The k-ε model's fields have no flux through the blocks: the ghosts inside them take the mean of
    their fluid neighbours, the diffusion through their sides is closed, the cells beside a block
    take the wall functions and the nodes on its sides the wall's viscosity. Its eddy viscosity is
    now zero at a ghost whose ε is not positive, as where the inflow meets a wall with wall
    functions. Runs without blocks repeat the earlier arithmetic bit for bit.
  - **Verification.** [test/test_solids.jl](test/test_solids.jl). A channel beside a block, along x
    or y, the block against one end of the channel or both, is the channel without it to rounding:
    after a projection and after steps, laminar (the velocity within 1e-13, the pressure 1e-12) and
    with the k-ε model (k and ε within 1e-14, the wall's shear stress within 1e-11 of its value). A
    block's cells, faces and ghosts are those expected on uniform and clustered grids, MAC2 refuses
    what it cannot take with blocks, and a step with blocks allocates nothing.
  - **Validation.** [examples/turbulent_backward_step/](examples/turbulent_backward_step/).
    Driver & Seegmiller's step with the standard k-ε model and wall functions on three grids, each
    halving the cells of the one before, to 528 × 120: the boundary layer 4H ahead of the step is
    the experiment's (Re_θ within 1.4% of 5000, C_f within 5%, inside its uncertainty of 7%, and
    the velocity within 0.042 of the measured), and the reattachment falls 22%, 16% and 13.5%
    short of the measured 6.26, as the model's is known to. It moves with the height of the cells
    either side of the step's top, as far for those alone as for the whole of a level's
    refinement, and far less with the cells along x or the others along y. From x/H = 4 on, the
    shear layer's peak shear stress is 7% to 31% above the measured, and past the reattachment the
    skin friction recovers faster than the measured. In
    [examples/backward_facing_step/](examples/backward_facing_step/), Erturk's laminar
    configuration at Re = 800 on N = 16 to 64 cells across: extrapolated, the lower eddy's
    reattachment is his 5.917, and the upper eddy's separation and reattachment are 2.4% short and
    0.3% long; the inlet channel moves the points 0.17 to 0.20 upstream, as his lie 0.11 to 0.20
    upstream of Gartling's.
  - **Other discretizations.** MAC4 and the DGSEM refuse blocks (`supports_solids`). MAC2 refuses
    them with RK3CN (its viscous solves would need the blocks' sides too), with the
    conjugate-gradient pressure solver, scalars or a variable density, with a viscosity other than a
    constant or the k-ε model with wall functions (step 14 adds the k-ω models and
    Spalart–Allmaras), and the k-ε model with a block on a periodic side.

- Step 14, more turbulence models: `KOmega()` (Wilcox 2006), `KOmegaSST()` (Menter 1994) and
  `SpalartAllmaras()` (Spalart & Allmaras 1992), as the NASA Turbulence Modeling Resource specifies
  them, which resolve the viscous sublayer; `manufactured_turbulence(; model)` gives a manufactured
  solution for each, and solid blocks and `TurbulentBackwardStep(; model)` take them.
  - **How MAC2 applies them.** [src/mac/wall_resolved.jl](src/mac/wall_resolved.jl),
    [src/mac/komega.jl](src/mac/komega.jl) and
    [src/mac/spalart_allmaras.jl](src/mac/spalart_allmaras.jl). Their fields take a step of their
    own after each of the flow's, as the low-Reynolds-number k-ε models' do: convection, diffusion
    along x and the sources explicitly, in substeps, and diffusion along y implicitly with each
    field's destruction, a tridiagonal solve along each column. k and ν̃ vanish on a no-slip wall,
    their ghosts on the parabola through it and the two cells nearest. ω takes no condition on a
    wall: the cells next to one hold its sublayer value 6ν/(βy²), which their implicit rows impose
    (`wall_treatment`, as OpenFOAM's ω condition does in the sublayer). SST's blending functions
    and Spalart–Allmaras's terms read the distance from each cell's centre to the nearest no-slip
    side or block side. Spalart–Allmaras's terms are implicit at the larger of the rates that
    destroy ν̃ and the slope of its source: near the walls the destruction grows like a high power
    of ν̃, and at its rate alone ν̃ flipped between two values every step and the channel never
    settled. Through a block's side the fields take the flux of the same parabola, so that the
    side is to them what a no-slip side of the domain is. Runs with the k-ε models repeat step
    13's bit for bit.
  - **Verification.** [test/test_komega_sa.jl](test/test_komega_sa.jl) and
    [test/test_solids.jl](test/test_solids.jl). The manufactured solutions take the generic
    manufactured flow at Re = 100 with smooth positive fields and a wall distance of their own,
    which SST's blending and Spalart–Allmaras's terms read. MAC2 converges at second order: from
    N = 32 to 64 at 1.97 and 2.01 in velocity and pressure with the k-ω models, 2.04 and 2.10 in k
    and 2.05 and 2.07 in ω, and with Spalart–Allmaras at 1.96, 1.83 and 2.12 in ν̃ (2.00, 2.00 and
    2.05 from 64 to 128). The wall distances, the cells' values of ω and the models' eddy
    viscosities and blending functions are those expected. A channel beside a block is the channel
    without it to 1e-12 with every model, and a step allocates nothing.
  - **Validation.** [examples/turbulent_channel/](examples/turbulent_channel/). At Re_τ = 178 to
    587 on 4 × 256 cells clustered at the walls, the three models follow the DNS's profile within
    0.11% below y⁺ = 1. Spalart–Allmaras's bulk velocity lies within 1.1% of the DNS's at every
    Re_τ, k-ω's and SST's 3.4% and 3.3% below it at Re_τ = 178 and within 0.6% and 1.2% at the
    higher Re_τ, deviating most in the buffer layer. The k-ω models converge at first order with
    the grid, where the others converge at second: ω's sublayer profile is singular at the wall,
    and Menter's wall value of ω converges no faster. Extrapolated, their bulk velocity at
    Re_τ = 392 lies 0.9% and 1.9% below the DNS's. Their peaks of k⁺ are 41% to 44% low, at
    y⁺ = 29 to 47. In [examples/free_shear_flows/](examples/free_shear_flows/), the self-similar
    plane mixing layer and plane jet, their similarity equations solved directly as NASA TM 110446
    poses them, with the models' own constants: the k-ε model's and Spalart–Allmaras's spreading
    rates are the TM's within 0.4%, SST's 1.1% and 1.5% below. Against the measured rates every
    model spreads the mixing layer too slowly (Spalart–Allmaras by 5.6%, within the measurement's
    10%, the k-ε model and SST by 14%, k-ω by 42%), the k-ε model and SST spread the jet within
    0.3% of the measured range, and Spalart–Allmaras 31% too fast. With the free streams' N∞ from
    10⁻¹⁰ to 10⁻³, the k-ε model's and SST's rates stay put, Spalart–Allmaras's too below 10⁻⁵,
    and Wilcox's k-ω's rise by 45% and 9%.
  - **The backward-facing step.** Not run with the new models
    ([examples/turbulent_backward_step/](examples/turbulent_backward_step/)). Their cells at the
    walls, about 1.4e-3 high, would run along the shear layer behind the step, where the k-ε
    model's ν_t/ν is 181 to 462. With blocks MAC2 takes the viscous terms explicitly, so its steps
    would be 9e-5 to 2.3e-4, against the k-ε runs' 0.02: over two million steps. Taking the viscous
    terms implicitly beside the blocks would lift the limit.

- Step 15, turbulent natural convection: in a turbulent flow the scalars diffuse with κ + ν_t/σ_t,
  and a buoyant one produces k, with its share of ε or ω, in the k-ε and k-ω models;
  `DifferentiallyHeatedCavity(; ends = :conducting)`; and `manufactured_turbulence(; buoyancy)`.
  - **How MAC2 applies them.** [src/mac/scalar_transport.jl](src/mac/scalar_transport.jl),
    [src/timestepping.jl](src/timestepping.jl), [src/mac/turbulence.jl](src/mac/turbulence.jl) and
    [src/mac/komega.jl](src/mac/komega.jl). At a face the diffusivity is the mean of the two cells'
    κ + ν_t/σ_t, ghosts included. The models that resolve the sublayer mirror ν_t through a no-slip
    wall, so the wall's flux is molecular; the k-ε model's wall functions have no thermal
    counterpart, and with them the wall cell's eddy diffusivity reaches the wall. RK3-CN takes 1.2
    times the largest diffusivity implicitly by the fast solves and the rest explicitly in a
    predictor–corrector, as it does a variable viscosity, and the other schemes take it explicitly.
    The buoyancy's production comes from central differences of the scalars at the cells and C3
    from the velocity there, once a step with the strain rate. Each term's positive part is a
    source and its negative part a point-implicit destruction, so the fields stay positive.
    Turbulent runs without scalars and laminar runs with them repeat step 14's bit for bit.
  - **Verification.** [test/test_buoyant_turbulence.jl](test/test_buoyant_turbulence.jl). The
    manufactured solutions add a buoyant scalar to every model's, on the channel at Re = 100, where
    the buoyancy produces about half as much k as the shear does (on the generic manufactured flow,
    under 1%). MAC2 converges at second order: from N = 64 to 128 at 2.00 and 2.01 in velocity,
    1.99 in pressure, 2.00 in the scalar and 1.92 to 2.37 in the fields. The turbulent diffusion is
    (κ + ν_t/σ_t)∇² for a uniform ν_t and a cell computed by hand for a varying one, the production
    and C3 are those of a linear scalar along, across and at 45° to gravity, and a step allocates
    nothing.
  - **Validation.** [examples/turbulent_tall_cavity/](examples/turbulent_tall_cavity/). Betts &
    Bokhari's cavity, 28.6 times as tall as it is wide, at Ra = 0.86 × 10⁶ and 1.43 × 10⁶, the
    floor and the ceiling conducting, on 32 × 256 cells clustered at the four sides: every model
    settles, and errs alike at both Rayleigh numbers. At mid-height Launder & Sharma's model puts
    the peaks of v a third below the measured, Chien's 16% and 22% below, k-ω 12% above, SST 22%
    and 20% and Spalart–Allmaras 47% and 42%; near the ends, where the peaks are largest, all but
    Chien's lie within 10.4% of them. SST and Spalart–Allmaras follow the measured stratification
    at mid-width near the ends within 0.023 in θ but stratify the isothermal core, Launder &
    Sharma's and Chien's models keep the core isothermal but fall short near the ends, by up to
    0.052 and 0.116. The hot plate's mean Nusselt number ranges from 4.22 (Spalart–Allmaras) to
    6.61 (Launder & Sharma) at the lower Rayleigh number and from 4.91 to 7.87 at the higher.
    On 64 × 512 cells Launder & Sharma's model at the lower Rayleigh number gives Nu = 6.38, 3.4%
    below its value on 32 × 256, and its peaks of v and θ move by at most 0.013.
  - **Other discretizations.** MAC4 and the DGSEM refuse turbulence models, so nothing changes for
    them; `scalar_diffusion!` is optional in the interface.

- Step 16, phase fields: two immiscible fluids of the same density and viscosity, told apart by a
  scalar that obeys the Cahn–Hilliard equation (`PhaseField`, a `Scalar` with a `CahnHilliard`),
  the surface tension pushing the flow through the capillary force μ∇φ; `StaticDrop`,
  `CapillaryWave` and `manufactured_phase_field`.
  - **How MAC2 applies them.** [src/mac/phase_field.jl](src/mac/phase_field.jl),
    [src/timestepping.jl](src/timestepping.jl), [src/mac/stepsize.jl](src/mac/stepsize.jl). ∇⁴φ is
    the five-point Laplacian twice, the first with ghosts that mirror it through a wall as φ's do,
    so that neither φ nor μ flows through one, and the second the operator whose lines the solver
    layer diagonalizes for the scalar. RK3-CN splits the φ³ term as it splits a variable viscosity:
    1.2 times its largest diffusivity, 3Mλφ²/ε², joins the linear rest in a Crank–Nicolson solve of
    I − h(a − Mλ/ε²)∇² + hMλ∇⁴ by fast transforms (`solve_biharmonic!`), and the remainder is
    explicit, in a predictor–corrector. Euler, AB2 and RK3 take the φ³ term explicitly and the rest
    by backward Euler, first order. The capillary force on a face is the mean of the two cells' μ
    times the difference of their φ, at rest the discrete gradient of μφ, which the pressure takes
    up exactly. The default step keeps within the capillary waves' limit, √3/ω for RK3-CN with
    ω = √(σk³/2) at k = π/h (2νk²/(ν²k⁴ + ω²) for Euler, half that for AB2), and for the explicit
    schemes within ε⁴/(2Mλ) times 0.5, 0.4 and 0.2 (Euler, RK3, AB2), the measured limits of the
    split Cahn–Hilliard term less a margin. Runs without a phase field repeat step 15's bit for bit.
  - **Verification.** [test/test_phase_field.jl](test/test_phase_field.jl). The manufactured phase
    field has no discrete steady state, since MAC2 keeps φ's mean and the source's discrete sum is
    off by O(h²), so the runs go from the exact state to a fixed time. MAC2 converges at second
    order: from N = 64 to 128 at 2.00 in velocity and pressure and 2.02 and 2.00 in φ, between walls
    and across periodic sides. The Cahn–Hilliard terms converge at second order to their limits, the
    implicit solve inverts the operator the explicit terms take, on uniform, stretched and periodic
    grids, a drop at rest comes to rest to rounding, and a step allocates nothing.
  - **Validation.** [examples/static_drop/](examples/static_drop/): a drop of radius 0.25 at rest,
    ε = 2h; the pressure jump converges to σ/R at second order (within 2.71%, 0.571% and 0.107% on 32, 64 and
    128 cells), the velocity at rest is rounding, and while the profile settles the flow stirs at up
    to 3.4e-3. [examples/capillary_wave/](examples/capillary_wave/): a wave of wavelength 1 and
    amplitude 0.01 at La = 3000 against Prosperetti's (1981) solution, as Denner (2016) gives it;
    with ε = 2h the amplitude is within 0.32, 0.17, 0.053 and 0.0072 a₀ of it on 32, 64, 128 and
    256 cells, the error mostly a lag in phase that the interface's width causes. The interface
    must be at least two cells wide (with ε = h on 64 cells the error is 0.94 a₀), and the mobility
    must not fall with ε²: with M ∝ ε² the error on 256 cells is 0.121, against 0.0072 with M fixed.
  - **Other discretizations.** MAC4 and the DGSEM refuse phase fields (`supports_phase_field`).

- Step 17, density and viscosity contrast: a phase field's `TwoFluids` gives the fluids densities
  and viscosities of their own, linear in φ, and the momentum Dong & Shen's (2012) mass flux;
  `RisingBubble`, `RayleighTaylor` and `manufactured_phase_field(pb; fluids)`.
  - **How MAC2 applies them.** [src/two_fluids.jl](src/two_fluids.jl),
    [src/mac/two_fluids.jl](src/mac/two_fluids.jl), [src/mac/density.jl](src/mac/density.jl). The
    density and viscosity are models of φ (`PhaseDensity`, `PhaseViscosity`), so step 9's variable
    density, its constant-coefficient pressure equation and Dodd & Ferrante's split, and step 8's
    stress carry them; the viscosity at a node is the mean of its four cells'. The mass flux
    J = −((ρ₁ − ρ₂)/2)M∇μ_c, which the Cahn–Hilliard diffusion carries, enters as −(J·∇u)/ρ by
    central differences, so that the momentum is consistent with the mass. The run's first
    projection settles by conjugate gradients on −∇·(β∇·), preconditioned by −ρ0 times the fast
    solve, in about 35 iterations at 10:1 and 350 at 1000:1 on every grid (step 9's repetitions
    would take some 25 000 at 1000:1), and a repetition of the projection then checks it; with the
    conjugate-gradient pressure solver it is repeated as before. RK3-CN takes 1.2 times the
    largest μ/ρ of the faces implicitly, and the capillary limit of the default step takes
    ω = √(σk³/(ρ₁ + ρ₂)). A phase field with `TwoFluids` is the problem's only density and
    viscosity model.
  - **Verification.** [test/test_two_fluids.jl](test/test_two_fluids.jl). Against the manufactured
    phase field with densities 10 and 1 and viscosities 0.05 and 0.005, MAC2 converges at second
    order: from N = 64 to 128 at 2.00 and 1.99 in velocity, 2.01 and 2.00 in pressure and 2.03 and
    2.00 in φ, between walls and across periodic sides. The settled first projection agrees with the
    repeated one within 1e-9, a drop at rest in a fluid ten times lighter stays at rest to rounding,
    and a step allocates nothing. Variable-density runs agree with step 16's to rounding, their
    first projection settled by the conjugate gradients; the others repeat it bit for bit.
  - **Validation.** [examples/rising_bubble/](examples/rising_bubble/): both bubbles of Hysing et
    al. (2009), ε = 2h and M = 1e-5, against the FEATFLOW groups' time series and Aland & Voigt's
    (2012) Model 3 (Abels, Garcke & Grün's, with the same mass flux). Case 1 on 256 × 512 cells is
    within 0.6%, 1.5% and 0.8% of TP2D's least circularity, peak rise velocity and centre of mass
    at t = 3, converging toward them, with Aland & Voigt's (ε = 0.005) between. Case 2, density
    ratio 1000, agrees up to t = 2, where Aland & Voigt compare: the first peak 1.2% below TP2D's,
    the circularity and centre of mass at t = 2 within 0.008 of Aland & Voigt's. After that the
    groups part, and the second peak of the rise velocity appears only on 512 × 1024 cells.
    [examples/rayleigh_taylor/](examples/rayleigh_taylor/): at Atwood number 0.5, a small wave's
    growth rate against the linear theory, Rayleigh's equation solved for the diffuse profile and
    for a sharp interface: with the width fixed within 0.7% of the profile's theory on every grid,
    and with ε = 2h nearing the sharp interface's (3.2% below on 256 cells, the profile's own 2.8%).
    At Re = 3000 the bubble's front changes by at most 0.005 between 64, 128 and 256 cells to
    t√(Ag) = 3, the spike's tip by 0.037 and 0.017.
  - **Limits.** J/ρ is a velocity the default step does not see: in the 1000:1 bubble on 256 × 512
    cells a mobility of 1e-4 blows up near t = 1.6 (1.9 with the step halved), and runs without J.
    Case 2 needs at least 64 × 128 cells at the default step. Central convection of φ overshoots in
    the Rayleigh–Taylor roll-up, which the van Leer limiter prevents.
  - **Other discretizations.** MAC4 and the DGSEM refuse phase fields, and so two fluids.

- Step 18, volumes of fluid: two immiscible fluids told apart by the fraction c of each cell that
  one of them fills, the interface sharp (`VolumeOfFluid`, a `Scalar` with a `VolumeTracking`), with
  balanced-force surface tension, of one density or with `TwoFluids` of their own; `DamBreak`, and
  `vof = true` for `StaticDrop` and `RisingBubble`.
  - **How MAC2 applies them.** [src/volume_of_fluid.jl](src/volume_of_fluid.jl),
    [src/mac/plic.jl](src/mac/plic.jl), [src/mac/volume_of_fluid.jl](src/mac/volume_of_fluid.jl),
    [src/timestepping.jl](src/timestepping.jl). In each cell that the interface crosses it is a
    straight segment (PLIC), its normal the mixed Youngs-centred estimate from the 3 × 3 cells
    around and its intercept from c in closed form. Each step advects c by half a step at its
    start, x then y, with the velocity there, and by the other half at its end, y then x, with the
    new velocity: each sweep moves the fluid that the upwind cell's segment leaves in the strip
    next to a face, with Weymouth & Yue's (2010) correction, which keeps c within [0, 1] while a
    face's Courant number is at most 1/2, a faster half-step being split, and each fluid's volume
    to rounding. The curvature comes from Popinet's (2009) generalized height functions, the
    columns of interface positions widening from three to five where three give too few, and the
    surface tension σκ(c_R − c_L)/Δ acts at the faces, where the pressure gradient does (Francois
    et al. 2006). With `TwoFluids` the density is linear in c smoothed over the 3 × 3 cells
    (weights 4, 2 and 1, as Basilisk's FILTERED option), the viscosity harmonic in c, and every
    projection is settled by the preconditioned conjugate gradients, to 1e-8, rather than the
    pressure extrapolated: Hysing et al.'s second bubble needs all three. The default step keeps
    the interface within half a cell per half-step at the velocity scale, and within the capillary
    waves' limit.
  - **Verification.** [test/test_volume_of_fluid.jl](test/test_volume_of_fluid.jl). The PLIC
    geometry is exact to 1e-15; the normal is exact for lines within 26° of an axis; the curvature
    of circles of radius 10, 20 and 40 cells converges at second order (the largest |κR − 1|
    9.86e-3, 2.06e-3 and 4.84e-4); the advection keeps each fluid's volume to rounding and c within
    [0, 1], between walls and across periodic sides; a drop at rest comes to rest to rounding, with
    one density and with two; with two fluids each projection leaves the velocity divergence-free
    to 1e-12; and a step allocates nothing. Runs without a volume fraction repeat step 17's bit for
    bit.
  - **Validation.** [examples/interface_advection/](examples/interface_advection/): on Rider &
    Kothe's (1998) single vortex the interface comes back within 0.087, 0.019 and 0.0061 of the
    circle on 64, 128 and 256 cells, and Zalesak's disk within 1.0 to 1.7 cells of its shape after
    a turn, at the slot's corners. [examples/static_drop/](examples/static_drop/): the pressure jump
    within 0.781%, 0.189% and 0.0467% of σ/R on 32, 64 and 128 cells, alike with densities 1 and
    0.1, and the drop at rest to rounding by t = 2.
    [examples/rising_bubble/](examples/rising_bubble/): case 1 on 256 × 512 cells within 0.01%,
    0.12% and 0.11% of TP2D's least circularity, peak rise velocity and centre of mass at t = 3,
    and within 0.33% on 64 × 128 cells already; case 2, density ratio 1000, near TP2D's to t = 3 on
    every grid, its first peak 0.7% below and its centre of mass at t = 3 0.29% above on 256 × 512
    cells, with the second peak of the rise velocity on every grid, where the phase field shows it
    only on 512 × 1024. [examples/dam_break/](examples/dam_break/): Martin & Moyce's (1952)
    collapse, water and air on 80 × 40 to 320 × 160 cells: the residual column within 0.019 of
    their heights at every time they give, the front ahead of theirs by 0.27 in their time where
    their records were normalized, of the size of the uncertainty in their time origin, and by 0.11
    to 0.21 later.
  - **Limits.** Uniform square cells, walls or periodic sides, one volume fraction, no turbulence
    model or solid blocks. Settling every projection costs: the second bubble on 128 × 256 cells
    takes 101 s, some 12 times as long as with the pressure extrapolated. The dam break needs van
    Leer's limiter on the velocity: with central differences it diverges before t = 2.5 on 80 × 40
    and 160 × 80 cells; on 320 × 160 cells it diverged at t ≈ 2.6, as the front reached the far
    wall.
  - **Other discretizations.** MAC4 and the DGSEM refuse volumes of fluid
    (`supports_volume_of_fluid`).

- Step 19, conservative level sets: the fluids told apart by Olsson & Kreiss's (2005) profile
  ψ = ½(1 + tanh(d/(2ε))) of the signed distance, a volume fraction smoothed across the interface
  (`ConservativeLevelSet`, a `VolumeTracking` with `method = LevelSet(; width)`), validated on the
  volume of fluid's cases; `level_set = true` for `StaticDrop`, `RisingBubble` and `DamBreak`.
  - **How MAC2 applies them.** [src/level_set.jl](src/level_set.jl),
    [src/mac/level_set.jl](src/mac/level_set.jl). Each half-step that advects a volume fraction
    carries ψ in flux form instead, through the scalars' van Leer fluxes with the face velocities
    held fixed, by Shu & Osher's three-stage Runge–Kutta scheme in parts of Courant number
    (|u| + |v|)h/Δ ≤ 1/2, which keep ψ within [0, 1] and each fluid's volume to rounding. Then
    Olsson & Kreiss's reinitialization ψ_τ + ∇·(ψ(1 − ψ)n) = ε∇²ψ, by forward Euler in steps of at
    most Δ/8, over the pseudo-time of half the largest distance the fluids moved in the half-step,
    so that fluids at rest are left alone; the normals n come from ψ smoothed twice by the 4-2-1
    filter: with normals from ψ itself the compression leaves droplets behind the interface
    (flotsam, which Desjardins, Moureau & Pitsch 2008 found too). The curvature comes from the
    profile inverted to the signed distance, d = ε ln(ψ/(1 − ψ)), by central differences, brought to
    the interface as κ/(1 + dκ), and the surface tension σκ∇ψ acts at the faces as a volume
    fraction's does. With `TwoFluids` the density is linear in ψ itself, the viscosity harmonic and
    every projection settled, as for a volume fraction. The interface is the 0.5-contour, by
    marching squares in d.
  - **Verification.** [test/test_level_set.jl](test/test_level_set.jl). The contour is exact
    across a flat interface and second order around a circle; the curvature of circles of radius
    10, 20 and 40 cells converges at second order (the largest |κR − 1| within two cells of the
    circle 3.09e-3, 6.89e-4 and 1.64e-4); the advection keeps each fluid's volume to rounding and
    ψ within [0, 1], between walls and across periodic sides; the reinitialization brings a flat
    profile twice as wide back to within 0.0102 of the profile, keeping the volume; a drop's
    pressure jump converges faster than at second order and its currents fall fourfold per
    refinement; and a step allocates nothing. Runs without a level set, volumes of fluid among
    them, repeat step 18's bit for bit.
  - **Validation.** On the same cases as the volume of fluid.
    [examples/interface_advection/](examples/interface_advection/): the single vortex back within
    0.147, 0.0457 and 0.0174 of the circle on 64, 128 and 256 cells, 1.7 to 2.8 times the volume
    fraction's error, and Zalesak's disk within 1.5 to 2.6 cells of its shape after a turn.
    [examples/static_drop/](examples/static_drop/): the pressure jump within 0.126%, 0.0124% and
    0.0032% of σ/R on 32, 64 and 128 cells, 6 to 15 times nearer than the volume fraction's, but
    the currents, though they fall fourfold per refinement, do not vanish: 3.0e-7 at t = 2 on 128
    cells. [examples/rising_bubble/](examples/rising_bubble/): the bubbles near TP2D's as the
    grid, and the profile with it, is refined: case 1 within 2.2% on 64 × 128 cells and 0.21% on
    256 × 512; case 2 its first peak 6.8%, 3.2% and 1.1% below TP2D's on 64, 128 and 256 cells,
    following the profile's width rather than the grid, and its centre of mass at t = 3 0.17%
    below on 256 × 512, with the second peak of the rise velocity on every grid.
    [examples/dam_break/](examples/dam_break/): the residual column within 0.019 of Martin &
    Moyce's at every time they give and the front 0.01 to 0.03 in their time ahead of the volume
    fraction's on 320 × 160 cells.
  - **Limits.** A volume fraction's: uniform square cells, walls or periodic sides, one volume
    fraction or level set, no turbulence model or solid blocks. The currents around a drop at rest
    remain, and with a profile half as wide (width = 0.5) they do not settle: on 128² cells with
    densities 1 and 0.1 they grow to 0.038. The bubbles need finer grids than with a volume
    fraction.
  - **Other discretizations.** MAC4 and the DGSEM refuse level sets, as volumes of fluid.
- Step 20, immersed boundaries: bodies whose surfaces need not follow the grid (`Cylinder`, an
  `ImmersedBody` at rest or turning; `WithBodies`, `bodies(pb)`), held by a sharp-interface
  immersed boundary method whose forces are found with the pressure, validated on Schäfer &
  Turek's (1996) cylinder in a channel (`CylinderInChannel`), its three cases.
  - **How MAC2 applies them.** [src/bodies.jl](src/bodies.jl),
    [src/mac/bodies.jl](src/mac/bodies.jl). The fluid fills the whole rectangle, the bodies'
    insides too. A velocity point outside the bodies with one of its four neighbours of the same
    component inside one is a forcing point, tied to the surface as Fadlun et al. (2000) and
    Balaras (2004) tie theirs: u = a u(x_i) + (1 − a) u_b, x_i the image point one diagonal of a
    cell further out along the normal through it, where u is bilinear in the four points around it,
    u_b the surface's velocity at the nearest point and a = d/(d + δ). The forces that hold the
    forcing points are Lagrange multipliers of these ties, found with the pressure in the
    projection, as Taira & Colonius (2007) find theirs at points spread by a smoothed delta
    function: after the plain projection, the capacitance matrix B P H of the forcing points, built
    from one fast pressure solve per point and factorized at the start, gives the forces that meet
    the ties, and one more fast solve keeps the velocity divergence-free. Where a body's forcing
    points close a fence around its inside, as around the cylinders of the tests and the benchmark,
    the matrix is singular and the ties one too many, a solenoidal velocity carrying no net flux
    through the fence: its pseudo-inverse meets them in the least-squares sense, missing them by
    far less than the discretization's error (7.4e-9 on 128² cells around a turning cylinder). The
    forces enter the momentum incrementally, as the pressure does, so a steady state does not
    depend on the step or the time scheme, RK3-CN's implicit viscosity over the whole rectangle
    included. The force on a body is minus the sum of its forcing points' forces times their cells.
  - **Verification.** [test/test_bodies.jl](test/test_bodies.jl). Around a cylinder at rest or
    turning in a fluid that turns rigidly far from it, an exact steady solution at any viscosity,
    the velocity outside the cylinder converges at second order (3.27e-5 on 512² cells), and so
    does the torque from the forcing points' forces (within 0.012%), the pressure in the fluid's
    cells at orders from 0.5 to 1.0 ([studies/turning_cylinder.jl](studies/turning_cylinder.jl)); a
    random field projected is divergence-free to rounding and a second projection changes nothing;
    the steady state is the same with every time scheme; and a step allocates nothing. Runs without
    bodies repeat step 19's bit for bit.
  - **Validation.** [examples/cylinder_channel/](examples/cylinder_channel/): Schäfer & Turek's
    three cases against FEATFLOW's reference values on 20, 40 and 80 cells across the cylinder.
    Case 1's drag within 1.39%, 0.47% and 0.12%, at close to second order, its lift within 1.6%
    and Δp within 0.54% from 40 cells on; on 80 cells, case 2's Strouhal number within 0.01%, its
    drag's extremes within 0.3% and its lift's within 2.3%, the lift converging at about second
    order, and case 3's largest drag within 0.44% and its time within 0.0008, its largest lift
    within 3.2% and Δp at t = 8 within 0.6%. FEATFLOW's page for case 3 prints Δp(8) without its
    sign, which their time series of the two pressures give.
  - **Limits.** Uniform cells and the direct pressure solver; bodies at rest or turning steadily,
    at least three cells from the domain's sides and apart; no solid blocks, scalars, variable
    viscosity or density, or turbulence model. Next to a body the pressure converges at orders
    below 1; inside it, and in the cells next to its surface behind its forcing points, the
    pressure is the body's own.
  - **Other discretizations.** MAC4 and the DGSEM refuse bodies.
- Step 21, 2D high-Re benchmarks, needing no new physics: the lid-driven cavity's first Hopf
  bifurcation, and Clercx & Bruneau's (2006) dipole driven against a no-slip wall
  (`DipoleWallCollision`).
  - **Validation.** [examples/cavity_hopf/](examples/cavity_hopf/): the bifurcation from the rate at
    which the oscillation decays at two Re below it on each grid, Re_c = 8228 on 256² cells and 8073
    on 512², the error falling by a factor of 3.8 to 3.9 against Auteri, Parolini & Quartapelle's
    (2002) 8017.6 to 8018.8; extrapolated at second order, Re_c = 8020.9, within 0.03% of theirs,
    and ω_c = 2.8267, 0.12% below King et al.'s (2026) 2.83.
    [examples/dipole_wall/](examples/dipole_wall/): the times and values of the enstrophy's first
    two maxima at Re = 625 to 5000 on up to 2048² cells against Clercx & Bruneau's spectral runs: at
    Re = 625 at second order, extrapolated within 0.03% of theirs; at Re = 1250 at orders 2.4 and
    2.8, extrapolated within 0.1%; at Re = 2500 the first maximum at second order, extrapolated
    within 0.1%, the second 1.0% below theirs on 2048² cells; at Re = 5000 the first 2.5% above on
    2048² cells and the second converging at second order to 6.2% above.
  - **Limits.** The cavity's runs must stay below the bifurcation, where the oscillation stays
    small, and the cavity's second order is the error's against Auteri et al.'s, not observed on a
    third grid, which would take about eight times as long as the 512² runs. The dipole's maxima at
    Re = 5000 are not settled on 2048² cells, a run on which takes about 3.6 hours.
- Step 23, 3D and large-eddy simulation: MAC2 on boxes (`MAC2(Nx, Ny, Nz)`, problems that
  subtype `Problem3D`, six sides) and the models of large-eddy simulation, `Smagorinsky`, `WALE`,
  `Vreman` and `DynamicSmagorinsky`, on the variable viscosity's stress, validated on the channel at
  Re_τ = 178 against Moser, Kim & Mansour's (1999) DNS and on the cubic lid-driven cavity at
  Re = 12 000 against Leriche & Gavrilakis's (2000) DNS.
  - **MAC2 in 3D.** [src/problems3.jl](src/problems3.jl), [src/mac/grid3.jl](src/mac/grid3.jl),
    [src/mac/boundary3.jl](src/mac/boundary3.jl), [src/mac/operators3.jl](src/mac/operators3.jl),
    [src/mac/solvers3.jl](src/mac/solvers3.jl), [src/mac/mac2_3d.jl](src/mac/mac2_3d.jl). The MAC
    grid on a box: u, v and w on the faces normal to x, y and z, the pressure at the cells'
    centres, each direction uniform or stretched as in 2D. A problem in 3D says so by subtyping
    `Problem3D` (`is3d(pb)`), with a domain `(Lx, Ly, Lz)`, data of `(x, y, z)` and six sides, each
    `NoSlip` (moving along itself at `(s1, s2, t) -> (a, b)`), `FreeSlip` or `Periodic`. The
    operators are the 2D ones along each direction: central convection, which conserves the kinetic
    energy, and the seven-point Laplacian, on stretched cells as in 2D. The pressure's Poisson
    equation and RK3-CN's Helmholtz equations are solved directly by fast diagonalization of the
    box's three lines, each a fast transform or a dense eigendecomposition as in 2D. The time
    schemes zip over the state's velocity, so `(U, V, W)` goes through them unchanged; the interface
    gained `supports_3d`, and `simulate` checks the domain's length.
  - **Large-eddy simulation.** [src/les.jl](src/les.jl), [src/mac/stress3.jl](src/mac/stress3.jl).
    An `LESModel` is a viscosity model: ν + ν_t at the cell centres, ν_t from the velocity gradient
    there (the diagonal from the faces either side, the rest the means of four differences across
    the edges around) and the filter width Δ, the cube root of the cell's volume; the ghost cells
    repeat the cells next to them, or wrap. The stress ∇·[2(ν + ν_t)S] takes its normal stresses at
    the centres and its shear stresses at the edges, each with the mean viscosity of the four cells
    around it, and RK3-CN its predictor–corrector as in 2D. Smagorinsky's constant is 0.18, the
    value that Ducros, Nicoud & Poinsot (1998) and Bouffanais, Deville & Leriche (2007) take, and
    WALE's √10.6 times it, as Ducros, Nicoud & Poinsot relate them; Vreman's is 0.07, the value he
    gives for C_s = 0.17. The dynamic model's test filter weighs each cell and its two neighbours
    (1/4, 1/2, 1/4) along each direction, twice the grid's width, and its coefficient is
    C = (M:L^d)/(M:M) as Bouffanais, Deville & Leriche write it, the products averaged along the
    directions named and C clipped to [0, 0.18²] as theirs.
  - **Verification.** [test/test_3d.jl](test/test_3d.jl). Five 2D flows extruded along z repeat
    MAC2 in 2D with every time scheme to rounding; the Beltrami flow and the manufactured solution
    converge at second order on uniform and clustered cells and on a 2:1:1.5 box, from 16³ to 32³
    cells at orders 1.97 to 2.00 in the velocity and 1.98 to 2.07 in the pressure, and so does the
    manufactured solution with a prescribed eddy viscosity through the stress
    ([studies/three_d_mms.jl](studies/three_d_mms.jl)); the models match their definitions and are
    invariant under rotations; the solves invert the box's operators to rounding; and a step
    allocates nothing.
  - **Validation.** Two examples:
    - [examples/les_channel/](examples/les_channel/): the channel at Re_τ = 178.12 against Moser,
      Kim & Mansour's (1999) DNS, from the 1/7 power law with eddies that set off the turbulence to
      t = 200 δ/u_τ, the statistics from t = 50 on, the first centres at y⁺ = 0.59. On 32 × 48 × 32
      cells (Δx⁺ = 35, Δz⁺ = 17.5) WALE, Vreman's model and the dynamic model put the bulk velocity
      8% to 11% above the DNS's and the peak of k⁺ 26% to 34% above it, at its height, and without a
      model the bulk velocity is 4.3% below and the peak 9% above; Smagorinsky's model, whose eddy
      viscosity does not vanish at the walls, carries 36% of their shear stress and damps the
      turbulence next to them, the peak of k⁺ moving out to y⁺ = 29. On 64 × 48 × 64 cells
      (Δx⁺ = 17.5, Δz⁺ = 8.7) the errors without a model fall three- to fivefold, the bulk
      velocity's to 1.1% below and the peak's to 1.9% below, and with the dynamic model by a third
      to a half, to 7.4% and 19% above.
    - [examples/cubic_cavity/](examples/cubic_cavity/): the lid-driven cube at Re = 12 000 against
      Leriche & Gavrilakis's (2000) DNS and Bouffanais, Deville & Leriche's (2007) large-eddy
      simulations, on cells clustered toward the walls, from rest to t = 600 h/U₀. Averaged over
      t = 200 to 600, on 48³ cells with the dynamic model the volume integral of the kinetic energy
      is 4.7% below the DNS's and that of the fluctuations 8.0% above, where Bouffanais et al.'s
      simulations put the latter 7.4% to 9.5% above; on 32³ cells the kinetic energy is 5.6% to 9.5%
      below without a model and with each, and the models damp the fluctuations, whose energy is 15%
      above the DNS's without a model and 4.1% to 20% below with one. The cells next to the walls
      set the energy more than the model: with the first ones three times as wide it is 21% below on
      48³ cells. Each run's averages over the last 400, 300 and 200 h/U₀ agree to 1.5 points in the
      kinetic energy and to 10 in the fluctuations'.
  - **Limits.** In 3D, central convection and the direct pressure solver only, sides that are
    walls or periodic, and no scalars, variable density, solid blocks, bodies or RANS models. The
    dynamic model's test filter keeps its weights on stretched cells, whatever their widths.
  - **Other discretizations.** MAC4 and the DGSEM refuse problems in 3D.
- Step 22, multithreading and a benchmark suite: MAC2's kernels and fast transforms on Julia's
  threads, the same bits on any number of them, and a BenchmarkTools suite. GPUs, which the step
  also named, wait under [Any time](#any-time).
  - **How.** [src/threads.jl](src/threads.jl): with several threads, a loop over the columns of a
    field, or over the entries of an array in blocks, goes to `Threads.@threads` once the array has
    131 072 entries: the convection (central and TVD), the Laplacians, the divergence, the pressure
    gradients (with a constant or a variable density), the time schemes' and the pressure's updates,
    the implicit viscous step's copies, and the variable-density projection's conjugate gradients.
    Each entry is computed as on one thread; the sums and maxima stay on one. The fast transforms go
    in blocks ([src/mac/solvers.jl](src/mac/solvers.jl)), along x over blocks of columns and then
    along y over blocks of rows, each block in place with a plan of its own. FFTW's own threaded
    plans split some kinds and sizes into hundreds of parallel loops per transform (1321 for the
    cosine transforms of 440 × 82 cells, against 2 for the cavity's on 128²), each a round trip to
    the threads: with other programs running, 50 steps of the cylinder example took 275 s on two
    threads against 1.7 s on one. In blocks a 2D transform is two parallel loops, and as FFTW's 2D
    plans transform along x first and do each line's arithmetic whatever lines it is done with, the
    blocks give their bits.
  - **Verification.** [test/test_threads.jl](test/test_threads.jl): twelve runs that take every
    threaded loop, two of them in 3D, give on the threads the bits they give on one, and
    [test/test_solvers.jl](test/test_solvers.jl): the transforms in blocks give the bits of FFTW's
    2D and 1D plans for every pair of kinds and any blocks. CI runs the suite on two threads on
    Linux and on one on macOS. On one thread runs repeat step 23's bit for bit, and a step of MAC2
    allocates nothing.
  - **Speed.** Loops over fewer than 131 072 entries stay on one thread. On an Apple M3 with
    nothing else running, a threshold of 16 384 made steps on 128² to 256² cells slower on several
    threads than on one, while four threads took a step on 512² and 1024² cells 2.1 and 1.8 times
    as fast as one.
  - **Benchmarks.** [benchmark/](benchmark/): MAC2's kernels and one step of each kind of run, in 3D
    too, a script that compares a run with an earlier one, and a CI job that runs each benchmark
    once.
  - **Limits.** Threads pay only while they have cores to themselves. The scalars, the turbulence
    models, a variable viscosity, the interfaces' advection, bodies and solid blocks, MAC2 in 3D but
    for its time schemes' updates, MAC4 and the DGSEM run on one thread.
- The pressure at the step's end: the pressure a (sub)step finds, as the multiplier that makes its
  velocity solenoidal, balances its explicit terms, which stand for their mean over it, so it stands
  for the pressure's mean over it, a second-order approximation of the pressure at the time the
  explicit terms are centred at (halfway through the step for AB2, at 5/6 of it for RK3 and RK3-CN,
  at its start for Euler) and only a first-order one at the step's end, whatever the scheme
  (Sanderse & Koren 2012). It was no splitting error, which a rotational pressure correction would
  remove: the explicit schemes have none, and RK3-CN already corrects its Crank–Nicolson half
  (Brown, Cortez & Minion 2001). `simulate` leaves in the state the pressure extrapolated to the
  step's end from the last two steps' (MAC2's bodies' forces with it: `multipliers(st)` in the
  interface), and starts each step from the scheme's own, so the velocity is unchanged bit for bit.
  On the transient manufactured solution the pressure converges at second order in time with AB2,
  RK3 and RK3-CN, at 2.00, 2.01 and 2.01 on MAC2 and at 1.96 to 2.06 on MAC4, the DGSEM and
  stretched cells and with buoyancy and a variable viscosity or density, as the tests check with a
  phase field too; Euler's is first order, as its velocity is. RK3's pressure stays second order, an
  order below its velocity; a pressure solve at the step's end would give it the velocity's.
- A variable viscosity and density on the DGSEM: [src/dgsem/properties.jl](src/dgsem/properties.jl).
  - **Viscosity.** The stress from the velocity's gradients, taken with central fluxes and the
    sides' data at Dirichlet ends (BR1), the model's viscosity at the nodes, and its divergence with
    central fluxes and a penalty weighted by the mean of ν either side. Where ν is constant it is
    the interior-penalty Laplacian times ν plus ν∇(∇·u), so RK3-CN splits it as on MAC2: its
    eigenvalues against the implicit part's lie between 0.30 and 1.63.
  - **Density.** At the velocity nodes, the pressure term split as on MAC2 (Dodd & Ferrante 2014),
    the run's first projection settled by repetitions.
  - **Verification.** On MAC2's manufactured solutions through every kind of side, at p = 3 from 4
    to 16 elements a side, the velocity converges at orders 3.80 to 5.36 from K = 8, about p + 1.
    The Carreau fluid's Kovasznay flow and Stokes layer approach it more slowly (3.21 and 3.54;
    4.33 and 3.86 on finer elements). The time schemes keep their orders, AB2, RK3 and RK3-CN
    being second order with a density.
- Elements of unequal sizes on the DGSEM: [src/dgsem/line.jl](src/dgsem/line.jl).
  - **Mesh.** `DGSEM(Kx, Ky, p; x, y)` takes MAC2's spacings, its element faces where MAC2's
    cells' would be. Each element has its own Jacobian and derivative matrix, and the interior
    penalty between sizes h₁ and h₂ is (p + 1)²(1/h₁ + 1/h₂)/2, (p + 1)²/h at an end; the
    viscosity's penalty and the walls' gradients follow. Equal elements keep the old arithmetic bit
    for bit.
  - **Verification.** On MAC2's manufactured solutions through every kind of side, at p = 3, the
    velocity converges at orders 4.08 to 4.71 from K = 8 on elements clustered toward both ends,
    and on the other spacings at 3.95 to 4.96, or where the sizes change sharply at 3.74 to 5.21
    from K = 16; the periodic Taylor–Green vortex at 3.10 to 3.45 (3.71 on equal elements). Scalars and a variable viscosity and density
    converge alike, the time schemes keep their orders, and clustered elements resolve Stokes'
    layer at Re = 100 78 to 207 times as accurately as equal ones.

## DGSEM phase (before Phase 4)

In this phase the DGSEM caught up with MAC2 one step at a time, each step verified and validated
as MAC2's were and lifting a restriction a `supports_` method declared: D2 `supports_domain`'s, D3
`supports_boundary_conditions`', and D4 `supports_scalars`' and `supports_buoyancy`'. Since then it
also takes a variable viscosity and density, and elements of unequal sizes. The phase is released
as v0.6.0, and Phase 4 then as v0.7.0.

## Phase 4: turbulence (RANS)

Steps 11 to 15, the standard k-ε model with wall functions, the low-Reynolds-number k-ε models,
the turbulent backward-facing step, the k-ω models and Spalart–Allmaras, and turbulent natural
convection in a tall cavity, are [done](#done). The phase is released as v0.7.0.

## Phase 5: multiphase

Steps 16 to 19, the phase field with equal densities and with a density and viscosity contrast,
the volume of fluid and the conservative level set, are [done](#done). The phase is released as
v0.8.0.

## Phase 6: geometry, high Reynolds number, performance, 3D

Steps 20 to 23, immersed boundaries, the 2D high-Re benchmarks, multithreading with a benchmark
suite, and 3D and large-eddy simulation, are [done](#done). The phase is released as v0.9.0.

## Any time

- TVD limiters next to an inflow and a free-slip wall: they fall back to upwind there. A closure
  from the boundary data (the inflow's values, the free-slip wall's mirror image) would keep them
  at second order, as the scalars' ghost cells do for theirs.
- TVD limiters that follow a stretched grid's spacing: they take their ratios of differences along
  the indices, and clip where the widths jump (see the notes on step 10).
- Newton–Krylov steady solver and linear stability analysis: faster steady states, and the Hopf
  point of step 21 computed directly.
- Documentation site (Documenter.jl), Aqua.jl checks, registration in Julia's General registry.
- GPUs through KernelAbstractions.jl: generic array and float types (Apple's GPUs have no Float64),
  and the fast solvers' cosine and sine transforms through complex FFTs, which cuFFT offers.

## Notes for implementers

**The solver layer** (step 3). The FFTW transform of each pair of boundary conditions is tabulated
in [src/mac/solvers.jl](src/mac/solvers.jl): "cell" unknowns sit at cell centres (pressure, and a
velocity component tangential to the boundaries), "face" unknowns on the faces normal to the
direction (the normal velocity). Each side's condition picks, for the pressure and each velocity
component along each direction, the cell or face line and its closure at that end
([src/mac/boundary.jl](src/mac/boundary.jl)). A Dirichlet pressure at an outlet removes the
pressure null space. On a stretched axis (step 10) MAC2's 1D operators are symmetric once their
rows are weighted by the widths of their control volumes, ω .* A = (ω .* A)ᵀ, so
`DenseLine(A, ω)` diagonalizes the symmetric W^½ A W^-½: its eigenvalues are real by
construction and its eigenvector matrix has the condition number √(max ω / min ω): on 64 cells
2.3 to 3.3 clustered toward both ends by β = 1.5, and 3.7 toward one by β = 2. A general
eigendecomposition of A is as accurate on these lines, but finds the eigenvalues real only to
rounding and picks an arbitrary basis where they nearly coincide, as a periodic line's do in
pairs (condition numbers up to 4 on nearly uniform periodic lines, against 1).

**Exact solutions and wall closures.** MAC2's ghost-cell no-slip walls shift the discrete
Poiseuille profile by exactly G h²/(8ν), so Poiseuille flow tests second-order convergence, not
exactness. The steady manufactured flows lose linear stability at Re ≈ 40 (default) and Re ≈ 17
(generic; ≈ 19 on 1 × 2) on a 2:1 rectangle, against more than 400 on the unit square ([studies/mms_stability.jl](studies/mms_stability.jl));
above that a steady run can settle on another steady state without any warning, so steady
manufactured-solution runs on elongated domains use Re = 10. Check the threshold whenever a new
domain or boundary condition gets a manufactured solution.

**Corners with an inflow** (step 4). The ghost cells impose a side's velocity with an O(h²) slip.
Where two walls meet, the slip vanishes at the corner. Where an inflow with a curved profile meets
another side it does not, and the jump it leaves makes the pressure first order within a few cells
of that corner ([examples/exact_solutions/](examples/exact_solutions/)). So measure pressure orders
away from such corners, as the example does, and expect the same at the backward-facing step's
inlet. The TVD limiters fall back to upwind next to every closed side, for want of a value beyond
it. Next to an inflow that makes the pressure first order there too, so the cases with an inflow
use central convection where they can.

**Scalars** (step 6). Their convective term is ∇·(uc) − c∇·u. Every projection leaves ∇·u at
rounding error, so this is the conservative form, but the second term keeps a uniform scalar
uniform where the velocity is not solenoidal: at an impulsive start through an inflow (the
backward-facing step), the first step convects with the fluid still at rest inside the domain, and
∇·(uc) alone moved a uniform scalar by up to 0.1 there in one step. The scalars' explicit terms are
taken at the (sub)step's start, like the velocity's, with their sides' data at that time. Loops
over the scalars go through `map` (`each_scalar` in [src/timestepping.jl](src/timestepping.jl)):
a `for` loop over `zip` of their NamedTuples allocated once there were two of them. A scalar's
default step adds its own limits to the velocity's. With central convection, Euler and AB2 need
the scalar to diffuse, dt ≤ 2κ/U² and κ/U²; a TVD limiter's upwind bias keeps it stable without,
so with one they drop that limit, and the velocity's own step, which keeps it with ν, binds.

**Buoyancy** (step 7). The force at a face is the mean of the scalar in the two cells either side,
which is exact for a linear scalar: a stratified fluid at rest stays at rest, its buoyancy a
gradient that the pressure takes up. A run from rest takes its default step from the problem's
velocity scale, which should bound |u| + |v| at the cell centres over the whole run, start-up
included. In free-fall units 0.35 does in a square cavity, but not in a tall one, so
`DifferentiallyHeatedCavity` scales it with the height as 0.35·H^(2/3); 0.35 alone let the 8:1
cavity diverge at t ≈ 10. Oscillatory instabilities need fine grids: at Ra = 3.4 × 10⁵ the 8:1
cavity is steady on 32 × 256 cells, its oscillation dies away on 64 × 512, and only on 128 × 1024
does it grow into the periodic flow of the references.

**Variable viscosity** (step 8). RK3CN takes ν₀∇²u implicitly and the rest of the stress,
∇·[2νS(u)] − ν₀∇²u, explicitly, in a predictor–corrector at each substep's end. That is stable
only if ν₀ is at least the largest ν, not half of it, as it would be for a solenoidal velocity:
within a substep the velocity is not solenoidal, and on a gradient the stress is 2ν∇²u. With
ν₀ = 0.6 max ν the linearized step grew tenfold per step at large steps; MAC2 takes 1.2 × the
largest ν at the substep's start, leaving ν room to grow within it. Where ν is far below ν₀ the
explicit remainder decays only by about 1 − 4ν/ν₀ per substep, so a steady run of a fluid whose
viscosity spans a large range (a Bingham plastic with a large Bn·m, a shear-thinning power law
with a high cap) takes longer to settle, not a smaller step. The pressure update corrects for the
Crank–Nicolson half (Brown, Cortez & Minion's term) with the viscous term's own coefficient on a
gradient where the pressure lives, 2ν/ρ for the stress, not with ν₀. The predictor's velocity
carries the pressure gradient, on which the explicit remainder is (2ν/ρ − ν₀)∇², so with ν₀ the
correction handed an error of the pressure on to its increment multiplied by up to 2 where ν/ρ is
far below ν₀; with 2ν/ρ, by a factor between 0 and 1. With ν₀, a variable density's extrapolation
of the pressure (below) made such errors grow, and RK3-CN diverged at its default step from
64 × 64 cells on whenever both the viscosity and the density varied. The shear rate at the domain's
corners reads V's ghosts beyond the west and east sides in the south and north rows, which an
inflow on the south or north side used to leave stale; `apply_bc!` now sets them again. An eddy
viscosity reuses the stress and RK3CN's split: k-ε's (step 11) comes from fields of its own in the
state, and the models of large eddies (step 23) from the whole velocity gradient at the cell
centres, in 3D.

**Variable density** (step 9). Dodd & Ferrante's split writes (1/ρ)∇p = (1/ρ0)∇p +
(1/ρ − 1/ρ0)∇p̂ and drops (1/ρ − 1/ρ0)∇(p − p̂), so p − p̂ sets the order. MAC2 extrapolates each
(sub)step's pressure by the increment the same (sub)step had in the previous step (p̂ = 2pⁿ − pⁿ⁻¹
for Euler and AB2), which leaves O(dt³) per (sub)step: second order, so RK3 loses its third. With
p̂ = pⁿ, AB2, RK3 and RK3-CN were first order (1.03 to 1.05 on the manufactured solution). Mode by
mode the extrapolation's error follows ε' = c(2ε − ε_old), with c between 0 and 1 − ρ0/ρmax, and
decays as √c < 1: stable because ρ0 is at most the least density. The quadratic extrapolation
3pⁿ − 3pⁿ⁻¹ + pⁿ⁻² would be stable only for ρmax/ρ0 < 2. The pressure term's density is the mean
of the densities at the (sub)step's start and end, the density halfway through it. Dodd & Ferrante
take the end one, which with a density changing in time left AB2, RK3 and RK3-CN first order
(1.05, 1.06 and 1.05). The run's first projection has no earlier pressure to extrapolate, so
p − p̂ is the whole pressure there: `settle_pressure!` repeats it, the velocity taking the last
increment over ρ rather than ρ0, until the increments vanish. Without it AB2, RK3 and RK3-CN were
first order (1.04 to 1.06). Each repetition shrinks the error by at least 1 − ρ0/ρmax: 47 to 51
repetitions reach 10⁻¹¹ with a threefold density, but the 1000:1 of Phase 5 would take some
25 000. A conjugate gradient preconditioned by the constant-coefficient solve replaces them since
step 17, in about 35 iterations at 10:1 and 350 at 1000:1, of the order of √(ρmax/ρ0). RK3-CN takes
1.2 νmax/ρmin implicitly, and corrects the pressure for it with ν/ρ where the pressure lives (2ν/ρ
with a viscosity model, see above). A density that the flow does not carry conserves no mass unless
the flow runs along its contours, so a prescribed one suits manufactured solutions and flows such as
a stratified fluid at rest. RK3-CN's first step starts from the pressure that balances the initial
state, found by a projected Euler step: from the pressure zero, its implicit viscous solve saw the
weight of a fluid at rest before the projection did and set it moving (by 3 × 10⁻⁵ on 12 × 16 cells
with dt = 0.01 and ν = 0.01), with a constant density as with a variable one.

**Stretched grids** (step 10). The control volume of a velocity on a face is made of halves of
the two cells either side of the face, so its other two sides cut through both cells. The
velocity that carries the flux through such a side is the two cells' mean weighted by their
widths: the flux is then the sum of the two half-sides' fluxes, so the control volume balances
mass whenever both cells do, and central convection, whose convected values stay plain means,
conserves kinetic energy, as in Verstappen & Veldman's (2003) symmetry-preserving
discretization. On a stirred, divergence-free field the energy rate Σ Ω u·C(u) vanishes to
6 × 10⁻¹⁷ of its terms; with the plain mean as the carrying velocity it reached 1.6 × 10⁻³ to
0.54. On a uniform axis the accessors return the spacing itself and the weighted mean is the
plain one, so the generic kernels repeat the uniform arithmetic exactly. Only the Laplacians
have methods of their own on a stretched grid, ((u_e − u)/Δ_e − (u − u_w)/Δ_w)/Ω along each
direction, since the uniform ones' r² weighting must stay for bit-identity. Cells of equal width
laid out by a map (`MappedSpacing(identity)`) send uniform cells through every stretched kernel
and the dense lines, so their runs must repeat the uniform ones to rounding: the quickest check
of a new stretched kernel. Keep those runs within the explicit schemes' limits: a Bingham
plastic with RK3 at 35 times its default step drifted 4.7 × 10⁻⁵ from the uniform run, the
unstable step amplifying rounding. The default step takes the narrowest widths along each
direction, which bound the stretched operators' spectra (Gershgorin): safe, but conservative
where the narrowest cells lie by walls at rest. The TVD limiters take their ratios of
differences along the indices. That stays second order on a smooth stretching (van Leer and
Koren 1.95 to 2.37 from N = 64 to 128), but where the widths jump, as across a periodic side
with the cells clustered toward one end (14-fold for β = 2), they clip: the periodic
Taylor–Green vortex converges at 1.52 to 1.66, against 1.84 and 1.96 with central convection.
Where the middle of the domain is not a face, the centreline profiles interpolate linearly
between the faces either side.

**k-ε** (step 11). A manufactured solution for k-ε must keep the production well away from ε.
With the sources fixed, the equilibrium of the k-ε equations at a production P = rε has, in units
of ε/k, the Jacobian [[2r, −(r + 1)], [C1r + C2, −2C2]]. Its determinant, 1.44r² − 4.32r + 1.92, is
negative for 0.54 < r < 2.46: a saddle, the growth of k-ε turbulence in homogeneous shear. At
r = 1 it grows at 0.42 ε/k, and the discrete solution left the exact one and diverged at
t ≈ 2.2. With P ≈ ε/8 (ε₀ = 8ν⟨γ̇²⟩, k₀ = √(νε₀/Cμ), so ν_t ≈ ν) the equilibrium is stable, and the
runs stop at t = 0.5 as the other transient manufactured runs do. Far above ε (P ≈ 50 against
ε ≈ 0.1 in a first attempt) the production's discretization error swamps k's balance. k and ε
need a limiter: convected centrally by an explicit step they went unstable at a cell Péclet number
of 16. The wall's viscosity sits at the wall's nodes, where the stress takes the velocity's mirror
ghosts, so ν_w = νκy*/ln(Ey*) makes ν_w u_p/y_p the log law's shear stress exactly, and it equals
ν at y_lam, where the log law meets u⁺ = y⁺. The wall cells' production is then the log law's from
the shear stress the momentum sees, and in equilibrium it equals their ε. Elsewhere on a side with
Dirichlet ghosts the mean of four cells at a node is the side's value to second order. Euler, AB2
and RK3 need `dt`, as the eddy viscosity has no bound known in advance; RK3CN's default step does
not depend on the viscosity.

**Bit-identical cavity results.** Write a generalized kernel as (f_e − f_w + r f_n − r f_s)/Δx with
r = Δx/Δy, multiplying term by term and keeping the left-to-right order; with r = 1.0 it repeats
the square-grid arithmetic exactly. Both the split form (f_e − f_w)/Δx + (f_n − f_s)/Δy and
r (f_n − f_s) change the rounding. Likewise keep the viscous time-step limit h²/(8ν) for square
cells: the general 1/(4ν(1/Δx² + 1/Δy²)) differs from it in the last bit for about 30% of N.

**Reference data.**
- Channel DNS (Moser, Kim & Mansour 1999; Lee & Moser 2015): https://turbulence.oden.utexas.edu
- NASA Turbulence Modeling Resource, now hosted at https://tmbwg.github.io/turbmodels/
- DFG cylinder and rising-bubble benchmarks: FEATFLOW,
  https://wwwold.mathematik.tu-dortmund.de/~featflow/
- ERCOFTAC classic database (tall cavity, case 79): licensed CC BY-NC-SA 4.0, so the script
  downloads it rather than the repository storing it.
- Dipole–wall collision: Clercx & Bruneau's (2006) values as Lam (2018) quotes them,
  https://arxiv.org/abs/1804.09640
- The cavity's Hopf bifurcation: King, Kaszás, Buza, Jussiau & Haller (2026, §4.2),
  https://arxiv.org/abs/2603.19079
