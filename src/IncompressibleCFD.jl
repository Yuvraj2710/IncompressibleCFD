module IncompressibleCFD
using LinearAlgebra
using FFTW

include("threads.jl")            # multithreaded loops, on when Julia has several threads
include("interface.jl")          # Problem / Discretization / TimeScheme and the interface contract
include("boundary_conditions.jl") # NoSlip, FreeSlip, Periodic, Inflow, Outflow
include("problems.jl")           # the cavity, the backward-facing step, exact and manufactured solutions
include("solids.jl")             # solid blocks: SolidBlock, WithSolids
include("bodies.jl")             # immersed bodies: Cylinder, WithBodies, CylinderInChannel
include("scalars.jl")            # transported scalars: Scalar, Dirichlet, Neumann, WithScalars, Buoyancy
include("buoyant_flows.jl")      # natural convection: DifferentiallyHeatedCavity, RayleighBenard
include("phase_field.jl")        # two immiscible fluids: PhaseField, StaticDrop, CapillaryWave
include("viscosity.jl")          # variable viscosity: PowerLaw, Bingham, Carreau, WithViscosity
include("problems3.jl")          # problems in 3D: LidDrivenCavity3D, BeltramiFlow, ManufacturedSolution3D, TurbulentChannel3D, Extruded
include("les.jl")                # eddy viscosities of large-eddy simulation, in 3D
include("density.jl")            # variable density: PrescribedDensity, ScalarDensity, WithDensity
include("two_fluids.jl")         # two fluids of their own densities and viscosities: TwoFluids
include("volume_of_fluid.jl")    # two fluids with a sharp interface: VolumeOfFluid, DamBreak
include("level_set.jl")          # two fluids told apart by a conservative level set: ConservativeLevelSet
include("turbulence.jl")         # turbulence models: the k-ε models, TurbulentChannel, TurbulentBackwardStep
include("komega.jl")             # the k-ω models: Wilcox's and Menter's SST
include("spalart_allmaras.jl")   # the Spalart–Allmaras model
include("resolved_manufactured.jl") # manufactured solutions for the k-ω models and Spalart–Allmaras
include("timestepping.jl")       # Euler, AB2, RK3, RK3CN, written against the interface

include("mac/grid.jl")           # MAC2: second-order staggered finite volumes
include("mac/grid3.jl")          # and its grid in 3D
include("mac/solids.jl")
include("mac/boundary.jl")
include("mac/boundary3.jl")
include("mac/convection.jl")
include("mac/diffusion.jl")
include("mac/stress.jl")
include("mac/density.jl")
include("mac/pressure.jl")
include("mac/solvers.jl")        # the solver layer: line solvers and fast diagonalization
include("mac/poisson_fft.jl")
include("mac/helmholtz.jl")
include("mac/operators3.jl")     # MAC2 in 3D: its operators and solvers
include("mac/solvers3.jl")
include("mac/stress3.jl")        # and its stresses with an eddy viscosity
include("mac/stepsize.jl")
include("mac/mac2.jl")
include("mac/mac2_3d.jl")
include("mac/bodies.jl")
include("mac/scalar_transport.jl")
include("mac/phase_field.jl")
include("mac/two_fluids.jl")
include("mac/plic.jl")           # the volume of fluid's interface in a cell
include("mac/volume_of_fluid.jl")
include("mac/level_set.jl")
include("mac/turbulence.jl")
include("mac/wall_resolved.jl")
include("mac/komega.jl")
include("mac/spalart_allmaras.jl")
include("mac/stencils.jl")       # MAC4: fourth-order staggered finite differences
include("mac/mac4.jl")

include("dgsem/basis.jl")        # DGSEM: nodal discontinuous Galerkin spectral elements
include("dgsem/line.jl")
include("dgsem/dgsem.jl")
include("dgsem/operators.jl")
include("dgsem/scalars.jl")
include("dgsem/properties.jl")

include("driver.jl")             # simulate, solve_cavity
include("verification.jl")       # manufactured-solution checks for any discretization

export Problem, LidDrivenCavity, BackwardFacingStep, DipoleWallCollision
export TaylorGreenVortex, CouetteFlow, PoiseuilleFlow, KovasznayFlow, StokesSecondProblem
export ManufacturedSolution
export Problem3D, LidDrivenCavity3D, BeltramiFlow, ManufacturedSolution3D, Extruded, TurbulentChannel3D
export SolidBlock, WithSolids, solids
export ImmersedBody, Cylinder, WithBodies, CylinderInChannel, bodies, body_force
export BoundaryCondition, NoSlip, FreeSlip, Periodic, Inflow, Outflow
export Scalar, ScalarCondition, Dirichlet, Neumann, WithScalars, manufactured_scalar
export Buoyancy, DifferentiallyHeatedCavity, RayleighBenard, manufactured_buoyancy, wall_gradient
export CahnHilliard, TwoFluids, RisingBubble, RayleighTaylor, PhaseField, StaticDrop, CapillaryWave, chemical_potential, manufactured_phase_field
export VolumeTracking, PLIC, LevelSet, VolumeOfFluid, ConservativeLevelSet, DamBreak, advect_fraction, interface_segments,
       interface_curvature
export ViscosityModel, PrescribedViscosity, PowerLaw, Bingham, Carreau, WithViscosity, manufactured_viscosity
export LESModel, Smagorinsky, WALE, Vreman, DynamicSmagorinsky
export DensityModel, PrescribedDensity, ScalarDensity, WithDensity, manufactured_density
export TurbulenceModel, KEpsilon, LaunderSharmaKEpsilon, ChienKEpsilon, KOmega, KOmegaSST, SpalartAllmaras,
       TurbulentChannel, TurbulentBackwardStep, manufactured_turbulence, wall_shear_stress
export Discretization, MAC2, MAC4, DGSEM
export TimeScheme, Euler, AB2, RK3, RK3CN
export ConvectionScheme, Central, Blend
export Limiter, VanLeer, Koren, Minmod, Superbee, MC
export Grid, Grid3, Params, Fields, Fields3, Spacing, UniformSpacing, ClusteredSpacing, MappedSpacing, cell_centres, cell_faces
export simulate, solve_cavity, mms_convergence, mms_temporal_order

end
