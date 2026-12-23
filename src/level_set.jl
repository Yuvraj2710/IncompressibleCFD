# Two immiscible fluids told apart by a conservative level set (Olsson & Kreiss 2005): the volume
# fraction ψ of fluid 1 smoothed across the interface into the profile
#   ψ = ½(1 + tanh(d/(2ε))),
# d being the signed distance from the interface, positive in fluid 1, and ε = wΔ for cells of side
# Δ and a width of w cells (1 by default). The flow carries ψ in flux form,
#   ∂ψ/∂t + ∇·(u ψ) = 0,
# so that each fluid's volume is conserved, and a reinitialization restores the profile that the
# advection smears; MAC2's schemes are in mac/level_set.jl. The interface is the 0.5-contour, the
# surface tension σ pushes the flow with the force σκ∇ψ, balanced as a volume fraction's is
# (volume_of_fluid.jl), and the fluids have the problem's density 1 and viscosity or, with
# fluids = TwoFluids(; densities, viscosities), their own, ρ linear and μ harmonic in ψ, clamped to
# [0, 1], as for a volume fraction but without smoothing. The time schemes advect ψ by half a step
# at each step's start and end, as they advect a volume fraction (advect_interface!,
# timestepping.jl).

# A conservative level set: fluid 1 fills the region where shape(x, y) > 0 at first, shape being
# the signed distance from the interface, or close to it there (Disk is). The surface tension is σ
# (zero by default) and, with `fluids`, the fluids have their own densities and viscosities. The
# sides bcs are Neumann() (by default), which the interface meets at right angles, or Periodic
# where the flow is. The profile's ε is `width` cells (1 by default: with 0.5 the currents around a
# drop at rest do not settle, examples/static_drop).
ConservativeLevelSet(; shape, tension::Real = 0.0, fluids::Union{Nothing, TwoFluids} = nothing,
                     bcs::NamedTuple = map(_ -> Neumann(), SIDE_NAMES), width::Real = 1.0) =
    Scalar(; diffusivity = 0.0, bcs, initial = FluidShape(shape), volume_tracking = VolumeTracking(; tension, fluids, method = LevelSet(; width)))
