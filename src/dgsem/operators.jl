# The DGSEM numerics: each method below is a stub to replace with the real operator. Until all of
# them work, test/test_dgsem.jl skips the manufactured-solution checks; afterwards it runs them.
# Conventions (time derivatives with the mass matrix applied, boundary data at the time passed,
# arrays shaped like the state's) are in interface.jl and the README section "Adding a
# discretization". A proven design is the incremental-projection DG of Fehn, Wall & Kronbichler
# (2017, 2018): SIPG viscous and pressure operators plus divergence and continuity penalty terms.

struct DGSEMTodo <: Exception
    method::Symbol
end
Base.showerror(io::IO, e::DGSEMTodo) =
    print(io, "DGSEM: `", e.method, "` is not implemented yet (src/dgsem/operators.jl)")

# Boundary conditions are imposed weakly, in the fluxes and penalty terms of the operators below
# (the lid moves at lid_speed(pb, t), the other walls are at rest), so there is nothing to do here.
apply_bc!(d::DGSEM, st, pb, t) = nothing

# C = div(u ⊗ u) at every node. Volume term with the derivative matrix d.D (in split form, or
# over-integrated, against aliasing), interface terms with a Lax–Friedrichs or upwind flux, wall
# fluxes with the wall velocity at time t; divide by the diagonal mass matrix.
convection!(C, d::DGSEM, ws, st, pb, t) = throw(DGSEMTodo(:convection!))

# L = lap(u) for each velocity component: symmetric interior penalty (SIPG) with a penalty of about
# (p + 1)² / h, boundary terms with the wall velocity at time t; divide by the mass matrix.
laplacian!(L, d::DGSEM, ws, st, pb, t) = throw(DGSEMTodo(:laplacian!))

# u += c grad(p): DG gradient with a central flux on the interfaces.
add_pressure_gradient!(d::DGSEM, st, c) = throw(DGSEMTodo(:add_pressure_gradient!))

# Solve the pressure Poisson problem lap(φ) = div(u*) / dt (SIPG; pure Neumann, so remove the mean)
# with preconditioned CG, set u -= dt grad(φ), then apply the divergence and continuity penalty
# step. Leave φ in ws.Φ and div(u*) in ws.div for update_pressure!.
project!(d::DGSEM, ws, st, dt, pb, t) = throw(DGSEMTodo(:project!))

# Replace u by the solution of (I - c L) u = u (SIPG Helmholtz, boundary data at t) with
# preconditioned CG. RK3CN calls this with three values of c per step: keep one preconditioner each.
implicit_viscous!(d::DGSEM, ws, st, c, pb, t) = throw(DGSEMTodo(:implicit_viscous!))

# Largest discrete divergence: element divergence together with the jumps of the normal velocity.
max_divergence(d::DGSEM, ws, st) = throw(DGSEMTodo(:max_divergence))
