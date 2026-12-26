# The three roles of a simulation and the contract between them:
#   Problem         (problems.jl)     what is solved: domain, viscosity, lid speed, forcing, initial and exact solution
#   Discretization  (this file)       how space is discretized: resolution, state, operators, projection, solvers
#   TimeScheme      (timestepping.jl) how time advances, written only against the methods below
# A new discretization (a DGSEM, say) subtypes Discretization and implements these methods; the time
# schemes, `simulate` and the verification helpers then work unchanged. The README section "Adding a
# discretization" gives each method's contract in full. Only `d` is typed in the fallbacks below, so
# an implementation may type its other arguments as it likes without creating method ambiguities.
abstract type Problem end
abstract type Discretization end
abstract type TimeScheme end

missing_method(f, x) = error("$(nameof(typeof(x))) does not implement `$f`; ",
                             "see the README section \"Adding a discretization\"")

# The state is whatever initial_state returns; the time schemes reach into it only through these.
# velocity must return the state's own arrays (or views of them), never copies: the time schemes
# update them in place.
velocity(st) = missing_method(:velocity, st)     # Tuple of velocity component arrays, e.g. (U, V)
pressure(st) = missing_method(:pressure, st)
# Optional: the state's own arrays that a step finds as the pressure is found, as multipliers of
# the constraints it imposes, which simulate extrapolates to the step's end (driver.jl): the
# pressure, and any others (MAC2 adds its immersed bodies' forces).
multipliers(st) = (pressure(st),)

# Buffers and solvers for one run, created once (the time loop must not allocate).
workspace(d::Discretization, pb, ts) = missing_method(:workspace, d)
# Velocity from initial_velocity(pb, x, y), pressure zero.
initial_state(d::Discretization, pb) = missing_method(:initial_state, d)
# Impose the velocity boundary conditions at time t (a no-op for weakly imposed conditions).
apply_bc!(d::Discretization, st, pb, t) = missing_method(:apply_bc!, d)
# C (a Tuple like velocity(st)) = discrete div(u u), as a time derivative (mass matrix applied).
convection!(C, d::Discretization, ws, st, pb, t) = missing_method(:convection!, d)
# L = discrete Laplacian of each velocity component, boundary data taken at time t.
laplacian!(L, d::Discretization, ws, st, pb, t) = missing_method(:laplacian!, d)
# F .+= body force at time t; called only when has_forcing(pb).
add_forcing!(F, d::Discretization, ws, pb, t) = missing_method(:add_forcing!, d)
# u += c * grad(p).
add_pressure_gradient!(d::Discretization, st, c) = missing_method(:add_pressure_gradient!, d)
# Make u discretely divergence-free over a (sub)step dt: solve for the pressure increment φ, set
# u -= dt grad(φ), impose the boundary conditions at t; keep φ and div(u*) for update_pressure!.
project!(d::Discretization, ws, st, dt, pb, t) = missing_method(:project!, d)
# p += φ - (nu_cn / 2) div(u*); nu_cn is ν for Crank–Nicolson viscosity and 0 otherwise. With a
# variable density, p += ρ0 (φ - (nu_cn / 2) div(u*)), ρ0 being the least density of the pressure
# term (update_density!); RK3CN calls update_pressure_variable! instead then, and with a variable
# viscosity.
update_pressure!(d::Discretization, ws, st, nu_cn) = missing_method(:update_pressure!, d)
# Replace u by the solution of (I - c L) u = u, boundary data at t (schemes with implicit viscosity).
# RK3CN calls it with three different c per step (α_k dt ν), so cache one factorization per c; with
# a variable viscosity, c changes from one substep to the next.
implicit_viscous!(d::Discretization, ws, st, c, pb, t) = missing_method(:implicit_viscous!, d)
# Default time step of the time scheme on this discretization.
stable_dt(d::Discretization, pb, ts) = missing_method(:stable_dt, d)
# Optional: whether the discretization handles a problem posed on [0, Lx] x [0, Ly] (domain(pb),
# problems.jl). simulate refuses the domains for which this is false; by default only the unit
# square is accepted, so a discretization written for it needs nothing more.
supports_domain(d::Discretization, Lx, Ly) = Lx == 1 && Ly == 1
# Optional: problems in 3D (problems3.jl), whose domain is (Lx, Ly, Lz); MAC2 solves them.
supports_3d(d::Discretization) = false
# Optional: whether the discretization imposes the problem's boundary conditions,
# boundary_conditions(pb) (boundary_conditions.jl). By default only the cavity's walls are imposed:
# no-slip, at rest except the north wall, which slides at lid_speed(pb, t).
supports_boundary_conditions(d::Discretization, pb) = has_cavity_walls(pb)

# Optional: transported scalars (scalars.jl), called only for a problem that has them. The state's
# scalar fields are scalar_fields(st), its own arrays in the order and with the names of scalars(pb)
# (none by default); the methods below parallel the velocity's, one array or coefficient per scalar.
supports_scalars(d::Discretization, pb) = !has_scalars(pb)
# Optional: solid blocks (solids.jl), called only for a problem that has them.
supports_solids(d::Discretization, pb) = !has_solids(pb)
# Optional: immersed bodies (bodies.jl), called only for a problem that has them.
supports_bodies(d::Discretization, pb) = !has_bodies(pb)
scalar_fields(st) = ()
# Impose each scalar's boundary conditions at time t.
apply_scalar_bc!(d::Discretization, ws, st, pb, t) = missing_method(:apply_scalar_bc!, d)
# C (like scalar_fields(st)) = discrete div(u c) of each scalar, as a time derivative (MAC2 and the
# DGSEM take div(u c) - c div(u), which keeps a uniform scalar uniform; on MAC2 it is div(u c) once
# the velocity is projected; see mac/scalar_transport.jl and dgsem/scalars.jl).
scalar_convection!(C, d::Discretization, ws, st, pb, t) = missing_method(:scalar_convection!, d)
# L = discrete Laplacian of each scalar, boundary data taken at time t.
scalar_laplacian!(L, d::Discretization, ws, st, pb, t) = missing_method(:scalar_laplacian!, d)
# F .+= each scalar's source at time t.
add_scalar_sources!(F, d::Discretization, ws, pb, t) = missing_method(:add_scalar_sources!, d)
# Replace each scalar c by the solution of (I - c_k L) c = c, boundary data at t; c holds one
# coefficient per scalar (α_k dt κ for RK3CN).
implicit_scalar_diffusion!(d::Discretization, ws, st, c, pb, t) = missing_method(:implicit_scalar_diffusion!, d)
# Max error of each scalar against its exact solution, as a NamedTuple named like scalars(pb).
scalar_error(d::Discretization, st, pb, t) = missing_method(:scalar_error, d)
# Optional: the scalars' buoyancy (scalars.jl), called only for a problem with a scalar that has
# one. F (like the velocity) .+= the body force -β (c - c₀) g of every such scalar, from the state's
# scalars; the time schemes call it at a (sub)step's start, with the other explicit terms.
supports_buoyancy(d::Discretization, pb) = !has_buoyancy(pb)
add_buoyancy!(F, d::Discretization, ws, st, pb, t) = missing_method(:add_buoyancy!, d)
# Optional: phase fields (phase_field.jl), called only for a problem with a scalar that is one, of
# mobility M, interface width ε and λ = 3σε/(2√2) for its surface tension σ. N and B (like
# scalar_fields(st)) = M ∇²(λφ³/ε²), the part of each phase field φ's Cahn–Hilliard term that is
# not linear, and ∇²∇²φ, from the state at time t; the entries of the other scalars are left alone.
# Returns, like scalar_diffusion!, N's largest diffusivity, 3Mλφ²/ε² for the largest φ² (zero for
# the other scalars), of which RK3CN takes a constant part implicitly.
supports_phase_field(d::Discretization, pb) = !has_phase_field(pb)
phase_field_terms!(N, B, d::Discretization, ws, st, pb, t) = missing_method(:phase_field_terms!, d)
# Replace each phase field φ by the solution of (I - h (a_k - Mλ/ε²) ∇² + h Mλ ∇²∇²) φ = φ, a holding
# one coefficient per scalar (zero, or with RK3CN the diffusivity plus the constant part of N's). The
# other scalars are left alone, and implicit_scalar_diffusion! leaves the phase fields alone.
implicit_phase_field!(d::Discretization, ws, st, h, a, pb, t) = missing_method(:implicit_phase_field!, d)
# F (like the velocity) .+= the capillary force μ∇φ of every phase field, μ = (λ/ε²)(φ³ - φ) - λ∇²φ
# its chemical potential from the state's φ; the time schemes call it with add_buoyancy!.
add_capillary_force!(F, d::Discretization, ws, st, pb, t) = missing_method(:add_capillary_force!, d)
# Optional: a volume fraction (volume_of_fluid.jl), called only for a problem with a scalar that is
# one. Advect it over half the step dt with the state's velocity: at the step's start (half = 1),
# before the flow's terms, which then take the fluids' density, viscosity and surface tension
# halfway through the step, and at its end (half = 2), with the new velocity. The time schemes'
# other scalar terms leave it alone, and add_capillary_force! adds its surface tension σκ∇c.
supports_volume_of_fluid(d::Discretization, pb) = !has_volume_of_fluid(pb)
advect_interface!(d::Discretization, ws, st, pb, dt, half) = missing_method(:advect_interface!, d)
# Optional: a variable viscosity (viscosity.jl), called only for a problem with a viscosity model,
# in place of laplacian! in the explicit terms. S (like the velocity) = discrete ∇·[2ν S(u)], ν being
# the model's at time t along the state's velocity; returns the largest ν it took, of which RK3CN
# then takes a constant part implicitly (implicit_viscous!).
supports_variable_viscosity(d::Discretization, pb) = !has_variable_viscosity(pb)
stress_divergence!(S, d::Discretization, ws, st, pb, t) = missing_method(:stress_divergence!, d)
# With a viscous term whose coefficient varies, a viscosity model's or a density's, RK3CN calls this
# in place of update_pressure!: p += ρ0 (φ - (θ/2) div(u*)), θ being the viscous term's coefficient
# on a gradient where p lives: 2ν/ρ for the stress ∇·[2ν S(u)] over ρ, ν from the last
# stress_divergence!, and ν/ρ for (ν/ρ)∇²u with ν = viscosity(pb); ρ is the last update_density!'s
# (ρ = ρ0 = 1 without a density model).
update_pressure_variable!(d::Discretization, ws, st, pb) = missing_method(:update_pressure_variable!, d)
# Optional: a turbulence model (turbulence.jl), a viscosity model whose eddy viscosity comes from
# fields the state carries, which stress_divergence! takes as they are. After each step of the
# flow, simulate calls advance_turbulence! to advance them from t - dt to t with the new velocity;
# it returns their residual, U max|Δf|/(dt max|f|) over the fields f, U the velocity scale, which a
# steady run brings below tol as it does the velocity's.
supports_turbulence(d::Discretization, pb) = !has_turbulence(pb)
advance_turbulence!(d::Discretization, ws, st, pb, t, dt) = missing_method(:advance_turbulence!, d)
# With scalars in a turbulent flow, in place of scalar_laplacian! times κ: S (like scalar_fields(st))
# = discrete ∇·[(κ + ν_t/σ_t) ∇c] of each scalar, ν_t as the last stress_divergence! took it and the
# boundary data at time t; returns the largest diffusivity of each scalar, of which RK3CN then takes a
# constant part implicitly (implicit_scalar_diffusion!).
scalar_diffusion!(S, d::Discretization, ws, st, pb, t) = missing_method(:scalar_diffusion!, d)
# Max errors of the model's fields against their exact solutions, (k = ..., ε = ...) for k-ε.
turbulence_error(d::Discretization, st, pb, t) = missing_method(:turbulence_error, d)
# Optional: a variable density (density.jl), called only for a problem with a density model. The
# time schemes divide the viscous term by ρ (taking it as a variable viscosity's: stress_divergence!
# or ν laplacian!, then divide_by_density!) and take the pressure term as (1/ρ)∇p, split as Dodd &
# Ferrante (2014) do: the predictor adds (1/ρ)∇p̂ for a pressure p̂ extrapolated in time
# (add_pressure_acceleration!), project! is unchanged, and update_pressure! adds ρ0 φ (RK3CN's
# update_pressure_variable!, with the viscous correction above).
supports_variable_density(d::Discretization, pb) = !has_variable_density(pb)
# Update the density to time t, from the state's scalars; the time schemes call it at the start and
# at the end of each (sub)step. Keep the previous one: the pressure term takes the mean of the two,
# and ρ0 is its least value. Returns the least density of this update.
update_density!(d::Discretization, ws, st, pb, t) = missing_method(:update_density!, d)
# F (like the velocity) ./= ρ, the density of the last update.
divide_by_density!(F, d::Discretization, ws, st) = missing_method(:divide_by_density!, d)
# u += c (1/ρ) grad(p), ρ being the pressure term's density.
add_pressure_acceleration!(d::Discretization, ws, st, c) = missing_method(:add_pressure_acceleration!, d)
# After the first projection and update_pressure! of a run, which has no earlier increment to
# extrapolate the pressure by (its pressure starts from zero, or with RK3CN from the initial
# state's), and with a volume fraction after every one: repeat the projection until the velocity
# and pressure are those of the projection with the variable coefficient (dt the projection's
# step), to the relative tolerance rtol; returns the number of repetitions.
settle_pressure!(d::Discretization, ws, st, dt, pb, t; rtol = 1e-11) = missing_method(:settle_pressure!, d)

# simulate's checks, which a discretization may also call in its own methods.
function check_domain(d::Discretization, pb)
    if is3d(pb)
        supports_3d(d) ||
            error("$(nameof(typeof(d))) solves problems in 2D, but $(nameof(typeof(pb))) is in 3D: a discretization ",
                  "solves them only if it extends IncompressibleCFD.supports_3d (MAC2 does)")
        length(domain(pb)) == 3 || error("a problem in 3D has a domain (Lx, Ly, Lz); $(nameof(typeof(pb))) has $(domain(pb))")
        return nothing
    end
    length(domain(pb)) == 2 ||
        error("a problem in 2D has a domain (Lx, Ly); $(nameof(typeof(pb))) has $(domain(pb)), and one in 3D says is3d(pb) = true")
    Lx, Ly = domain(pb)
    supports_domain(d, Lx, Ly) ||
        error("$(nameof(typeof(d))) does not support the domain $Lx × $Ly of this problem: a discretization covers ",
              "the unit square only, unless it extends IncompressibleCFD.supports_domain (MAC2 and DGSEM cover any rectangle)")
    return nothing
end

function check_boundary_conditions(d::Discretization, pb)
    validate_bcs(boundary_conditions(pb))
    supports_boundary_conditions(d, pb) ||
        error("$(nameof(typeof(d))) does not impose the boundary conditions of $(nameof(typeof(pb))): a discretization ",
              "imposes only the cavity's walls (no-slip, at rest except the north wall sliding at lid_speed), unless ",
              "it extends IncompressibleCFD.supports_boundary_conditions (MAC2 and the DGSEM impose every condition, ",
              "but MAC2 with psolver = :cg only walls and inflow)")
    return nothing
end

function check_scalars(d::Discretization, pb)
    validate_scalars(pb)
    supports_scalars(d, pb) ||
        error("$(nameof(typeof(d))) does not transport scalars, but $(nameof(typeof(pb))) has some: a discretization ",
              "transports them only if it extends IncompressibleCFD.supports_scalars (MAC2 and the DGSEM do)")
    supports_buoyancy(d, pb) ||
        error("$(nameof(typeof(d))) does not let scalars push the flow, but a scalar of $(nameof(typeof(pb))) has a ",
              "buoyancy: a discretization applies it only if it extends IncompressibleCFD.supports_buoyancy (MAC2 and the DGSEM do)")
    supports_phase_field(d, pb) ||
        error("$(nameof(typeof(d))) does not carry phase fields, but a scalar of $(nameof(typeof(pb))) is one: a ",
              "discretization carries them only if it extends IncompressibleCFD.supports_phase_field (MAC2 does)")
    supports_volume_of_fluid(d, pb) ||
        error("$(nameof(typeof(d))) does not track volumes of fluid, but a scalar of $(nameof(typeof(pb))) is a volume ",
              "fraction: a discretization tracks them only if it extends IncompressibleCFD.supports_volume_of_fluid (MAC2 does)")
    return nothing
end

function check_solids(d::Discretization, pb)
    supports_solids(d, pb) ||
        error("$(nameof(typeof(d))) does not support solid blocks, but $(nameof(typeof(pb))) has some: a discretization ",
              "supports them only if it extends IncompressibleCFD.supports_solids (MAC2 does)")
    return nothing
end

function check_bodies(d::Discretization, pb)
    supports_bodies(d, pb) ||
        error("$(nameof(typeof(d))) does not immerse bodies, but $(nameof(typeof(pb))) has some: a discretization ",
              "immerses them only if it extends IncompressibleCFD.supports_bodies (MAC2 does)")
    return nothing
end

function check_density(d::Discretization, pb)
    validate_density(pb)
    supports_variable_density(d, pb) ||
        error("$(nameof(typeof(d))) does not support a variable density, but $(nameof(typeof(pb))) has one: a ",
              "discretization supports it only if it extends IncompressibleCFD.supports_variable_density (MAC2 and the DGSEM do)")
    return nothing
end

function check_turbulence(d::Discretization, pb)
    validate_turbulence(pb)
    supports_turbulence(d, pb) ||
        error("$(nameof(typeof(d))) does not support turbulence models, but $(nameof(typeof(pb))) has one: a ",
              "discretization supports them only if it extends IncompressibleCFD.supports_turbulence (MAC2 does)")
    return nothing
end

function check_viscosity(d::Discretization, pb)
    validate_viscosity(pb)
    supports_variable_viscosity(d, pb) ||
        error("$(nameof(typeof(d))) does not support a variable viscosity, but $(nameof(typeof(pb))) has one: a ",
              "discretization supports it only if it extends IncompressibleCFD.supports_variable_viscosity (MAC2 and the DGSEM do)")
    return nothing
end

# Diagnostics. centerlines -> (; yu, u_cl, xv, v_cl): u along x = Lx/2 at heights yu and v along
# y = Ly/2 at abscissae xv, strictly inside (0, Ly) and (0, Lx) and increasing (consumers add the
# wall values themselves). The errors are maxima against exact_solution(pb, x, y, t), the pressure
# one with the mean removed from both.
centerlines(d::Discretization, st) = missing_method(:centerlines, d)
max_divergence(d::Discretization, ws, st) = missing_method(:max_divergence, d)
velocity_error(d::Discretization, st, pb, t) = missing_method(:velocity_error, d)
pressure_error(d::Discretization, st, pb, t) = missing_method(:pressure_error, d)
