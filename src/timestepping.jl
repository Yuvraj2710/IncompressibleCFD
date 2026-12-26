# Time schemes, written only against the Discretization interface (interface.jl), so they drive any
# discretization. Each step ends in an incremental projection: the predictor uses the old pressure
# gradient, project! removes the divergence and update_pressure! accumulates the increment. The
# transported scalars, if any, take the same steps; without them their code compiles away. Their
# buoyancy joins the velocity's explicit terms, taken from the scalars at the (sub)step's start.
# With a variable viscosity the viscous term ∇·[2ν S(u)] (stress_divergence!) replaces ν∇²u: among
# the explicit terms in Euler, AB2 and RK3, and in RK3CN's Crank–Nicolson half as described below;
# without one, that code compiles away too.
#
# A phase field (phase_field.jl) adds the Cahn–Hilliard terms M∇²μ = N - (Mλ/ε²)∇²φ - Mλ∇⁴φ,
# N = (Mλ/ε²)∇²φ³, to its scalar's, and the capillary force μ∇φ to the velocity's explicit terms,
# from the fields at the (sub)step's start. RK3CN takes them as it takes a variable viscosity: N less
# D0∇²φ, D0 = 1.2 × 3(Mλ/ε²) max φ² at the substep's start, explicitly in a predictor–corrector, and
# the rest, D0∇² - (Mλ/ε²)∇² - Mλ∇⁴ with the diffusivity's κ∇², by Crank–Nicolson, one solve of
# I - h(a - Mλ/ε²)∇² + hMλ∇⁴ (solve_biharmonic!). Euler, AB2 and RK3 take N and κ∇²φ explicitly
# and the rest by backward Euler over each (sub)step: first order in time.
#
# A volume fraction (volume_of_fluid.jl) is advected by its own scheme, half a step at each step's
# start with the velocity there and the other half at its end with the new velocity
# (advect_interface!); the scalars' terms leave it alone, so in between, over every substep, it
# holds its value halfway through the step, from which the density, the viscosity and the surface
# tension σκ∇c come, the last joining the capillary force.
#
# With a variable density ρ (density.jl) the viscous term V(u) is divided by ρ, the density at the
# term's time, and takes the variable viscosity's path even with a constant ν (as (ν/ρ)∇²u). The
# pressure term (1/ρ)∇p is split as Dodd & Ferrante (2014) split it: with a constant ρ0, at most the
# least density, (1/ρ)∇p = (1/ρ0)∇p + (1/ρ - 1/ρ0)∇p̂ + (1/ρ - 1/ρ0)∇(p - p̂), whose last term is
# dropped. The predictor takes (1/ρ)∇p̂ (add_pressure_acceleration!), the projection's
# constant-coefficient Poisson equation the rest, as φ = (p - p̂)/ρ0, and the pressure becomes
# p̂ + ρ0 φ. p̂ is the pressure extrapolated by the increment the same (sub)step had in the previous
# step (p̂ = 2pⁿ - pⁿ⁻¹ for Euler and AB2), so p - p̂ = O(dt²) and the dropped term costs O(dt³) per
# (sub)step: second order, one below RK3's own. Mode by mode the extrapolation's error follows
# ε' = c (2ε - ε_old), c = 1 - b between 0 and 1 - ρ0/ρmax for b an eigenvalue of ρ0 [∇·(1/ρ)∇]/∇²,
# so it decays as √c: stable because ρ0 is at most ρ (b ≤ 1). (RK3CN's Crank–Nicolson correction
# multiplies b by a factor between 0 and 1, see its advance!.) The pressure term takes the mean of
# the densities at the (sub)step's start and end, the density halfway through it: with the end's
# alone a density that changes in time would leave the steps first order. The first projection of
# a run has no earlier increment to extrapolate by, and with Euler, AB2 and RK3 its pressure starts
# from zero, where p - p̂ is the whole pressure (RK3CN's from the initial state's, initial_pressure!);
# settle_pressure! repeats it until it is the projection with the variable coefficient. With a
# volume fraction every projection is settled, and none extrapolated: across its sharp interface
# the split's error grew, the second rising bubble (densities 1000 and 1) rising at 0.34 rather than
# 0.25 (mac/volume_of_fluid.jl).
struct Euler <: TimeScheme end
struct AB2   <: TimeScheme end
struct RK3   <: TimeScheme end      # low-storage RK3, convection and diffusion explicit
struct RK3CN <: TimeScheme end      # low-storage RK3 convection, Crank–Nicolson diffusion

uses_implicit_viscous(::TimeScheme) = false
uses_implicit_viscous(::RK3CN) = true

# Adams-Bashforth weights for F^n and F^(n-1); the first step falls back to Euler.
ab_coeffs(::Euler, it) = (1.0, 0.0)
ab_coeffs(::AB2,  it) = it == 1 ? (1.0, 0.0) : (1.5, -0.5)

# Wray's low-storage third-order Runge–Kutta (Spalart, Moser & Rogers 1991) in the form of
# Le & Moin (1991): substep k advances the explicit terms by dt (γ_k F^{k-1} + ρ_k F^{k-2})
# and the implicit (Crank–Nicolson) and pressure terms by 2α_k dt, α_k = (γ_k + ρ_k) / 2.
const RK3_γ = (8/15, 5/12, 3/4)
const RK3_ρ = (0.0, -17/60, -5/12)
const RK3_α = (4/15, 1/15, 1/6)

# With a variable viscosity, RK3CN takes ν₀ ∇²u implicitly, ν₀ being this multiple of the largest
# viscosity at the substep's start, and the rest explicitly (see advance!).
const IMPLICIT_FRACTION = 1.2

# How far before its end, as a fraction of the step, the pressure a step leaves is centred. The
# pressure a (sub)step finds, as the multiplier that makes its velocity solenoidal, balances its
# explicit terms, which stand for their mean over it, so it stands for the pressure's mean over it:
# a second-order approximation of the pressure at the time the explicit terms are taken at, and only
# a first-order one at the step's end (Sanderse & Koren 2012). Euler takes them at the step's start,
# AB2 halfway through it (3/2 F^n - 1/2 F^{n-1}; its first step is Euler's), RK3's last substep at
# 5/6 of the step (9/4 F₂ - 5/4 F₁, F₂ at 2/3 of it and F₁ at 8/15), where RK3CN's Crank–Nicolson
# half is centred too. simulate extrapolates the pressure to the step's end from the last two steps'
# (driver.jl); for a scheme without a method here it takes the step's own.
pressure_lag(::TimeScheme, it) = 0.0
pressure_lag(::Euler, it) = 1.0
pressure_lag(::AB2, it) = it == 1 ? 1.0 : 0.5
pressure_lag(::Union{RK3, RK3CN}, it) = 1 / 6

# Buffers of the time schemes, one array per velocity component shaped like the state's, and the
# same for each transported scalar (empty without scalars); with a variable density, given the
# state's pressure p, some shaped like it.
struct TimeWorkspace{T<:Tuple, A<:AbstractArray, S, Q, R}
    C::T                        # convection
    L::T                        # Laplacian
    S::T                        # stress divergence, with a variable viscosity
    F::T                        # explicit right-hand side of this (sub)step
    Fprev::T                    # and of the previous one
    old::A                      # first velocity component before the step, for the residual
    Cs::S                       # the same for the scalars
    Ls::S
    Ss::S                       # diffusion with a variable diffusivity (variable_diffusion)
    Ns::S                       # a phase field's explicit Cahn–Hilliard term (phase_field_terms!)
    Bs::S                       # and the biharmonic in its implicit part
    Fs::S
    Fsprev::S
    olds::S                     # every scalar before the step, for the residual
    Pold::Q                     # with a variable density: the pressure before its extrapolation,
    Δ::R                        # and each (sub)step's increment in the previous step (else nothing)
end
TimeWorkspace(u::Tuple, c = (), p = nothing) =
    TimeWorkspace(map(zero, u), map(zero, u), map(zero, u), map(zero, u), map(zero, u), similar(first(u)),
                  map(zero, c), map(zero, c), map(zero, c), map(zero, c), map(zero, c), map(zero, c), map(zero, c),
                  map(zero, c), p === nothing ? nothing : zero(p), p === nothing ? nothing : ntuple(_ -> zero(p), 3))

# f(x, y, ...) for each scalar, with x, y, ... its entries of the NamedTuples (or tuples) xs, all
# named alike. `map` unrolls over them, where a loop over zip(xs...) may allocate once there are
# several scalars. Inlined, and specialized on f and on the number of xs, which it only passes on:
# a call to it that was not inlined boxed its arguments, a closure capturing the workspace among
# them (with two scalars, the DGSEM's convection allocated 3 kB per call).
@inline each_scalar(f::F, xs::Vararg{Any, N}) where {F, N} = (map(f, map(values, xs)...); nothing)

# The explicit terms of the scalars at the (sub)step's start: convection, and the Laplacian; with a
# variable diffusivity the diffusion in Ss, and the Laplacian too for RK3CN's implicit part if
# `laplacian`. Returns the largest diffusivity of each scalar.
function scalar_terms!(tw, d, ws, st, pb, t, laplacian = true)
    scalar_convection!(tw.Cs, d, ws, st, pb, t)
    if variable_diffusion(pb)
        κs = scalar_diffusion!(tw.Ss, d, ws, st, pb, t)
        laplacian && scalar_laplacian!(tw.Ls, d, ws, st, pb, t)
        return κs
    end
    scalar_laplacian!(tw.Ls, d, ws, st, pb, t)
    return diffusivities(pb)
end

# Fs = -C + κ L (or -C + S with a variable diffusivity) + sources for each scalar; with implicit
# diffusion, the diffusion is left out, and otherwise a phase field's N joins it.
function scalar_rhs!(tw, d, ws, pb, t, implicit)
    if implicit
        each_scalar((F, C) -> (@. F = -C; nothing), tw.Fs, tw.Cs)
    elseif variable_diffusion(pb)
        each_scalar((F, C, S) -> (@. F = -C + S; nothing), tw.Fs, tw.Cs, tw.Ss)
    else
        each_scalar((F, C, L, κ) -> (@. F = -C + κ * L; nothing), tw.Fs, tw.Cs, tw.Ls, diffusivities(pb))
    end
    has_phase_field(pb) && !implicit &&
        each_scalar((F, N, s) -> (s.cahn_hilliard === nothing || (F .+= N); nothing), tw.Fs, tw.Ns, scalars(pb))
    add_scalar_sources!(tw.Fs, d, ws, pb, t)
    return nothing
end

# One step or substep of the scalars, X += dt (a F + b Fprev) (+ dt c κ L, or dt c S with a variable
# diffusivity, the explicit half of an implicit diffusion), then Fprev = F.
function advance_scalars!(cs, tw, dt, a, b)
    each_scalar((X, F, Fp) -> (@. X += dt * (a * F + b * Fp); nothing), cs, tw.Fs, tw.Fsprev)
    each_scalar((Fp, F) -> (Fp .= F; nothing), tw.Fsprev, tw.Fs)
    return nothing
end
function advance_scalars!(cs, tw, dt, a, b, c, κs, variable)
    if variable
        each_scalar((X, F, Fp, S) -> (@. X += dt * (a * F + b * Fp + c * S); nothing), cs, tw.Fs, tw.Fsprev, tw.Ss)
    else
        each_scalar((X, F, Fp, L, κ) -> (@. X += dt * (a * F + b * Fp + c * κ * L); nothing), cs, tw.Fs, tw.Fsprev,
                    tw.Ls, κs)
    end
    each_scalar((Fp, F) -> (Fp .= F; nothing), tw.Fsprev, tw.Fs)
    return nothing
end

# RK3CN's explicit half of a phase field's Cahn–Hilliard term, φ += h (N - (Mλ/ε²) Lφ - Mλ L²φ) with
# h = α_k dt (its diffusion's half joins the other scalars', in advance_scalars!).
function phase_field_half!(cs, tw, h, pb)
    each_scalar(cs, tw.Ns, tw.Ls, tw.Bs, scalars(pb)) do X, N, L, B, s
        ch = s.cahn_hilliard
        ch === nothing && return nothing
        Mλ = ch.mobility * mixing_energy(ch)
        a = Mλ / ch.width^2
        @. X += h * (N - a * L - Mλ * B)
        return nothing
    end
    return nothing
end

# RK3CN's predictor for a phase field, as predict_scalars! is for a variable diffusivity: N is split
# as D₀ Lφ + (N - D₀ Lφ), D₀ = IMPLICIT_FRACTION × its largest diffusivity at the substep's start,
# whose first part joins the implicit solve. From φ holding R = φ_{k-1} + the substep's explicit
# terms + the Cahn–Hilliard term's half at φ_{k-1}, and Ns and Ls holding N and Lφ there: solves
# (I - h A₀) φ* = R + h (N - D₀ L)(φ_{k-1}), A₀ the linear operator with a = κ + D₀ (implicit_phase_field!),
# then leaves φ = R + h (N - D₀ L)(φ*) for the corrector's solve. R waits in Cs, spent.
function predict_phase_field!(st, tw, ws, d, pb, t, h, D0s, as)
    cs = scalar_fields(st)
    each_scalar(tw.Cs, cs, tw.Ns, tw.Ls, D0s, scalars(pb)) do R, X, N, L, D0, s
        s.cahn_hilliard === nothing && return nothing
        R .= X
        @. X += h * (N - D0 * L)
        return nothing
    end
    implicit_phase_field!(d, ws, st, h, as, pb, t)
    apply_scalar_bc!(d, ws, st, pb, t)
    phase_field_terms!(tw.Ns, tw.Bs, d, ws, st, pb, t)
    scalar_laplacian!(tw.Ls, d, ws, st, pb, t)
    each_scalar(cs, tw.Cs, tw.Ns, tw.Ls, D0s, scalars(pb)) do X, R, N, L, D0, s
        s.cahn_hilliard === nothing && return nothing
        @. X = R + h * (N - D0 * L)
        return nothing
    end
    return nothing
end

# RK3CN's predictor with a variable diffusivity, as predict_viscous! for the velocity: from the
# scalars holding R = c_{k-1} + the substep's explicit terms + h S(c_{k-1}), h = α_k dt, and Ss and
# Ls holding S(c_{k-1}) and ∇²c_{k-1}: solves c* - h κ₀ ∇²c* = R + h E(c_{k-1}), E = S - κ₀ ∇², then
# leaves c = R + h E(c*) for the corrector's solve, the boundary data at t. R waits in Cs, whose
# convection is spent.
function predict_scalars!(st, tw, ws, d, pb, t, h, κ0s)
    cs = scalar_fields(st)
    each_scalar((R, X, S, L, κ) -> (R .= X; @. X += h * (S - κ * L); nothing), tw.Cs, cs, tw.Ss, tw.Ls, κ0s)
    implicit_scalar_diffusion!(d, ws, st, map(κ -> h * κ, κ0s), pb, t)
    apply_scalar_bc!(d, ws, st, pb, t)
    scalar_diffusion!(tw.Ss, d, ws, st, pb, t)
    scalar_laplacian!(tw.Ls, d, ws, st, pb, t)
    each_scalar((X, R, S, L, κ) -> (@. X = R + h * (S - κ * L); nothing), cs, tw.Cs, tw.Ss, tw.Ls, κ0s)
    return nothing
end

# Whether the viscous term has a variable coefficient, ν or ρ; it then sits in S (variable_viscous!).
variable_viscous(pb) = has_variable_viscosity(pb) || has_variable_density(pb)

# The viscous term with a variable coefficient in S: ∇·[2ν S(u)], or ν∇²u with a constant ν, divided
# by the density of the last update_density! if it varies. Returns the largest viscosity it took.
function variable_viscous!(tw, d, ws, st, pb, t)
    if has_variable_viscosity(pb)
        νmax = stress_divergence!(tw.S, d, ws, st, pb, t)
    else
        laplacian!(tw.S, d, ws, st, pb, t)
        νmax = viscosity(pb)
        for S in tw.S
            S .*= νmax
        end
    end
    has_variable_density(pb) && divide_by_density!(tw.S, d, ws, st)
    return νmax
end

# The explicit schemes' viscous term at the (sub)step's start: ν∇²u in L, or the variable one in S.
function viscous_terms!(tw, d, ws, st, pb, t)
    if variable_viscous(pb)
        variable_viscous!(tw, d, ws, st, pb, t)
    else
        laplacian!(tw.L, d, ws, st, pb, t)
    end
    return nothing
end

# F = -C + ν L, or -C + S with a variable viscous coefficient.
function explicit_rhs!(tw, nu, pb)
    if variable_viscous(pb)
        for (F, C, S) in zip(tw.F, tw.C, tw.S)
            @. F = -C + S
        end
    else
        for (F, C, L) in zip(tw.F, tw.C, tw.L)
            threaded_entries(length(F)) do e
                @inbounds F[e] = -C[e] + nu * L[e]
            end
        end
    end
    return nothing
end

# One Adams–Bashforth step (Euler, AB2, or any scheme defining ab_coeffs); returns the new time.
# The explicit terms of the velocity and of the scalars are all taken from the state at the start.
function advance!(st, tw::TimeWorkspace, ws, d::Discretization, pb::Problem, ts::TimeScheme, it, t, dt)
    uses_implicit_viscous(ts) &&
        error("$(nameof(typeof(ts))) treats viscosity implicitly, but the Adams–Bashforth step is explicit; ",
              "define advance! for it")
    has_volume_of_fluid(pb) && advect_interface!(d, ws, st, pb, dt, 1)
    u, nu, cs = velocity(st), viscosity(pb), scalar_fields(st)
    convection!(tw.C, d, ws, st, pb, t)
    has_variable_density(pb) && update_density!(d, ws, st, pb, t)
    viscous_terms!(tw, d, ws, st, pb, t)
    isempty(cs) || scalar_terms!(tw, d, ws, st, pb, t, false)
    has_phase_field(pb) && phase_field_terms!(tw.Ns, tw.Bs, d, ws, st, pb, t)
    a, b = ab_coeffs(ts, it)
    explicit_rhs!(tw, nu, pb)
    has_forcing(pb) && add_forcing!(tw.F, d, ws, pb, t)
    has_buoyancy(pb) && add_buoyancy!(tw.F, d, ws, st, pb, t)
    has_capillary_force(pb) && add_capillary_force!(tw.F, d, ws, st, pb, t)
    for (X, F, Fp) in zip(u, tw.F, tw.Fprev)
        X .+= dt .* (a .* F .+ b .* Fp)
    end
    for (Fp, F) in zip(tw.Fprev, tw.F)
        Fp .= F
    end
    if !isempty(cs)
        scalar_rhs!(tw, d, ws, pb, t, false)
        advance_scalars!(cs, tw, dt, a, b)
    end
    t += dt
    has_phase_field(pb) && implicit_phase_field!(d, ws, st, dt, map(_ -> 0.0, scalars(pb)), pb, t)
    isempty(cs) || apply_scalar_bc!(d, ws, st, pb, t)
    pressure_predictor!(tw, d, ws, st, pb, -dt, t, 1)     # incremental: old pressure gradient
    apply_bc!(d, st, pb, t)
    project!(d, ws, st, dt, pb, t)
    update_pressure!(d, ws, st, 0.0)
    has_variable_density(pb) && pressure_corrector!(tw, d, ws, st, pb, dt, t, 1, it == 1)
    has_volume_of_fluid(pb) && advect_interface!(d, ws, st, pb, dt, 2)
    return t
end

# The predictor's pressure term over a (sub)step of length -c ending at t: ∇p, or with a variable
# density (1/ρ)∇p̂, after updating the density to t and extrapolating the pressure by the increment
# Δ[k] of this (sub)step in the previous step.
function pressure_predictor!(tw, d, ws, st, pb, c, t, k)
    if has_variable_density(pb)
        update_density!(d, ws, st, pb, t)
        P = pressure(st)
        tw.Pold .= P
        P .+= tw.Δ[k]
        add_pressure_acceleration!(d, ws, st, c)
    else
        add_pressure_gradient!(d, st, c)
    end
    return nothing
end

# After a projection with a variable density: the run's first projection is settled (its pressure
# started from zero), and the increment of every other one kept for the next step's extrapolation;
# the first one's, the whole pressure, is not an increment to extrapolate by. With a volume fraction
# every projection is settled, to SETTLE_RTOL, and none extrapolated.
const SETTLE_RTOL = 1e-8
settles_every_projection(pb) = has_volume_of_fluid(pb) && has_variable_density(pb)
function pressure_corrector!(tw, d, ws, st, pb, dt, t, k, first)
    if first
        settle_pressure!(d, ws, st, dt, pb, t)
        fill!(tw.Δ[k], 0.0)
    elseif settles_every_projection(pb)
        settle_pressure!(d, ws, st, dt, pb, t; rtol = SETTLE_RTOL)
        fill!(tw.Δ[k], 0.0)
    else
        tw.Δ[k] .= pressure(st) .- tw.Pold
    end
    return nothing
end

# One RK3 / RK3CN step: three substeps, each ending in an incremental projection over 2α_k dt.
# The explicit terms use the substep's starting state and time (boundary data and forcing at that
# time); RK3CN takes half the viscous term there and half implicitly at the substep's end time,
# and corrects the pressure update for it (Brown, Cortez & Minion 2001). The scalars advance
# alongside, their diffusion treated as the viscosity is: a variable diffusivity D (in a turbulent
# flow) is split as a variable viscosity is below, κ₀ ∇²c + (∇·(D∇c) - κ₀ ∇²c), with κ₀ =
# IMPLICIT_FRACTION × the largest D at the substep's start, by predict_scalars!; there μ ≤ D/κ₀ < 1,
# ∇·(D∇c) having no factor 2 on any field.
#
# With a variable viscosity, RK3CN's Crank–Nicolson half at the substep's end, V(u_k) with
# V(u) = ∇·[2ν S(u)], is split as ν₀∇²u_k + E(ũ), E = V - ν₀∇², and solved for u_k by the fast
# solvers with ν₀ in place of ν. A predictor takes ũ = u_{k-1}, and a corrector ũ = u*, the
# predictor's result (Picard's iteration, stopped after one step): second order. On the stiffest
# modes the corrected substep multiplies u by 1 - 4μ + 2μ² (the predictor alone by 1 - 2μ), μ
# running over the eigenvalues of (ν₀∇²)⁻¹V, so it is stable for 0 ≤ μ ≤ 2. That needs ν₀ ≥ ν
# everywhere, not ν₀ ≥ ν/2: within a substep the velocity is not solenoidal, and on a gradient V is
# 2ν∇², not ν∇². (With ν₀ = 0.6 max ν, a steady ν(x, y) varying by ±50% made the linearized step
# grow tenfold at large steps; from ν₀ = max ν on, no step grew.) So ν₀ = IMPLICIT_FRACTION × the
# largest ν at the substep's start, which leaves ν room to grow within it; larger multiples damp
# where ν is near its largest faster, and where it is far below it more slowly. A constant ν = ν₀
# leaves E = 0: the scheme is RK3CN, the corrector changing nothing.
#
# The pressure update corrects for the Crank–Nicolson half with V's own coefficient on a gradient,
# θ = 2ν/ρ where the pressure lives (ν/ρ for a constant ν over a variable ρ), not with ν₀
# (update_pressure_variable!). The predictor's velocity carries the pressure gradient, on which E
# is (θ - ν₀)∇², so mode by mode the substep passes an error of the pressure on to its increment
# multiplied by β = 1 + (1 - θ/ν₀) m with ν₀'s correction, m = cν₀k²/(1 + cν₀k²) between 0 and 1
# for c = α_k dt and a wavenumber k, and by β = 1 - (1 - θ/ν₀)² m² with θ's, between 0 and 1 as
# θ ≤ 2ν₀. With a variable density the extrapolation's error then follows ε' = (1 - βb)(2ε - ε_old)
# (b as above), which grows once βb > 4/3: with ν₀'s correction a variable viscosity and density
# diverged at the default step from 64 × 64 cells on, β reaching 2 where ν/ρ is far below ν₀.
function advance!(st, tw::TimeWorkspace, ws, d::Discretization, pb::Problem, ts::Union{RK3, RK3CN}, it, t, dt)
    u, nu, cs = velocity(st), viscosity(pb), scalar_fields(st)
    implicit = uses_implicit_viscous(ts)
    variable = variable_viscous(pb)
    has_volume_of_fluid(pb) && advect_interface!(d, ws, st, pb, dt, 1)
    implicit && it == 1 && initial_pressure!(st, tw, ws, d, pb, t, dt)
    for k in 1:3
        γ, ρ, α = RK3_γ[k], RK3_ρ[k], RK3_α[k]
        convection!(tw.C, d, ws, st, pb, t)
        ν0 = nu                                   # the viscosity taken implicitly
        if variable
            ρmin = has_variable_density(pb) ? update_density!(d, ws, st, pb, t) : 1.0
            ν0 = IMPLICIT_FRACTION * variable_viscous!(tw, d, ws, st, pb, t)
            has_variable_density(pb) && (ν0 /= ρmin)
            two_fluids(pb) && (ν0 = IMPLICIT_FRACTION * largest_kinematic_viscosity(d, ws, st))
            implicit && laplacian!(tw.L, d, ws, st, pb, t)
        else
            laplacian!(tw.L, d, ws, st, pb, t)
        end
        κs = isempty(cs) ? diffusivities(pb) : scalar_terms!(tw, d, ws, st, pb, t, implicit)
        Ds = has_phase_field(pb) ? phase_field_terms!(tw.Ns, tw.Bs, d, ws, st, pb, t) : nothing
        if implicit                               # F holds the explicit terms only
            for (F, C) in zip(tw.F, tw.C)
                threaded_entries(length(F)) do e
                    @inbounds F[e] = -C[e]
                end
            end
            has_forcing(pb) && add_forcing!(tw.F, d, ws, pb, t)
            has_buoyancy(pb) && add_buoyancy!(tw.F, d, ws, st, pb, t)
            has_capillary_force(pb) && add_capillary_force!(tw.F, d, ws, st, pb, t)
            if variable
                for (X, F, Fp, S) in zip(u, tw.F, tw.Fprev, tw.S)
                    @. X += dt * (γ * F + ρ * Fp + α * S)
                end
            else
                for (X, F, Fp, L) in zip(u, tw.F, tw.Fprev, tw.L)
                    threaded_entries(length(X)) do e
                        @inbounds X[e] += dt * (γ * F[e] + ρ * Fp[e] + α * nu * L[e])
                    end
                end
            end
        else
            explicit_rhs!(tw, nu, pb)
            has_forcing(pb) && add_forcing!(tw.F, d, ws, pb, t)
            has_buoyancy(pb) && add_buoyancy!(tw.F, d, ws, st, pb, t)
            has_capillary_force(pb) && add_capillary_force!(tw.F, d, ws, st, pb, t)
            for (X, F, Fp) in zip(u, tw.F, tw.Fprev)
                threaded_entries(length(X)) do e
                    @inbounds X[e] += dt * (γ * F[e] + ρ * Fp[e])
                end
            end
        end
        for (Fp, F) in zip(tw.Fprev, tw.F)
            threaded_entries(length(Fp)) do e
                @inbounds Fp[e] = F[e]
            end
        end
        if !isempty(cs)
            scalar_rhs!(tw, d, ws, pb, t, implicit)
            implicit ? advance_scalars!(cs, tw, dt, γ, ρ, α, κs, variable_diffusion(pb)) : advance_scalars!(cs, tw, dt, γ, ρ)
            implicit && has_phase_field(pb) && phase_field_half!(cs, tw, α * dt, pb)
        end
        t += 2α * dt
        if implicit && !isempty(cs)
            κ0s = variable_diffusion(pb) ? map(κ -> IMPLICIT_FRACTION * κ, κs) : κs
            variable_diffusion(pb) && predict_scalars!(st, tw, ws, d, pb, t, α * dt, κ0s)
            implicit_scalar_diffusion!(d, ws, st, map(κ -> α * dt * κ, κ0s), pb, t)
        end
        if has_phase_field(pb)
            if implicit
                D0s = map(D -> IMPLICIT_FRACTION * D, Ds)
                as = map(+, κs, D0s)
                predict_phase_field!(st, tw, ws, d, pb, t, α * dt, D0s, as)
                implicit_phase_field!(d, ws, st, α * dt, as, pb, t)
            else
                implicit_phase_field!(d, ws, st, 2α * dt, map(_ -> 0.0, Ds), pb, t)
            end
        end
        isempty(cs) || apply_scalar_bc!(d, ws, st, pb, t)
        pressure_predictor!(tw, d, ws, st, pb, -2α * dt, t, k)
        implicit && variable && predict_viscous!(st, tw, ws, d, pb, t, α * dt, ν0)
        implicit && implicit_viscous!(d, ws, st, α * dt * ν0, pb, t)
        apply_bc!(d, st, pb, t)
        project!(d, ws, st, 2α * dt, pb, t)
        if implicit && variable
            update_pressure_variable!(d, ws, st, pb)
        else
            update_pressure!(d, ws, st, implicit ? ν0 : 0.0)
        end
        has_variable_density(pb) && pressure_corrector!(tw, d, ws, st, pb, 2α * dt, t, k, it == 1 && k == 1)
    end
    has_volume_of_fluid(pb) && advect_interface!(d, ws, st, pb, dt, 2)
    return t
end

# RK3CN's first step starts from the pressure that balances the state's explicit terms at t, the
# one Euler's first step finds: an Euler predictor over dt from the state, projected (and settled
# with a variable density), after which the velocity is the state's again. From the pressure zero,
# the first predictor would carry all that the pressure balances, the weight of a fluid at rest say,
# and the implicit viscous solve would turn that gradient into a field that is no longer one next
# to a no-slip wall, whose difference the projection leaves in the velocity: the fluid at rest
# would move. The explicit schemes need no such start, their first projection removing it all.
# Fprev, which the first substep does not read, keeps the velocity meanwhile.
function initial_pressure!(st, tw, ws, d, pb, t, dt)
    u = velocity(st)
    for (B, X) in zip(tw.Fprev, u)
        B .= X
    end
    convection!(tw.C, d, ws, st, pb, t)
    has_variable_density(pb) && update_density!(d, ws, st, pb, t)
    viscous_terms!(tw, d, ws, st, pb, t)
    explicit_rhs!(tw, viscosity(pb), pb)
    has_forcing(pb) && add_forcing!(tw.F, d, ws, pb, t)
    has_buoyancy(pb) && add_buoyancy!(tw.F, d, ws, st, pb, t)
    has_capillary_force(pb) && add_capillary_force!(tw.F, d, ws, st, pb, t)
    for (X, F) in zip(u, tw.F)
        X .+= dt .* F
    end
    if has_variable_density(pb)
        update_density!(d, ws, st, pb, t + dt)
        add_pressure_acceleration!(d, ws, st, -dt)
    else
        add_pressure_gradient!(d, st, -dt)
    end
    apply_bc!(d, st, pb, t + dt)
    project!(d, ws, st, dt, pb, t + dt)
    update_pressure!(d, ws, st, 0.0)
    has_variable_density(pb) && settle_pressure!(d, ws, st, dt, pb, t + dt)
    for (X, B) in zip(u, tw.Fprev)
        X .= B
        fill!(B, 0.0)
    end
    apply_bc!(d, st, pb, t)
    return nothing
end

# RK3CN's predictor with a variable viscosity, from u holding R = u_{k-1} + the substep's explicit
# and pressure terms + c V(u_{k-1}), c = α_k dt, and S and L holding V(u_{k-1}) and ∇²u_{k-1}: solves
# u* - c ν₀ ∇²u* = R + c E(u_{k-1}), then leaves u = R + c E(u*), for the corrector's solve. R waits
# in C, whose convection is spent.
function predict_viscous!(st, tw, ws, d, pb, t, c, ν0)
    u = velocity(st)
    for (R, X, S, L) in zip(tw.C, u, tw.S, tw.L)
        R .= X
        @. X += c * (S - ν0 * L)
    end
    implicit_viscous!(d, ws, st, c * ν0, pb, t)
    apply_bc!(d, st, pb, t)
    variable_viscous!(tw, d, ws, st, pb, t)
    laplacian!(tw.L, d, ws, st, pb, t)
    for (X, R, S, L) in zip(u, tw.C, tw.S, tw.L)
        @. X = R + c * (S - ν0 * L)
    end
    return nothing
end
