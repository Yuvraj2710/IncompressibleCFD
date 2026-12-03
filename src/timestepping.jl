# Time schemes, written only against the Discretization interface (interface.jl), so they drive any
# discretization. Each step ends in an incremental projection: the predictor uses the old pressure
# gradient, project! removes the divergence and update_pressure! accumulates the increment.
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

# Buffers of the time schemes, one array per velocity component, shaped like the state's.
struct TimeWorkspace{T<:Tuple, A<:AbstractArray}
    C::T                        # convection
    L::T                        # Laplacian
    F::T                        # explicit right-hand side of this (sub)step
    Fprev::T                    # and of the previous one
    old::A                      # first velocity component before the step, for the residual
end
TimeWorkspace(u::Tuple) = TimeWorkspace(map(zero, u), map(zero, u), map(zero, u), map(zero, u), similar(first(u)))

# One Adams–Bashforth step (Euler, AB2, or any scheme defining ab_coeffs); returns the new time.
function advance!(st, tw::TimeWorkspace, ws, d::Discretization, pb::Problem, ts::TimeScheme, it, t, dt)
    uses_implicit_viscous(ts) &&
        error("$(nameof(typeof(ts))) treats viscosity implicitly, but the Adams–Bashforth step is explicit; ",
              "define advance! for it")
    u, nu = velocity(st), viscosity(pb)
    convection!(tw.C, d, ws, st, pb, t)
    laplacian!(tw.L, d, ws, st, pb, t)
    a, b = ab_coeffs(ts, it)
    for (F, C, L) in zip(tw.F, tw.C, tw.L)
        @. F = -C + nu * L
    end
    has_forcing(pb) && add_forcing!(tw.F, d, ws, pb, t)
    for (X, F, Fp) in zip(u, tw.F, tw.Fprev)
        X .+= dt .* (a .* F .+ b .* Fp)
    end
    for (Fp, F) in zip(tw.Fprev, tw.F)
        Fp .= F
    end
    add_pressure_gradient!(d, st, -dt)        # incremental: old pressure gradient
    t += dt
    apply_bc!(d, st, pb, t)
    project!(d, ws, st, dt, pb, t)
    update_pressure!(d, ws, st, 0.0)
    return t
end

# One RK3 / RK3CN step: three substeps, each ending in an incremental projection over 2α_k dt.
# The explicit terms use the substep's starting state and time (boundary data and forcing at that
# time); RK3CN takes half the viscous term there and half implicitly at the substep's end time,
# and corrects the pressure update for it (Brown, Cortez & Minion 2001).
function advance!(st, tw::TimeWorkspace, ws, d::Discretization, pb::Problem, ts::Union{RK3, RK3CN}, _, t, dt)
    u, nu = velocity(st), viscosity(pb)
    for k in 1:3
        γ, ρ, α = RK3_γ[k], RK3_ρ[k], RK3_α[k]
        convection!(tw.C, d, ws, st, pb, t)
        laplacian!(tw.L, d, ws, st, pb, t)
        if uses_implicit_viscous(ts)              # F holds the explicit terms only
            for (F, C) in zip(tw.F, tw.C)
                @. F = -C
            end
            has_forcing(pb) && add_forcing!(tw.F, d, ws, pb, t)
            for (X, F, Fp, L) in zip(u, tw.F, tw.Fprev, tw.L)
                @. X += dt * (γ * F + ρ * Fp + α * nu * L)
            end
        else
            for (F, C, L) in zip(tw.F, tw.C, tw.L)
                @. F = -C + nu * L
            end
            has_forcing(pb) && add_forcing!(tw.F, d, ws, pb, t)
            for (X, F, Fp) in zip(u, tw.F, tw.Fprev)
                @. X += dt * (γ * F + ρ * Fp)
            end
        end
        for (Fp, F) in zip(tw.Fprev, tw.F)
            Fp .= F
        end
        add_pressure_gradient!(d, st, -2α * dt)
        t += 2α * dt
        uses_implicit_viscous(ts) && implicit_viscous!(d, ws, st, α * dt * nu, pb, t)
        apply_bc!(d, st, pb, t)
        project!(d, ws, st, 2α * dt, pb, t)
        update_pressure!(d, ws, st, uses_implicit_viscous(ts) ? nu : 0.0)
    end
    return t
end
