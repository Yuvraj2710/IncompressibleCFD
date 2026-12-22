# Spalart and Allmaras's (1992) one-equation model as NASA's Turbulence Modeling Resource (TMR)
# gives it (SA): a working viscosity ν̃, equal to ν_t away from walls, is carried by the mean flow and
# diffused, and the state holds it as (ν̃ = ...,):
#   ∂ν̃/∂t + ∇·(u ν̃) = cb1 (1 - ft2) S̃ ν̃ - (cw1 fw - (cb1/κ²) ft2) (ν̃/d)²
#                       + (1/σ) [∇·((ν + ν̃) ∇ν̃) + cb2 |∇ν̃|²],
# with ν_t = ν̃ fv1, fv1 = χ³/(χ³ + cv1³) and χ = ν̃/ν; S̃ = Ω + S̄, Ω the vorticity's magnitude,
# S̄ = ν̃ fv2/(κ² d²), fv2 = 1 - χ/(1 + χ fv1) and d the distance to the nearest wall;
# fw = g ((1 + cw3⁶)/(g⁶ + cw3⁶))^(1/6), g = r + cw2 (r⁶ - r), r = min(ν̃/(S̃ κ² d²), 10); and
# ft2 = ct3 exp(-ct4 χ²). Where S̄ < -c2 Ω, S̃ = Ω + Ω (c2² Ω + c3 S̄)/((c3 - 2c2) Ω - S̄) instead
# (TMR's note 1(c), after Allmaras, Johnson & Spalart 2012, with c2 = 0.7 and c3 = 0.9), which keeps
# S̃ positive where Ω is; where S̃ vanishes, r = 10. Away from every wall (d = ∞) S̄ and the
# destruction vanish. The constants are cb1 = 0.1355, σ = 2/3, cb2 = 0.622, κ = 0.41,
# cw1 = cb1/κ² + (1 + cb2)/σ, cw2 = 0.3, cw3 = 2, cv1 = 7.1, ct3 = 1.2 and ct4 = 0.5; ct3 = 0 is
# TMR's SA-noft2. ν̃ grows linearly from zero on a no-slip wall, on grids whose cells next to it have
# their centres at y⁺ of about 1 or less.
#
# ν̃ takes, on each side, the condition of bcs, by default the flow's: periodic where the flow is,
# zero on a no-slip wall, and no flux through a free-slip wall or an outflow. An inflow needs its
# value there, which TMR puts at 3ν to 5ν in a free stream: give bcs = (ν̃ = sides,), sides a
# NamedTuple of Dirichlet, Neumann or Periodic for south, east, north and west (scalars.jl). initial
# gives ν̃ at t = 0, (ν̃ = f,) with f(x, y) or a number, by default the k-ε models' ν_t, uniform at
# k₀ = 1.5 (0.05 U)² and a length of 7% of the domain's smaller side ℓ: ν̃₀ = Cμ^(1/4) √k₀ 0.07 ℓ.
# sources adds (ν̃ = f,) with f(x, y, t) to its equation, and exact gives its exact solution, for
# manufactured solutions. scheme convects it, van Leer's limiter by default.
struct SpalartAllmaras{S, B, I, Q, X} <: TurbulenceModel
    cb1::Float64
    σ::Float64
    cb2::Float64
    κ::Float64
    cw1::Float64
    cw2::Float64
    cw3::Float64
    cv1::Float64
    ct3::Float64
    ct4::Float64
    c2::Float64
    c3::Float64
    scheme::S
    bcs::B                      # nothing, or (ν̃ = sides,)
    initial::I                  # nothing, or (ν̃ = f(x, y),)
    sources::Q                  # nothing, or (ν̃ = f(x, y, t),)
    exact::X                    # nothing, or (ν̃ = f(x, y, t),)
end

function SpalartAllmaras(; cb1::Real = 0.1355, σ::Real = 2 / 3, cb2::Real = 0.622, κ::Real = 0.41, cw2::Real = 0.3,
                         cw3::Real = 2.0, cv1::Real = 7.1, ct3::Real = 1.2, ct4::Real = 0.5, scheme = VanLeer(),
                         bcs = nothing, initial = nothing, sources = nothing, exact = nothing)
    all(c -> isfinite(c) && c > 0, (cb1, σ, cb2, κ, cw2, cw3, cv1, ct4)) && isfinite(ct3) && ct3 >= 0 ||
        throw(ArgumentError("the Spalart–Allmaras constants cb1, σ, cb2, κ, cw2, cw3, cv1 and ct4 must be positive and " *
                            "finite and ct3 ≥ 0; got cb1 = $cb1, σ = $σ, cb2 = $cb2, κ = $κ, cw2 = $cw2, cw3 = $cw3, " *
                            "cv1 = $cv1, ct3 = $ct3, ct4 = $ct4"))
    check_model_options((:ν̃,), scheme, bcs, initial, sources, exact)
    cw1 = cb1 / κ^2 + (1 + cb2) / σ
    return SpalartAllmaras(Float64(cb1), Float64(σ), Float64(cb2), Float64(κ), cw1, Float64(cw2), Float64(cw3),
                           Float64(cv1), Float64(ct3), Float64(ct4), 0.7, 0.9, scheme, bcs, initial, sources, exact)
end
field_names(::SpalartAllmaras) = (:ν̃,)

# The model with other conditions, initial fields, sources or exact field.
rebuild(m::SpalartAllmaras; bcs = m.bcs, initial = m.initial, sources = m.sources, exact = m.exact) =
    SpalartAllmaras(m.cb1, m.σ, m.cb2, m.κ, m.cw1, m.cw2, m.cw3, m.cv1, m.ct3, m.ct4, m.c2, m.c3, m.scheme, bcs, initial,
                    sources, exact)

# The model's functions of χ = ν̃/ν.
sa_fv1(m::SpalartAllmaras, χ) = χ^3 / (χ^3 + m.cv1^3)
sa_fv2(m::SpalartAllmaras, χ) = 1 - χ / (1 + χ * sa_fv1(m, χ))
sa_ft2(m::SpalartAllmaras, χ) = m.ct3 * exp(-m.ct4 * χ^2)

# ν_t from ν̃, zero where ν̃ is not positive.
eddy_viscosity(m::SpalartAllmaras, ν̃, ν) = ν̃ > 0 ? ν̃ * sa_fv1(m, ν̃ / ν) : 0.0

# The ν̃ whose ν_t is νt > 0, by bisection: χ fv1(χ) rises from 0, and exceeds χ - cv1.
function sa_working_viscosity(m::SpalartAllmaras, νt, ν)
    lo, hi = 0.0, νt / ν + m.cv1
    for _ in 1:100
        χ = (lo + hi) / 2
        χ * sa_fv1(m, χ) < νt / ν ? (lo = χ) : (hi = χ)
    end
    return (lo + hi) / 2 * ν
end

# S̃ from Ω and S̄, limited as above.
function sa_S̃(m::SpalartAllmaras, Ω, S̄)
    S̄ >= -m.c2 * Ω && return Ω + S̄
    return Ω + Ω * (m.c2^2 * Ω + m.c3 * S̄) / ((m.c3 - 2m.c2) * Ω - S̄)
end

# fw from ν̃, S̃ and d.
function sa_fw(m::SpalartAllmaras, ν̃, S̃, d)
    r = S̃ > 0 ? min(ν̃ / (S̃ * m.κ^2 * d^2), 10.0) : 10.0
    g = r + m.cw2 * (r^6 - r)
    return g * ((1 + m.cw3^6) / (g^6 + m.cw3^6))^(1 / 6)
end

# The terms of ν̃'s equation at a point but its transport, from ν̃, Ω, d and ν: the production
# cb1 (1 - ft2) S̃ ν̃ and the destruction (cw1 fw - (cb1/κ²) ft2) (ν̃/d)², each as a rate times ν̃.
function sa_rates(m::SpalartAllmaras, ν̃, Ω, d, ν)
    ν̃ = max(ν̃, 0.0)
    χ = ν̃ / ν
    ft2 = sa_ft2(m, χ)
    S̃ = sa_S̃(m, Ω, ν̃ * sa_fv2(m, χ) / (m.κ^2 * d^2))
    return m.cb1 * (1 - ft2) * S̃, (m.cw1 * sa_fw(m, ν̃, S̃, d) - m.cb1 / m.κ^2 * ft2) * ν̃ / d^2
end

# The slope dQ/dν̃ of those terms, Q = cb1 (1 - ft2) S̃ ν̃ - (cw1 fw - (cb1/κ²) ft2) (ν̃/d)², through
# every function of ν̃ in them: S̃ by S̄ (and the limiter), r and ft2, with Ω held.
function sa_slope(m::SpalartAllmaras, ν̃, Ω, d, ν)
    ν̃ = max(ν̃, 0.0)
    χ = ν̃ / ν
    κd² = m.κ^2 * d^2
    fv1 = sa_fv1(m, χ)
    u = 1 + χ * fv1
    fv2 = 1 - χ / u
    dfv2 = -(1 - χ^2 * 3χ^2 * m.cv1^3 / (χ^3 + m.cv1^3)^2) / u^2      # d fv2/dχ
    S̄ = ν̃ * fv2 / κd²
    dS̄ = (fv2 + χ * dfv2) / κd²
    if S̄ >= -m.c2 * Ω
        S̃, dS̃ = Ω + S̄, dS̄
    else
        b = (m.c3 - 2m.c2) * Ω - S̄
        S̃, dS̃ = Ω + Ω * (m.c2^2 * Ω + m.c3 * S̄) / b, (Ω * (m.c3 - m.c2) / b)^2 * dS̄
    end
    ft2 = sa_ft2(m, χ)
    dft2 = -2m.ct4 * χ / ν * ft2
    q = S̃ * κd²
    capped = !(q > 0) || ν̃ >= 10q
    r = capped ? 10.0 : ν̃ / q
    dr = capped ? 0.0 : (1 - ν̃ * dS̃ / S̃) / q
    g = r + m.cw2 * (r^6 - r)
    c6 = m.cw3^6
    fw = g * ((1 + c6) / (g^6 + c6))^(1 / 6)
    dfw = ((1 + c6) / (g^6 + c6))^(1 / 6) * c6 / (g^6 + c6) * (1 + m.cw2 * (6r^5 - 1)) * dr
    return m.cb1 * ((1 - ft2) * (S̃ + ν̃ * dS̃) - dft2 * S̃ * ν̃) -
           (m.cw1 * (dfw * ν̃ + 2fw) - m.cb1 / m.κ^2 * (dft2 * ν̃ + 2ft2)) * ν̃ / d^2
end

# The condition of ν̃ on each side: the model's, or the flow's own.
function turbulence_bcs(m::SpalartAllmaras, flow)
    m.bcs === nothing || return m.bcs
    side_bc(side) = begin
        bc = flow[side]
        bc isa Periodic && return Periodic()
        bc isa Inflow && throw(ArgumentError("an inflow needs the value of ν̃: give SpalartAllmaras bcs = (ν̃ = sides,) " *
                                             "with a Dirichlet condition on the $side side"))
        return bc isa NoSlip ? Dirichlet(0.0) : Neumann()
    end
    return (ν̃ = (south = side_bc(:south), east = side_bc(:east), north = side_bc(:north), west = side_bc(:west)),)
end

# ν̃ at t = 0 at (x, y): the model's, or the default above.
function initial_turbulence(m::SpalartAllmaras, pb)
    if m.initial === nothing
        Lx, Ly = domain(pb)
        k0 = 1.5 * (0.05 * velocity_scale(pb))^2
        ν̃0 = 0.09^0.25 * sqrt(k0) * 0.07 * min(Lx, Ly)
        return ((x, y) -> ν̃0,)
    end
    return (initial_function(m.initial.ν̃),)
end

# The turbulent backward-facing step's Spalart–Allmaras (turbulence.jl).
function step_model(model::SpalartAllmaras, k, νt, ν)
    ν̃ = sa_working_viscosity(model, νt, ν)
    N, Z = Neumann(), Dirichlet(0.0)
    bcs = model.bcs === nothing ? (ν̃ = (south = Z, east = N, north = Z, west = Dirichlet(ν̃)),) : model.bcs
    initial = model.initial === nothing ? (ν̃ = ν̃,) : model.initial
    return rebuild(model; bcs, initial)
end
