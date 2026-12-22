# The k-ω models: the turbulent kinetic energy k and its specific rate of dissipation ω are carried
# by the mean flow and diffused, and the state holds them as (k = ..., ω = ...). Both models resolve
# the viscous sublayer, on grids whose cells next to a no-slip wall have their centres at y⁺ of about
# 1 or less. k vanishes on such a wall, and ω grows toward it as 6ν/(β y²), y being the distance from
# it and β the model's own there (β0, or SST's β1): infinite on the wall itself. With wall_treatment
# (the default), ω takes that value at the centres of the cells next to every no-slip wall, the sides
# of solid blocks included, as OpenFOAM's ω condition does in the sublayer; codes that set ω on the
# wall itself take Menter's (1994) 60ν/(β1 Δy1²) there instead, which TMR recommends. Without
# wall_treatment the fields take the conditions of bcs there, as a manufactured solution's do.
#
# Each field takes, on each side, the condition of bcs, by default the flow's: periodic where the
# flow is, on a no-slip wall k = 0 (ω's is the wall treatment's), and no flux through a free-slip
# wall or an outflow. An inflow needs the fields' values there, and a no-slip wall without the wall
# treatment conditions of its own: give bcs = (k = sides, ω = sides), each a NamedTuple of Dirichlet,
# Neumann or Periodic for south, east, north and west (scalars.jl). initial gives the fields at
# t = 0, (k = f, ω = g) with f(x, y) and g(x, y) or numbers, by default uniform at a turbulence
# intensity of 5% of the velocity scale U and a length of 7% of the domain's smaller side ℓ, as for
# the k-ε models: k₀ = 1.5 (0.05 U)² and ω₀ = √k₀/(β*^(1/4) 0.07 ℓ). sources adds (k = f, ω = g)
# with f(x, y, t) to their equations, and exact gives their exact solutions, for manufactured
# solutions. scheme convects both fields, van Leer's limiter by default, which keeps them positive.
abstract type AbstractKOmega <: TurbulenceModel end
field_names(::AbstractKOmega) = (:k, :ω)

# Wilcox's (2006) k-ω model as NASA's Turbulence Modeling Resource (TMR) gives it (Wilcox2006):
#   ∂k/∂t + ∇·(u k) = P - β* k ω + ∇·[(ν + σk k/ω) ∇k],
#   ∂ω/∂t + ∇·(u ω) = γ (ω/k) P - β ω² + (σd/ω) ∇k·∇ω + ∇·[(ν + σω k/ω) ∇ω],
# with ν_t = k/ω̂, the stress limiter ω̂ = max(ω, Clim √(γ̇²/β*)), P = ν_t γ̇², and σd = σd0 where
# ∇k·∇ω > 0, zero elsewhere. In two dimensions β = β0 (Wilcox's fβ is 1). The constants are
# β* = 0.09, β0 = 0.0708, γ = 13/25, σk = 3/5, σω = 1/2, σd0 = 1/8 and Clim = 7/8. With
# production_limiter, k's production is min(P, 20β* ω k), TMR's Wilcox2006-klim (ω's is not
# limited), which TMR finds makes very little difference.
struct KOmega{S, B, I, Q, X} <: AbstractKOmega
    βstar::Float64
    β0::Float64
    γ::Float64
    σk::Float64
    σω::Float64
    σd0::Float64
    Clim::Float64
    production_limiter::Bool
    wall_treatment::Bool
    scheme::S
    bcs::B                      # nothing, or (k = sides, ω = sides)
    initial::I                  # nothing, or (k = f(x, y), ω = g(x, y))
    sources::Q                  # nothing, or (k = f(x, y, t), ω = g(x, y, t))
    exact::X                    # nothing, or (k = f(x, y, t), ω = g(x, y, t))
end

function KOmega(; βstar::Real = 0.09, β0::Real = 0.0708, γ::Real = 13 / 25, σk::Real = 0.6, σω::Real = 0.5,
                σd0::Real = 0.125, Clim::Real = 7 / 8, production_limiter::Bool = false, wall_treatment::Bool = true,
                scheme = VanLeer(), bcs = nothing, initial = nothing, sources = nothing, exact = nothing)
    all(c -> isfinite(c) && c > 0, (βstar, β0, γ, σk, σω, Clim)) && isfinite(σd0) && σd0 >= 0 ||
        throw(ArgumentError("the k-ω constants β*, β0, γ, σk, σω and Clim must be positive and finite and σd0 ≥ 0; " *
                            "got β* = $βstar, β0 = $β0, γ = $γ, σk = $σk, σω = $σω, Clim = $Clim, σd0 = $σd0"))
    check_model_options((:k, :ω), scheme, bcs, initial, sources, exact)
    return KOmega(Float64(βstar), Float64(β0), Float64(γ), Float64(σk), Float64(σω), Float64(σd0), Float64(Clim),
                  production_limiter, wall_treatment, scheme, bcs, initial, sources, exact)
end

# Menter's (1994) shear-stress transport (SST) model as TMR gives it (SST): Wilcox's (1988) k-ω
# model near walls, blended into the k-ε model written for ω away from them,
#   ∂k/∂t + ∇·(u k) = P_k - β* k ω + ∇·[(ν + σk ν_t) ∇k],
#   ∂ω/∂t + ∇·(u ω) = (γ/ν_t) P - β ω² + ∇·[(ν + σω ν_t) ∇ω] + 2 (1 - F1) (σω2/ω) ∇k·∇ω,
# with ν_t = a1 k/max(a1 ω, Ω F2), Ω the vorticity's magnitude, P = ν_t γ̇², and with
# production_limiter (the default, as TMR recommends) P_k = min(P, 20β* ω k), else P. Each of σk,
# σω, β and γ blends its value near walls (set 1) with its value away from them (set 2),
# φ = F1 φ1 + (1 - F1) φ2, through
#   F1 = tanh(arg1⁴),  arg1 = min(max(√k/(β* ω d), 500ν/(d² ω)), 4σω2 k/(CD d²)),
#   CD = max(2σω2 ∇k·∇ω/ω, 10⁻²⁰),  F2 = tanh(arg2²),  arg2 = max(2√k/(β* ω d), 500ν/(d² ω)),
# d being the distance to the nearest wall; away from every wall (d = ∞) both vanish. The constants
# are σk1 = 0.85, σω1 = 0.5, β1 = 0.075, σk2 = 1, σω2 = 0.856, β2 = 0.0828, β* = 0.09, κ = 0.41 and
# a1 = 0.31, and γi = βi/β* - σωi κ²/√β*.
struct KOmegaSST{S, B, I, Q, X} <: AbstractKOmega
    βstar::Float64
    κ::Float64
    a1::Float64
    σk1::Float64
    σω1::Float64
    β1::Float64
    γ1::Float64
    σk2::Float64
    σω2::Float64
    β2::Float64
    γ2::Float64
    production_limiter::Bool
    wall_treatment::Bool
    scheme::S
    bcs::B
    initial::I
    sources::Q
    exact::X
end

function KOmegaSST(; σk1::Real = 0.85, σω1::Real = 0.5, β1::Real = 0.075, σk2::Real = 1.0, σω2::Real = 0.856,
                   β2::Real = 0.0828, βstar::Real = 0.09, κ::Real = 0.41, a1::Real = 0.31, production_limiter::Bool = true,
                   wall_treatment::Bool = true, scheme = VanLeer(), bcs = nothing, initial = nothing, sources = nothing,
                   exact = nothing)
    all(c -> isfinite(c) && c > 0, (σk1, σω1, β1, σk2, σω2, β2, βstar, κ, a1)) ||
        throw(ArgumentError("the SST constants must be positive and finite; got σk1 = $σk1, σω1 = $σω1, β1 = $β1, " *
                            "σk2 = $σk2, σω2 = $σω2, β2 = $β2, β* = $βstar, κ = $κ, a1 = $a1"))
    check_model_options((:k, :ω), scheme, bcs, initial, sources, exact)
    γ1 = β1 / βstar - σω1 * κ^2 / sqrt(βstar)
    γ2 = β2 / βstar - σω2 * κ^2 / sqrt(βstar)
    return KOmegaSST(Float64(βstar), Float64(κ), Float64(a1), Float64(σk1), Float64(σω1), Float64(β1), γ1, Float64(σk2),
                     Float64(σω2), Float64(β2), γ2, production_limiter, wall_treatment, scheme, bcs, initial, sources, exact)
end

# The model with other conditions, initial fields, sources, exact fields or wall treatment.
rebuild(m::KOmega; bcs = m.bcs, initial = m.initial, sources = m.sources, exact = m.exact,
        wall_treatment = m.wall_treatment) =
    KOmega(m.βstar, m.β0, m.γ, m.σk, m.σω, m.σd0, m.Clim, m.production_limiter, wall_treatment, m.scheme, bcs, initial,
           sources, exact)
rebuild(m::KOmegaSST; bcs = m.bcs, initial = m.initial, sources = m.sources, exact = m.exact,
        wall_treatment = m.wall_treatment) =
    KOmegaSST(m.βstar, m.κ, m.a1, m.σk1, m.σω1, m.β1, m.γ1, m.σk2, m.σω2, m.β2, m.γ2, m.production_limiter, wall_treatment,
              m.scheme, bcs, initial, sources, exact)

# β where ω meets a wall, in its sublayer value 6ν/(β y²).
wall_β(m::KOmega) = m.β0
wall_β(m::KOmegaSST) = m.β1

# Wilcox's ν_t from k, ω and γ̇², zero where k is not positive.
eddy_viscosity(m::KOmega, k, ω, G) = k > 0 ? k / max(ω, m.Clim * sqrt(G / m.βstar), floatmin()) : 0.0

# SST's ν_t from k, ω, the vorticity's magnitude Ω and F2, zero where k is not positive.
eddy_viscosity(m::KOmegaSST, k, ω, Ω, F2) = k > 0 ? m.a1 * k / max(m.a1 * ω, Ω * F2, floatmin()) : 0.0

# SST's F2 at a point from k, ω, the distance d to the nearest wall and ν; and F1 from those and
# ∇k·∇ω.
function sst_F2(m::KOmegaSST, k, ω, d, ν)
    rk, ω = sqrt(max(k, 0.0)), max(ω, floatmin())
    return tanh(max(2rk / (m.βstar * ω * d), 500ν / (d^2 * ω))^2)
end
function sst_F1(m::KOmegaSST, k, ω, d, ν, kω)
    rk, ω = sqrt(max(k, 0.0)), max(ω, floatmin())
    CD = max(2m.σω2 * kω / ω, 1e-20)
    return tanh(min(max(rk / (m.βstar * ω * d), 500ν / (d^2 * ω)), 4m.σω2 * max(k, 0.0) / (CD * d^2))^4)
end
blend(F1, a, b) = F1 * a + (1 - F1) * b

# The condition of k and ω on each side: the model's, or the flow's own.
function turbulence_bcs(m::AbstractKOmega, flow)
    m.bcs === nothing || return m.bcs
    side_bc(side, f) = begin
        bc = flow[side]
        bc isa Periodic && return Periodic()
        bc isa Inflow && throw(ArgumentError("an inflow needs the values of k and ω: give the model bcs = (k = sides, " *
                                             "ω = sides) with a Dirichlet condition on the $side side"))
        bc isa NoSlip && !m.wall_treatment &&
            throw(ArgumentError("without the wall treatment a no-slip wall needs conditions on k and ω: give the model " *
                                "bcs = (k = sides, ω = sides)"))
        return bc isa NoSlip && f === :k ? Dirichlet(0.0) : Neumann()
    end
    sides(f) = (south = side_bc(:south, f), east = side_bc(:east, f), north = side_bc(:north, f), west = side_bc(:west, f))
    return (k = sides(:k), ω = sides(:ω))
end

# The fields' values at t = 0 at (x, y): the model's, or the defaults above.
function initial_turbulence(m::AbstractKOmega, pb)
    if m.initial === nothing
        Lx, Ly = domain(pb)
        k0 = 1.5 * (0.05 * velocity_scale(pb))^2
        ω0 = sqrt(k0) / (m.βstar^0.25 * 0.07 * min(Lx, Ly))
        return ((x, y) -> k0, (x, y) -> ω0)
    end
    return (initial_function(m.initial.k), initial_function(m.initial.ω))
end
initial_function(f) = f isa Real ? let c = Float64(f); (x, y) -> c; end : f

# The turbulent backward-facing step's k-ω model (turbulence.jl).
function step_model(model::AbstractKOmega, k, νt, ν)
    model.wall_treatment ||
        throw(ArgumentError("the turbulent backward-facing step takes the k-ω models with the wall treatment"))
    N, Z = Neumann(), Dirichlet(0.0)
    bcs = model.bcs === nothing ? (k = (south = Z, east = N, north = Z, west = Dirichlet(k)),
                                   ω = (south = N, east = N, north = N, west = Dirichlet(k / νt))) : model.bcs
    initial = model.initial === nothing ? (k = k, ω = k / νt) : model.initial
    return rebuild(model; bcs, initial)
end
