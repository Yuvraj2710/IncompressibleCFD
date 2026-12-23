# Turbulence models (RANS): the Reynolds-averaged equations close with an eddy viscosity ν_t, which
# joins the fluid's own in the stress, ∇·[2(ν + ν_t) S(u)]. A turbulence model is therefore a
# ViscosityModel (viscosity.jl): a problem declares one with viscosity_model(pb), as TurbulentChannel
# does, or WithViscosity(pb, KEpsilon()) gives any problem one. Its ν_t comes from fields that the
# flow carries, which the state holds and a discretization that supports the model advances
# (supports_turbulence and advance_turbulence!, interface.jl). viscosity(pb) stays the fluid's own
# viscosity. The model's fields diffuse with ν + ν_t/σ, and transported scalars with their own
# diffusivity alone. A turbulence model's viscosity is not bounded in advance, so Euler, AB2 and RK3
# need dt; RK3CN's default step does not depend on the viscosity.
abstract type TurbulenceModel <: ViscosityModel end

has_turbulence(pb) = viscosity_model(pb) isa TurbulenceModel
(m::TurbulenceModel)(x, y, t, γ̇) =
    error("the viscosity of $(nameof(typeof(m))) comes from the fields the flow carries, not from (x, y, t, γ̇)")

# The distance from (x, y) to the nearest wall, for the models that read it: nothing for the
# discretization's own distance to the no-slip sides and the solid blocks' sides, or a function of
# (x, y) that a problem prescribes instead, as a manufactured solution does.
wall_distance(pb) = nothing

# The k-ε models: the turbulent kinetic energy k and its rate of dissipation ε are carried by the
# mean flow and diffused, and the state holds them as (k = ..., ε = ...).
abstract type AbstractKEpsilon <: TurbulenceModel end

# The names of a model's fields, as the state holds them and its bcs, initial, sources and exact
# name them.
field_names(::AbstractKEpsilon) = (:k, :ε)

# The standard k-ε model (Launder & Spalding 1974):
#   ∂k/∂t + ∇·(u k) = ∇·[(ν + ν_t/σk) ∇k] + P - ε,
#   ∂ε/∂t + ∇·(u ε) = ∇·[(ν + ν_t/σε) ∇ε] + (ε/k)(C1 P - C2 ε),
# with ν_t = Cμ k²/ε and P = ν_t γ̇², γ̇² = 2 S:S. With wall_functions, the cells next to a no-slip wall
# lie in the log layer, u⁺ = ln(E y⁺)/κ: the wall's shear stress is that of the log law at the
# friction velocity u* = Cμ^(1/4) √k, k at the wall's distance y_p from the centres of the cells next
# to it; there P is the log law's, τ_w u*/(κ y_p), and ε = u*³/(κ y_p); k has no flux through the
# wall. Where y* = u* y_p/ν falls below y_lam, the crossing of the log law with the viscous sublayer's
# u⁺ = y⁺ (11.53 with the defaults), the shear stress is the viscous one.
#
# Each field takes, on each side, the condition of bcs, by default the flow's: periodic where the
# flow is, no flux through a no-slip wall (with wall functions), a free-slip wall or an outflow. An
# inflow needs the fields' values there, and a wall without wall functions (as for a manufactured
# solution) needs a condition of its own: give bcs = (k = sides, ε = sides), each a NamedTuple of
# Dirichlet, Neumann or Periodic for south, east, north and west (scalars.jl). initial gives the
# fields at t = 0, (k = f, ε = g) with f(x, y) and g(x, y) or numbers, by default uniform at a
# turbulence intensity of 5% of the velocity scale U and a length of 7% of the domain's smaller
# side ℓ, k₀ = 1.5 (0.05 U)² and ε₀ = Cμ^(3/4) k₀^(3/2)/(0.07 ℓ). sources adds (k = f, ε = g) with
# f(x, y, t) to their equations, and exact gives their exact solutions, for manufactured solutions.
# scheme convects both fields, van Leer's limiter by default, which keeps them positive.
struct KEpsilon{S, B, I, Q, X} <: AbstractKEpsilon
    Cμ::Float64
    C1::Float64
    C2::Float64
    σk::Float64
    σε::Float64
    κ::Float64
    E::Float64
    ylam::Float64               # y* where the log law meets the viscous sublayer
    wall_functions::Bool
    scheme::S
    bcs::B                      # nothing, or (k = sides, ε = sides)
    initial::I                  # nothing, or (k = f(x, y), ε = g(x, y))
    sources::Q                  # nothing, or (k = f(x, y, t), ε = g(x, y, t))
    exact::X                    # nothing, or (k = f(x, y, t), ε = g(x, y, t))
end

function KEpsilon(; Cμ::Real = 0.09, C1::Real = 1.44, C2::Real = 1.92, σk::Real = 1.0, σε::Real = 1.3, κ::Real = 0.41,
                  E::Real = 9.8, wall_functions::Bool = true, scheme = VanLeer(), bcs = nothing, initial = nothing,
                  sources = nothing, exact = nothing)
    all(c -> isfinite(c) && c > 0, (Cμ, C1, C2, σk, σε, κ)) && isfinite(E) && E > 1 ||
        throw(ArgumentError("the k-ε constants Cμ, C1, C2, σk, σε and κ must be positive and finite and E > 1; got " *
                            "Cμ = $Cμ, C1 = $C1, C2 = $C2, σk = $σk, σε = $σε, κ = $κ, E = $E"))
    check_kepsilon_options(scheme, bcs, initial, sources, exact)
    ylam = 11.0
    for _ in 1:100                                  # y = ln(E y)/κ, a contraction near its root
        ylam = log(E * ylam) / κ
    end
    return KEpsilon(Float64(Cμ), Float64(C1), Float64(C2), Float64(σk), Float64(σε), Float64(κ), Float64(E), ylam,
                    wall_functions, scheme, bcs, initial, sources, exact)
end

check_kepsilon_options(scheme, bcs, initial, sources, exact) = check_model_options((:k, :ε), scheme, bcs, initial, sources, exact)

# A model's scheme, and its bcs, initial, sources and exact, each nothing or a NamedTuple naming the
# model's fields.
function check_model_options(names, scheme, bcs, initial, sources, exact)
    scheme isa ConvectionScheme || throw(ArgumentError("scheme must be a ConvectionScheme; got $(typeof(scheme))"))
    fields = join(("$f = ..." for f in names), ", ")
    for (name, x) in (("bcs", bcs), ("initial", initial), ("sources", sources), ("exact", exact))
        x === nothing || x isa NamedTuple && keys(x) == names ||
            throw(ArgumentError("$name must be nothing or a NamedTuple ($fields); got $x"))
    end
    return nothing
end

eddy_viscosity(m::KEpsilon, k, ε) = m.Cμ * k^2 / ε

# The total viscosity at a no-slip wall from the log law: with u* = Cμ^(1/4) √k at the distance y_p,
# the shear stress ν_w (u_p - u_wall)/y_p is the log law's τ_w = κ u* (u_p - u_wall)/ln(E y*) when
# y* = u* y_p/ν exceeds y_lam, and the viscous one below.
function wall_viscosity(m::KEpsilon, ν, k, yp)
    ystar = m.Cμ^0.25 * sqrt(max(k, 0.0)) * yp / ν
    return ystar > m.ylam ? ν * m.κ * ystar / log(m.E * ystar) : ν
end
# ε in a cell next to a wall, and k's production there from the wall's shear stress τ_w.
wall_dissipation(m::KEpsilon, k, yp) = m.Cμ^0.75 * max(k, 0.0)^1.5 / (m.κ * yp)
wall_production(m::KEpsilon, τw, k, yp) = τw * m.Cμ^0.25 * sqrt(max(k, 0.0)) / (m.κ * yp)

# Low-Reynolds-number k-ε models resolve the viscous sublayer instead of bridging it with wall
# functions, on grids whose cells next to a wall are fine enough for their centres to lie at y⁺ of
# about 1 or less. They carry k and ε̃, the dissipation less its value at the wall, and both vanish
# at a no-slip wall:
#   ∂k/∂t + ∇·(u k) = ∇·[(ν + ν_t/σk) ∇k] + P - ε̃ - D,
#   ∂ε̃/∂t + ∇·(u ε̃) = ∇·[(ν + ν_t/σε) ∇ε̃] + C1 (ε̃/k) P - C2 f2 ε̃²/k + E,
# with ν_t = Cμ fμ k²/ε̃, P = ν_t γ̇² and the turbulence's Reynolds number Re_t = k²/(ν ε̃). The
# damping functions fμ and f2 and the terms D and E carry the model across the sublayer:
#   LaunderSharmaKEpsilon() (Launder & Sharma 1974, as OpenFOAM's LaunderSharmaKE takes it):
#     fμ = exp(-3.4/(1 + Re_t/50)²),  f2 = 1 - 0.3 exp(-Re_t²),  D = 2ν |∇√k|²,  E = 2ν ν_t |∇∇u|²,
#     |∇∇u|² the sum of the squares of the velocity's second derivatives; Cμ = 0.09, C1 = 1.44,
#     C2 = 1.92, σk = 1 and σε = 1.3;
#   ChienKEpsilon() (Chien 1982, as NASA's Turbulence Modeling Resource specifies it):
#     fμ = 1 - exp(-0.0115 y⁺),  f2 = 1 - (0.4/1.8) exp(-(Re_t/6)²),  D = 2ν k/d²,
#     E = -2ν (ε̃/d²) exp(-y⁺/2); Cμ = 0.09, C1 = 1.35, C2 = 1.8, σk = 1 and σε = 1.3. d is the
#     distance to the nearest no-slip wall and y⁺ = u_τ d/ν, u_τ = √(ν |∂u_t/∂n|) being the
#     friction velocity at the point of that wall nearest, u_t the velocity along the wall and n
#     the distance from it. Away from every wall (d = ∞) D and E vanish and fμ = 1.
# By default k and ε̃ vanish on a no-slip wall and take the flow's conditions elsewhere, as KEpsilon's
# do; scheme, bcs, initial, sources and exact are as for KEpsilon, the field ε being ε̃.
abstract type LowReDamping end
struct LaunderSharma <: LowReDamping end
struct Chien <: LowReDamping end

struct LowReKEpsilon{F<:LowReDamping, S, B, I, Q, X} <: AbstractKEpsilon
    damping::F
    Cμ::Float64
    C1::Float64
    C2::Float64
    σk::Float64
    σε::Float64
    scheme::S
    bcs::B                      # nothing, or (k = sides, ε = sides)
    initial::I                  # nothing, or (k = f(x, y), ε = g(x, y))
    sources::Q                  # nothing, or (k = f(x, y, t), ε = g(x, y, t))
    exact::X                    # nothing, or (k = f(x, y, t), ε = g(x, y, t))
end
const LaunderSharmaKEpsilon = LowReKEpsilon{LaunderSharma}
const ChienKEpsilon = LowReKEpsilon{Chien}

function LowReKEpsilon(damping::LowReDamping; Cμ::Real, C1::Real, C2::Real, σk::Real, σε::Real, scheme = VanLeer(),
                       bcs = nothing, initial = nothing, sources = nothing, exact = nothing)
    all(c -> isfinite(c) && c > 0, (Cμ, C1, C2, σk, σε)) ||
        throw(ArgumentError("the k-ε constants Cμ, C1, C2, σk and σε must be positive and finite; got " *
                            "Cμ = $Cμ, C1 = $C1, C2 = $C2, σk = $σk, σε = $σε"))
    check_kepsilon_options(scheme, bcs, initial, sources, exact)
    return LowReKEpsilon(damping, Float64(Cμ), Float64(C1), Float64(C2), Float64(σk), Float64(σε), scheme, bcs, initial,
                         sources, exact)
end
LowReKEpsilon{LaunderSharma}(; Cμ::Real = 0.09, C1::Real = 1.44, C2::Real = 1.92, σk::Real = 1.0, σε::Real = 1.3, kw...) =
    LowReKEpsilon(LaunderSharma(); Cμ, C1, C2, σk, σε, kw...)
LowReKEpsilon{Chien}(; Cμ::Real = 0.09, C1::Real = 1.35, C2::Real = 1.8, σk::Real = 1.0, σε::Real = 1.3, kw...) =
    LowReKEpsilon(Chien(); Cμ, C1, C2, σk, σε, kw...)

# Whether the model needs the distance to the walls and y⁺.
uses_wall_distance(::AbstractKEpsilon) = false
uses_wall_distance(::ChienKEpsilon) = true

# fμ at Re_t and y⁺, and f2 at Re_t.
damping_μ(::LaunderSharma, Ret, yp) = exp(-3.4 / (1 + Ret / 50)^2)
damping_μ(::Chien, Ret, yp) = -expm1(-0.0115 * yp)
damping_2(::LaunderSharma, Ret) = 1 - 0.3 * exp(-Ret^2)
damping_2(::Chien, Ret) = 1 - (0.4 / 1.8) * exp(-(Ret / 6)^2)

# ν_t from k, ε̃ and y⁺ (which only Chien's model reads), zero where k is.
function eddy_viscosity(m::LowReKEpsilon, k, ε, ν, yp)
    k > 0 || return 0.0
    ε = max(ε, floatmin())
    return m.Cμ * damping_μ(m.damping, k^2 / (ν * ε), yp) * k^2 / ε
end

# The condition of k and ε on each side: the model's, or the flow's own.
function turbulence_bcs(m::KEpsilon, flow)
    m.bcs === nothing || return m.bcs
    side_bc(side) = begin
        bc = flow[side]
        bc isa Periodic && return Periodic()
        bc isa Inflow && throw(ArgumentError("an inflow needs the values of k and ε: give KEpsilon bcs = (k = sides, ε = sides) " *
                                             "with a Dirichlet condition on the $side side"))
        bc isa NoSlip && !m.wall_functions &&
            throw(ArgumentError("without wall functions a no-slip wall needs conditions on k and ε: give KEpsilon " *
                                "bcs = (k = sides, ε = sides)"))
        return Neumann()
    end
    sides = (south = side_bc(:south), east = side_bc(:east), north = side_bc(:north), west = side_bc(:west))
    return (k = sides, ε = sides)
end
function turbulence_bcs(m::LowReKEpsilon, flow)
    m.bcs === nothing || return m.bcs
    side_bc(side) = begin
        bc = flow[side]
        bc isa Periodic && return Periodic()
        bc isa Inflow && throw(ArgumentError("an inflow needs the values of k and ε: give the model bcs = (k = sides, " *
                                             "ε = sides) with a Dirichlet condition on the $side side"))
        return bc isa NoSlip ? Dirichlet(0.0) : Neumann()
    end
    sides = (south = side_bc(:south), east = side_bc(:east), north = side_bc(:north), west = side_bc(:west))
    return (k = sides, ε = sides)
end

function validate_turbulence(pb)
    has_turbulence(pb) || return nothing
    has_variable_density(pb) && error("a turbulence model takes a fluid of constant density")
    m = viscosity_model(pb)
    flow = boundary_conditions(pb)
    bcs = turbulence_bcs(m, flow)
    for f in field_names(m), side in SIDES
        b = bcs[f]
        b isa NamedTuple && haskey(b, side) && b[side] isa ScalarSide ||
            error("the condition of $f on the $side side must be Dirichlet, Neumann or Periodic; got ",
                  b isa NamedTuple && haskey(b, side) ? typeof(b[side]) : "none")
        (b[side] isa Periodic) == (flow[side] isa Periodic) ||
            error("$f is periodic on the sides where the flow is, and only there; the $side side has ",
                  "$(nameof(typeof(b[side]))) where the flow has $(nameof(typeof(flow[side])))")
    end
    return nothing
end

# The fields' values at t = 0 at (x, y): the model's, or the defaults above.
function initial_turbulence(m::AbstractKEpsilon, pb)
    if m.initial === nothing
        Lx, Ly = domain(pb)
        k0 = 1.5 * (0.05 * velocity_scale(pb))^2
        ε0 = m.Cμ^0.75 * k0^1.5 / (0.07 * min(Lx, Ly))
        return ((x, y) -> k0, (x, y) -> ε0)
    end
    as_function(f) = f isa Real ? let c = Float64(f); (x, y) -> c; end : f
    return (as_function(m.initial.k), as_function(m.initial.ε))
end

# Fully developed flow between two parallel walls, the channel: walls at y = 0 and y = 2 (half
# height δ = 1), periodic along x over a length L, driven by a pressure gradient as the body force
# f = (1, 0), so that the wall's shear stress is u_τ² = 1 once the flow is steady: lengths are in δ,
# velocities in the friction velocity u_τ, and the viscosity is ν = 1/Re_τ, Re_τ = u_τ δ/ν. The flow
# starts from the 1/7 power law at the bulk velocity of the log law, and the velocity scale is that
# bulk velocity, U_b = ln(Re_τ)/0.41 + 5.2 - 1/0.41. model is the turbulence model.
struct TurbulentChannel{M<:TurbulenceModel} <: Problem
    Re_τ::Float64
    L::Float64
    model::M
end
function TurbulentChannel(; Re_τ::Real = 1000.0, L::Real = 1.0, model::TurbulenceModel = KEpsilon())
    isfinite(Re_τ) && Re_τ > 0 && isfinite(L) && L > 0 ||
        throw(ArgumentError("Re_τ and the length L must be positive and finite; got $Re_τ and $L"))
    return TurbulentChannel(Float64(Re_τ), Float64(L), model)
end
domain(pb::TurbulentChannel) = (pb.L, 2.0)
viscosity(pb::TurbulentChannel) = 1 / pb.Re_τ
viscosity_model(pb::TurbulentChannel) = pb.model
channel_bulk(Re_τ) = log(Re_τ) / 0.41 + 5.2 - 1 / 0.41
velocity_scale(pb::TurbulentChannel) = channel_bulk(pb.Re_τ)
boundary_conditions(::TurbulentChannel) = (south = NoSlip(), east = Periodic(), north = NoSlip(), west = Periodic())
has_cavity_walls(::TurbulentChannel) = false
lid_speed(::TurbulentChannel, t) = 0.0
has_forcing(::TurbulentChannel) = true
forcing(::TurbulentChannel, x, y, t) = (1.0, 0.0)
has_initial_velocity(::TurbulentChannel) = true
initial_velocity(pb::TurbulentChannel, x, y) = (8 / 7 * channel_bulk(pb.Re_τ) * max(1 - abs(1 - y), 0.0)^(1 / 7), 0.0)

# Driver & Seegmiller's (1985) backward-facing step as NASA's Turbulence Modeling Resource (TMR)
# poses it, in lengths of the step's height H = 1: a channel 8 high over the step, 9 behind it, the
# step at x = upstream and the outflow downstream behind it. The fluid enters the channel at x = 0,
# 1 < y < 9, at the uniform velocity 1, with turbulence of intensity Tu and viscosity ratio
# ν_t/ν = ratio: k = 1.5 Tu², and for the k-ε model ε = Cμ k²/(ratio ν), for the k-ω models
# ω = k/(ratio ν), and for Spalart–Allmaras the ν̃ whose ν_t = ν̃ fv1 is ratio ν. The channel's walls
# start there, so its boundary layers grow along the length upstream ahead of the step. The step is
# the solid block [0, upstream] x [0, 1] (solids.jl). Re = H/ν on the inflow's velocity. The flow
# starts at the inflow's velocity above the step's top, and at rest below it; the model's fields
# start at the inflow's values. model is the k-ε model with wall functions (KEpsilon()), a k-ω model
# with the wall treatment or Spalart–Allmaras, the last two on grids fine enough at the walls for
# them: unless it has conditions and initial fields of its own, it takes the inflow's, and on the
# other sides Neumann conditions, but zero for k and ν̃ on the floor and ceiling where they resolve
# the sublayer.
#
# The experiment's Re_H = 36,000 is on U_ref, the channel's centreline velocity 4H ahead of the step,
# where the boundary layer on its floor is Re_θ ≈ 5000. With the standard k-ε model and wall
# functions the defaults give both: the boundary layers grown over 96H make U_ref about 5% faster
# than the inflow, Re_H about 36,000, and Re_θ about 5000.
struct TurbulentBackwardStep{M<:TurbulenceModel} <: Problem
    Re::Float64
    upstream::Float64
    downstream::Float64
    Tu::Float64
    ratio::Float64
    model::M
end
function TurbulentBackwardStep(; Re::Real = 34_300.0, upstream::Real = 100.0, downstream::Real = 50.0, Tu::Real = 0.01,
                               ratio::Real = 10.0, model::TurbulenceModel = KEpsilon())
    all(c -> isfinite(c) && c > 0, (Re, upstream, downstream, Tu, ratio)) ||
        throw(ArgumentError("Re, the lengths upstream and downstream, Tu and the viscosity ratio must be positive and " *
                            "finite; got $Re, $upstream, $downstream, $Tu and $ratio"))
    m = step_model(model, 1.5 * Tu^2, ratio / Re, 1 / Re)
    return TurbulentBackwardStep(Float64(Re), Float64(upstream), Float64(downstream), Float64(Tu), Float64(ratio), m)
end

# The step's model, with the inflow's conditions and initial fields unless it has its own, from the
# inflow's k and ν_t (komega.jl and spalart_allmaras.jl add their models').
function step_model(model::KEpsilon, k, νt, ν)
    model.wall_functions ||
        throw(ArgumentError("the turbulent backward-facing step takes the k-ε model with wall functions, KEpsilon()"))
    ε = model.Cμ * k^2 / νt
    N = Neumann()
    bcs = model.bcs === nothing ? (k = (south = N, east = N, north = N, west = Dirichlet(k)),
                                   ε = (south = N, east = N, north = N, west = Dirichlet(ε))) : model.bcs
    initial = model.initial === nothing ? (k = k, ε = ε) : model.initial
    return KEpsilon(model.Cμ, model.C1, model.C2, model.σk, model.σε, model.κ, model.E, model.ylam, model.wall_functions,
                    model.scheme, bcs, initial, model.sources, model.exact)
end
step_model(model::TurbulenceModel, k, νt, ν) =
    throw(ArgumentError("the turbulent backward-facing step takes the k-ε model with wall functions (KEpsilon()), a k-ω " *
                        "model or Spalart–Allmaras; got a $(nameof(typeof(model)))"))

domain(pb::TurbulentBackwardStep) = (pb.upstream + pb.downstream, 9.0)
viscosity(pb::TurbulentBackwardStep) = 1 / pb.Re
viscosity_model(pb::TurbulentBackwardStep) = pb.model
velocity_scale(::TurbulentBackwardStep) = 1.0
step_channel_inflow(y, t) = (y > 1 ? 1.0 : 0.0, 0.0)
boundary_conditions(::TurbulentBackwardStep) =
    (south = NoSlip(), east = Outflow(), north = NoSlip(), west = Inflow(step_channel_inflow))
solids(pb::TurbulentBackwardStep) = (SolidBlock((0.0, pb.upstream), (0.0, 1.0)),)
has_initial_velocity(::TurbulentBackwardStep) = true
initial_velocity(::TurbulentBackwardStep, x, y) = step_channel_inflow(y, 0.0)

# A manufactured solution for a k-ε model, after Eça and co-workers' for eddy-viscosity models:
# pb's exact velocity and pressure, and smooth positive fields
#   k = k₀ Φ_k(x, y),  ε = ε₀ Φ_ε(x, y).
# For the standard model Φ is the manufactured scalars' shape (scalars.jl) with amplitudes 0.3 and
# 0.2, periodic in both directions and symmetric about no side, and the fields take their exact
# values on every side that is not periodic, without wall functions. A low-Reynolds-number model's
# fields vanish on the walls, which takes a channel: pb has no-slip walls on its south and north
# sides and is periodic along x, as PoiseuilleFlow is (the default, at Re = 100 on the unit square),
# and with s = sin(πy/H)
#   Φ_k = s² (1 + 0.3 cos(2πx/L + 0.4)),  Φ_ε = s² (1 + 0.2 cos(2πx/L + 2.0)).
# k vanishes at a wall as y², as it does in a flow; ε̃ vanishes as y² too. Chien's distance to the
# nearest wall, and with it his y⁺ (whose u_τ comes from pb's exact velocity), has a kink at the
# centreline. The momentum's force is pb's less ∇·[2 ν_t S(u)] along the exact solution
# (manufactured_viscosity's, with ν + ν_t of the exact fields), and sources balance the fields'
# equations along it, so the exact velocity, pressure, k and ε solve the model's equations; ∇ν_t
# and, for Launder and Sharma's E, the velocity's second derivatives come from fourth-order central
# differences with the step e = 10⁻³ min(Lx, Ly), as the force's do. model gives the constants and
# the scheme.
#
# By default ν_t is as large as ν where fμ = 1 and the production P = ν_t γ̇² an eighth of ε there, on
# average over the domain: ε₀ = 8ν⟨γ̇²⟩ and k₀ = √(ν ε₀/Cμ), ⟨γ̇²⟩ the mean of the exact flow's γ̇².
# With the sources fixed, the k-ε equations' equilibrium at P = rε is a saddle for 0.54 < r < 2.46
# (det of their Jacobian, 1.44r² - 4.32r + 1.92 < 0: the growth of k-ε turbulence in homogeneous
# shear), which grows at 0.42 ε/k at r = 1, and the discrete solution would leave the exact one;
# below r = 0.54 it is stable. Far above ε, P's discretization error would swamp k.
#
# With a buoyancy, the solution carries a buoyant scalar c = Φ(0.5, 0.3), the manufactured scalars'
# shape, of diffusivity κ (diffusivity, 0.01 by default) and turbulent Prandtl number σ_t
# (turbulent_prandtl, 0.9): its source balances its transport with κ + ν_t/σ_t along the exact
# solution, pb's force less c's buoyancy drives the flow (as manufactured_buoyancy's does), and the
# fields' sources take the buoyancy's terms too (mac/turbulence.jl, mac/komega.jl). The default pb
# is then the channel for every model, PoiseuilleFlow at Re = 100 on the unit square: on the generic
# manufactured flow the buoyancy's production of k is under 1% of the shear's, on the channel about
# half of it (more than twice it for the low-Reynolds-number models). manufactured_turbulence for
# the k-ω models and Spalart–Allmaras (resolved_manufactured.jl) takes the same keywords.
struct TurbulentManufactured{P<:Problem, M<:TurbulenceModel, D} <: Problem
    vm::P                               # the ViscousManufactured whose force balances ν_t's stress
    model::M
    d::D                                # the wall distance the model reads, a function of (x, y), or nothing
end
TurbulentManufactured(vm, model) = TurbulentManufactured(vm, model, nothing)

# The low-Reynolds-number models' shape on the channel [0, L] x [0, H]: sin(πy/H)^n (1 + a cos(2πx/L + φ)),
# with its time derivative, gradient and Laplacian, as ManufacturedField gives them.
struct ChannelField
    L::Float64
    H::Float64
    n::Int
    a::Float64
    φ::Float64
end
function (f::ChannelField)(x, y, t)
    kx, ky, n = 2π / f.L, π / f.H, f.n
    X, Xx, Xxx = 1 + f.a * cos(kx * x + f.φ), -f.a * kx * sin(kx * x + f.φ), -f.a * kx^2 * cos(kx * x + f.φ)
    sn, c = sin(ky * y), cos(ky * y)
    s, sy, syy = sn^n, n * ky * sn^(n - 1) * c, n * ky^2 * ((n - 1) * sn^(n - 2) * c^2 - sn^n)
    return (s * X, 0.0, s * Xx, sy * X, s * Xxx + syy * X)
end

# A buoyant scalar of a turbulent manufactured solution (manufactured_turbulence with a buoyancy):
# c = Φ(x, y), the manufactured scalars' shape (scalars.jl), which pushes the flow with `buoyancy` and
# diffuses with κ + ν_t/σ_t.
struct ManufacturedScalar
    field::ManufacturedField
    κ::Float64
    σt::Float64
    buoyancy::Buoyancy
end

# k's buoyant production per unit of ν_t along the exact solution at (x, y, t), B = -b·∇c/σ_t, and C3 B
# with C3 = tanh(|u_b|/|u_⊥|) from the exact velocity, as mac/turbulence.jl's buoyancy_production!
# takes them; zero without a buoyant scalar.
exact_buoyancy_rates(::Nothing, pb, x, y, t) = (0.0, 0.0)
function exact_buoyancy_rates(ms::ManufacturedScalar, pb, x, y, t)
    _, _, cx, cy, _ = ms.field(x, y, t)
    bx, by = buoyancy_vector(ms.buoyancy)
    B = -(bx * cx + by * cy) / ms.σt
    nb = hypot(bx, by)
    u, v = exact_solution(pb, x, y, t)
    along, across = abs(u * bx + v * by) / nb, abs(u * by - v * bx) / nb
    return B, tanh(along / max(across, floatmin())) * B
end

# The scalar's source along the exact solution of mt (a ManufacturedTurbulence or a
# ResolvedManufactured): c_t + u·∇c - ∇·[(κ + ν_t/σ_t)∇c], ∇ν_t by fourth-order central differences.
struct TurbulentScalarSource{T}
    mt::T
    ms::ManufacturedScalar
end
function (s::TurbulentScalarSource)(x, y, t)
    mt, ms, e = s.mt, s.ms, s.mt.e
    _, ct, cx, cy, cl = ms.field(x, y, t)
    νt(x, y) = exact_eddy_viscosity(mt, x, y, t)
    νx = (νt(x - 2e, y) - 8 * νt(x - e, y) + 8 * νt(x + e, y) - νt(x + 2e, y)) / (12e)
    νy = (νt(x, y - 2e) - 8 * νt(x, y - e) + 8 * νt(x, y + e) - νt(x, y + 2e)) / (12e)
    u, v = exact_solution(mt.pb, x, y, t)
    return ct + u * cx + v * cy - (ms.κ + νt(x, y) / ms.σt) * cl - (νx * cx + νy * cy) / ms.σt
end

# The problem tm (a TurbulentManufactured) with the buoyant scalar of ms along mt's exact solution,
# whose buoyancy tm's force balances (manufactured_buoyancy's BuoyantManufactured), or tm itself.
with_scalar(tm, mt, ::Nothing) = tm
function with_scalar(tm, mt, ms::ManufacturedScalar)
    flow = boundary_conditions(tm)
    Lx, Ly = domain(tm)
    f = ms.field
    exact = (x, y, t) -> f(x, y, t)[1]
    side_bc(side) = flow[side] isa Periodic ? Periodic() :
        Dirichlet(let side = side
            (s, t) -> exact(side_xy(side, s, Lx, Ly)..., t)
        end)
    bcs = (south = side_bc(:south), east = side_bc(:east), north = side_bc(:north), west = side_bc(:west))
    c = Scalar(; diffusivity = ms.κ, bcs, source = TurbulentScalarSource(mt, ms), initial = (x, y) -> exact(x, y, 0.0),
               exact, buoyancy = ms.buoyancy, turbulent_prandtl = ms.σt)
    return BuoyantManufactured(tm, (; c))
end

# The buoyant scalar of manufactured_turbulence's keywords on the domain Lx × Ly, or nothing.
function manufactured_scalar_part(Lx, Ly, buoyancy, diffusivity, turbulent_prandtl)
    buoyancy === nothing && return nothing
    isfinite(diffusivity) && diffusivity >= 0 && isfinite(turbulent_prandtl) && turbulent_prandtl > 0 ||
        throw(ArgumentError("the scalar's diffusivity must be nonnegative and its turbulent Prandtl number positive, both " *
                            "finite; got $diffusivity and $turbulent_prandtl"))
    return ManufacturedScalar(ManufacturedField(Lx, Ly, 0.5, 0.3, false), Float64(diffusivity), Float64(turbulent_prandtl),
                              buoyancy)
end

# The exact fields along pb's exact velocity.
struct ManufacturedTurbulence{M<:AbstractKEpsilon, P<:Problem, F, S<:Union{Nothing, ManufacturedScalar}}
    model::M                            # for its constants and damping functions
    pb::P
    ν::Float64
    k::F                                # Φ_k and Φ_ε: (Φ, ∂Φ/∂t, ∂Φ/∂x, ∂Φ/∂y, ∇²Φ) at (x, y, t)
    ε::F
    k0::Float64
    ε0::Float64
    e::Float64                          # the step of the differences
    scalar::S                           # the buoyant scalar, or nothing
end

# y⁺ along the exact solution, for Chien's model: the distance to the nearer wall of the channel,
# negative beyond it, times u_τ there, from pb's exact velocity, over ν.
function exact_yplus(mt::ManufacturedTurbulence, x, y, t)
    uses_wall_distance(mt.model) || return 0.0
    H = domain(mt.pb)[2]
    wall = y <= H / 2 ? 0.0 : H
    uy = velocity_gradient(mt.pb, x, wall, t, mt.e)[2]
    return (wall == 0 ? y : H - y) * sqrt(abs(uy) / mt.ν)
end

# ν_t of the exact fields, without eddy_viscosity's guards: smooth across a wall, where the fields
# change sign and the differences of the force and the sources next to it reach (zero on it).
function exact_eddy_viscosity(mt::ManufacturedTurbulence, x, y, t)
    m = mt.model
    k, ε = mt.k0 * mt.k(x, y, t)[1], mt.ε0 * mt.ε(x, y, t)[1]
    ε == 0 && return 0.0
    m isa KEpsilon && return m.Cμ * k^2 / ε
    return m.Cμ * damping_μ(m.damping, k^2 / (mt.ν * ε), exact_yplus(mt, x, y, t)) * k^2 / ε
end

# The exact ν + ν_t, a function of (x, y, t) for PrescribedViscosity.
struct ManufacturedEddyViscosity{T}
    mt::T
end
(f::ManufacturedEddyViscosity)(x, y, t) = f.mt.ν + exact_eddy_viscosity(f.mt, x, y, t)

# |∇∇u|² of pb's exact velocity, by fourth-order central differences of its gradient.
function exact_hessian2(pb, x, y, t, e)
    d(a, b, c, f) = (a .- 8 .* b .+ 8 .* c .- f) ./ (12e)
    gx = d(velocity_gradient(pb, x - 2e, y, t, e), velocity_gradient(pb, x - e, y, t, e),
           velocity_gradient(pb, x + e, y, t, e), velocity_gradient(pb, x + 2e, y, t, e))
    gy = d(velocity_gradient(pb, x, y - 2e, t, e), velocity_gradient(pb, x, y - e, t, e),
           velocity_gradient(pb, x, y + e, t, e), velocity_gradient(pb, x, y + 2e, t, e))
    return sum(abs2, gx) + sum(abs2, gy)        # u_xx² + 2u_xy² + u_yy² and the same of v
end

# A model's terms beyond the standard one's along the exact solution: D, E and f2.
near_wall_source(m::KEpsilon, mt, k, kx, ky, ε, νt, yp, x, y, t) = (0.0, 0.0, 1.0)
function near_wall_source(m::LaunderSharmaKEpsilon, mt, k, kx, ky, ε, νt, yp, x, y, t)
    return (mt.ν * (kx^2 + ky^2) / 2k, 2mt.ν * νt * exact_hessian2(mt.pb, x, y, t, mt.e), damping_2(m.damping, k^2 / (mt.ν * ε)))
end
function near_wall_source(m::ChienKEpsilon, mt, k, kx, ky, ε, νt, yp, x, y, t)
    H = domain(mt.pb)[2]
    d = min(y, H - y)
    return (2mt.ν * k / d^2, -2mt.ν * ε / d^2 * exp(-yp / 2), damping_2(m.damping, k^2 / (mt.ν * ε)))
end

# The sources of k (field = 1) and ε (field = 2) at (x, y, t).
struct ManufacturedTurbulenceSource{T<:ManufacturedTurbulence}
    mt::T
    field::Int
end
function (s::ManufacturedTurbulenceSource)(x, y, t)
    mt = s.mt
    m, ν, e = mt.model, mt.ν, mt.e
    k, kt, kx, ky, kl = mt.k0 .* mt.k(x, y, t)
    ε, εt, εx, εy, εl = mt.ε0 .* mt.ε(x, y, t)
    νt = exact_eddy_viscosity(mt, x, y, t)
    νtx = (exact_eddy_viscosity(mt, x - 2e, y, t) - 8 * exact_eddy_viscosity(mt, x - e, y, t) +
           8 * exact_eddy_viscosity(mt, x + e, y, t) - exact_eddy_viscosity(mt, x + 2e, y, t)) / (12e)
    νty = (exact_eddy_viscosity(mt, x, y - 2e, t) - 8 * exact_eddy_viscosity(mt, x, y - e, t) +
           8 * exact_eddy_viscosity(mt, x, y + e, t) - exact_eddy_viscosity(mt, x, y + 2e, t)) / (12e)
    u, v = exact_solution(mt.pb, x, y, t)
    ux, uy, vx, vy = velocity_gradient(mt.pb, x, y, t, e)
    P = νt * (2ux^2 + 2vy^2 + (uy + vx)^2)
    D, E, f2 = near_wall_source(m, mt, k, kx, ky, ε, νt, exact_yplus(mt, x, y, t), x, y, t)
    B, B3 = exact_buoyancy_rates(mt.scalar, mt.pb, x, y, t)
    if s.field == 1
        diffusion = (ν + νt / m.σk) * kl + (νtx * kx + νty * ky) / m.σk
        return kt + u * kx + v * ky - diffusion - P - νt * B + ε + D
    else
        diffusion = (ν + νt / m.σε) * εl + (νtx * εx + νty * εy) / m.σε
        return εt + u * εx + v * εy - diffusion - m.C1 * (ε / k) * (P + νt * B3) + m.C2 * f2 * ε^2 / k - E
    end
end

# The model with the manufactured solution's conditions, initial fields, sources and exact fields.
with_fields(m::KEpsilon, bcs, initial, sources, exact) =
    KEpsilon(m.Cμ, m.C1, m.C2, m.σk, m.σε, m.κ, m.E, m.ylam, false, m.scheme, bcs, initial, sources, exact)
with_fields(m::LowReKEpsilon, bcs, initial, sources, exact) =
    LowReKEpsilon(m.damping, m.Cμ, m.C1, m.C2, m.σk, m.σε, m.scheme, bcs, initial, sources, exact)

manufactured_turbulence(pb::Union{Nothing, Problem} = nothing; model::TurbulenceModel = KEpsilon(), kw...) =
    manufactured_turbulence(pb, model; kw...)

function manufactured_turbulence(pb::Union{Nothing, Problem}, model::AbstractKEpsilon; k0 = nothing, ε0 = nothing,
                                 buoyancy::Union{Nothing, Buoyancy} = nothing, diffusivity::Real = 0.01,
                                 turbulent_prandtl::Real = 0.9)
    low_re = model isa LowReKEpsilon
    pb = something(pb, low_re || buoyancy !== nothing ? PoiseuilleFlow(Re = 100.0, L = 1.0) :
                                                       ManufacturedSolution(Re = 100.0, generic = true))
    check_exact(pb)
    (has_variable_viscosity(pb) || has_variable_density(pb)) &&
        throw(ArgumentError("manufactured_turbulence takes a problem of constant viscosity and density"))
    flow = boundary_conditions(pb)
    low_re && !(flow.south isa NoSlip && flow.north isa NoSlip && flow.west isa Periodic) &&
        throw(ArgumentError("a low-Reynolds-number model's manufactured solution takes a channel: no-slip walls on the " *
                            "south and north sides, periodic along x; $(nameof(typeof(pb))) has $flow"))
    Lx, Ly = domain(pb)
    ν = viscosity(pb)
    e = 1e-3 * min(Lx, Ly)
    if ε0 === nothing
        G = sum(range(0, Lx, 65)) do x
            sum(range(0, Ly, 65)) do y
                ux, uy, vx, vy = velocity_gradient(pb, x, y, 0.0, e)
                2ux^2 + 2vy^2 + (uy + vx)^2
            end
        end / 65^2
        ε0 = 8ν * G
    end
    k0 === nothing && (k0 = sqrt(ν * ε0 / model.Cμ))
    isfinite(k0) && k0 > 0 && isfinite(ε0) && ε0 > 0 || throw(ArgumentError("k0 and ε0 must be positive and finite; got $k0 and $ε0"))
    fk, fε = low_re ? (ChannelField(Lx, Ly, 2, 0.3, 0.4), ChannelField(Lx, Ly, 2, 0.2, 2.0)) :
                      (ManufacturedField(Lx, Ly, 0.3, 0.2, false), ManufacturedField(Lx, Ly, -0.2, 0.3, false))
    ms = manufactured_scalar_part(Lx, Ly, buoyancy, diffusivity, turbulent_prandtl)
    mt = ManufacturedTurbulence(model, pb, ν, fk, fε, Float64(k0), Float64(ε0), e, ms)
    νm = ManufacturedEddyViscosity(mt)
    lo, hi = extrema(νm(x, y, 0.0) for x in range(0, Lx, 65), y in range(0, Ly, 65))
    vm = manufactured_viscosity(pb; viscosity = PrescribedViscosity(νm; bounds = (lo, hi)))
    exact_k = (x, y, t) -> mt.k0 * mt.k(x, y, t)[1]
    exact_ε = (x, y, t) -> mt.ε0 * mt.ε(x, y, t)[1]
    side_bc(f, side) = flow[side] isa Periodic ? Periodic() :
        Dirichlet(let f = f, side = side, Lx = Lx, Ly = Ly
            (s, t) -> f(side_xy(side, s, Lx, Ly)..., t)
        end)
    sides(f) = (south = side_bc(f, :south), east = side_bc(f, :east), north = side_bc(f, :north), west = side_bc(f, :west))
    bcs = low_re ? nothing : (k = sides(exact_k), ε = sides(exact_ε))      # a low-Re model's: zero on the walls
    m = with_fields(model, bcs, (k = (x, y) -> exact_k(x, y, 0.0), ε = (x, y) -> exact_ε(x, y, 0.0)),
                    (k = ManufacturedTurbulenceSource(mt, 1), ε = ManufacturedTurbulenceSource(mt, 2)),
                    (k = exact_k, ε = exact_ε))
    return with_scalar(TurbulentManufactured(vm, m), mt, ms)
end
side_xy(side, s, Lx, Ly) = side === :south ? (s, 0.0) : side === :north ? (s, Ly) : side === :west ? (0.0, s) : (Lx, s)

viscosity_model(m::TurbulentManufactured) = m.model
wall_distance(m::TurbulentManufactured) = m.d
for f in (:domain, :viscosity, :velocity_scale, :boundary_conditions, :has_initial_velocity, :has_exact_solution,
          :ramp_time, :has_cavity_walls, :scalars, :density_model, :has_forcing, :solids, :bodies)
    @eval $f(m::TurbulentManufactured) = $f(m.vm)
end
lid_speed(m::TurbulentManufactured, t) = lid_speed(m.vm, t)
initial_velocity(m::TurbulentManufactured, x, y) = initial_velocity(m.vm, x, y)
exact_solution(m::TurbulentManufactured, x, y, t) = exact_solution(m.vm, x, y, t)
velocity_gradient(m::TurbulentManufactured, x, y, t, e) = velocity_gradient(m.vm, x, y, t, e)
forcing(m::TurbulentManufactured, x, y, t) = forcing(m.vm, x, y, t)
