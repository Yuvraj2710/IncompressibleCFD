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

# The standard k-ε model (Launder & Spalding 1974): the turbulent kinetic energy k and its rate of
# dissipation ε are carried by the mean flow and diffused,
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
struct KEpsilon{S, B, I, Q, X} <: TurbulenceModel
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
    scheme isa ConvectionScheme || throw(ArgumentError("scheme must be a ConvectionScheme; got $(typeof(scheme))"))
    for (name, x) in (("bcs", bcs), ("initial", initial), ("sources", sources), ("exact", exact))
        x === nothing || x isa NamedTuple && keys(x) == (:k, :ε) ||
            throw(ArgumentError("$name must be nothing or a NamedTuple (k = ..., ε = ...); got $x"))
    end
    ylam = 11.0
    for _ in 1:100                                  # y = ln(E y)/κ, a contraction near its root
        ylam = log(E * ylam) / κ
    end
    return KEpsilon(Float64(Cμ), Float64(C1), Float64(C2), Float64(σk), Float64(σε), Float64(κ), Float64(E), ylam,
                    wall_functions, scheme, bcs, initial, sources, exact)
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

function validate_turbulence(pb)
    has_turbulence(pb) || return nothing
    has_variable_density(pb) && error("a turbulence model takes a fluid of constant density")
    m = viscosity_model(pb)
    flow = boundary_conditions(pb)
    bcs = turbulence_bcs(m, flow)
    for f in (:k, :ε), side in SIDES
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
function initial_turbulence(m::KEpsilon, pb)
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

# A manufactured solution for the k-ε model, after Eça and co-workers' for eddy-viscosity models:
# pb's exact velocity and pressure, and smooth positive fields
#   k = k₀ Φ_k(x, y),  ε = ε₀ Φ_ε(x, y),
# Φ the manufactured scalars' shape (scalars.jl) with amplitudes 0.3 and 0.2, periodic in both
# directions and symmetric about no side. The momentum's force is pb's less ∇·[2 ν_t S(u)] along the
# exact solution (manufactured_viscosity's, with ν + ν_t of the exact fields), and sources balance
# the fields' equations along it, so the exact velocity, pressure, k and ε solve the k-ε equations.
# The fields take their exact values on every side that is not periodic, without wall functions.
# By default ν_t is as large as ν and the production P = ν_t γ̇² an eighth of ε, on average over the
# domain: ε₀ = 8ν⟨γ̇²⟩ and k₀ = √(ν ε₀/Cμ), ⟨γ̇²⟩ the mean of the exact flow's γ̇². With the sources
# fixed, the k-ε equations' equilibrium at P = rε is a saddle for 0.54 < r < 2.46 (det of their
# Jacobian, 1.44r² - 4.32r + 1.92 < 0: the growth of k-ε turbulence in homogeneous shear), which
# grows at 0.42 ε/k at r = 1, and the discrete solution would leave the exact one; below r = 0.54 it
# is stable. Far above ε, P's discretization error would swamp k.
struct TurbulentManufactured{P<:Problem, M<:KEpsilon} <: Problem
    vm::P                               # the ViscousManufactured whose force balances ν_t's stress
    model::M
end

struct ManufacturedTurbulence
    model_constants::NTuple{5, Float64} # Cμ, C1, C2, σk, σε
    ν::Float64
    k::ManufacturedField
    ε::ManufacturedField
    k0::Float64
    ε0::Float64
end

# The exact ν + ν_t, a function of (x, y, t) for PrescribedViscosity.
struct ManufacturedEddyViscosity
    mt::ManufacturedTurbulence
end
function (f::ManufacturedEddyViscosity)(x, y, t)
    mt = f.mt
    k, ε = mt.k0 * mt.k(x, y, t)[1], mt.ε0 * mt.ε(x, y, t)[1]
    return mt.ν + mt.model_constants[1] * k^2 / ε
end

# The sources of k (field = 1) and ε (field = 2) at (x, y, t), along the exact velocity of pb.
struct ManufacturedTurbulenceSource{P}
    pb::P
    mt::ManufacturedTurbulence
    field::Int
end
function (s::ManufacturedTurbulenceSource)(x, y, t)
    mt = s.mt
    Cμ, C1, C2, σk, σε = mt.model_constants
    k, kt, kx, ky, kl = mt.k0 .* mt.k(x, y, t)
    ε, εt, εx, εy, εl = mt.ε0 .* mt.ε(x, y, t)
    νt = Cμ * k^2 / ε
    νtx = Cμ * (2k * kx / ε - k^2 * εx / ε^2)
    νty = Cμ * (2k * ky / ε - k^2 * εy / ε^2)
    u, v = exact_solution(s.pb, x, y, t)
    ux, uy, vx, vy = velocity_gradient(s.pb, x, y, t, 1e-3 * min(domain(s.pb)...))
    P = νt * (2ux^2 + 2vy^2 + (uy + vx)^2)
    if s.field == 1
        diffusion = (mt.ν + νt / σk) * kl + (νtx * kx + νty * ky) / σk
        return kt + u * kx + v * ky - diffusion - P + ε
    else
        diffusion = (mt.ν + νt / σε) * εl + (νtx * εx + νty * εy) / σε
        return εt + u * εx + v * εy - diffusion - (ε / k) * (C1 * P - C2 * ε)
    end
end

function manufactured_turbulence(pb::Problem = ManufacturedSolution(Re = 100.0, generic = true); k0 = nothing, ε0 = nothing,
                                 scheme = VanLeer(), kw...)
    check_exact(pb)
    (has_variable_viscosity(pb) || has_variable_density(pb)) &&
        throw(ArgumentError("manufactured_turbulence takes a problem of constant viscosity and density"))
    Lx, Ly = domain(pb)
    proto = KEpsilon(; kw...)
    ν = viscosity(pb)
    if ε0 === nothing
        e = 1e-3 * min(Lx, Ly)
        G = sum(range(0, Lx, 65)) do x
            sum(range(0, Ly, 65)) do y
                ux, uy, vx, vy = velocity_gradient(pb, x, y, 0.0, e)
                2ux^2 + 2vy^2 + (uy + vx)^2
            end
        end / 65^2
        ε0 = 8ν * G
    end
    k0 === nothing && (k0 = sqrt(ν * ε0 / proto.Cμ))
    isfinite(k0) && k0 > 0 && isfinite(ε0) && ε0 > 0 || throw(ArgumentError("k0 and ε0 must be positive and finite; got $k0 and $ε0"))
    mt = ManufacturedTurbulence((proto.Cμ, proto.C1, proto.C2, proto.σk, proto.σε), viscosity(pb),
                                ManufacturedField(Lx, Ly, 0.3, 0.2, false), ManufacturedField(Lx, Ly, -0.2, 0.3, false),
                                Float64(k0), Float64(ε0))
    νm = ManufacturedEddyViscosity(mt)
    lo, hi = extrema(νm(x, y, 0.0) for x in range(0, Lx, 65), y in range(0, Ly, 65))
    vm = manufactured_viscosity(pb; viscosity = PrescribedViscosity(νm; bounds = (lo, hi)))
    flow = boundary_conditions(pb)
    exact_k = (x, y, t) -> mt.k0 * mt.k(x, y, t)[1]
    exact_ε = (x, y, t) -> mt.ε0 * mt.ε(x, y, t)[1]
    side_bc(f, side) = flow[side] isa Periodic ? Periodic() :
        Dirichlet(let f = f, side = side, Lx = Lx, Ly = Ly
            (s, t) -> f(side_xy(side, s, Lx, Ly)..., t)
        end)
    sides(f) = (south = side_bc(f, :south), east = side_bc(f, :east), north = side_bc(f, :north), west = side_bc(f, :west))
    model = KEpsilon(; kw..., wall_functions = false, scheme, bcs = (k = sides(exact_k), ε = sides(exact_ε)),
                     initial = (k = (x, y) -> exact_k(x, y, 0.0), ε = (x, y) -> exact_ε(x, y, 0.0)),
                     sources = (k = ManufacturedTurbulenceSource(pb, mt, 1), ε = ManufacturedTurbulenceSource(pb, mt, 2)),
                     exact = (k = exact_k, ε = exact_ε))
    return TurbulentManufactured(vm, model)
end
side_xy(side, s, Lx, Ly) = side === :south ? (s, 0.0) : side === :north ? (s, Ly) : side === :west ? (0.0, s) : (Lx, s)

viscosity_model(m::TurbulentManufactured) = m.model
for f in (:domain, :viscosity, :velocity_scale, :boundary_conditions, :has_initial_velocity, :has_exact_solution,
          :ramp_time, :has_cavity_walls, :scalars, :density_model, :has_forcing)
    @eval $f(m::TurbulentManufactured) = $f(m.vm)
end
lid_speed(m::TurbulentManufactured, t) = lid_speed(m.vm, t)
initial_velocity(m::TurbulentManufactured, x, y) = initial_velocity(m.vm, x, y)
exact_solution(m::TurbulentManufactured, x, y, t) = exact_solution(m.vm, x, y, t)
velocity_gradient(m::TurbulentManufactured, x, y, t, e) = velocity_gradient(m.vm, x, y, t, e)
forcing(m::TurbulentManufactured, x, y, t) = forcing(m.vm, x, y, t)
