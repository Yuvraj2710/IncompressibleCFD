# A manufactured solution for the k-ω models and Spalart–Allmaras, as manufactured_turbulence builds
# the k-ε models' (turbulence.jl): pb's exact velocity and pressure, by default ManufacturedSolution's
# generic one at Re = 100 on the unit square (no-slip on every side), and smooth positive fields, each
# an amplitude times the manufactured scalars' shape Φ(a, b) (scalars.jl):
#   k = k₀ Φ(0.3, 0.2) and ω = ω₀ Φ(-0.2, 0.3),  or  ν̃ = ν̃₀ Φ(0.3, 0.2),
# which take their exact values on every side that is not periodic (the k-ω models without the wall
# treatment). The wall distance d is the problem's own, the smooth
#   d = ℓ (0.25 + 0.2 sin(2πx/Lx + 0.5) cos(πy/Ly + 0.3)),  ℓ = min(Lx, Ly),
# from 0.05ℓ to 0.45ℓ, which SST's blending functions and Spalart–Allmaras's terms read. The
# momentum's force is pb's less ∇·[2 ν_t S(u)] along the exact solution, and sources balance the
# fields' equations along it, so that the exact velocity, pressure and fields solve the model's
# equations; ∇ν_t and the fields' diffusivities' gradients come from fourth-order central
# differences with the step e = 10⁻³ ℓ, as the k-ε models' do.
#
# By default ν_t is about ν for the k-ω models: ω₀ = √(8⟨γ̇²⟩/β*), ⟨γ̇²⟩ the mean of the exact flow's
# γ̇², which makes k's production an eighth of its destruction on average (with the sources fixed the
# equilibrium is stable where production is less than destruction, the k-ω equations' Jacobian being
# triangular), and k₀ = ν ω₀. For Spalart–Allmaras ν̃₀ = 3ν, TMR's free-stream value, where fv2 is
# negative and ft2 has not vanished, and ν_t is 0.07ν to 0.55ν. With a buoyancy, a buoyant scalar
# joins them as for the k-ε models, and the default pb is the channel, PoiseuilleFlow at Re = 100.
struct ResolvedManufactured{M<:TurbulenceModel, P<:Problem, F, A, D, S<:Union{Nothing, ManufacturedScalar}}
    model::M
    pb::P
    ν::Float64
    shapes::F                           # each field's shape: (Φ, ∂Φ/∂t, ∂Φ/∂x, ∂Φ/∂y, ∇²Φ) at (x, y, t)
    amplitudes::A
    d::D                                # the wall distance, a function of (x, y)
    e::Float64                          # the step of the differences
    scalar::S                           # the buoyant scalar, or nothing
end

# The exact field n's (c, ∂c/∂t, ∂c/∂x, ∂c/∂y, ∇²c) at (x, y, t).
exact_field(mr::ResolvedManufactured, n, x, y, t) = mr.amplitudes[n] .* mr.shapes[n](x, y, t)

# The exact flow's γ̇² and vorticity's magnitude Ω at (x, y, t).
function exact_strain(mr::ResolvedManufactured, x, y, t)
    ux, uy, vx, vy = velocity_gradient(mr.pb, x, y, t, mr.e)
    return 2ux^2 + 2vy^2 + (uy + vx)^2, abs(vx - uy)
end

# ν_t of the exact fields.
function exact_eddy_viscosity(mr::ResolvedManufactured{<:KOmega}, x, y, t)
    k, ω = exact_field(mr, 1, x, y, t)[1], exact_field(mr, 2, x, y, t)[1]
    return eddy_viscosity(mr.model, k, ω, exact_strain(mr, x, y, t)[1])
end
function exact_eddy_viscosity(mr::ResolvedManufactured{<:KOmegaSST}, x, y, t)
    m = mr.model
    k, ω = exact_field(mr, 1, x, y, t)[1], exact_field(mr, 2, x, y, t)[1]
    return eddy_viscosity(m, k, ω, exact_strain(mr, x, y, t)[2], sst_F2(m, k, ω, mr.d(x, y), mr.ν))
end
exact_eddy_viscosity(mr::ResolvedManufactured{<:SpalartAllmaras}, x, y, t) =
    eddy_viscosity(mr.model, exact_field(mr, 1, x, y, t)[1], mr.ν)

# The exact fields' k, ω and ∇k·∇ω at (x, y, t), and SST's F1 there.
function exact_kω(mr::ResolvedManufactured, x, y, t)
    k, _, kx, ky, _ = exact_field(mr, 1, x, y, t)
    ω, _, ωx, ωy, _ = exact_field(mr, 2, x, y, t)
    return k, ω, kx * ωx + ky * ωy
end
function exact_F1(mr::ResolvedManufactured{<:KOmegaSST}, x, y, t)
    k, ω, kω = exact_kω(mr, x, y, t)
    return sst_F1(mr.model, k, ω, mr.d(x, y), mr.ν, kω)
end

# The diffusivity of field n at (x, y, t).
function exact_diffusivity(mr::ResolvedManufactured{<:KOmega}, n, x, y, t)
    m, ν = mr.model, mr.ν
    r = exact_field(mr, 1, x, y, t)[1] / exact_field(mr, 2, x, y, t)[1]
    return n == 1 ? ν + m.σk * r : ν + m.σω * r
end
function exact_diffusivity(mr::ResolvedManufactured{<:KOmegaSST}, n, x, y, t)
    m, F1, νt = mr.model, exact_F1(mr, x, y, t), exact_eddy_viscosity(mr, x, y, t)
    return n == 1 ? mr.ν + blend(F1, m.σk1, m.σk2) * νt : mr.ν + blend(F1, m.σω1, m.σω2) * νt
end
exact_diffusivity(mr::ResolvedManufactured{<:SpalartAllmaras}, n, x, y, t) = (mr.ν + exact_field(mr, 1, x, y, t)[1]) / mr.model.σ

# The terms of field n's equation besides its transport, along the exact solution; with a buoyant
# scalar, the buoyancy's: k's production ν_t B, and ω's (ω ν_t/k)((γ + 1) B3 - B) (mac/komega.jl).
function exact_terms(mr::ResolvedManufactured{<:KOmega}, n, x, y, t)
    m = mr.model
    k, ω, kω = exact_kω(mr, x, y, t)
    G = exact_strain(mr, x, y, t)[1]
    νt = eddy_viscosity(m, k, ω, G)
    B, B3 = exact_buoyancy_rates(mr.scalar, mr.pb, x, y, t)
    if n == 1
        P = νt * G
        return (m.production_limiter ? min(P, 20 * m.βstar * ω * k) : P) - m.βstar * k * ω + νt * B
    end
    ω̂ = max(ω, m.Clim * sqrt(G / m.βstar))
    return m.γ * ω / ω̂ * G - m.β0 * ω^2 + m.σd0 * max(kω, 0.0) / ω + ω * νt / k * ((m.γ + 1) * B3 - B)
end
function exact_terms(mr::ResolvedManufactured{<:KOmegaSST}, n, x, y, t)
    m = mr.model
    k, ω, kω = exact_kω(mr, x, y, t)
    G = exact_strain(mr, x, y, t)[1]
    νt = exact_eddy_viscosity(mr, x, y, t)
    B, B3 = exact_buoyancy_rates(mr.scalar, mr.pb, x, y, t)
    if n == 1
        P = νt * G
        return (m.production_limiter ? min(P, 20 * m.βstar * ω * k) : P) - m.βstar * k * ω + νt * B
    end
    F1 = sst_F1(m, k, ω, mr.d(x, y), mr.ν, kω)
    γ = blend(F1, m.γ1, m.γ2)
    return γ * G - blend(F1, m.β1, m.β2) * ω^2 + 2(1 - F1) * m.σω2 * kω / ω + ω * νt / k * ((γ + 1) * B3 - B)
end
function exact_terms(mr::ResolvedManufactured{<:SpalartAllmaras}, n, x, y, t)
    m = mr.model
    ν̃, _, νx, νy, _ = exact_field(mr, 1, x, y, t)
    P, E = sa_rates(m, ν̃, exact_strain(mr, x, y, t)[2], mr.d(x, y), mr.ν)
    return (P - E) * ν̃ + m.cb2 / m.σ * (νx^2 + νy^2)
end

# The source of field n at (x, y, t).
struct ResolvedManufacturedSource{T<:ResolvedManufactured}
    mr::T
    field::Int
end
function (s::ResolvedManufacturedSource)(x, y, t)
    mr, n = s.mr, s.field
    e = mr.e
    _, ct, cx, cy, cl = exact_field(mr, n, x, y, t)
    D(x, y) = exact_diffusivity(mr, n, x, y, t)
    Dx = (D(x - 2e, y) - 8D(x - e, y) + 8D(x + e, y) - D(x + 2e, y)) / (12e)
    Dy = (D(x, y - 2e) - 8D(x, y - e) + 8D(x, y + e) - D(x, y + 2e)) / (12e)
    u, v = exact_solution(mr.pb, x, y, t)
    return ct + u * cx + v * cy - (D(x, y) * cl + Dx * cx + Dy * cy) - exact_terms(mr, n, x, y, t)
end

# The model with the manufactured solution's conditions, initial fields, sources and exact fields,
# and for the k-ω models without the wall treatment.
with_fields(m::AbstractKOmega, bcs, initial, sources, exact) =
    rebuild(m; bcs, initial, sources, exact, wall_treatment = false)
with_fields(m::SpalartAllmaras, bcs, initial, sources, exact) = rebuild(m; bcs, initial, sources, exact)

# The manufactured wall distance on [0, Lx] x [0, Ly].
struct ManufacturedDistance
    Lx::Float64
    Ly::Float64
end
(f::ManufacturedDistance)(x, y) = min(f.Lx, f.Ly) * (0.25 + 0.2 * sin(2π * x / f.Lx + 0.5) * cos(π * y / f.Ly + 0.3))

function manufactured_turbulence(pb::Union{Nothing, Problem}, model::Union{AbstractKOmega, SpalartAllmaras}; k0 = nothing,
                                 ω0 = nothing, ν̃0 = nothing, buoyancy::Union{Nothing, Buoyancy} = nothing,
                                 diffusivity::Real = 0.01, turbulent_prandtl::Real = 0.9)
    pb = something(pb, buoyancy === nothing ? ManufacturedSolution(Re = 100.0, generic = true) : PoiseuilleFlow(Re = 100.0, L = 1.0))
    check_exact(pb)
    (has_variable_viscosity(pb) || has_variable_density(pb)) &&
        throw(ArgumentError("manufactured_turbulence takes a problem of constant viscosity and density"))
    flow = boundary_conditions(pb)
    Lx, Ly = domain(pb)
    ν = viscosity(pb)
    e = 1e-3 * min(Lx, Ly)
    names = field_names(model)
    if model isa AbstractKOmega
        if ω0 === nothing
            G = sum(range(0, Lx, 65)) do x
                sum(range(0, Ly, 65)) do y
                    ux, uy, vx, vy = velocity_gradient(pb, x, y, 0.0, e)
                    2ux^2 + 2vy^2 + (uy + vx)^2
                end
            end / 65^2
            ω0 = sqrt(8G / model.βstar)
        end
        k0 = something(k0, ν * ω0)
        amplitudes = (Float64(k0), Float64(ω0))
        shapes = (ManufacturedField(Lx, Ly, 0.3, 0.2, false), ManufacturedField(Lx, Ly, -0.2, 0.3, false))
    else
        amplitudes = (Float64(something(ν̃0, 3ν)),)
        shapes = (ManufacturedField(Lx, Ly, 0.3, 0.2, false),)
    end
    all(a -> isfinite(a) && a > 0, amplitudes) ||
        throw(ArgumentError("the fields' amplitudes must be positive and finite; got $amplitudes"))
    d = ManufacturedDistance(Lx, Ly)
    ms = manufactured_scalar_part(Lx, Ly, buoyancy, diffusivity, turbulent_prandtl)
    mr = ResolvedManufactured(model, pb, ν, shapes, amplitudes, d, e, ms)
    νm = ManufacturedEddyViscosity(mr)
    lo, hi = extrema(νm(x, y, 0.0) for x in range(0, Lx, 65), y in range(0, Ly, 65))
    vm = manufactured_viscosity(pb; viscosity = PrescribedViscosity(νm; bounds = (lo, hi)))
    exact = ntuple(n -> let mr = mr, n = n; (x, y, t) -> exact_field(mr, n, x, y, t)[1]; end, length(names))
    side_bc(f, side) = flow[side] isa Periodic ? Periodic() :
        Dirichlet(let f = f, side = side, Lx = Lx, Ly = Ly
            (s, t) -> f(side_xy(side, s, Lx, Ly)..., t)
        end)
    sides(f) = (south = side_bc(f, :south), east = side_bc(f, :east), north = side_bc(f, :north), west = side_bc(f, :west))
    m = with_fields(model, NamedTuple{names}(map(sides, exact)),
                    NamedTuple{names}(map(f -> let f = f; (x, y) -> f(x, y, 0.0); end, exact)),
                    NamedTuple{names}(ntuple(n -> ResolvedManufacturedSource(mr, n), length(names))),
                    NamedTuple{names}(exact))
    return with_scalar(TurbulentManufactured(vm, m, d), mr, ms)
end
