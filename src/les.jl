# Eddy viscosities of large-eddy simulation, for problems in 3D: WithViscosity(pb, model) gives one
# a model, and MAC2 then takes the viscous term as ∇·[2(ν + ν_t) S], ν = viscosity(pb) being the
# molecular viscosity and ν_t the model's eddy viscosity (mac/stress3.jl). The local models give ν_t
# at a cell's centre from the resolved velocity gradient there, G[a][b] = ∂u_a/∂x_b, the widths of
# the cell h = (Δx, Δy, Δz) and its centre x = (x, y, z), as eddy_viscosity(model, G, h, x); the
# filter width is the cube root of the cell's volume, Δ = (ΔxΔyΔz)^(1/3). The dynamic model takes its
# coefficient from the resolved field around each cell (mac/stress3.jl). Their bounds on ν are not
# known, (0, Inf), so the explicit time schemes need dt; RK3CN's default step is convective.
abstract type LESModel <: ViscosityModel end

filter_width(h) = cbrt(h[1] * h[2] * h[3])

# S:S = S_ab S_ab, S = (G + Gᵀ)/2 being the rate of strain.
function strain_squared(G)
    s = 0.0
    for a in 1:3, b in 1:3
        s += ((G[a][b] + G[b][a]) / 2)^2
    end
    return s
end

function check_constant(name, c)
    isfinite(c) && c >= 0 || throw(ArgumentError("the $name's constant must be nonnegative and finite; got $c"))
    return Float64(c)
end

# Smagorinsky's model: ν_t = (C_s Δ)² |S|, |S| = √(2 S:S), C_s = 0.18 by default, the value for
# isotropic turbulence of Ducros, Nicoud & Poinsot (1998) and of Bouffanais, Deville & Leriche
# (2007), who took it for the lid-driven cube at Re = 12 000 (Vreman (2004) gives 0.17). Near a wall
# it does not vanish, and too much eddy viscosity there can relaminarize a wall-bounded flow;
# `damping`, a function f(x, y, z) between 0 and 1, then multiplies C_s Δ at each cell's centre (a
# van Driest damping, say, which needs the distance to the walls in wall units).
struct Smagorinsky{F} <: LESModel
    constant::Float64
    damping::F
end
Smagorinsky(; constant::Real = 0.18, damping = nothing) = Smagorinsky(check_constant("Smagorinsky model", constant), damping)
damping_factor(::Nothing, x) = 1.0
damping_factor(f, x) = f(x...)
eddy_viscosity(m::Smagorinsky, G, h, x) = (m.constant * damping_factor(m.damping, x) * filter_width(h))^2 * sqrt(2 * strain_squared(G))

# The wall-adapting local eddy viscosity (WALE) of Ducros, Nicoud & Poinsot (1998):
#   ν_t = (C_w Δ)² (S^d:S^d)^(3/2) / ((S:S)^(5/2) + (S^d:S^d)^(5/4)),
# S^d = (g² + g²ᵀ)/2 - tr(g²) I/3 being the traceless symmetric part of the square g² = G G of the
# velocity gradient. It vanishes in a pure shear, and near a wall ν_t grows as the cube of the
# distance to it, without damping. By their estimate C_w² ≈ 10.6 C_s², so C_w = 0.586 by default,
# from C_s = 0.18.
struct WALE <: LESModel
    constant::Float64
end
WALE(; constant::Real = sqrt(10.6) * 0.18) = WALE(check_constant("WALE model", constant))
function eddy_viscosity(m::WALE, G, h, x)
    g2 = ntuple(a -> ntuple(b -> G[a][1] * G[1][b] + G[a][2] * G[2][b] + G[a][3] * G[3][b], 3), 3)
    trace = (g2[1][1] + g2[2][2] + g2[3][3]) / 3
    SdSd = 0.0
    for a in 1:3, b in 1:3
        SdSd += ((g2[a][b] + g2[b][a]) / 2 - (a == b ? trace : 0.0))^2
    end
    den = strain_squared(G)^2.5 + SdSd^1.25
    return den > 0 ? (m.constant * filter_width(h))^2 * SdSd^1.5 / den : 0.0
end

# Vreman's model (Vreman 2004): ν_t = c √(B_β / (α_ij α_ij)), α_ij = ∂u_j/∂x_i, β_ij = Δ_m² α_mi α_mj
# with Δ_m the cell's width along direction m, and B_β = β11β22 - β12² + β11β33 - β13² + β22β33 - β23²;
# zero where the gradient is. c ≈ 2.5 C_s², and Vreman takes c = 0.07, from C_s = 0.17, for a mixing
# layer and a channel flow alike. It vanishes in a pure shear and at a wall, without damping.
struct Vreman <: LESModel
    constant::Float64
end
Vreman(; constant::Real = 0.07) = Vreman(check_constant("Vreman model", constant))
function eddy_viscosity(m::Vreman, G, h, x)
    aa = 0.0
    for a in 1:3, b in 1:3
        aa += G[a][b]^2
    end
    aa > 0 || return 0.0
    h1, h2, h3 = h[1]^2, h[2]^2, h[3]^2
    β(i, j) = h1 * G[i][1] * G[j][1] + h2 * G[i][2] * G[j][2] + h3 * G[i][3] * G[j][3]
    b11, b22, b33, b12, b13, b23 = β(1, 1), β(2, 2), β(3, 3), β(1, 2), β(1, 3), β(2, 3)
    B = b11 * b22 - b12^2 + b11 * b33 - b13^2 + b22 * b33 - b23^2
    return B > 0 ? m.constant * sqrt(B / aa) : 0.0
end

# The dynamic Smagorinsky model: ν_t = C Δ² |S| with the coefficient C = C_s² taken from the resolved
# field, as Bouffanais, Deville & Leriche (2007) write it, from the grid's filter and a test filter
# twice as wide, Δ̂ = 2Δ:
#   C = (M:L^d) / (M:M),  L = \hat{u u} - û û,  M = 2 \hat{Δ²|S|S} - 2Δ̂² |Ŝ| Ŝ,
# the hat being the test filter (mac/stress3.jl) and L^d the traceless part of L. Locally C can be
# negative or large, so it is clipped to [0, max_coefficient], 0.18² by default as theirs is.
# `average` names the directions in which the flow is homogeneous, (:x, :z) in a channel along x,
# say; then M:L^d and M:M are first averaged over them, which steadies C.
struct DynamicSmagorinsky <: LESModel
    averaged::NTuple{3, Bool}
    max_coefficient::Float64
end
function DynamicSmagorinsky(; average = (), max_coefficient::Real = 0.18^2)
    average isa Tuple && all(in((:x, :y, :z)), average) && allunique(average) ||
        throw(ArgumentError("average names directions among :x, :y and :z, each at most once, as a tuple; got $average"))
    return DynamicSmagorinsky((:x in average, :y in average, :z in average), check_constant("dynamic model", max_coefficient))
end
