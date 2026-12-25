# Helpers for the large-eddy simulations of the channel, shared by the study (les_channel.jl) and the
# CI check (test.jl): the DNS profiles, a run's statistics, gathered as it goes, and its profiles.
using IncompressibleCFD
include(joinpath(@__DIR__, "..", "common.jl"))

const ICFD = IncompressibleCFD
const DNS_FILE = joinpath(@__DIR__, "..", "turbulent_channel", "data", "moser_kim_mansour_retau180.csv")

# Moser, Kim & Mansour's (1999) run at Re_τ = 178.12 (turbulent_channel/README.md): its bulk velocity
# U_b⁺, from the trapezoid rule over all 65 points of its mean profile, and its profiles of U⁺ and k⁺
# at y/δ and y⁺, from the wall to the centreline, the last point on it.
const DNS_RE_TAU = 178.12
const DNS_BULK = 15.67873
function dns_profiles()
    yd, yp, U, k = read_columns(DNS_FILE)
    return (; yd, yp, U, k)
end

# The runs: the channel at the DNS's Re_τ in the box 2π x 2 x π, on Nx x Ny x Nz cells clustered at
# the walls with ClusteredSpacing(2), so that on 48 cells across the first cells' centres lie at
# y⁺ = 0.6, and the model given (nothing for none).
channel(model) = model === nothing ? TurbulentChannel3D(Re_τ = DNS_RE_TAU) : WithViscosity(TurbulentChannel3D(Re_τ = DNS_RE_TAU), model)
grid(Nx, Ny, Nz) = MAC2(Nx, Ny, Nz; y = ClusteredSpacing(2.0))

heights(g) = [ICFD.cell_at(g.yaxis, j) for j in 2:g.Ny+1]

# The bulk velocity, u's mean over the box, and the viscous shear stress ν ∂u/∂y on the walls,
# averaged over both, from the first cells' centres, where u is nearly linear in y (the DNS's
# u⁺/y⁺ is 0.9986 at y⁺ = 0.48).
function bulk_and_wall_stress(st, ν)
    g = st.grid
    Nx, Ny, Nz, U = g.Nx, g.Ny, g.Nz, st.U
    y1, yn = ICFD.cell_at(g.yaxis, 2), 2 - ICFD.cell_at(g.yaxis, Ny + 1)
    ub, s = 0.0, 0.0
    for k in 2:Nz+1, i in 2:Nx+1
        for j in 2:Ny+1
            ub += U[i, j, k] * ICFD.width(g.yaxis, j)
        end
        s += U[i, 2, k] / y1 + U[i, Ny+1, k] / yn
    end
    return ub / (2Nx * Nz), ν * s / (2Nx * Nz)
end

# A run's statistics, sums over the samples taken: the plane means over x and z, at the heights of
# the cells' centres, of u, w, u², v², w² and uv, v and w averaged there from the faces either side,
# and u too for uv. (v's plane mean is zero: no fluid crosses a plane parallel to the walls.) And the
# time series of (t, U_b, τ_w).
mutable struct Statistics
    n::Int
    u::Vector{Float64}
    w::Vector{Float64}
    uu::Vector{Float64}
    vv::Vector{Float64}
    ww::Vector{Float64}
    uv::Vector{Float64}
    series::Vector{NTuple{3, Float64}}
end
Statistics(Ny) = Statistics(0, zeros(Ny), zeros(Ny), zeros(Ny), zeros(Ny), zeros(Ny), zeros(Ny), NTuple{3, Float64}[])

# Adds the state's plane means to the sums.
function sample!(s::Statistics, st)
    g = st.grid
    Nx, Ny, Nz, U, V, W = g.Nx, g.Ny, g.Nz, st.U, st.V, st.W
    s.n += 1
    a = 1 / (Nx * Nz)
    for j in 2:Ny+1
        u, w, uu, vv, ww, uv = 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
        for k in 2:Nz+1, i in 2:Nx+1
            uf, vc, wc = U[i, j, k], (V[i, j-1, k] + V[i, j, k]) / 2, (W[i, j, k-1] + W[i, j, k]) / 2
            u, w, uu, vv, ww = u + uf, w + wc, uu + uf^2, vv + vc^2, ww + wc^2
            uv += (U[i-1, j, k] + uf) / 2 * vc
        end
        for (f, x) in ((s.u, u), (s.w, w), (s.uu, uu), (s.vv, vv), (s.ww, ww), (s.uv, uv))
            f[j-1] += a * x
        end
    end
    return s
end

# A callback for simulate that every `every` steps records (t, U_b, τ_w), and from t0 on samples the
# state too.
function gatherer(s::Statistics, ν, t0, every)
    return function (st, t, it)
        if it % every == 0
            push!(s.series, (t, bulk_and_wall_stress(st, ν)...))
            t >= t0 && sample!(s, st)
        end
        return nothing
    end
end

# The mean profiles from the sums at the lower half's heights y, folded about the centreline, about
# which the channel is symmetric (uv antisymmetric): U, the root-mean-square fluctuations of u, v and
# w, the resolved turbulent kinetic energy k = (u'² + v'² + w'²)/2 and the Reynolds shear stress
# -u'v'.
function profiles(s::Statistics, y)
    Ny = length(s.u)
    h = Ny ÷ 2
    fold(f, sign = 1) = [(f[j] + sign * f[Ny+1-j]) / 2 / s.n for j in 1:h]
    U, Wm, uu, vv, ww, uv = fold(s.u), fold(s.w), fold(s.uu), fold(s.vv), fold(s.ww), fold(s.uv, -1)
    up, vp, wp = sqrt.(max.(uu .- U .^ 2, 0.0)), sqrt.(vv), sqrt.(max.(ww .- Wm .^ 2, 0.0))
    return (; y = y[1:h], U, up, vp, wp, k = (up .^ 2 .+ vp .^ 2 .+ wp .^ 2) ./ 2, uv = -uv)
end

# The DNS's profile f at y⁺, linear in ln y⁺ between its points, and a run's profile f at the height
# yq, linear between its centres, and between the wall, where u and k vanish, and the first centre.
dns_at(ref, f, yp) = interp1(log.(ref.yp), f, log(yp))
run_at(y, f, yq) = interp1([0.0; y], [0.0; f], yq)

# U at the centreline, from the even parabola through the two centres nearest it.
function centreline(y, U)
    n = length(y)
    a1, a2 = 1 - y[n], 1 - y[n-1]
    return (a2^2 * U[n] - a1^2 * U[n-1]) / (a2^2 - a1^2)
end
