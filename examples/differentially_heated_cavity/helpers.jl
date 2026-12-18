# Shared by this example's scripts and its CI check. The solver works in free-fall units
# (DifferentiallyHeatedCavity: velocity scale √(gβΔT L), θ = ±1/2 on the heated walls); the
# references work in κ/L with T from 0 to 1. A velocity or stream function converts from the one
# to the other by √(Ra Pr), and a Nusselt number is the same in both.
include(joinpath(@__DIR__, "..", "common.jl"))
include(joinpath(@__DIR__, "..", "dgsem.jl"))

const PR = 0.71

# The steady flow at Rayleigh number Ra on N × N cells: MAC2 with central convection and RK3CN,
# from rest at θ = 0. Or with the discretization d, such as a DGSEM.
solve(Ra, N::Integer; tol = 1e-7) = solve(Ra, MAC2(N); tol)
solve(Ra, d; tol = 1e-7) = simulate(DifferentiallyHeatedCavity(Ra = Ra, Pr = PR), d, RK3CN(); tol)

# The heat crossing each column of faces x = (i − 1) dx, ∫ (√(Ra Pr) u θ − ∂θ/∂x) dy, in units of
# the conduction across the cavity: the hot wall's Nusselt number at i = 1 (where u = 0, and
# ∂θ/∂x is the solver's own wall gradient). The net flow through a column is zero, so θ's offset
# from de Vahl Davis's T does not matter. At a steady state every column carries the same heat.
function heat_flux(U, C, dx, dy, Ra)
    k = sqrt(Ra * PR)
    return [sum(k * U[i, j] * (C[i, j] + C[i+1, j]) / 2 - (C[i+1, j] - C[i, j]) / dx for j in 2:size(C, 2)-1) * dy
            for i in axes(U, 1)]
end

# What the tables report, in κ/L units. ψ is negative (the flow turns clockwise), so its extremum
# is a minimum, reported as |ψ|. The steady flow is centro-symmetric, so its two extrema of ψ are
# alike; the one left of the centre is reported. u_max is on the vertical centreline, v_max on the
# horizontal one, Nu_max on the hot wall; `spread` is the largest difference between the heat
# crossing a column and the hot wall's Nu.
analyse(s, Ra) = analyse(s.state, s, Ra)
function analyse(st::Fields, s, Ra)
    g = st.grid
    k = sqrt(Ra * PR)
    ψ = streamfunction(st.U, g.dy) .* k
    e = extremum2(ψ, g.dx, g.dy, argmin)
    xψ, yψ = e.x <= 0.5 ? (e.x, e.y) : (1 - e.x, 1 - e.y)
    umax, yu = extremum(s.yu, s.u_cl, argmax)
    vmax, xv = extremum(s.xv, s.v_cl, argmax)
    q = heat_flux(st.U, st.C.T, g.dx, g.dy, Ra)
    numax, ynu = extremum(((1:g.Ny) .- 0.5) .* g.dy, wall_gradient(st, :T, :west), argmax)
    return (ψmid = -ψ[g.Nx÷2+1, g.Ny÷2+1], ψmax = -e.value, xψ, yψ, umax = k * umax, yu, vmax = k * vmax, xv,
            nu = q[1], numax, ynu, spread = maximum(abs, q .- q[1]))
end

# The DGSEM's, from its polynomials (../dgsem.jl): ψ's extremum by dg_extremum2, u_max and v_max
# where the velocity peaks along the centreline, and Nu_max where the hot wall's flux, of degree p
# along it (wall_gradient), does. A face between elements is no column of faces through which the
# heat could be taken; `spread` is the difference between the heat the hot wall gives and the heat
# the cold wall takes, which balance at a steady state.
function analyse(st::ICFD.DGState, s, Ra)
    m, k = st.mesh, sqrt(Ra * PR)
    e = dg_extremum2((xs, ys) -> ψ_grid(st, xs, ys), m, argmin)
    xψ, yψ = e.x <= 0.5 ? (e.x, e.y) : (1 - e.x, 1 - e.y)
    u = dg_extremum(y -> ICFD.point_value(st, st.U, 0.5, y), 0.0, 1.0, argmax)
    v = dg_extremum(x -> ICFD.point_value(st, st.V, x, 0.5), 0.0, 1.0, argmax)
    hot = wall_gradient(st, :T, :west)
    q = dg_extremum(y -> dot(ICFD.line_weights(m.y, y), hot), 0.0, 1.0, argmax)
    nu = side_integral(m.y, hot)
    return (ψmid = -k * ψ_at(st, 0.5, 0.5), ψmax = -k * e.value, xψ, yψ, umax = k * u.value, yu = u.x, vmax = k * v.value,
            xv = v.x, nu, numax = q.value, ynu = q.x, spread = abs(nu + side_integral(m.y, wall_gradient(st, :T, :east))))
end

# The quantities in the order the tables print them, with their labels and decimals.
const QUANTITIES = ((:ψmid, "ψ_mid", 4), (:ψmax, "ψ_max", 4), (:xψ, "  at x", 4), (:yψ, "  at y", 4),
                    (:umax, "u_max", 4), (:yu, "  at y", 4), (:vmax, "v_max", 3), (:xv, "  at x", 4),
                    (:nu, "Nu", 4), (:numax, "Nu_max", 4), (:ynu, "  at y", 4))

# Reference values in κ/L units, NaN where a source gives none. ψ_max is at the centre for
# Ra ≤ 10⁴, where de Vahl Davis gives none.
blank(; kw...) = merge((ψmid = NaN, ψmax = NaN, xψ = NaN, yψ = NaN, umax = NaN, yu = NaN, vmax = NaN, xv = NaN,
                        nu = NaN, numax = NaN, ynu = NaN), values(kw))

# de Vahl Davis (1983), Int. J. Numer. Methods Fluids 3, 249–264, Table V: extrapolated from
# finite differences on up to 81 × 81 points. His average over the cavity, on the mid-plane and on
# the hot wall differ by up to 0.2% (the last 8.817 at Ra = 10⁶); Nu here is the average over
# the cavity.
const DE_VAHL_DAVIS = Dict(
    1e3 => blank(ψmid = 1.174, umax = 3.649, yu = 0.813, vmax = 3.697, xv = 0.178, nu = 1.118, numax = 1.505, ynu = 0.092),
    1e4 => blank(ψmid = 5.071, umax = 16.178, yu = 0.823, vmax = 19.617, xv = 0.119, nu = 2.243, numax = 3.528, ynu = 0.143),
    1e5 => blank(ψmid = 9.111, ψmax = 9.612, xψ = 0.285, yψ = 0.601, umax = 34.73, yu = 0.855, vmax = 68.59, xv = 0.066,
                 nu = 4.519, numax = 7.717, ynu = 0.081),
    1e6 => blank(ψmid = 16.32, ψmax = 16.750, xψ = 0.151, yψ = 0.547, umax = 64.63, yu = 0.850, vmax = 219.36, xv = 0.0379,
                 nu = 8.800, numax = 17.925, ynu = 0.0378))

# Hortmann, Perić & Scheuerer (1990), Int. J. Numer. Methods Fluids 11, 189–207: finite volumes
# with multigrid, extrapolated. Quoted in Liu, He, Li & Li, arXiv:1510.08224, Table 3, which gives
# Nu_max on the cold wall; its position is mirrored here to the hot wall (y → 1 − y).
const HORTMANN = Dict(
    1e4 => blank(umax = 16.1802, yu = 0.8265, vmax = 19.6295, xv = 0.1193, nu = 2.2448, numax = 3.5309, ynu = 1 - 0.8531),
    1e5 => blank(umax = 34.7399, yu = 0.8558, vmax = 68.6396, xv = 0.0657, nu = 4.5216, numax = 7.7201, ynu = 1 - 0.9180),
    1e6 => blank(umax = 64.8367, yu = 0.8505, vmax = 220.461, xv = 0.0390, nu = 8.8251, numax = 17.5360, ynu = 1 - 0.9608))

# Le Quéré (1991), Comput. Fluids 20, 29–41: Chebyshev pseudo-spectral, steady. For Ra = 10⁶ and
# 10⁷, quoted in Leal & Pérez Guerrero (2000), ENCIT 2000, Table 1; for Ra = 10⁸, in Wang, Tao &
# Guo, arXiv:1412.2866, Table 3.
const LE_QUERE = Dict(
    1e6 => blank(ψmid = 16.386, ψmax = 16.811, xψ = 0.150, yψ = 0.547, nu = 8.825),
    1e7 => blank(ψmid = 29.36, ψmax = 30.16, xψ = 0.086, yψ = 0.556, nu = 16.523),
    1e8 => blank(umax = 321.876, yu = 0.928, vmax = 2222.39, xv = 0.012, nu = 30.225))

const REFERENCES = (("de Vahl Davis (1983)", DE_VAHL_DAVIS), ("Hortmann et al. (1990)", HORTMANN), ("Le Quéré (1991)", LE_QUERE))
