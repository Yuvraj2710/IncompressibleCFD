# Shared by this example's scripts and its CI check. RayleighBenard works in free-fall units
# (velocity scale √(gβΔT H), θ = +1/2 on the floor and −1/2 on the ceiling), as Ouertatani et al.
# do; its height is 1.
include(joinpath(@__DIR__, "..", "common.jl"))
include(joinpath(@__DIR__, "..", "dgsem.jl"))

const PR = 0.71

# Onset of convection between rigid plates (Chandrasekhar 1961, Hydrodynamic and Hydromagnetic
# Stability, §15): Ra_c = 1707.762 at the wavenumber k_c = 3.117, independent of Pr.
const RA_C = 1707.762
const K_C = 3.117

# A layer one critical wavelength long, periodic along it, with the perturbation a cos(k x) sin(π y)
# on the conduction profile: close to the critical mode's own temperature.
layer(Ra; a = 1e-4) = RayleighBenard(Ra = Ra, Pr = PR, L = 2π / K_C, periodic = true, perturbation = a)

# The perturbation's growth rate at Ra on N cells across the layer (2N along it), or with the
# discretization d, in free-fall units: the least-squares slope of log ‖v‖ over t1 ≤ t ≤ t2 (any
# norm, the mode's shape being fixed). The perturbation stays small enough to grow linearly, and by
# t = 10 the critical mode is all that is left of it: the slope is the same to six digits over any
# later interval.
growth_rate(Ra, N::Integer; kw...) = growth_rate(Ra, MAC2(2N, N); kw...)
function growth_rate(Ra, d; t1 = 10.0, t2 = 30.0)
    ts, ls = Float64[], Float64[]
    record(st, t, _) = t >= t1 && (push!(ts, t); push!(ls, log(sqrt(sum(abs2, st.V)))))
    simulate(layer(Ra), d, RK3CN(); tend = t2, callback = record)
    tm, lm = sum(ts) / length(ts), sum(ls) / length(ls)
    return sum((ts .- tm) .* (ls .- lm)) / sum(abs2, ts .- tm)
end

# The Rayleigh number at which the growth rate on N cells across (or with d) is zero: the secant
# method from Ra = 1650 and 1750, until two iterates agree to tol.
function critical_rayleigh(d; tol = 1e-3)
    r0, r1 = 1650.0, 1750.0
    s0, s1 = growth_rate(r0, d), growth_rate(r1, d)
    while abs(r1 - r0) > tol
        r0, r1, s0 = r1, r1 - s1 * (r1 - r0) / (s1 - s0), s1
        s1 = growth_rate(r1, d)
    end
    return r1
end

# The square box of Ouertatani et al. (2008) at Ra on N × N cells, with insulated sides: from
# conduction, the perturbation lifting the fluid at the west wall, to the steady roll. MAC2 with
# central convection and RK3CN, or the discretization d.
solve_box(Ra, N::Integer; tol = 1e-7) = solve_box(Ra, MAC2(N); tol)
solve_box(Ra, d; tol = 1e-7) = simulate(RayleighBenard(Ra = Ra, Pr = PR), d, RK3CN(); tol)

# What Ouertatani et al. report, in free-fall units: Nu averaged over the floor and over the
# ceiling, the largest u on the vertical centreline, the largest downward v on the horizontal one
# (as a speed), and the floor's largest local Nu, each with its position. The roll rises at the west
# wall, as theirs does.
analyse_box(s) = analyse_box(s.state, s)
function analyse_box(st::Fields, s)
    g = st.grid
    floor_nu = wall_gradient(st, :T, :south)                  # −∂θ/∂y on the floor
    umax, yu = extremum(s.yu, s.u_cl, argmax)
    vmin, xv = extremum(s.xv, s.v_cl, argmin)
    numax, xnu = extremum(((1:g.Nx) .- 0.5) .* g.dx, floor_nu, argmax)
    return (nu = sum(floor_nu) * g.dx, nuc = -sum(wall_gradient(st, :T, :north)) * g.dx,
            umax, yu, vmax = -vmin, xv, numax, xnu)
end

# The DGSEM's, from its polynomials (../dgsem.jl): the velocities where they peak along the
# centrelines, and the floor's local Nu, the wall's flux of degree p along it (wall_gradient), where
# it does.
function analyse_box(st::ICFD.DGState, s)
    m = st.mesh
    floor_nu = wall_gradient(st, :T, :south)
    u = dg_extremum(y -> ICFD.point_value(st, st.U, 0.5, y), 0.0, 1.0, argmax)
    v = dg_extremum(x -> ICFD.point_value(st, st.V, x, 0.5), 0.0, 1.0, argmin)
    q = dg_extremum(x -> dot(ICFD.line_weights(m.x, x), floor_nu), 0.0, 1.0, argmax)
    return (nu = side_integral(m.x, floor_nu), nuc = -side_integral(m.x, wall_gradient(st, :T, :north)),
            umax = u.value, yu = u.x, vmax = -v.value, xv = v.x, numax = q.value, xnu = q.x)
end

const QUANTITIES = ((:nu, "Nu, floor", 4), (:nuc, "Nu, ceiling", 4), (:umax, "u_max", 5), (:yu, "  at y", 4),
                    (:vmax, "v_max", 5), (:xv, "  at x", 4), (:numax, "Nu_max", 3), (:xnu, "  at x", 4))

# Ouertatani, Ben Cheikh, Ben Beya & Lili (2008), C. R. Mécanique 336, 464–470: finite volumes with
# multigrid on a non-uniform 256 × 256 grid; Tables 4 and 5, and Nu_max from the text.
const OUERTATANI = Dict(
    1e4 => (nu = 2.1581, nuc = 2.1580, umax = 0.25228, yu = 0.8023, vmax = 0.26369, xv = 0.8263, numax = 3.023, xnu = 0.7183),
    1e5 => (nu = 3.9103, nuc = 3.9103, umax = 0.34434, yu = 0.8636, vmax = 0.37569, xv = 0.8973, numax = 6.065, xnu = 0.6993),
    1e6 => (nu = 6.3092, nuc = 6.3092, umax = 0.37088, yu = 0.9036, vmax = 0.40600, xv = 0.9359, numax = 11.69, xnu = 0.6448))
