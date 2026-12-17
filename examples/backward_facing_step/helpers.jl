# Shared by this example's scripts and its CI check. Every function takes a solution's face
# velocities U and V (MAC2's arrays, ghost cells included) and the spacings, so it serves a run's
# result and a saved state alike; the DGSEM's, at the end, take its state.
include(joinpath(@__DIR__, "..", "common.jl"))
using IncompressibleCFD
using IncompressibleCFD.LinearAlgebra: dot
const ICFD = IncompressibleCFD

const DATA = joinpath(@__DIR__, "data")

# The solver's channel is [0, L] × [0, 1] and Gartling's [0, L] × [−1/2, 1/2]. The reference values
# and every result here are in Gartling's coordinates: y is the solver's minus 1/2.
const YSHIFT = 0.5

# A reference profile from data/, as (y, u, v).
reference(name) = Tuple(read_columns(joinpath(DATA, name)))

# h ∂u/∂n on the lower (:south) or upper (:north) wall at each column of faces, with n pointing into
# the flow, from the two rows of faces next to the wall. The parabola u = a n + b n² through u₁ at
# n = h/2 and u₂ at 3h/2 gives a h = (9u₁ − u₂)/3, second order where the ghost cell's 2u₁ is only
# first. Its sign is the direction of the flow along the wall: positive downstream.
function wall_flow(U, wall)
    Ny = size(U, 2) - 2
    j1, j2 = wall === :south ? (2, 3) : wall === :north ? (Ny + 1, Ny) :
             throw(ArgumentError("wall must be :south or :north; got $wall"))
    return [(9U[i, j1] - U[i, j2]) / 3 for i in axes(U, 1)]
end

# Where the flow along a wall reverses, by linear interpolation of wall_flow between the columns of
# faces at x = (i − 1) dx: a separation where it turns upstream, a reattachment where it turns back
# downstream. The column at x = 0, where the lower wall meets the step's face, is left out.
function wall_zeros(U, dx, wall)
    f = wall_flow(U, wall)
    zs = NamedTuple{(:x, :kind), Tuple{Float64, Symbol}}[]
    for i in 2:length(f)-1
        a, b = f[i], f[i+1]
        (a > 0) == (b > 0) && continue
        push!(zs, (x = (i - 1 + a / (a - b)) * dx, kind = a > b ? :separation : :reattachment))
    end
    return zs
end

# The first zero of a kind beyond x = after, or NaN if there is none.
function first_zero(zs, kind; after = -Inf)
    for z in zs
        z.kind === kind && z.x > after && return z.x
    end
    return NaN
end

# The lower eddy's reattachment x₁, and the separation x₂ and reattachment x₃ of the eddy on the
# upper wall, from the zeros on the lower and upper walls. A corner eddy at the foot of the step,
# which ends in a separation of the lower wall's reversed flow a few hundredths from it, is not
# counted.
function eddy_points(lower, upper)
    x2 = first_zero(upper, :separation)
    return (x1 = first_zero(lower, :reattachment), x2 = x2, x3 = first_zero(upper, :reattachment; after = x2))
end
eddy_lengths(U, dx) = eddy_points(wall_zeros(U, dx, :south), wall_zeros(U, dx, :north))

# The flux through each column of faces, at x = (i − 1) dx. Mass is conserved if each equals the
# inflow's, the midpoint sum of its parabola: 1/2 + dy². ψ (common.jl's streamfunction) on the
# upper wall is the same flux.
flux(U, dy) = [sum(@view U[i, 2:end-1]) * dy for i in axes(U, 1)]

# An eddy's centre (pick = argmin for the lower eddy, argmax for the upper): the extremum of ψ off
# the grid (common.jl's extremum2), ψ there, and ω by bilinear interpolation. NaNs if the extreme
# vertex is on a side.
function eddy_centre(ψ, ω, dx, dy, pick)
    e = extremum2(ψ, dx, dy, pick)
    isnan(e.x) && return (ψ = NaN, x = NaN, y = NaN, ω = NaN)
    return (ψ = e.value, x = e.x, y = e.y - YSHIFT, ω = bilinear(ω, dx, dy, e.x, e.y))
end

# What the tables report: the eddies' lengths, and their centres with ψ and ω there.
function analyse(U, V, dx, dy)
    ψ, ω = streamfunction(U, dy), vorticity(U, V, dx, dy)
    return (; eddy_lengths(U, dx)..., lower = eddy_centre(ψ, ω, dx, dy, argmin), upper = eddy_centre(ψ, ω, dx, dy, argmax))
end
analyse(s) = analyse(s.state)
analyse(st::Fields) = analyse(st.U, st.V, st.grid.dx, st.grid.dy)

# u and v across the channel at x = x0, a multiple of dx: u on the column of faces there, v the mean
# of the columns of faces either side, with the walls' zeros.
function profile(U, V, dx, dy, x0)
    i = round(Int, x0 / dx) + 1
    abs((i - 1) * dx - x0) <= 1e-9 * dx || throw(ArgumentError("x0 = $x0 is not a multiple of dx = $dx"))
    Ny = size(U, 2) - 2
    return (yu = [0.0; ((1:Ny) .- 0.5) .* dy; 1.0] .- YSHIFT, u = [0.0; U[i, 2:Ny+1]; 0.0],
            yv = (0:Ny) .* dy .- YSHIFT, v = (V[i, :] .+ V[i+1, :]) ./ 2)
end
profile(s, x0) = profile(s.state.U, s.state.V, s.state.grid.dx, s.state.grid.dy, x0)

# Steady flow at Re = 800 with the outflow at x = 30, in Gartling's coordinates. ψ is zero on the
# lower wall and 1/2 on the upper, and ω = ∂v/∂x − ∂u/∂y. All four are quoted in Erturk (2008),
# Tables 8 and 9, which give lengths in step heights (1/2 here); NaN where one gives no value.
#   Gartling (1990), Int. J. Numer. Methods Fluids 11, 953–967.
#   Gresho et al. (1993), Int. J. Numer. Methods Fluids 17, 501–541.
#   Keskar & Lyn (1999), Int. J. Numer. Methods Fluids 29, 411–427.
#   Grigoriev & Dargush (1999), Int. J. Numer. Methods Eng. 46, 1127–1158.
const GARTLING = (x1 = 6.10, x2 = 4.85, x3 = 10.48,
                  lower = (ψ = -0.0342, x = 3.35, y = -0.20, ω = -2.283),
                  upper = (ψ = 0.5064, x = 7.40, y = 0.30, ω = 1.322))
const GRESHO = (x1 = 6.10, x2 = 4.86, x3 = 10.49,
                lower = (ψ = -0.0342, x = NaN, y = NaN, ω = NaN),
                upper = (ψ = 0.5065, x = NaN, y = NaN, ω = NaN))
const KESKAR_LYN = (x1 = 6.095, x2 = 4.855, x3 = 10.48,
                    lower = (ψ = -0.03419, x = NaN, y = NaN, ω = -2.2822),
                    upper = (ψ = 0.50639, x = NaN, y = NaN, ω = 1.3212))
const GRIGORIEV_DARGUSH = (x1 = 6.09, x2 = 4.85, x3 = 10.47,
                           lower = (ψ = -0.03437, x = 3.41, y = -0.206, ω = NaN),
                           upper = (ψ = 0.50653, x = 7.44, y = 0.315, ω = NaN))
const REFERENCES = (("Gartling (1990)", GARTLING), ("Gresho et al. (1993)", GRESHO),
                    ("Keskar & Lyn (1999)", KESKAR_LYN), ("Grigoriev & Dargush (1999)", GRIGORIEV_DARGUSH))

# Erturk (2008), Comput. Fluids 37, 633–655, with a channel 10 long ahead of the step (20 step
# heights) and the outflow at x = 150: the inflow reaches the step no longer a parabola, and the
# eddies are about 3% shorter than in Gartling's configuration (Table 8).
const ERTURK = (x1 = 5.917, x2 = 4.738, x3 = 10.2765,
                lower = (ψ = -0.03374, x = 3.34, y = -0.21, ω = -2.2621),
                upper = (ψ = 0.50651, x = 7.30, y = 0.32, ω = 1.0919))

# The DGSEM, scored from its polynomials, in the solver's coordinates (y from 0 to 1) unless said
# otherwise. Weights over a line's nodes that give, at x, the derivative (k = 1) of the line's
# polynomial or its integral from 0 (k = −1); IncompressibleCFD.line_weights gives its value. At a
# face between elements the derivative is the mean of the two elements'.
function dg_weights(l, x, k)
    0 <= x <= l.L || throw(ArgumentError("x = $x is outside [0, $(l.L)]"))
    K, n, t = l.K, l.n, x * l.K / l.L
    w = zeros(l.N)
    if k == 1
        r = round(Int, t)
        es = isapprox(t, r; atol = 1e-12) && 0 < r < K ? (r, r + 1) : (min(floor(Int, t) + 1, K),)
        for e in es
            w[ICFD.element(e, n)] .+= vec(ICFD.interpolation_matrix(l.ξ, [2 * (t - e + 1) - 1]) * l.Dj) ./ length(es)
        end
    elseif k == -1
        e = min(floor(Int, t) + 1, K)
        for f in 1:e-1
            w[ICFD.element(f, n)] .= l.ω[ICFD.element(f, n)]
        end
        ξ = 2 * (t - e + 1) - 1                                 # x in element e, on [−1, 1]
        g, gw = ICFD.gauss_nodes_weights(n)                     # exact on [−1, ξ] for degree p
        w[ICFD.element(e, n)] .= vec(((ξ + 1) / 2 * l.jac .* gw)' * ICFD.interpolation_matrix(l.ξ, (ξ + 1) / 2 .* (g .+ 1) .- 1))
    else
        throw(ArgumentError("k must be 1 or -1; got $k"))
    end
    return w
end

# ψ = ∫₀ʸ u and ω = ∂v/∂x − ∂u/∂y at (x, y).
ψ_at(st, x, y) = dot(ICFD.line_weights(st.mesh.x, x), st.U, dg_weights(st.mesh.y, y, -1))
ω_at(st, x, y) = dot(dg_weights(st.mesh.x, x, 1), st.V, ICFD.line_weights(st.mesh.y, y)) -
                 dot(ICFD.line_weights(st.mesh.x, x), st.U, dg_weights(st.mesh.y, y, 1))

# ψ and ω at (x, y) in Gartling's coordinates, such as his eddies' centres.
point(st::ICFD.DGState, x, y) = (ψ = ψ_at(st, x, y + YSHIFT), ω = ω_at(st, x, y + YSHIFT))

# ∂u/∂n on the lower (:south) or upper (:north) wall at the nodes along x, n pointing into the flow.
function dg_wall_flow(st, wall)
    y = st.mesh.y
    wall in (:south, :north) || throw(ArgumentError("wall must be :south or :north; got $wall"))
    return wall === :south ? st.U * dg_weights(y, 0.0, 1) : -(st.U * dg_weights(y, y.L, 1))
end

# Where the flow along a wall reverses: the zeros of the wall flow's polynomial on each element,
# by sampling and bisection, and a change of sign across a face. The node at x = 0, where the lower
# wall meets the step's face, is left out, as MAC2 leaves out its column of faces there: the wall
# flow vanishes at that corner, where the polynomial's sign is noise.
function dg_wall_zeros(st, wall)
    l, τ = st.mesh.x, dg_wall_flow(st, wall)
    f(e, ξ) = dot(vec(ICFD.interpolation_matrix(l.ξ, [ξ])), view(τ, ICFD.element(e, l.n)))
    zs = NamedTuple{(:x, :kind), Tuple{Float64, Symbol}}[]
    zero!(x, a, b) = push!(zs, (x = x, kind = a > b ? :separation : :reattachment))
    before = NaN                                                # the wall flow at the end of the last element
    for e in 1:l.K
        ξs = range(e == 1 ? l.ξ[2] : -1.0, 1.0, length = 8l.n)
        vals = [f(e, ξ) for ξ in ξs]
        isnan(before) || (before > 0) == (vals[1] > 0) || zero!((e - 1) * l.h, before, vals[1])
        for k in 1:length(ξs)-1
            a, b = vals[k], vals[k+1]
            (a > 0) == (b > 0) && continue
            lo, hi = ξs[k], ξs[k+1]
            for _ in 1:60
                m = (lo + hi) / 2
                (f(e, m) > 0) == (a > 0) ? (lo = m) : (hi = m)
            end
            zero!((e - 1) * l.h + ((lo + hi) / 2 + 1) * l.jac, a, b)
        end
        before = vals[end]
    end
    return zs
end

# An eddy's centre (pick = argmin for the lower eddy, argmax for the upper), in Gartling's
# coordinates: from the node where ψ is extreme, the extreme of ψ on 21 × 21 points over the
# elements about the estimate, the window shrinking fourfold each time (the extremum stays within
# it, a tenth of its width from the best point). NaNs if the extreme node is on a side.
function dg_eddy_centre(st, pick)
    m = st.mesh
    Ψ = st.U * reduce(hcat, (dg_weights(m.y, y, -1) for y in m.y.x))     # ψ at the nodes
    I, J = Tuple(pick(Ψ))
    x, y = m.x.x[I], m.y.x[J]
    0 < x < m.x.L && 0 < y < m.y.L || return (ψ = NaN, x = NaN, y = NaN, ω = NaN)
    a, b = m.x.h, m.y.h                                                 # the window's half-widths
    for _ in 1:25
        xs = range(max(x - a, 0.0), min(x + a, m.x.L), length = 21)
        ys = range(max(y - b, 0.0), min(y + b, m.y.L), length = 21)
        Q = reduce(hcat, (ICFD.line_weights(m.x, ξ) for ξ in xs))' * st.U * reduce(hcat, (dg_weights(m.y, η, -1) for η in ys))
        i, j = Tuple(pick(Q))
        x, y, a, b = xs[i], ys[j], a / 4, b / 4
    end
    return (ψ = ψ_at(st, x, y), x = x, y = y - YSHIFT, ω = ω_at(st, x, y))
end

analyse(st::ICFD.DGState) = (; eddy_points(dg_wall_zeros(st, :south), dg_wall_zeros(st, :north))...,
                             lower = dg_eddy_centre(st, argmin), upper = dg_eddy_centre(st, argmax))

# The flux through each vertical face between elements, of the mean of the two elements' u, and
# through the outflow. Mass is conserved if each equals the inflow's, 1/2: the inflow's parabola
# is integrated exactly when the step's edge, y = 1/2, is a face between elements.
function face_fluxes(st::ICFD.DGState)
    x, F = st.mesh.x, st.U * st.mesh.y.ω
    return [[(F[e * x.n] + F[e * x.n + 1]) / 2 for e in 1:x.K-1]; F[end]]
end
