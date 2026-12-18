# Helpers shared by the examples that score the DGSEM, from its polynomials: each quantity is
# evaluated where it is needed, as interpolating between the nodes would add an error of its own.
# Each takes the state, or one of its lines (st.mesh.x or st.mesh.y). IncompressibleCFD's
# line_weights gives the weights over a line's nodes that evaluate its polynomial at a point, and
# point_value a velocity component or a scalar at (x, y). A point on a face between two elements
# gets the mean of their two polynomials.
using IncompressibleCFD
using IncompressibleCFD.LinearAlgebra: dot
const ICFD = IncompressibleCFD

# The elements of a line that hold x: the one it lies in, or both on a face between two, and x's
# position on the reference element [−1, 1] of element e.
function holding(l, x)
    0 <= x <= l.L || throw(ArgumentError("x = $x is outside [0, $(l.L)]"))
    t = x * l.K / l.L
    r = round(Int, t)
    es = isapprox(t, r; atol = 1e-12) && 0 < r < l.K ? (r, r + 1) : (min(floor(Int, t) + 1, l.K),)
    return es, e -> 2 * (t - e + 1) - 1
end

# Weights over a line's nodes that give, at x, the derivative (k = 1) of the line's polynomial or
# its integral from 0 (k = −1).
function dg_weights(l, x, k)
    es, ξ = holding(l, x)
    n, w = l.n, zeros(l.N)
    if k == 1
        for e in es
            w[ICFD.element(e, n)] .+= vec(ICFD.interpolation_matrix(l.ξ, [ξ(e)]) * l.Dj) ./ length(es)
        end
    elseif k == -1
        e = last(es)
        for f in 1:e-1
            w[ICFD.element(f, n)] .= l.ω[ICFD.element(f, n)]
        end
        g, gw = ICFD.gauss_nodes_weights(n)                     # exact on [−1, ξ] for degree p
        s = ξ(e)
        w[ICFD.element(e, n)] .= vec(((s + 1) / 2 * l.jac .* gw)' * ICFD.interpolation_matrix(l.ξ, (s + 1) / 2 .* (g .+ 1) .- 1))
    else
        throw(ArgumentError("k must be 1 or -1; got $k"))
    end
    return w
end

# ψ = ∫₀ʸ u and ω = ∂v/∂x − ∂u/∂y at (x, y).
ψ_at(st, x, y) = dot(ICFD.line_weights(st.mesh.x, x), st.U, dg_weights(st.mesh.y, y, -1))
ω_at(st, x, y) = dot(dg_weights(st.mesh.x, x, 1), st.V, ICFD.line_weights(st.mesh.y, y)) -
                 dot(ICFD.line_weights(st.mesh.x, x), st.U, dg_weights(st.mesh.y, y, 1))

# The derivative of a line's polynomials at its nodes, element by element: block diagonal.
function derivative_matrix(l)
    D = zeros(l.N, l.N)
    for e in 1:l.K
        D[ICFD.element(e, l.n), ICFD.element(e, l.n)] .= l.Dj
    end
    return D
end

# ψ on the grid of points xs × ys.
ψ_grid(st, xs, ys) = reduce(hcat, (ICFD.line_weights(st.mesh.x, x) for x in xs))' * st.U *
                     reduce(hcat, (dg_weights(st.mesh.y, y, -1) for y in ys))

# The pressure, of degree p − 1 on the Gauss nodes, at (x, y).
function pressure_weights(l, x)
    es, ξ = holding(l, x)
    p, w = l.n - 1, zeros(l.Np)
    g, _ = ICFD.gauss_nodes_weights(p)
    for e in es
        w[ICFD.element(e, p)] .+= vec(ICFD.interpolation_matrix(g, [ξ(e)])) ./ length(es)
    end
    return w
end
pressure_at(st, x, y) = dot(pressure_weights(st.mesh.x, x), st.P, pressure_weights(st.mesh.y, y))

# The integral of a quantity given at the nodes along a side, by the line's quadrature: a wall's
# Nusselt number from wall_gradient, for instance. A side along x takes the line x, one along y the
# line y.
side_integral(l, q) = dot(l.ω, q)

# The extremum (pick = argmax or argmin) of f over [a, b], f smooth but on the faces between
# elements, as a polynomial along a line is: from the best of n samples, the best of 21 across the
# two spacings about it, each spacing a tenth of the last, until it is below 1e-13 (b − a). Near
# the extremum f varies as the square of the distance from it, so its position is found to about
# the square root of the rounding error (1e-8), its value to rounding.
function dg_extremum(f, a, b, pick; n = 400)
    xs = range(a, b, length = n)
    x, h = xs[pick(f.(xs))], step(xs)
    while h > 1e-13 * (b - a)
        xs = range(max(x - h, a), min(x + h, b), length = 21)
        x, h = xs[pick(f.(xs))], step(xs)
    end
    return (value = f(x), x = x)
end

# The extremum of a field over the mesh m's domain, fs(xs, ys) giving its values on the grid of
# points xs × ys: from the best of the nodes, the best of 21 × 21 points over the window about it,
# the window shrinking fourfold each time from twice the elements' size (the extremum lies within a
# spacing of the best point, a twentieth of the window, so within the next). NaNs if the best node
# is on a side.
function dg_extremum2(fs, m, pick)
    I, J = Tuple(pick(fs(m.x.x, m.y.x)))
    x, y = m.x.x[I], m.y.x[J]
    0 < x < m.x.L && 0 < y < m.y.L || return (value = NaN, x = NaN, y = NaN)
    a, b = m.x.h, m.y.h
    for _ in 1:25
        xs = range(max(x - a, 0.0), min(x + a, m.x.L), length = 21)
        ys = range(max(y - b, 0.0), min(y + b, m.y.L), length = 21)
        i, j = Tuple(pick(fs(xs, ys)))
        x, y, a, b = xs[i], ys[j], a / 4, b / 4
    end
    return (value = only(fs([x], [y])), x = x, y = y)
end
