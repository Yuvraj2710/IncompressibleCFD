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
