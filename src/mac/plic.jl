# The piecewise-linear interface of the volume of fluid (mac/volume_of_fluid.jl) in one cell. In the
# cell's own coordinates, which make it the unit square [0, 1]², the interface is the line m·x = α,
# and fluid 1 fills the part of the cell where m·x ≤ α: the normal m points out of fluid 1.
#
# The area of that part, the cell's volume fraction c, follows from the line's intercepts. With
# both components of m nonnegative and m₁ + m₂ = 1 (any other normal reflects and scales to this
# one), and l ≤ u the smaller and the larger of them, the part is a triangle while α ≤ l, a
# trapezium while l ≤ α ≤ u and the square less a triangle beyond:
#   c = α²/(2m₁m₂),   (α - l/2)/u,   1 - (1 - α)²/(2m₁m₂),
# which join at α = l, where c = l/(2u), and at α = u. Each piece inverts in closed form, so α
# follows from c without iterations.

# The area of {(x, y) ∈ [0, 1]²: m₁x + m₂y ≤ α}, for a normal (m₁, m₂) of any signs and length, not
# zero: x → 1 - x turns m₁x into -m₁(1 - x) + m₁, so a negative component moves α by its size.
function plic_area(m1, m2, α)
    if m1 < 0
        α -= m1
        m1 = -m1
    end
    if m2 < 0
        α -= m2
        m2 = -m2
    end
    s = m1 + m2
    s > 0 || return α >= 0 ? 1.0 : 0.0
    m1, m2, α = m1 / s, m2 / s, α / s
    α <= 0 && return 0.0
    α >= 1 && return 1.0
    l, u = minmax(m1, m2)
    α < l && return α^2 / (2 * m1 * m2)
    α <= u && return (α - l / 2) / u
    return 1 - (1 - α)^2 / (2 * m1 * m2)
end

# α such that plic_area(m₁, m₂, α) = c, for 0 ≤ c ≤ 1.
function plic_alpha(m1, m2, c)
    a1, a2 = abs(m1), abs(m2)
    s = a1 + a2
    n1, n2 = a1 / s, a2 / s
    l, u = minmax(n1, n2)
    cl = l / (2u)                       # the area at α = l; u ≥ 1/2
    a = c <= cl ? sqrt(2 * n1 * n2 * c) : c <= 1 - cl ? u * c + l / 2 : 1 - sqrt(2 * n1 * n2 * (1 - c))
    α = s * a
    m1 < 0 && (α += m1)
    m2 < 0 && (α += m2)
    return α
end

# The area of fluid 1 in the box [x₀, x₁] × [y₀, y₁] of the cell, a fraction of the cell's area:
# the box maps onto the unit square by x = x₀ + (x₁ - x₀)ξ, y = y₀ + (y₁ - y₀)η, which scales the
# normal.
function plic_box_area(m1, m2, α, x0, x1, y0, y1)
    w, h = x1 - x0, y1 - y0
    (w <= 0 || h <= 0) && return 0.0
    return w * h * plic_area(m1 * w, m2 * h, α - m1 * x0 - m2 * y0)
end

# The ends of the interface's segment in the cell, ((x₁, y₁), (x₂, y₂)) in its own coordinates: the
# two points of the line on the cell's sides farthest apart (a line through a corner meets two sides
# there). A cell the line misses, or touches at a corner only, returns its centre twice.
function plic_segment(m1, m2, α)
    pts = ntuple(_ -> (NaN, NaN), 4)
    n = 0
    if m2 != 0
        for x in (0.0, 1.0)
            y = (α - m1 * x) / m2
            if 0 <= y <= 1
                n += 1
                pts = Base.setindex(pts, (x, y), n)
            end
        end
    end
    if m1 != 0
        for y in (0.0, 1.0)
            x = (α - m2 * y) / m1
            if 0 <= x <= 1
                n += 1
                pts = Base.setindex(pts, (x, y), n)
            end
        end
    end
    best, p, q = -1.0, (0.5, 0.5), (0.5, 0.5)
    for a in 1:n-1, b in a+1:n
        d = (pts[a][1] - pts[b][1])^2 + (pts[a][2] - pts[b][2])^2
        d > best && ((best, p, q) = (d, pts[a], pts[b]))
    end
    best > 0 || return ((0.5, 0.5), (0.5, 0.5))
    return (p, q)
end

# The normal of the interface in a cell from the 3 × 3 block around it, c(a, b) being the volume
# fraction of the cell a along x and b along y from it: the normal points out of fluid 1 and is
# scaled to |m₁| + |m₂| = 1. It is the mixed Youngs-centred estimate (MYC), which Arrufat et al.
# (2021) use with the same advection. A line y = h(x) with fluid 1 below it fills each column of the
# block up to h(x) (in cells), so the sums of the left and the right columns differ by -2h', and the
# normal is (-h', 1) up to scale, exactly for a line that crosses no column's top or bottom; with
# fluid 1 above, a column holds 3 - h and the normal is (h', -1). Both are m₁ = (left sum - right
# sum)/2 and m₂ = ±1, with the sign of the bottom row's sum less the top row's. The rows give the
# other candidate likewise, and the one less steep in its own frame is kept, the interface crossing
# its columns nearer their middles. Youngs' estimate, -∇c from the block's corners, replaces it when
# it is the steeper in that frame: a column full or empty throughout no longer measures the slope,
# which Youngs' estimate still follows.
@inline function myc_normal(c::F) where {F}
    c11, c12, c13 = c(-1, -1), c(-1, 0), c(-1, 1)
    c21, c23 = c(0, -1), c(0, 1)
    c31, c32, c33 = c(1, -1), c(1, 0), c(1, 1)
    mx, my = ((c11 + c12 + c13) - (c31 + c32 + c33)) / 2, ((c11 + c21 + c31) - (c13 + c23 + c33)) / 2
    along_y = abs(mx) <= abs(my)        # columns along y: the line's slope along x is the smaller
    if along_y
        my = my >= 0 ? 1.0 : -1.0
    else
        mx = mx >= 0 ? 1.0 : -1.0
    end
    yx = (c11 + 2c12 + c13) - (c31 + 2c32 + c33)
    yy = (c11 + 2c21 + c31) - (c13 + 2c23 + c33)
    if along_y
        abs(yx) > abs(mx) * abs(yy) && ((mx, my) = (yx, yy))
    else
        abs(yy) > abs(my) * abs(yx) && ((mx, my) = (yx, yy))
    end
    s = abs(mx) + abs(my)
    s > 0 || return (0.0, 1.0)
    return (mx / s, my / s)
end
