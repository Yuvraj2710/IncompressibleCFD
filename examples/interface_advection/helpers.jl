# Helpers of the interface advection example, shared by interface_advection.jl and the CI check
# test.jl: the two shapes and their flows, the distance of a point from each exact interface, and
# the runs with their errors.
using IncompressibleCFD

# Rider & Kothe's (1998) single vortex: the disk of radius 0.15 centred at (0.5, 0.75) in the unit
# box, carried by the stream function ψ = sin²(πx) sin²(πy) cos(πt/T)/π, which stretches it into a
# spiral and, reversing at T/2, brings it back by T.
const VORTEX_T = 8.0
vortex_disk(x, y) = 0.15 - hypot(x - 0.5, y - 0.75)
vortex(x, y, t) = sinpi(x)^2 * sinpi(y)^2 * cospi(t / VORTEX_T) / π
vortex_distance(x, y) = abs(vortex_disk(x, y))

# Zalesak's (1979) slotted disk, as Rider & Kothe scale it to the unit box: the disk of radius 0.15
# centred at (0.5, 0.75) less a slot 0.05 wide from its bottom up to y = 0.85, turning about the
# box's centre once in 2π (ψ = ((x - 1/2)² + (y - 1/2)²)/2: u = y - 1/2, v = 1/2 - x).
const SLOT = (x = 0.5, y = 0.75, R = 0.15, w = 0.025, top = 0.85)       # w: half the slot's width
slotted_disk(x, y) = min(SLOT.R - hypot(x - SLOT.x, y - SLOT.y), max(abs(x - SLOT.x) - SLOT.w, y - SLOT.top))
rotation(x, y, t) = ((x - 0.5)^2 + (y - 0.5)^2) / 2

# The distance from (x, y) to the segment from a to b.
function segment_distance(x, y, a, b)
    dx, dy = b[1] - a[1], b[2] - a[2]
    s = clamp(((x - a[1]) * dx + (y - a[2]) * dy) / (dx^2 + dy^2), 0, 1)
    return hypot(x - a[1] - s * dx, y - a[2] - s * dy)
end

# The distance from (x, y) to the slotted disk's boundary: the circle less the slot's mouth, and the
# slot's two walls and its top.
function slotted_distance(x, y)
    (; R, w, top) = SLOT
    xc, yc = SLOT.x, SLOT.y
    ye = yc - sqrt(R^2 - w^2)                   # where the slot's walls meet the circle
    r = hypot(x - xc, y - yc)
    qx, qy = xc + R * (x - xc) / r, yc + R * (y - yc) / r       # the circle's nearest point
    arc = abs(qx - xc) < w && qy < yc ? min(hypot(x - xc + w, y - ye), hypot(x - xc - w, y - ye)) : abs(r - R)
    return min(arc, segment_distance(x, y, (xc - w, ye), (xc - w, top)), segment_distance(x, y, (xc + w, ye), (xc + w, top)),
               segment_distance(x, y, (xc - w, top), (xc + w, top)))
end

# The largest distance of the interface's segments, their ends and midpoints, from the exact
# interface, whose distance from a point is dist(x, y): a volume fraction's PLIC segments or, with
# method = LevelSet(), a level set's 0.5-contour.
interface_error(C, g, bcs, dist, method = PLIC()) =
    maximum(max(dist(p...), dist(q...), dist((p[1] + q[1]) / 2, (p[2] + q[2]) / 2)) for (p, q) in interface_segments(C, g, bcs, method))

cells(C) = view(C, 2:size(C, 1)-1, 2:size(C, 2)-1)

# The single vortex on N × N cells over T, in 8N steps (a Courant number up to 1/2 per half-step),
# or Zalesak's disk over one turn in round(2πN) steps, as a volume fraction or, with
# method = LevelSet(), a conservative level set: the interface's error at the start and at the end,
# the change in fluid 1's volume relative to it, the extreme fractions and the result.
function run_shape(shape, N; method = PLIC())
    r = shape === :vortex ? advect_fraction(vortex_disk, vortex; N, tend = VORTEX_T, steps = 8N, method) :
                            advect_fraction(slotted_disk, rotation; N, tend = 2π, steps = round(Int, 2π * N), method)
    dist = shape === :vortex ? vortex_distance : slotted_distance
    v0, v1 = sum(cells(r.initial)), sum(cells(r.final))
    return (; error0 = interface_error(r.initial, r.grid, r.bcs, dist, method), error = interface_error(r.final, r.grid, r.bcs, dist, method),
            volume = (v1 - v0) / v0, cmin = minimum(cells(r.final)), cmax = maximum(cells(r.final)), r)
end
