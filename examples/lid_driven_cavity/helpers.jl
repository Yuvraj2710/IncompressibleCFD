# Shared by this example's scripts and its CI check.
include(joinpath(@__DIR__, "..", "common.jl"))

const DATA = joinpath(@__DIR__, "data")

# A reference profile from data/, as (coordinates, velocities).
reference(name) = Tuple(read_columns(joinpath(DATA, name)))

# A solution's centreline profiles with the wall values added, so that reference points at 0 and 1
# lie inside the interpolation range (the lid moves at u = 1).
profiles(s) = (ys = [0.0; s.yu; 1.0], us = [0.0; s.u_cl; 1.0], xs = [0.0; s.xv; 1.0], vs = [0.0; s.v_cl; 0.0])

# Largest deviation of a solution's centrelines from reference profiles (y, u) on x = 0.5 and
# (x, v) on y = 0.5.
function centreline_errors(s, (yr, ur), (xr, vr); interp = interp1)
    p = profiles(s)
    return (u = maximum(abs(interp(p.ys, p.us, y) - u) for (y, u) in zip(yr, ur)),
            v = maximum(abs(interp(p.xs, p.vs, x) - v) for (x, v) in zip(xr, vr)))
end

# Extremum of a uniformly sampled profile, at the vertex of the parabola through the extreme
# sample and its two neighbours, so the location is not snapped to the grid.
function extremum(xs, fs, pick)
    k = clamp(pick(fs), 2, length(fs) - 1)
    a, b, c = fs[k-1], fs[k], fs[k+1]            # not f0/f1/f2: Julia reads `2f1` as 20f0
    d = a - 2b + c
    s = iszero(d) ? 0.0 : (a - c) / (2d)         # vertex offset in grid spacings
    return (b - (a - c) * s / 4, xs[k] + s * (xs[k+1] - xs[k]))
end

# Centreline extrema at Re = 1000 from Papadopoulos's independent benchmark (acenumerics.com),
# which agrees with Botella & Peyret to ~1e-7 where both tabulate values.
const REF_UMIN = (-0.3885698, 0.1716968)    # (min u, y) on x = 0.5
const REF_VMAX = ( 0.3769447, 0.1578365)    # (max v, x) on y = 0.5
const REF_VMIN = (-0.5270773, 0.9092470)    # (min v, x) on y = 0.5
