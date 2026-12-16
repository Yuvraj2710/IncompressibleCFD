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

# The same for a DGSEM solution, its polynomials evaluated at the reference points: interpolating
# between its nodes would add an error of its own.
function dg_centreline_errors(s, (yr, ur), (xr, vr))
    d, (U, V) = s.discretization, IncompressibleCFD.velocity(s.state)
    return (u = maximum(abs(IncompressibleCFD.point_value(d, U, 0.5, y) - u) for (y, u) in zip(yr, ur)),
            v = maximum(abs(IncompressibleCFD.point_value(d, V, x, 0.5) - v) for (x, v) in zip(xr, vr)))
end

# A DGSEM solution's centrelines sampled at n equally spaced points, the walls included, laid out
# as profiles' are: for the extrema (extremum needs equal spacing) and the plots.
function dg_profiles(s; n = 2001)
    d, (U, V) = s.discretization, IncompressibleCFD.velocity(s.state)
    t = collect(range(0, 1, length = n))
    return (ys = t, us = [IncompressibleCFD.point_value(d, U, 0.5, y) for y in t],
            xs = t, vs = [IncompressibleCFD.point_value(d, V, x, 0.5) for x in t])
end

# Centreline extrema at Re = 1000 from Papadopoulos's independent benchmark (acenumerics.com),
# which agrees with Botella & Peyret to ~1e-7 where both tabulate values.
const REF_UMIN = (-0.3885698, 0.1716968)    # (min u, y) on x = 0.5
const REF_VMAX = ( 0.3769447, 0.1578365)    # (max v, x) on y = 0.5
const REF_VMIN = (-0.5270773, 0.9092470)    # (min v, x) on y = 0.5
