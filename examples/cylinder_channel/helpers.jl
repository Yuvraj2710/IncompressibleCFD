# Helpers of the cylinder in a channel, shared by cylinder_channel.jl and the CI check test.jl:
# FEATFLOW's reference values, the drag and lift coefficients, the pressure difference across the
# cylinder, and the cycle of the periodic flow.
using IncompressibleCFD

# The FEATFLOW benchmark pages' reference values (see the README): case 1 Nabh's, case 2 level 6
# with the step 1/200 (Q2/P1disc), case 3 level 6 with the step 1/1600. Case 3's page prints Δp(8)
# without its sign, which FEATFLOW's time series of the two pressures gives.
const CASE1 = (cd = 5.57953523384, cl = 0.010618948146, dp = 0.11752016697)
const CASE2 = (cd_max = 3.2200, cd_min = 3.1569, cl_max = 0.9859, cl_min = -1.0206, St = 0.30188)
const CASE3 = (t_cd = 3.9365625, cd_max = 2.9437637214, t_cl = 5.6928125, cl_max = 0.47748781595, dp8 = -0.11154138872)

# D/h = n cells across the cylinder's diameter, on the channel's 2.2 × 0.41.
cells(n) = (22n, round(Int, 4.1n))

# The drag and lift coefficients 2F/(Ū² D) of the force F of the fluid on the cylinder, D = 0.1
# and Ū = 2U/3 the inflow's mean velocity at its peak (0.2 in case 1, 1 in cases 2 and 3).
function coefficients(st, pb)
    F = body_force(st, pb)
    c = 2 / ((2 * pb.U / 3)^2 * 0.1)
    return (cd = c * F.x, cl = c * F.y)
end

# The cells the fluid's pressure is in, which the flood fill from the corner cell reaches without
# crossing a forcing point, as a matrix of P's shape: around the benchmark's cylinder, centred on a
# grid node, the forcing points close a fence, and the cells inside it hold the body's pressure.
function fluid_cells(st)
    g, B = st.grid, st.B
    fu, fv = Set(B.pts[1:B.nu]), Set(B.pts[B.nu+1:end])
    ext = falses(g.Nx, g.Ny)
    stack = [CartesianIndex(1, 1)]
    ext[1, 1] = true
    while !isempty(stack)
        c = pop!(stack)
        i, j = c[1], c[2]
        # U[i+1, j+1] is the face between cells (i, j) and (i+1, j), V[i+1, j+1] between (i, j) and (i, j+1)
        for (p, q, face, set) in ((i + 1, j, CartesianIndex(i + 1, j + 1), fu), (i - 1, j, CartesianIndex(i, j + 1), fu),
                                  (i, j + 1, CartesianIndex(i + 1, j + 1), fv), (i, j - 1, CartesianIndex(i + 1, j), fv))
            (1 <= p <= g.Nx && 1 <= q <= g.Ny) || continue
            (ext[p, q] || face in set) && continue
            ext[p, q] = true
            push!(stack, CartesianIndex(p, q))
        end
    end
    return ext
end

# The pressure at the point (xs, ys) of the surface on the grid line y = ys, extrapolated along it
# by the parabola through the three nearest fluid cells on the side dir (-1 ahead, +1 behind), each
# the mean of the two rows of cells on either side of the line.
function surface_pressure(st, fluid, xs, ys, dir)
    g = st.grid
    j = round(Int, ys / g.dy)
    abs(j * g.dy - ys) < 1e-9 * g.dy || throw(ArgumentError("y = $ys is not a grid line"))
    x, p = Float64[], Float64[]
    i = dir < 0 ? floor(Int, xs / g.dx + 0.5) : ceil(Int, xs / g.dx + 0.5)
    while length(x) < 3 && 1 <= i <= g.Nx
        if fluid[i, j] && fluid[i, j+1]
            push!(x, (i - 0.5) * g.dx)
            push!(p, (st.P[i, j] + st.P[i, j+1]) / 2)
        end
        i += dir
    end
    length(x) == 3 || error("fewer than three fluid cells on the line y = $ys")
    return sum(p[k] * prod((xs - x[m]) / (x[k] - x[m]) for m in 1:3 if m != k) for k in 1:3)
end

# The benchmark's pressure difference between the cylinder's front and back, p(0.15, 0.2) - p(0.25, 0.2).
pressure_difference(st, fluid) = surface_pressure(st, fluid, 0.15, 0.2, -1) - surface_pressure(st, fluid, 0.25, 0.2, 1)

# The extremum of the samples f at the uniformly spaced times t around the index k: the vertex of
# the parabola through the three samples k - 1, k and k + 1, or the sample itself at either end.
function vertex(t, f, k)
    (k == firstindex(f) || k == lastindex(f)) && return (t = t[k], f = f[k])
    a, b, c = f[k-1], f[k], f[k+1]
    s = a - 2b + c
    iszero(s) && return (t = t[k], f = b)
    δ = (a - c) / (2s)
    return (t = t[k] + δ * (t[k+1] - t[k]), f = b - (a - c) * δ / 4)
end

# The last whole cycle of the periodic flow in the series (t, cd, cl): from one minimum of C_L to
# the next, as the benchmark takes it, the minima and the extremes within the cycle the vertices of
# the parabolas through the samples around them. The Strouhal number D f/Ū, Ū = 1.
function last_cycle(t, cd, cl)
    mins = [k for k in 2:length(cl)-1 if cl[k] < cl[k-1] && cl[k] <= cl[k+1]]
    length(mins) >= 2 || error("fewer than two minima of C_L in the series")
    k0, k1 = mins[end-1], mins[end]
    t0, t1 = vertex(t, cl, k0).t, vertex(t, cl, k1).t
    ext(f, pick) = vertex(t, f, k0 - 1 + pick(view(f, k0:k1))[2]).f
    return (; t0, t1, St = 0.1 / (t1 - t0), cd_max = ext(cd, findmax), cd_min = ext(cd, findmin),
            cl_max = ext(cl, findmax), cl_min = ext(cl, findmin))
end

# Case 3's maxima of C_D and C_L over the run and when they occur.
function maxima(t, cd, cl)
    d, l = vertex(t, cd, argmax(cd)), vertex(t, cl, argmax(cl))
    return (; t_cd = d.t, cd_max = d.f, t_cl = l.t, cl_max = l.f)
end

# Case `case` on D/h = n cells by RK3-CN at its default step: case 1 to its steady state, with
# C_D, C_L and Δp; cases 2 and 3 to tend, with their series, recorded every step from tfrom on.
# Case 2's cycles have settled by t = 12 (on D/h = 40 their extremes change by less than 1e-4 after
# t = 8).
function run_cylinder(case, n; tend = case == 3 ? 8.0 : 12.0, tfrom = 0.0, tol = 1e-8)
    pb = CylinderInChannel(; case)
    d = MAC2(cells(n)...)
    if case == 1
        s = simulate(pb, d, RK3CN(); tol)
        return (; s, coefficients(s.state, pb)..., dp = pressure_difference(s.state, fluid_cells(s.state)))
    end
    t, cd, cl, dp = Float64[], Float64[], Float64[], Float64[]
    fluid = Ref{BitMatrix}()
    function record(st, τ, it)
        τ >= tfrom - 1e-12 || return nothing
        isassigned(fluid) || (fluid[] = fluid_cells(st))
        c = coefficients(st, pb)
        push!(t, τ); push!(cd, c.cd); push!(cl, c.cl); push!(dp, pressure_difference(st, fluid[]))
        return nothing
    end
    s = simulate(pb, d, RK3CN(); tend, callback = record)
    return (; s, series = (; t, cd, cl, dp))
end
