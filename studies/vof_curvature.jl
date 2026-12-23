using IncompressibleCFD, Printf, Random
const ICFD = IncompressibleCFD

# The height-function curvature of mac/volume_of_fluid.jl on circles of radius 2 to 40 cells, each
# at 100 random centres within a cell, the volume fractions from initial_fractions!: the largest
# error |κR - 1| (κ and R in cells) over every cell that the circle crosses, and how many cells
# each path of the algorithm takes. MAC2's columns of interface positions widen from three to five
# when the three give fewer than three independent positions; `widen = false` repeats Popinet's
# (2009) three, for which more cells fall back on the segments' midpoints, or on κ = 0.
function circle_curvature(; radii = (2, 3, 4, 5, 6, 8, 10, 20, 40), samples = 100, widen = true)
    bcs = (south = Neumann(), east = Neumann(), north = Neumann(), west = Neumann())
    rng = MersenneTwister(7)
    println("\ncurvature of circles, ", widen ? "columns widening to five" : "Popinet's three columns",
            ": largest |κR - 1| by path, and the cells taking it")
    for Rc in radii
        N = 2 * ceil(Int, Rc + 6)
        h = 1 / N
        g = ICFD.Grid(N, N)
        C = zeros(N + 2, N + 2)
        A = ICFD.VOFArrays(g)
        err = Dict(p => 0.0 for p in (:heights, :fit, :midpoints, :zero))
        cells = Dict(p => 0 for p in keys(err))
        for _ in 1:samples
            x0, y0 = 0.5 + h * rand(rng), 0.5 + h * rand(rng)
            ICFD.initial_fractions!(C, g, ICFD.Disk(x0, y0, Rc * h))
            ICFD.vof_ghosts!(C, g, bcs)
            ICFD.reconstruct!(A, C, g)
            for j in 2:N+1, i in 2:N+1
                0 < C[i, j] < 1 || continue
                κ, path = widen ? (ICFD.cell_curvature!(A, C, g, false, false, i, j), nothing) :
                                  three_columns(A, C, g, i, j)
                path === nothing && (path = curvature_path(A, C, g, i, j))
                err[path] = max(err[path], abs(κ * Rc - 1))
                cells[path] += 1
            end
        end
        @printf("R = %2d cells:", Rc)
        for p in (:heights, :fit, :midpoints, :zero)
            @printf("  %s %5d (%.3g)", p, cells[p], err[p])
        end
        println()
    end
end

# The directions of the heights, nearest the normal first, and the side of fluid 2 along each.
function directions(A, i, j)
    m1, m2 = A.m1[i, j], A.m2[i, j]
    ds = abs(m1) > abs(m2) ? (1, 2) : (2, 1)
    return (ds, map(d -> (d == 1 ? m1 : m2) >= 0 ? 1 : -1, ds))
end

# Which path MAC2's cell_curvature! takes in cell (i, j).
function curvature_path(A, C, g, i, j)
    ds, σs = directions(A, i, j)
    any(((d, σ),) -> !isnan(ICFD.height_curvature(C, g, false, false, i, j, d, σ)), zip(ds, σs)) && return :heights
    n = 0
    for r in 1:2
        n = 0
        for (d, σ) in zip(ds, σs)
            n = ICFD.column_positions!(A, C, g, false, false, i, j, d, σ, n, r)
        end
        ICFD.independent_positions(A, n) >= 3 && return :fit
    end
    n = ICFD.segment_midpoints!(A, C, g, false, false, i, j)
    return ICFD.independent_positions(A, n) >= 3 ? :midpoints : :zero
end

# Popinet's Algorithm 7 with the positions from the three columns only; returns (κ, path).
function three_columns(A, C, g, i, j)
    ds, σs = directions(A, i, j)
    for (d, σ) in zip(ds, σs)
        κ = ICFD.height_curvature(C, g, false, false, i, j, d, σ)
        isnan(κ) || return (κ, :heights)
    end
    n = 0
    for (d, σ) in zip(ds, σs)
        n = ICFD.column_positions!(A, C, g, false, false, i, j, d, σ, n, 1)
    end
    path = :fit
    if ICFD.independent_positions(A, n) < 3
        n, path = ICFD.segment_midpoints!(A, C, g, false, false, i, j), :midpoints
        ICFD.independent_positions(A, n) < 3 && return (0.0, :zero)
    end
    (x1, y1), (x2, y2) = ICFD.plic_segment(A.m1[i, j], A.m2[i, j], A.α[i, j])
    κ = ICFD.parabola_curvature(A, n, A.m1[i, j], A.m2[i, j], ((x1 + x2) / 2 - 0.5, (y1 + y2) / 2 - 0.5))
    return (isnan(κ) ? 0.0 : κ, path)
end

circle_curvature(widen = false)
circle_curvature()
