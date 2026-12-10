# Helpers shared by the examples' scripts and their CI checks (test.jl). Plain Julia with no
# dependencies, so the checks can use them from the test environment.

# The numeric columns of a reference-data file. A line holding a comma is split at its commas,
# any other at whitespace. Lines starting with # or % are comments, and lines before the data in
# which no field is a number are headers; any other line that is not all numbers is an error, so a
# malformed row (a decimal comma, a typographic minus sign) cannot be dropped silently.
function read_columns(path)
    rows = Vector{Float64}[]
    for (n, line) in enumerate(eachline(path))
        s = strip(n == 1 ? lstrip(line, '﻿') : line)          # a byte-order mark
        (isempty(s) || startswith(s, '#') || startswith(s, '%')) && continue
        fields = occursin(',', s) ? strip.(split(s, ','; keepempty = false)) : split(s)
        vals = tryparse.(Float64, fields)
        all(isnothing, vals) && isempty(rows) && continue           # a header
        any(isnothing, vals) && error("$path, line $n: not a row of numbers: $line")
        push!(rows, Float64.(vals))
    end
    isempty(rows) && error("$path: no numeric data")
    all(length(r) == length(rows[1]) for r in rows) || error("$path: rows of different lengths")
    return [getindex.(rows, j) for j in eachindex(rows[1])]
end

# Linear interpolation of samples ys at ascending xs.
function interp1(xs, ys, x)
    k = clamp(searchsortedlast(xs, x), 1, length(xs) - 1)
    t = (x - xs[k]) / (xs[k+1] - xs[k])
    return (1 - t) * ys[k] + t * ys[k+1]
end

# Cubic interpolation through the four samples nearest x. Use it for fourth-order solutions:
# linear interpolation has an O(h²) error of its own, which would hide theirs.
function interp3(xs, ys, x)
    k = clamp(searchsortedlast(xs, x) - 1, 1, length(xs) - 3)
    s = 0.0
    for i in k:k+3
        l = 1.0
        for j in k:k+3
            j == i || (l *= (x - xs[j]) / (xs[i] - xs[j]))
        end
        s += l * ys[i]
    end
    return s
end

# Bilinear interpolation of f[i, j] given at (x0 + (i − 1) dx, y0 + (j − 1) dy): the vertices
# with the default origin, and MAC2's other arrays (ghost cells included) with theirs, which
# `origin` gives.
function bilinear(f, dx, dy, x, y; x0 = 0.0, y0 = 0.0)
    a, b = (x - x0) / dx + 1, (y - y0) / dy + 1
    i, j = clamp(floor(Int, a), 1, size(f, 1) - 1), clamp(floor(Int, b), 1, size(f, 2) - 1)
    s, t = a - i, b - j
    return (1 - s) * (1 - t) * f[i, j] + s * (1 - t) * f[i+1, j] + (1 - s) * t * f[i, j+1] + s * t * f[i+1, j+1]
end

# Where the first entry of each of MAC2's arrays sits, as keywords for bilinear: U and V (the face
# velocities), C (a scalar's cells) and P, all with the spacings dx, dy.
origin(kind::Symbol, dx, dy) = kind === :U ? (x0 = 0.0, y0 = -dy / 2) : kind === :V ? (x0 = -dx / 2, y0 = 0.0) :
                              kind === :C ? (x0 = -dx / 2, y0 = -dy / 2) : kind === :P ? (x0 = dx / 2, y0 = dy / 2) :
                              throw(ArgumentError("kind must be :U, :V, :C or :P; got :$kind"))

# Extremum of a uniformly sampled profile, at the vertex of the parabola through the extreme
# sample and its two neighbours, so the location is not snapped to the grid. An extreme sample at
# either end has no neighbour beyond it to bracket the extremum, so it is returned as it is.
function extremum(xs, fs, pick)
    k = pick(fs)
    (k == 1 || k == length(fs)) && return (fs[k], xs[k])
    a, b, c = fs[k-1], fs[k], fs[k+1]            # not f0/f1/f2: Julia reads `2f1` as 20f0
    d = a - 2b + c
    s = iszero(d) ? 0.0 : (a - c) / (2d)         # vertex offset in grid spacings
    return (b - (a - c) * s / 4, xs[k] + s * (xs[k+1] - xs[k]))
end

# Extremum (pick = argmin or argmax) of f[i, j] given at the vertices (i − 1) dx, (j − 1) dy: the
# stationary point of the quadratic through the extreme vertex and its eight neighbours, so it is
# not snapped to the grid. NaNs if the extreme vertex is on a side.
function extremum2(f, dx, dy, pick)
    i, j = Tuple(pick(f))
    (1 < i < size(f, 1) && 1 < j < size(f, 2)) || return (value = NaN, x = NaN, y = NaN)
    p(a, b) = f[i+a, j+b]
    gx, gy = (p(1, 0) - p(-1, 0)) / 2, (p(0, 1) - p(0, -1)) / 2          # per grid spacing
    hxx, hyy = p(1, 0) - 2p(0, 0) + p(-1, 0), p(0, 1) - 2p(0, 0) + p(0, -1)
    hxy = (p(1, 1) - p(1, -1) - p(-1, 1) + p(-1, -1)) / 4
    d = hxx * hyy - hxy^2
    sx, sy = -(hyy * gx - hxy * gy) / d, -(hxx * gy - hxy * gx) / d     # the offset, in spacings
    return (value = p(0, 0) + (gx * sx + gy * sy) / 2, x = (i - 1 + sx) * dx, y = (j - 1 + sy) * dy)
end

# The stream function at the vertices: ψ[i, j] at x = (i − 1) dx and y = (j − 1) dy, zero on the
# lower side, integrated up each column of faces (u = ∂ψ/∂y). The cells conserve mass to rounding,
# so integrating along the rows instead would agree.
function streamfunction(U, dy)
    Nx1, Ny = size(U, 1), size(U, 2) - 2
    ψ = zeros(Nx1, Ny + 1)
    for i in 1:Nx1, j in 1:Ny
        ψ[i, j+1] = ψ[i, j] + U[i, j+1] * dy
    end
    return ψ
end

# The vorticity ∂v/∂x − ∂u/∂y at the vertices, from the faces either side (the ghost values on the
# sides, first order there).
vorticity(U, V, dx, dy) = [(V[i+1, j] - V[i, j]) / dx - (U[i, j+1] - U[i, j]) / dy for i in axes(U, 1), j in axes(V, 2)]

# The observed order of three values on grids each refined by 2 (coarse to fine), or NaN if they do
# not converge monotonically (or the two finest are equal), and the finest extrapolated to zero
# spacing at second order.
function richardson(f1, f2, f3)
    r = (f2 - f1) / (f3 - f2)
    return (order = r > 0 && isfinite(r) ? log2(r) : NaN, extrapolated = f3 + (f3 - f2) / 3)
end
