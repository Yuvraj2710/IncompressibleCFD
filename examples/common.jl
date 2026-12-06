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
