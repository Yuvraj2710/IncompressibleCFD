# Shared by this example's script and its CI check. The 8:1 cavity of Christon, Gresho & Sutton
# (2002): DifferentiallyHeatedCavity with H = 8 at Ra = 3.4 × 10⁵ (based on the width) and
# Pr = 0.71, in their free-fall units. It starts at rest at θ = 0 and settles, after a long
# transient, into a periodic oscillation.
include(joinpath(@__DIR__, "..", "common.jl"))
include(joinpath(@__DIR__, "..", "dgsem.jl"))

const RA, PR, H = 3.4e5, 0.71, 8.0

tall_cavity() = DifferentiallyHeatedCavity(Ra = RA, Pr = PR, H = H)

# The points where they record time histories (their Table I).
const POINTS = ((0.1810, 7.3700), (0.8190, 0.6300), (0.1810, 0.6300), (0.8190, 7.3700), (0.1810, 4.0000))

# ψ (zero on the walls, u = ∂ψ/∂y) at the vertex (i, j), integrated up its column of faces.
function ψ_vertex(U, dy, i, j)
    s = 0.0
    for k in 2:j
        s += U[i, k] * dy
    end
    return s
end

# ω = ∂v/∂x − ∂u/∂y at the vertex (i, j), as common.jl's vorticity has it.
ω_vertex(U, V, dx, dy, i, j) = (V[i+1, j] - V[i, j]) / dx - (U[i, j+1] - U[i, j]) / dy

# A field given at the vertices, by bilinear interpolation from the four around (x, y).
function at_vertices(f, dx, dy, x, y)
    a, b = x / dx + 1, y / dy + 1
    i, j = floor(Int, a), floor(Int, b)
    s, t = a - i, b - j
    return (1 - s) * (1 - t) * f(i, j) + s * (1 - t) * f(i + 1, j) + (1 - s) * t * f(i, j + 1) + s * t * f(i + 1, j + 1)
end

# What they ask for at each instant, in their notation: u, v, θ, ψ and ω at point 1; the skewness
# ε₁₂ = θ₁ + θ₂, zero while the flow keeps its centro-symmetry; the pressure difference
# ΔP₁₄ = P₁ − P₄; the hot wall's Nusselt number (1/H) ∫ |∂θ/∂x| dy; and the global metrics
# û = √(∫ u·u dA / 2A) and ω̂ = √(∫ ω² dA / 2A), here by the midpoint rule on the faces and the
# trapezoidal rule on the vertices.
function probe(st::Fields)
    g = st.grid
    dx, dy, U, V, θ, P = g.dx, g.dy, st.U, st.V, st.C.T, st.P
    at(f, kind, (x, y)) = bilinear(f, dx, dy, x, y; origin(kind, dx, dy)...)
    x1, y1 = POINTS[1]
    uu = 0.0
    for j in 2:g.Ny+1, i in 1:g.Nx+1
        uu += U[i, j]^2
    end
    for j in 1:g.Ny+1, i in 2:g.Nx+1
        uu += V[i, j]^2
    end
    ww = 0.0
    for j in 1:g.Ny+1, i in 1:g.Nx+1
        w = (i == 1 || i == g.Nx + 1 ? 0.5 : 1.0) * (j == 1 || j == g.Ny + 1 ? 0.5 : 1.0)
        ww += w * ω_vertex(U, V, dx, dy, i, j)^2
    end
    A = g.Nx * dx * g.Ny * dy
    return (u1 = at(U, :U, POINTS[1]), v1 = at(V, :V, POINTS[1]), θ1 = at(θ, :C, POINTS[1]),
            ψ1 = at_vertices((i, j) -> ψ_vertex(U, dy, i, j), dx, dy, x1, y1),
            ω1 = at_vertices((i, j) -> ω_vertex(U, V, dx, dy, i, j), dx, dy, x1, y1),
            ε12 = at(θ, :C, POINTS[1]) + at(θ, :C, POINTS[2]),
            ΔP14 = at(P, :P, POINTS[1]) - at(P, :P, POINTS[4]),
            nu = sum(abs, wall_gradient(st, :T, :west)) * dy / (g.Ny * dy),
            û = sqrt(uu * dx * dy / (2A)), ω̂ = sqrt(ww * dx * dy / (2A)))
end

# The same on the DGSEM, from its polynomials (../dgsem.jl): the values at the points, ψ₁ and ω₁
# exactly, the pressure of degree p − 1 at points 1 and 4, Nu by the quadrature along the wall,
# and û and ω̂ by the mesh's, ω at the nodes from each element's polynomials. The weights depend only
# on the mesh, so they are computed once for it.
const DG_PROBES = IdDict{Any, Any}()
probe(st::ICFD.DGState) = get!(() -> dg_probe(st.mesh), DG_PROBES, st.mesh)(st)
function dg_probe(m)
    (x1, y1), (x2, y2), (x4, y4) = POINTS[1], POINTS[2], POINTS[4]
    a1, b1, a2, b2 = ICFD.line_weights(m.x, x1), ICFD.line_weights(m.y, y1), ICFD.line_weights(m.x, x2), ICFD.line_weights(m.y, y2)
    ∫b1, ∂a1, ∂b1 = dg_weights(m.y, y1, -1), dg_weights(m.x, x1, 1), dg_weights(m.y, y1, 1)
    p1, q1, p4, q4 = pressure_weights(m.x, x1), pressure_weights(m.y, y1), pressure_weights(m.x, x4), pressure_weights(m.y, y4)
    Dx, Dy, W, A = derivative_matrix(m.x), derivative_matrix(m.y), m.x.ω * m.y.ω', m.x.L * m.y.L
    return function (st)
        U, V, θ, P = st.U, st.V, st.C.T, st.P
        θ1 = dot(a1, θ, b1)
        uu = sum(W .* (U .^ 2 .+ V .^ 2))
        ww = sum(W .* (Dx * V .- U * Dy') .^ 2)
        return (u1 = dot(a1, U, b1), v1 = dot(a1, V, b1), θ1, ψ1 = dot(a1, U, ∫b1), ω1 = dot(∂a1, V, b1) - dot(a1, U, ∂b1),
                ε12 = θ1 + dot(a2, θ, b2), ΔP14 = dot(p1, P, q1) - dot(p4, P, q4),
                nu = side_integral(m.y, abs.(wall_gradient(st, :T, :west))) / m.y.L, û = sqrt(uu / (2A)), ω̂ = sqrt(ww / (2A)))
    end
end

# The run from rest to tend on Nx × 8Nx cells, or with the discretization d, probed after every
# step: the times and, for each quantity, its history.
history(Nx::Integer; tend = 2000.0) = history(MAC2(Nx, 8Nx); tend)
function history(d; tend = 2000.0)
    ts = Float64[]
    rec = Dict{Symbol, Vector{Float64}}()
    record(st, t, _) = begin
        push!(ts, t)
        for (k, v) in pairs(probe(st))
            push!(get!(rec, k, Float64[]), v)
        end
    end
    s = simulate(tall_cavity(), d, RK3CN(); tend, callback = record)
    return (; t = ts, rec..., final = s)
end

# The period of an oscillating history over the samples k: the mean spacing of the times at which
# it rises through its mean (interpolated between samples), the mean over those whole periods, and
# the peak-to-valley amplitude (max − min) over them.
function oscillation(t, f, k)
    m0 = sum(f[k]) / length(k)
    ups = Float64[]
    for n in k[1:end-1]
        f[n] < m0 <= f[n+1] && push!(ups, t[n] + (m0 - f[n]) / (f[n+1] - f[n]) * (t[n+1] - t[n]))
    end
    length(ups) >= 2 || return (period = NaN, mean = m0, amplitude = maximum(f[k]) - minimum(f[k]), periods = 0)
    whole = findall(n -> ups[1] <= t[n] <= ups[end], k)
    w = k[whole]
    # the trapezoidal mean over the whole periods between the first and last upward crossings
    integral = sum((f[n] + f[n+1]) / 2 * (t[n+1] - t[n]) for n in w[1:end-1])
    return (period = (ups[end] - ups[1]) / (length(ups) - 1), mean = integral / (t[w[end]] - t[w[1]]),
            amplitude = maximum(f[w]) - minimum(f[w]), periods = length(ups) - 1)
end

# Whether the oscillation over the samples k grows or decays: its peak-to-valley amplitude in each
# period (between successive upward crossings of the mean), and the least-squares slope of the
# amplitude's logarithm against time, the growth rate (negative if it decays).
function growth(t, f, k)
    m0 = sum(f[k]) / length(k)
    ups = [n for n in k[1:end-1] if f[n] < m0 <= f[n+1]]
    length(ups) >= 3 || return (rate = NaN, times = Float64[], amplitudes = Float64[])
    times = [(t[a] + t[b]) / 2 for (a, b) in zip(ups[1:end-1], ups[2:end])]
    amps = [maximum(f[a:b]) - minimum(f[a:b]) for (a, b) in zip(ups[1:end-1], ups[2:end])]
    tm, lm = sum(times) / length(times), sum(log, amps) / length(amps)
    return (rate = sum((times .- tm) .* (log.(amps) .- lm)) / sum(abs2, times .- tm), times, amplitudes = amps)
end

# Xin & Le Quéré's Chebyshev solution, which Christon, Gresho & Sutton (2002), Int. J. Numer.
# Methods Fluids 40, 953–980, take as the truth (their Table III, No. 31): the means, the
# peak-to-valley amplitudes, and the period of θ₁.
const XIN_LE_QUERE = (u1 = (0.056356, 0.054828), θ1 = (0.265480, 0.042740), nu = (4.57946, 0.007100),
                      ΔP14 = (0.001850, 0.020380), period = 3.41150)

# Their Table IV, the workshop's mean over the contributions that report each (Xin & Le Quéré's does
# not): ψ₁, ω₁, û and ω̂, mean and peak-to-valley amplitude.
const WORKSHOP = (ψ1 = (-7.249e-2, 7.864e-3), ω1 = (-2.2845, 1.2325), û = (0.2397, 4.093e-5), ω̂ = (2.9998, 3.488e-3))
