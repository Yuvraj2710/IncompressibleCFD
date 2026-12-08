# Shared by this example's scripts and its CI check. Every function takes a solution's face
# velocities U and V (MAC2's arrays, ghost cells included) and the spacings, so it serves a run's
# result and a saved state alike.
include(joinpath(@__DIR__, "..", "common.jl"))

const DATA = joinpath(@__DIR__, "data")

# The solver's channel is [0, L] × [0, 1] and Gartling's [0, L] × [−1/2, 1/2]. The reference values
# and every result here are in Gartling's coordinates: y is the solver's minus 1/2.
const YSHIFT = 0.5

# A reference profile from data/, as (y, u, v).
reference(name) = Tuple(read_columns(joinpath(DATA, name)))

# h ∂u/∂n on the lower (:south) or upper (:north) wall at each column of faces, with n pointing into
# the flow, from the two rows of faces next to the wall. The parabola u = a n + b n² through u₁ at
# n = h/2 and u₂ at 3h/2 gives a h = (9u₁ − u₂)/3, second order where the ghost cell's 2u₁ is only
# first. Its sign is the direction of the flow along the wall: positive downstream.
function wall_flow(U, wall)
    Ny = size(U, 2) - 2
    j1, j2 = wall === :south ? (2, 3) : wall === :north ? (Ny + 1, Ny) :
             throw(ArgumentError("wall must be :south or :north; got $wall"))
    return [(9U[i, j1] - U[i, j2]) / 3 for i in axes(U, 1)]
end

# Where the flow along a wall reverses, by linear interpolation of wall_flow between the columns of
# faces at x = (i − 1) dx: a separation where it turns upstream, a reattachment where it turns back
# downstream. The column at x = 0, where the lower wall meets the step's face, is left out.
function wall_zeros(U, dx, wall)
    f = wall_flow(U, wall)
    zs = NamedTuple{(:x, :kind), Tuple{Float64, Symbol}}[]
    for i in 2:length(f)-1
        a, b = f[i], f[i+1]
        (a > 0) == (b > 0) && continue
        push!(zs, (x = (i - 1 + a / (a - b)) * dx, kind = a > b ? :separation : :reattachment))
    end
    return zs
end

# The first zero of a kind beyond x = after, or NaN if there is none.
function first_zero(zs, kind; after = -Inf)
    for z in zs
        z.kind === kind && z.x > after && return z.x
    end
    return NaN
end

# The lower eddy's reattachment x₁, and the separation x₂ and reattachment x₃ of the eddy on the
# upper wall. A corner eddy at the foot of the step, which ends in a separation of the lower wall's
# reversed flow a few hundredths from it, is not counted.
function eddy_lengths(U, dx)
    lower, upper = wall_zeros(U, dx, :south), wall_zeros(U, dx, :north)
    x2 = first_zero(upper, :separation)
    return (x1 = first_zero(lower, :reattachment), x2 = x2, x3 = first_zero(upper, :reattachment; after = x2))
end

# The stream function at the vertices: ψ[i, j] at x = (i − 1) dx and y = (j − 1) dy, zero on the
# lower wall, integrated up each column of faces. The cells conserve mass to rounding, so integrating
# along the rows instead would agree, and ψ on the upper wall is the flux.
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

# The flux through each column of faces, at x = (i − 1) dx. Mass is conserved if each equals the
# inflow's, the midpoint sum of its parabola: 1/2 + dy².
flux(U, dy) = [sum(@view U[i, 2:end-1]) * dy for i in axes(U, 1)]

# Bilinear interpolation of values at the vertices.
function bilinear(f, dx, dy, x, y)
    a, b = x / dx + 1, y / dy + 1
    i, j = clamp(floor(Int, a), 1, size(f, 1) - 1), clamp(floor(Int, b), 1, size(f, 2) - 1)
    s, t = a - i, b - j
    return (1 - s) * (1 - t) * f[i, j] + s * (1 - t) * f[i+1, j] + (1 - s) * t * f[i, j+1] + s * t * f[i+1, j+1]
end

# An eddy's centre (pick = argmin for the lower eddy, argmax for the upper): the stationary point of
# the quadratic through the extreme vertex of ψ and its eight neighbours, so it is not snapped to
# the grid; ψ there, and ω by bilinear interpolation. NaNs if the extreme vertex is on a side.
function eddy_centre(ψ, ω, dx, dy, pick)
    i, j = Tuple(pick(ψ))
    (1 < i < size(ψ, 1) && 1 < j < size(ψ, 2)) || return (ψ = NaN, x = NaN, y = NaN, ω = NaN)
    p(a, b) = ψ[i+a, j+b]
    gx, gy = (p(1, 0) - p(-1, 0)) / 2, (p(0, 1) - p(0, -1)) / 2          # per grid spacing
    hxx, hyy = p(1, 0) - 2p(0, 0) + p(-1, 0), p(0, 1) - 2p(0, 0) + p(0, -1)
    hxy = (p(1, 1) - p(1, -1) - p(-1, 1) + p(-1, -1)) / 4
    d = hxx * hyy - hxy^2
    sx, sy = -(hyy * gx - hxy * gy) / d, -(hxx * gy - hxy * gx) / d     # the offset, in spacings
    x, y = (i - 1 + sx) * dx, (j - 1 + sy) * dy
    return (ψ = p(0, 0) + (gx * sx + gy * sy) / 2, x = x, y = y - YSHIFT, ω = bilinear(ω, dx, dy, x, y))
end

# What the tables report: the eddies' lengths, and their centres with ψ and ω there.
function analyse(U, V, dx, dy)
    ψ, ω = streamfunction(U, dy), vorticity(U, V, dx, dy)
    return (; eddy_lengths(U, dx)..., lower = eddy_centre(ψ, ω, dx, dy, argmin), upper = eddy_centre(ψ, ω, dx, dy, argmax))
end
analyse(s) = analyse(s.state.U, s.state.V, s.state.grid.dx, s.state.grid.dy)

# u and v across the channel at x = x0, a multiple of dx: u on the column of faces there, v the mean
# of the columns of faces either side, with the walls' zeros.
function profile(U, V, dx, dy, x0)
    i = round(Int, x0 / dx) + 1
    abs((i - 1) * dx - x0) <= 1e-9 * dx || throw(ArgumentError("x0 = $x0 is not a multiple of dx = $dx"))
    Ny = size(U, 2) - 2
    return (yu = [0.0; ((1:Ny) .- 0.5) .* dy; 1.0] .- YSHIFT, u = [0.0; U[i, 2:Ny+1]; 0.0],
            yv = (0:Ny) .* dy .- YSHIFT, v = (V[i, :] .+ V[i+1, :]) ./ 2)
end
profile(s, x0) = profile(s.state.U, s.state.V, s.state.grid.dx, s.state.grid.dy, x0)

# The observed order of three values on grids each refined by 2 (coarse to fine), or NaN if they do
# not converge monotonically, and the finest extrapolated to zero spacing at second order.
function richardson(f1, f2, f3)
    r = (f2 - f1) / (f3 - f2)
    return (order = r > 0 ? log2(r) : NaN, extrapolated = f3 + (f3 - f2) / 3)
end

# Steady flow at Re = 800 with the outflow at x = 30, in Gartling's coordinates. ψ is zero on the
# lower wall and 1/2 on the upper, and ω = ∂v/∂x − ∂u/∂y. All four are quoted in Erturk (2008),
# Tables 8 and 9, which give lengths in step heights (1/2 here); NaN where one gives no value.
#   Gartling (1990), Int. J. Numer. Methods Fluids 11, 953–967.
#   Gresho et al. (1993), Int. J. Numer. Methods Fluids 17, 501–541.
#   Keskar & Lyn (1999), Int. J. Numer. Methods Fluids 29, 411–427.
#   Grigoriev & Dargush (1999), Int. J. Numer. Methods Eng. 46, 1127–1158.
const GARTLING = (x1 = 6.10, x2 = 4.85, x3 = 10.48,
                  lower = (ψ = -0.0342, x = 3.35, y = -0.20, ω = -2.283),
                  upper = (ψ = 0.5064, x = 7.40, y = 0.30, ω = 1.322))
const GRESHO = (x1 = 6.10, x2 = 4.86, x3 = 10.49,
                lower = (ψ = -0.0342, x = NaN, y = NaN, ω = NaN),
                upper = (ψ = 0.5065, x = NaN, y = NaN, ω = NaN))
const KESKAR_LYN = (x1 = 6.095, x2 = 4.855, x3 = 10.48,
                    lower = (ψ = -0.03419, x = NaN, y = NaN, ω = -2.2822),
                    upper = (ψ = 0.50639, x = NaN, y = NaN, ω = 1.3212))
const GRIGORIEV_DARGUSH = (x1 = 6.09, x2 = 4.85, x3 = 10.47,
                           lower = (ψ = -0.03437, x = 3.41, y = -0.206, ω = NaN),
                           upper = (ψ = 0.50653, x = 7.44, y = 0.315, ω = NaN))
const REFERENCES = (("Gartling (1990)", GARTLING), ("Gresho et al. (1993)", GRESHO),
                    ("Keskar & Lyn (1999)", KESKAR_LYN), ("Grigoriev & Dargush (1999)", GRIGORIEV_DARGUSH))

# Erturk (2008), Comput. Fluids 37, 633–655, with a channel 10 long ahead of the step (20 step
# heights) and the outflow at x = 150: the inflow reaches the step no longer a parabola, and the
# eddies are about 3% shorter than in Gartling's configuration (Table 8).
const ERTURK = (x1 = 5.917, x2 = 4.738, x3 = 10.2765,
                lower = (ψ = -0.03374, x = 3.34, y = -0.21, ω = -2.2621),
                upper = (ψ = 0.50651, x = 7.30, y = 0.32, ω = 1.0919))
