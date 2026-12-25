# Staggered (MAC) layout on the rectangle [0, Lx] x [0, Ly] with Nx x Ny cells, uniform or stretched
# along each direction (an axis, below), and one ghost layer on U and V:
#   U[i, j] : u on face i along x, at the centre of cell j along y     (U is (Nx+1) x (Ny+2))
#   V[i, j] : v at the centre of cell i along x, on face j along y     (V is (Nx+2) x (Ny+1))
#   P[i, j] : p at the centre of cell (i+1, j+1)                       (P is Nx x Ny)
# Along a direction of N cells, faces 1 … N+1 run from 0 to L, and cells 1 … N+2 count a ghost beyond
# either side: face i lies between cells i and i+1. On a uniform direction the cells are Δ = L/N wide,
# face i at (i-1)Δ and the centre of cell i at (i-3/2)Δ.
#
# The kernels take each control volume's own widths from the axes (width and gap, below): a cell's
# width, and the distance between the centres either side of a face, which is the width of the
# control volume of a velocity on that face. The kernels that combine x- and y-differences
# (convection, the divergence, the viscous stresses) divide by the width along x and weight the
# y-differences by r = Δx/Δy; the gradient divides each difference by its own spacing. On a uniform
# grid every width is Δx or Δy, which keeps the order of the operations of the square-grid code: on
# square cells r = 1.0 and Δy = Δx, which changes no bit, so square grids reproduce the earlier
# results exactly. The Laplacians alone take another form on a stretched grid (diffusion.jl,
# scalar_transport.jl).
#
# Each side ends the grid in one of three ways, given by the boundary condition there (grid_ends,
# boundary.jl): Closed, the face on the side carries a known normal velocity (a wall, an inflow);
# Open, that face is an unknown too (an outflow); Wrapped, on two opposite sides, the grid
# continues on the other side (periodic), and face N+1 is the unknown, face 1 a copy of it. Which
# faces are unknowns, and where a stencil finds the values beyond the arrays, follow from the ends
# alone (unknown_faces, face_index, cell_index in boundary.jl).
abstract type GridEnd end
struct Closed <: GridEnd end
struct Open <: GridEnd end
struct Wrapped <: GridEnd end

const CLOSED = (west = Closed(), east = Closed(), south = Closed(), north = Closed())
# The ends of a grid, named once: written out in a method, the type is built at every call.
const GridEnds = NamedTuple{(:west, :east, :south, :north), <:NTuple{4, GridEnd}}

# How the cells of a direction are spaced: the faces 1 … N+1 of its N cells lie at L s((i-1)/N) for
# an increasing map s of [0, 1] onto itself. Second order needs a smooth map, so that neighbouring
# cells differ in width by O(Δ²) (the default and ClusteredSpacing are smooth).
abstract type Spacing end

# Cells of equal width L/N: the default.
struct UniformSpacing <: Spacing end

# Cells clustered toward one side of the direction, or toward both, by a hyperbolic tangent of
# strength β > 0 (β → 0 is uniform; each unit of β shrinks the cells next to the side about e²-fold
# against the middle ones). toward is a side of the direction (:west or :east along x, :south or
# :north along y, :back or :front along z in 3D) or :both, which clusters alike toward both sides,
# so the middle face of an even number of cells lies at L/2:
#   toward the low side  s(ξ) = 1 + tanh(β(ξ - 1))/tanh β
#   toward the high side s(ξ) = tanh(βξ)/tanh β
#   toward both          s(ξ) = (1 + tanh(β(2ξ - 1))/tanh β)/2.
struct ClusteredSpacing <: Spacing
    β::Float64
    toward::Symbol
    function ClusteredSpacing(β::Real; toward::Symbol = :both)
        isfinite(β) && β > 0 || throw(ArgumentError("the clustering strength β must be positive and finite; got $β"))
        toward in (:both, :west, :east, :south, :north, :back, :front) ||
            throw(ArgumentError("cells cluster toward :both sides or toward one of :west, :east, :south, :north, :back and :front; got :$toward"))
        return new(Float64(β), toward)
    end
end

# Faces at L s((i-1)/N) for a function s of one's own, increasing from s(0) = 0 to s(1) = 1.
struct MappedSpacing{F} <: Spacing
    s::F
end

# The map of a spacing along the direction whose low and high sides are named lo and hi.
function spacing_map(c::ClusteredSpacing, lo::Symbol, hi::Symbol)
    β, t = c.β, tanh(c.β)
    c.toward === :both && return ξ -> (1 + tanh(β * (2ξ - 1)) / t) / 2
    c.toward === lo && return ξ -> 1 + tanh(β * (ξ - 1)) / t
    c.toward === hi && return ξ -> tanh(β * ξ) / t
    throw(ArgumentError("along the direction from $lo to $hi, cells cluster toward :$lo, :$hi or :both; got :$(c.toward)"))
end
spacing_map(m::MappedSpacing, lo, hi) = m.s

# The positions and widths of one direction of a grid. A uniform axis holds its cells' width; a
# stretched one its faces, cell centres and widths (the ghosts' included: the mirror image of the
# cell inside, or across a wrapped side the cell a period away) and gaps, gap[i] being the distance
# between the centres of cells i and i+1 either side of face i, (w[i] + w[i+1])/2.
abstract type Axis end

struct UniformAxis <: Axis
    h::Float64
end

struct StretchedAxis <: Axis
    f::Vector{Float64}          # faces 1 … N+1, from 0 to L
    c::Vector{Float64}          # cell centres 1 … N+2
    w::Vector{Float64}          # cell widths 1 … N+2
    d::Vector{Float64}          # gaps across faces 1 … N+1
end

axis(::UniformSpacing, n, L, lo::GridEnd, hi::GridEnd, sides) = UniformAxis(L / n)

function axis(s::Spacing, n, L, lo::GridEnd, hi::GridEnd, sides)
    m = spacing_map(s, sides...)
    s0, s1 = m(0.0), m(1.0)
    abs(s0) <= 1e-12 && abs(s1 - 1) <= 1e-12 ||
        throw(ArgumentError("a spacing's map takes [0, 1] onto itself, from s(0) = 0 to s(1) = 1; got s(0) = $s0 and s(1) = $s1"))
    f = [L * m((i - 1) / n) for i in 1:n+1]
    f[1], f[n+1] = 0.0, L
    all(>(0), diff(f)) ||
        throw(ArgumentError("a spacing's map must increase: the faces of the $n cells from $(sides[1]) to $(sides[2]) do not"))
    w = zeros(n + 2)
    w[2:n+1] .= diff(f)
    w[1], w[n+2] = lo isa Wrapped ? (w[n+1], w[2]) : (w[2], w[n+1])
    c = [i == 1 ? -w[1] / 2 : i == n + 2 ? L + w[n+2] / 2 : (f[i-1] + f[i]) / 2 for i in 1:n+2]
    return StretchedAxis(f, c, w, [(w[i] + w[i+1]) / 2 for i in 1:n+1])
end

# Position of face i and of the centre of cell i, the width of cell i and the gap across face i.
face_at(a::UniformAxis, i) = (i - 1) * a.h
cell_at(a::UniformAxis, i) = (i - 1.5) * a.h
width(a::UniformAxis, i) = a.h
gap(a::UniformAxis, i) = a.h
Base.@propagate_inbounds face_at(a::StretchedAxis, i) = a.f[i]
Base.@propagate_inbounds cell_at(a::StretchedAxis, i) = a.c[i]
Base.@propagate_inbounds width(a::StretchedAxis, i) = a.w[i]
Base.@propagate_inbounds gap(a::StretchedAxis, i) = a.d[i]
min_width(a::UniformAxis) = a.h
min_width(a::StretchedAxis) = minimum(@view a.w[2:end-1])
cell_size(a::UniformAxis) = a.h
cell_size(::StretchedAxis) = NaN

# The mean of p and q, the values in cells i and i+1 of an axis, weighted by the cells' widths: the
# velocity that carries the flux through a side of a control volume made of halves of both cells,
# for which the control volume balances mass when both cells do (convection.jl). On a uniform axis
# the plain mean.
@inline flux_mean(::UniformAxis, i, p, q) = 0.5 * (p + q)
Base.@propagate_inbounds flux_mean(a::StretchedAxis, i, p, q) = (a.w[i] * p + a.w[i+1] * q) / (a.w[i] + a.w[i+1])

struct Grid{E, X<:Axis, Y<:Axis, S}
    Nx::Int
    Ny::Int
    Lx::Float64
    Ly::Float64
    dx::Float64                 # the cells' width along a uniform x, NaN along a stretched one
    dy::Float64
    ends::E                     # GridEnd of each side: (; west, east, south, north)
    xaxis::X
    yaxis::Y
    solids::S                   # NoSolids(), or the cells of solid blocks (solids.jl)
end

const UniformGrid = Grid{<:Any, UniformAxis, UniformAxis}

function Grid(Nx::Int, Ny::Int, Lx::Real = 1.0, Ly::Real = 1.0, ends = CLOSED;
              x::Spacing = UniformSpacing(), y::Spacing = UniformSpacing(), solids = ())
    Nx >= 2 && Ny >= 2 && iseven(Nx) && iseven(Ny) ||
        throw(ArgumentError("the cell counts must be positive and even, so the centrelines lie on grid lines; got $Nx × $Ny"))
    isfinite(Lx) && isfinite(Ly) && Lx > 0 && Ly > 0 ||
        throw(ArgumentError("the domain lengths must be positive and finite; got $Lx × $Ly"))
    ends isa GridEnds ||
        throw(ArgumentError("the ends of a grid are a NamedTuple (; west, east, south, north) of GridEnd values; got $ends"))
    (ends.west isa Wrapped) == (ends.east isa Wrapped) && (ends.south isa Wrapped) == (ends.north isa Wrapped) ||
        throw(ArgumentError("a grid wraps around on two opposite sides or on neither; got $ends"))
    xa = axis(x, Nx, Lx, ends.west, ends.east, (:west, :east))
    ya = axis(y, Ny, Ly, ends.south, ends.north, (:south, :north))
    return Grid(Nx, Ny, Float64(Lx), Float64(Ly), cell_size(xa), cell_size(ya), ends, xa, ya,
                solid_cells(solids, xa, ya, Nx, Ny, Lx, Ly, ends))
end
Grid(N::Int) = Grid(N, N)

# The centres of the Nx x Ny cells, and the Nx+1 x Ny+1 faces, along x and along y.
cell_centres(g::Grid) = (x = [cell_at(g.xaxis, i) for i in 2:g.Nx+1], y = [cell_at(g.yaxis, j) for j in 2:g.Ny+1])
cell_faces(g::Grid) = (x = [face_at(g.xaxis, i) for i in 1:g.Nx+1], y = [face_at(g.yaxis, j) for j in 1:g.Ny+1])

struct Params
    Re::Float64
    ulid::Float64
    nu::Float64
end

Params(; Re::Real = 100.0, ulid::Real = 1.0) = Params(Re, ulid, abs(ulid) / Re)  # Re = |U| L / ν, L = 1

# The state of a MAC discretization, and the grid it lives on. The transported scalars, named as
# in scalars(pb), sit at the cell centres with one ghost layer: C.name[i+1, j+1] is the value at
# the centre of cell (i, j), each array (Nx+2) x (Ny+2).
struct Fields{G<:Grid, S<:NamedTuple, T, B}
    U::Matrix{Float64}
    V::Matrix{Float64}
    P::Matrix{Float64}
    C::S
    grid::G
    T::T                        # a turbulence model's fields, each like a scalar's, or nothing
    B::B                        # the immersed bodies' BodyForces (mac/bodies.jl), or nothing
end

# One scalar array for each entry of sc, named alike: mapping over sc keeps its names in the type,
# where NamedTuple{keys(sc)} hides them from inference on Julia 1.10. T holds a turbulence model's
# fields (turbulence_arrays, mac/turbulence.jl), or nothing, and B the immersed bodies' forces.
Fields(g::Grid, sc::NamedTuple = (;), T = nothing, B = nothing) =
    Fields(zeros(g.Nx + 1, g.Ny + 2), zeros(g.Nx + 2, g.Ny + 1), zeros(g.Nx, g.Ny),
           map(_ -> zeros(g.Nx + 2, g.Ny + 2), sc), g, T, B)
