# Staggered (MAC) layout on the rectangle [0, Lx] x [0, Ly] with Nx x Ny cells of size
# Δx = Lx/Nx by Δy = Ly/Ny, and one ghost layer on U and V:
#   U[i, j+1] : u at x=(i-1)Δx,   y=(j-1/2)Δy   i=1..Nx+1, j=1..Ny   (U is (Nx+1)x(Ny+2))
#   V[i+1, j] : v at x=(i-1/2)Δx, y=(j-1)Δy     i=1..Nx,   j=1..Ny+1 (V is (Nx+2)x(Ny+1))
#   P[i, j]   : p at cell centres                                     (P is Nx x Ny)
# The kernels that combine x- and y-differences (convection, the Laplacians, divergence!, neglap!)
# divide by Δx only and weight the y-differences by r = Δx/Δy (r² for second differences); the
# gradient divides each difference by its own spacing. Either way they keep the order of the
# operations of the square-grid code: on square cells r = 1.0 and Δy = Δx, which changes no bit,
# so square grids reproduce the earlier results exactly.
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

struct Grid{E}
    Nx::Int
    Ny::Int
    Lx::Float64
    Ly::Float64
    dx::Float64
    dy::Float64
    ends::E                     # GridEnd of each side: (; west, east, south, north)
end

function Grid(Nx::Int, Ny::Int, Lx::Real = 1.0, Ly::Real = 1.0, ends = CLOSED)
    Nx >= 2 && Ny >= 2 && iseven(Nx) && iseven(Ny) ||
        throw(ArgumentError("the cell counts must be positive and even, so the centrelines lie on grid lines; got $Nx × $Ny"))
    isfinite(Lx) && isfinite(Ly) && Lx > 0 && Ly > 0 ||
        throw(ArgumentError("the domain lengths must be positive and finite; got $Lx × $Ly"))
    ends isa GridEnds ||
        throw(ArgumentError("the ends of a grid are a NamedTuple (; west, east, south, north) of GridEnd values; got $ends"))
    (ends.west isa Wrapped) == (ends.east isa Wrapped) && (ends.south isa Wrapped) == (ends.north isa Wrapped) ||
        throw(ArgumentError("a grid wraps around on two opposite sides or on neither; got $ends"))
    return Grid(Nx, Ny, Float64(Lx), Float64(Ly), Lx / Nx, Ly / Ny, ends)
end
Grid(N::Int) = Grid(N, N)

struct Params
    Re::Float64
    ulid::Float64
    nu::Float64
end

Params(; Re::Real = 100.0, ulid::Real = 1.0) = Params(Re, ulid, abs(ulid) / Re)  # Re = |U| L / ν, L = 1

# The state of a MAC discretization, and the grid it lives on. The transported scalars, named as
# in scalars(pb), sit at the cell centres with one ghost layer: C.name[i+1, j+1] is the value at
# the centre of cell (i, j), each array (Nx+2) x (Ny+2).
struct Fields{G<:Grid, S<:NamedTuple}
    U::Matrix{Float64}
    V::Matrix{Float64}
    P::Matrix{Float64}
    C::S
    grid::G
end

# One scalar array for each entry of sc, named alike: mapping over sc keeps its names in the type,
# where NamedTuple{keys(sc)} hides them from inference on Julia 1.10.
Fields(g::Grid, sc::NamedTuple = (;)) =
    Fields(zeros(g.Nx + 1, g.Ny + 2), zeros(g.Nx + 2, g.Ny + 1), zeros(g.Nx, g.Ny),
           map(_ -> zeros(g.Nx + 2, g.Ny + 2), sc), g)
