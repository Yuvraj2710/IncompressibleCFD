# MAC2's staggered layout in 3D, on the box [0, Lx] x [0, Ly] x [0, Lz] with Nx x Ny x Nz cells, each
# direction an axis of grid.jl (uniform or stretched), and one ghost layer on U, V and W:
#   U[i, j, k] : u on face i along x, at the centres of cell j along y and cell k along z   ((Nx+1) x (Ny+2) x (Nz+2))
#   V[i, j, k] : v at the centre of cell i along x, on face j along y, at the centre of cell k along z
#   W[i, j, k] : w at the centres of cells i and j, on face k along z
#   P[i, j, k] : p at the centre of cell (i+1, j+1, k+1)                                   (Nx x Ny x Nz)
# Along every direction faces and cells are numbered as in 2D (grid.jl): faces 1 … N+1 from 0 to L,
# cells 1 … N+2 with a ghost beyond either side. The six sides are west (x = 0), east (x = Lx), south
# (y = 0), north (y = Ly), back (z = 0) and front (z = Lz); a side ends the grid as in 2D, Closed by a
# wall or Wrapped by periodicity (an outflow, Open, is not offered in 3D).
const GridEnds3 = NamedTuple{(:west, :east, :south, :north, :back, :front), <:NTuple{6, GridEnd}}
const CLOSED3 = (west = Closed(), east = Closed(), south = Closed(), north = Closed(), back = Closed(), front = Closed())

struct Grid3{E, X<:Axis, Y<:Axis, Z<:Axis}
    Nx::Int
    Ny::Int
    Nz::Int
    Lx::Float64
    Ly::Float64
    Lz::Float64
    dx::Float64                 # the cells' width along a uniform direction, NaN along a stretched one
    dy::Float64
    dz::Float64
    ends::E                     # GridEnd of each side: (; west, east, south, north, back, front)
    xaxis::X
    yaxis::Y
    zaxis::Z
end

const UniformGrid3 = Grid3{<:Any, UniformAxis, UniformAxis, UniformAxis}

function Grid3(Nx::Int, Ny::Int, Nz::Int, Lx::Real = 1.0, Ly::Real = 1.0, Lz::Real = 1.0, ends = CLOSED3;
               x::Spacing = UniformSpacing(), y::Spacing = UniformSpacing(), z::Spacing = UniformSpacing())
    all(n -> n >= 2 && iseven(n), (Nx, Ny, Nz)) ||
        throw(ArgumentError("the cell counts must be positive and even, so the centrelines lie on grid lines; got $Nx × $Ny × $Nz"))
    all(L -> isfinite(L) && L > 0, (Lx, Ly, Lz)) ||
        throw(ArgumentError("the domain lengths must be positive and finite; got $Lx × $Ly × $Lz"))
    ends isa GridEnds3 ||
        throw(ArgumentError("the ends of a 3D grid are a NamedTuple (; west, east, south, north, back, front) of GridEnd values; got $ends"))
    any(e -> e isa Open, ends) && throw(ArgumentError("a 3D grid ends in walls (Closed) or periodic sides (Wrapped); got $ends"))
    (ends.west isa Wrapped) == (ends.east isa Wrapped) && (ends.south isa Wrapped) == (ends.north isa Wrapped) &&
        (ends.back isa Wrapped) == (ends.front isa Wrapped) ||
        throw(ArgumentError("a grid wraps around on two opposite sides or on neither; got $ends"))
    xa = axis(x, Nx, Lx, ends.west, ends.east, (:west, :east))
    ya = axis(y, Ny, Ly, ends.south, ends.north, (:south, :north))
    za = axis(z, Nz, Lz, ends.back, ends.front, (:back, :front))
    return Grid3(Nx, Ny, Nz, Float64(Lx), Float64(Ly), Float64(Lz), cell_size(xa), cell_size(ya), cell_size(za), ends, xa, ya, za)
end
Grid3(N::Int) = Grid3(N, N, N)

cell_centres(g::Grid3) = (x = [cell_at(g.xaxis, i) for i in 2:g.Nx+1], y = [cell_at(g.yaxis, j) for j in 2:g.Ny+1],
                          z = [cell_at(g.zaxis, k) for k in 2:g.Nz+1])
cell_faces(g::Grid3) = (x = [face_at(g.xaxis, i) for i in 1:g.Nx+1], y = [face_at(g.yaxis, j) for j in 1:g.Ny+1],
                        z = [face_at(g.zaxis, k) for k in 1:g.Nz+1])

# The state of MAC2 in 3D, and its grid.
struct Fields3{G<:Grid3}
    U::Array{Float64, 3}
    V::Array{Float64, 3}
    W::Array{Float64, 3}
    P::Array{Float64, 3}
    grid::G
end
Fields3(g::Grid3) = Fields3(zeros(g.Nx + 1, g.Ny + 2, g.Nz + 2), zeros(g.Nx + 2, g.Ny + 1, g.Nz + 2),
                            zeros(g.Nx + 2, g.Ny + 2, g.Nz + 1), zeros(g.Nx, g.Ny, g.Nz), g)

# The positions of U[i, j, k], V[i, j, k], W[i, j, k] and of the cell centre (i, j, k) (ghosts numbered).
uface(g::Grid3, i, j, k) = (face_at(g.xaxis, i), cell_at(g.yaxis, j), cell_at(g.zaxis, k))
vface(g::Grid3, i, j, k) = (cell_at(g.xaxis, i), face_at(g.yaxis, j), cell_at(g.zaxis, k))
wface(g::Grid3, i, j, k) = (cell_at(g.xaxis, i), cell_at(g.yaxis, j), face_at(g.zaxis, k))
centre(g::Grid3, i, j, k) = (cell_at(g.xaxis, i), cell_at(g.yaxis, j), cell_at(g.zaxis, k))

# The unknown faces of each component: all but the faces of closed sides, and face 1 across a
# wrapped direction, a copy of face N+1 (unknown_faces, boundary.jl).
u_unknowns(g::Grid3) = unknown_faces(g.ends.west, g.ends.east, g.Nx)
v_unknowns(g::Grid3) = unknown_faces(g.ends.south, g.ends.north, g.Ny)
w_unknowns(g::Grid3) = unknown_faces(g.ends.back, g.ends.front, g.Nz)
