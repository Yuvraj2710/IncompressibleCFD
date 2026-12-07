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

struct Grid
    Nx::Int
    Ny::Int
    Lx::Float64
    Ly::Float64
    dx::Float64
    dy::Float64
end

function Grid(Nx::Int, Ny::Int, Lx::Real = 1.0, Ly::Real = 1.0)
    Nx >= 2 && Ny >= 2 && iseven(Nx) && iseven(Ny) ||
        throw(ArgumentError("the cell counts must be positive and even, so the centrelines lie on grid lines; got $Nx × $Ny"))
    isfinite(Lx) && isfinite(Ly) && Lx > 0 && Ly > 0 ||
        throw(ArgumentError("the domain lengths must be positive and finite; got $Lx × $Ly"))
    return Grid(Nx, Ny, Lx, Ly, Lx / Nx, Ly / Ny)
end
Grid(N::Int) = Grid(N, N)

struct Params
    Re::Float64
    ulid::Float64
    nu::Float64
end

Params(; Re::Real = 100.0, ulid::Real = 1.0) = Params(Re, ulid, abs(ulid) / Re)  # Re = |U| L / ν, L = 1

# The state of a MAC discretization, and the grid it lives on.
struct Fields
    U::Matrix{Float64}
    V::Matrix{Float64}
    P::Matrix{Float64}
    grid::Grid
end

Fields(g::Grid) = Fields(zeros(g.Nx + 1, g.Ny + 2), zeros(g.Nx + 2, g.Ny + 1), zeros(g.Nx, g.Ny), g)
