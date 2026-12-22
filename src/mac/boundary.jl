# Boundary conditions on the MAC2 grid. Each side's condition ends the grid in one of three ways
# (grid.jl): walls and inflow fix the normal velocity on the side's faces (Closed), an outflow leaves
# it unknown (Open), and periodic sides wrap the grid around (Wrapped). apply_bc! sets what the
# condition fixes: the known normal faces, the tangential velocity's ghosts, and the copies of a
# wrapped grid.

grid_end(::Union{NoSlip, FreeSlip, Inflow}) = Closed()
grid_end(::Outflow) = Open()
grid_end(::Periodic) = Wrapped()
grid_ends(bcs) = (west = grid_end(bcs.west), east = grid_end(bcs.east), south = grid_end(bcs.south), north = grid_end(bcs.north))

function check_ends(g::Grid, bcs)
    g.ends === grid_ends(bcs) ||
        throw(ArgumentError("the grid ends as $(g.ends), but the boundary conditions end it as $(grid_ends(bcs))"))
    return nothing
end

# The unknown faces of a line of n cells (faces 1 … n+1) between the ends lo and hi: all but the
# face of a closed end and face 1 of a wrapped line, a copy of face n+1.
unknown_faces(lo::GridEnd, hi::GridEnd, n) = (lo isa Open ? 1 : 2):(hi isa Closed ? n : n + 1)
u_unknowns(g::Grid) = unknown_faces(g.ends.west, g.ends.east, g.Nx)     # the i of the unknown U[i, j]
v_unknowns(g::Grid) = unknown_faces(g.ends.south, g.ends.north, g.Ny)   # the j of the unknown V[i, j]

# Where a stencil finds face i of such a line when i lies beyond it: across an open end, at its
# mirror image (no normal derivative); across a wrapped end, a period away; across a closed end
# nowhere, which nanread (convection.jl) reads as NaN. Within the line, at i.
@inline face_index(lo, hi, n, i) = i < 1 ? beyond(lo, i, 2 - i, i + n) : i > n + 1 ? beyond(hi, i, 2n + 2 - i, i - n) : i
# Likewise for cell i of a line of n cells with a ghost at either end (cells 1 … n+2), the side
# lying halfway between a ghost and the cell next to it.
@inline cell_index(lo, hi, n, i) = i < 1 ? beyond(lo, i, 3 - i, i + n) : i > n + 2 ? beyond(hi, i, 2n + 3 - i, i - n) : i
@inline beyond(::Closed, i, mirror, wrapped) = i
@inline beyond(::Open, i, mirror, wrapped) = mirror
@inline beyond(::Wrapped, i, mirror, wrapped) = wrapped

# U at face i of row j along x, and V at face j of column i along y, as the convective fluxes read
# them (convection.jl). Across an open end the faces continue linearly from the two next to it,
# not as the mirror image the viscous fluxes take (∂u/∂n = 0): then the control volume of the face
# on the side, half of it beyond, balances mass as the cell inside it does, and the fluxes' divergence
# form conserves kinetic energy there as everywhere else. With the mirror image it did not, and at
# Re = 800 a checkerboard grew at the outflow. Across a wrapped end, a period away; across a closed
# end, NaN, which the limiters read as absent.
Base.@propagate_inbounds function convected_u(U, g::Grid, i, j)
    n, lo, hi = g.Nx, g.ends.west, g.ends.east
    i < 1 && return lo isa Open ? U[1, j] + (1 - i) * (U[1, j] - U[2, j]) : lo isa Wrapped ? U[i+n, j] : NaN
    i > n + 1 && return hi isa Open ? U[n+1, j] + (i - n - 1) * (U[n+1, j] - U[n, j]) : hi isa Wrapped ? U[i-n, j] : NaN
    return U[i, j]
end
Base.@propagate_inbounds function convected_v(V, g::Grid, i, j)
    n, lo, hi = g.Ny, g.ends.south, g.ends.north
    j < 1 && return lo isa Open ? V[i, 1] + (1 - j) * (V[i, 1] - V[i, 2]) : lo isa Wrapped ? V[i, j+n] : NaN
    j > n + 1 && return hi isa Open ? V[i, n+1] + (j - n - 1) * (V[i, n+1] - V[i, n]) : hi isa Wrapped ? V[i, j-n] : NaN
    return V[i, j]
end

# The ends of the solver layer's lines (solvers.jl). The normal velocity and the pressure end as the
# grid does, the pressure being 0 on an outflow; the tangential velocity as its condition says.
normal_end(::Closed) = :dirichlet
normal_end(::Open) = :neumann
normal_end(::Wrapped) = :periodic
pressure_end(::Closed) = :neumann
pressure_end(::Open) = :dirichlet
pressure_end(::Wrapped) = :periodic
tangential_end(::Union{NoSlip, Inflow}) = :dirichlet
tangential_end(::Union{FreeSlip, Outflow}) = :neumann
tangential_end(::Periodic) = :periodic

# The x sides go first: a south or north condition then sets U's ghosts beyond the west and east
# faces, from these faces' values. V's ghosts beyond the west and east sides in the south and north
# rows (the four corners of V) continue the row as the side's condition does; the shear rate at the
# domain's corners reads them (stress.jl). Beyond a closed side the west and east conditions set
# them before an inflow on the south or north side sets the row's faces, so they are set again.
# Solid blocks (solids.jl) go first, so that the sides' ghosts see the zeros on their faces. The
# sides then set every face along them, an inflow's inside a block too, so afterwards the blocks'
# faces are zeroed again and their ghosts on the closed sides take their images (close_solids!).
function apply_bc!(U::AbstractMatrix, V::AbstractMatrix, g::Grid, bcs::NamedTuple, t)
    check_ends(g, bcs)
    apply_solids!(U, V, g.solids)
    apply_west!(U, V, g, bcs.west, t)
    apply_east!(U, V, g, bcs.east, t)
    apply_south!(U, V, g, bcs.south, t)
    apply_north!(U, V, g, bcs.north, t)
    bcs.south isa Inflow && v_corners!(V, g, bcs, 1, t)
    bcs.north isa Inflow && v_corners!(V, g, bcs, g.Ny + 1, t)
    close_solids!(U, V, g.solids)
    return nothing
end

# V's ghosts beyond a closed west and east side in row j, as apply_west! and apply_east! set them.
@inline function v_corners!(V, g::Grid, bcs, j, t)
    y = face_at(g.yaxis, j)
    @inbounds g.ends.west isa Closed && (V[1, j] = tangential_ghost(bcs.west, V[2, j], y, t))
    @inbounds g.ends.east isa Closed && (V[g.Nx+2, j] = tangential_ghost(bcs.east, V[g.Nx+1, j], y, t))
    return nothing
end
@inline tangential_ghost(bc::NoSlip, v, s, t) = 2 * bc.wall_velocity(s, t) - v
@inline tangential_ghost(::FreeSlip, v, s, t) = v
@inline tangential_ghost(bc::Inflow, v, s, t) = 2 * bc.velocity(s, t)[2] - v

# V's ghosts beyond an open or a wrapped west and east side in row j, once the row is set.
@inline function continue_row!(V, g::Grid, j)
    Nx, west, east = g.Nx, g.ends.west, g.ends.east
    west isa Open && (V[1, j] = V[2, j])
    west isa Wrapped && (V[1, j] = V[Nx+1, j])
    east isa Open && (V[Nx+2, j] = V[Nx+1, j])
    east isa Wrapped && (V[Nx+2, j] = V[2, j])
    return nothing
end

# --- South (y = 0): V is normal, U is tangential -------------------------------------------

function apply_south!(U, V, g::Grid, bc::NoSlip, t)
    @inbounds V[:, 1] .= 0.0
    @inbounds for i in 1:g.Nx+1
        U[i, 1] = 2 * bc.wall_velocity(face_at(g.xaxis, i), t) - U[i, 2]
    end
end

function apply_south!(U, V, g::Grid, ::FreeSlip, t)
    @inbounds V[:, 1] .= 0.0
    @inbounds for i in 1:g.Nx+1
        U[i, 1] = U[i, 2]
    end
end

function apply_south!(U, V, g::Grid, bc::Inflow, t)
    @inbounds for i in 2:g.Nx+1
        V[i, 1] = bc.velocity(cell_at(g.xaxis, i), t)[2]
    end
    @inbounds continue_row!(V, g, 1)
    @inbounds for i in 1:g.Nx+1
        U[i, 1] = 2 * bc.velocity(face_at(g.xaxis, i), t)[1] - U[i, 2]
    end
end

function apply_south!(U, V, g::Grid, ::Outflow, t)               # V[:, 1] is unknown
    @inbounds for i in 1:g.Nx+1
        U[i, 1] = U[i, 2]
    end
end

function apply_south!(U, V, g::Grid, ::Periodic, t)              # V[:, Ny+1] is unknown, V[:, 1] its copy
    Ny = g.Ny
    @inbounds for i in 1:g.Nx+1
        U[i, 1] = U[i, Ny+1]
    end
    @inbounds for i in 1:g.Nx+2
        V[i, 1] = V[i, Ny+1]
    end
end

# --- North (y = Ly): V is normal, U is tangential ------------------------------------------

function apply_north!(U, V, g::Grid, bc::NoSlip, t)
    Ny = g.Ny
    @inbounds V[:, Ny+1] .= 0.0
    @inbounds for i in 1:g.Nx+1
        U[i, Ny+2] = 2 * bc.wall_velocity(face_at(g.xaxis, i), t) - U[i, Ny+1]
    end
end

function apply_north!(U, V, g::Grid, ::FreeSlip, t)
    Ny = g.Ny
    @inbounds V[:, Ny+1] .= 0.0
    @inbounds for i in 1:g.Nx+1
        U[i, Ny+2] = U[i, Ny+1]
    end
end

function apply_north!(U, V, g::Grid, bc::Inflow, t)
    Ny = g.Ny
    @inbounds for i in 2:g.Nx+1
        V[i, Ny+1] = bc.velocity(cell_at(g.xaxis, i), t)[2]
    end
    @inbounds continue_row!(V, g, Ny + 1)
    @inbounds for i in 1:g.Nx+1
        U[i, Ny+2] = 2 * bc.velocity(face_at(g.xaxis, i), t)[1] - U[i, Ny+1]
    end
end

function apply_north!(U, V, g::Grid, ::Outflow, t)               # V[:, Ny+1] is unknown
    Ny = g.Ny
    @inbounds for i in 1:g.Nx+1
        U[i, Ny+2] = U[i, Ny+1]
    end
end

function apply_north!(U, V, g::Grid, ::Periodic, t)
    @inbounds for i in 1:g.Nx+1
        U[i, g.Ny+2] = U[i, 2]
    end
end

# --- West (x = 0): U is normal, V is tangential --------------------------------------------

function apply_west!(U, V, g::Grid, bc::NoSlip, t)
    @inbounds U[1, :] .= 0.0
    @inbounds for j in 1:g.Ny+1
        V[1, j] = 2 * bc.wall_velocity(face_at(g.yaxis, j), t) - V[2, j]
    end
end

function apply_west!(U, V, g::Grid, ::FreeSlip, t)
    @inbounds U[1, :] .= 0.0
    @inbounds for j in 1:g.Ny+1
        V[1, j] = V[2, j]
    end
end

function apply_west!(U, V, g::Grid, bc::Inflow, t)
    @inbounds for j in 2:g.Ny+1
        U[1, j] = bc.velocity(cell_at(g.yaxis, j), t)[1]
    end
    @inbounds for j in 1:g.Ny+1
        V[1, j] = 2 * bc.velocity(face_at(g.yaxis, j), t)[2] - V[2, j]
    end
end

function apply_west!(U, V, g::Grid, ::Outflow, t)                # U[1, :] is unknown
    @inbounds for j in 1:g.Ny+1
        V[1, j] = V[2, j]
    end
end

function apply_west!(U, V, g::Grid, ::Periodic, t)               # U[Nx+1, :] is unknown, U[1, :] its copy
    Nx = g.Nx
    @inbounds for j in 2:g.Ny+1
        U[1, j] = U[Nx+1, j]
    end
    @inbounds for j in 1:g.Ny+1
        V[1, j] = V[Nx+1, j]
    end
end

# --- East (x = Lx): U is normal, V is tangential -------------------------------------------

function apply_east!(U, V, g::Grid, bc::NoSlip, t)
    Nx = g.Nx
    @inbounds U[Nx+1, :] .= 0.0
    @inbounds for j in 1:g.Ny+1
        V[Nx+2, j] = 2 * bc.wall_velocity(face_at(g.yaxis, j), t) - V[Nx+1, j]
    end
end

function apply_east!(U, V, g::Grid, ::FreeSlip, t)
    Nx = g.Nx
    @inbounds U[Nx+1, :] .= 0.0
    @inbounds for j in 1:g.Ny+1
        V[Nx+2, j] = V[Nx+1, j]
    end
end

function apply_east!(U, V, g::Grid, bc::Inflow, t)
    Nx = g.Nx
    @inbounds for j in 2:g.Ny+1
        U[Nx+1, j] = bc.velocity(cell_at(g.yaxis, j), t)[1]
    end
    @inbounds for j in 1:g.Ny+1
        V[Nx+2, j] = 2 * bc.velocity(face_at(g.yaxis, j), t)[2] - V[Nx+1, j]
    end
end

function apply_east!(U, V, g::Grid, ::Outflow, t)                # U[Nx+1, :] is unknown
    Nx = g.Nx
    @inbounds for j in 1:g.Ny+1
        V[Nx+2, j] = V[Nx+1, j]
    end
end

function apply_east!(U, V, g::Grid, ::Periodic, t)
    Nx = g.Nx
    @inbounds for j in 1:g.Ny+1
        V[Nx+2, j] = V[2, j]
    end
end
