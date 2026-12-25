# Boundary conditions on MAC2's 3D grid (grid3.jl): walls (NoSlip, FreeSlip) close a side, and
# periodic sides wrap the grid around (boundary_conditions.jl). apply_bc! sets what they fix: the
# normal velocity on a wall's faces, the tangential velocities' ghosts beyond it, and the copies
# across periodic sides. The x sides go first, then y and z, each over the whole of the other two
# directions, ghosts included, so that the ghosts along the box's edges are set too (no stencil
# reads them, but they stay finite and repeat across periodic sides).

grid_ends3(bcs) = (west = grid_end(bcs.west), east = grid_end(bcs.east), south = grid_end(bcs.south), north = grid_end(bcs.north),
                   back = grid_end(bcs.back), front = grid_end(bcs.front))

function check_ends(g::Grid3, bcs)
    g.ends === grid_ends3(bcs) ||
        throw(ArgumentError("the grid ends as $(g.ends), but the boundary conditions end it as $(grid_ends3(bcs))"))
    return nothing
end

# A tangential velocity's ghost beyond a wall, from the value inside: 2 u_wall - u on a no-slip wall
# moving at u_wall (component c of its velocity along the side), u on a free-slip one.
@inline wall_ghost(bc::NoSlip, inner, s1, s2, t, c) = 2 * bc.wall_velocity(s1, s2, t)[c] - inner
@inline wall_ghost(::FreeSlip, inner, s1, s2, t, c) = inner

function apply_bc!(U::Array{Float64, 3}, V::Array{Float64, 3}, W::Array{Float64, 3}, g::Grid3, bcs::NamedTuple, t)
    check_ends(g, bcs)
    x_side!(U, V, W, g, bcs.west, true, t)
    x_side!(U, V, W, g, bcs.east, false, t)
    y_side!(U, V, W, g, bcs.south, true, t)
    y_side!(U, V, W, g, bcs.north, false, t)
    z_side!(U, V, W, g, bcs.back, true, t)
    z_side!(U, V, W, g, bcs.front, false, t)
    return nothing
end

# --- x sides (west, lo = true; east): U is normal, V and W tangential ------------------------

function x_side!(U, V, W, g::Grid3, bc::Union{NoSlip, FreeSlip}, lo::Bool, t)
    Nx, Ny, Nz, ay, az = g.Nx, g.Ny, g.Nz, g.yaxis, g.zaxis
    f, gh, in = lo ? (1, 1, 2) : (Nx + 1, Nx + 2, Nx + 1)
    @inbounds for k in 1:Nz+2, j in 1:Ny+2
        U[f, j, k] = 0.0
    end
    @inbounds for k in 1:Nz+2, j in 1:Ny+1
        V[gh, j, k] = wall_ghost(bc, V[in, j, k], face_at(ay, j), cell_at(az, k), t, 1)
    end
    @inbounds for k in 1:Nz+1, j in 1:Ny+2
        W[gh, j, k] = wall_ghost(bc, W[in, j, k], cell_at(ay, j), face_at(az, k), t, 2)
    end
    return nothing
end

function x_side!(U, V, W, g::Grid3, ::Periodic, lo::Bool, t)
    Nx, Ny, Nz = g.Nx, g.Ny, g.Nz
    if lo                                        # U[Nx+1, :, :] is unknown, U[1, :, :] its copy
        @inbounds for k in 1:Nz+2, j in 1:Ny+2
            U[1, j, k] = U[Nx+1, j, k]
        end
        @inbounds for k in 1:Nz+2, j in 1:Ny+1
            V[1, j, k] = V[Nx+1, j, k]
        end
        @inbounds for k in 1:Nz+1, j in 1:Ny+2
            W[1, j, k] = W[Nx+1, j, k]
        end
    else
        @inbounds for k in 1:Nz+2, j in 1:Ny+1
            V[Nx+2, j, k] = V[2, j, k]
        end
        @inbounds for k in 1:Nz+1, j in 1:Ny+2
            W[Nx+2, j, k] = W[2, j, k]
        end
    end
    return nothing
end

# --- y sides (south, lo = true; north): V is normal, U and W tangential ----------------------

function y_side!(U, V, W, g::Grid3, bc::Union{NoSlip, FreeSlip}, lo::Bool, t)
    Nx, Ny, Nz, ax, az = g.Nx, g.Ny, g.Nz, g.xaxis, g.zaxis
    f, gh, in = lo ? (1, 1, 2) : (Ny + 1, Ny + 2, Ny + 1)
    @inbounds for k in 1:Nz+2, i in 1:Nx+2
        V[i, f, k] = 0.0
    end
    @inbounds for k in 1:Nz+2, i in 1:Nx+1
        U[i, gh, k] = wall_ghost(bc, U[i, in, k], face_at(ax, i), cell_at(az, k), t, 1)
    end
    @inbounds for k in 1:Nz+1, i in 1:Nx+2
        W[i, gh, k] = wall_ghost(bc, W[i, in, k], cell_at(ax, i), face_at(az, k), t, 2)
    end
    return nothing
end

function y_side!(U, V, W, g::Grid3, ::Periodic, lo::Bool, t)
    Nx, Ny, Nz = g.Nx, g.Ny, g.Nz
    if lo
        @inbounds for k in 1:Nz+2, i in 1:Nx+2
            V[i, 1, k] = V[i, Ny+1, k]
        end
        @inbounds for k in 1:Nz+2, i in 1:Nx+1
            U[i, 1, k] = U[i, Ny+1, k]
        end
        @inbounds for k in 1:Nz+1, i in 1:Nx+2
            W[i, 1, k] = W[i, Ny+1, k]
        end
    else
        @inbounds for k in 1:Nz+2, i in 1:Nx+1
            U[i, Ny+2, k] = U[i, 2, k]
        end
        @inbounds for k in 1:Nz+1, i in 1:Nx+2
            W[i, Ny+2, k] = W[i, 2, k]
        end
    end
    return nothing
end

# --- z sides (back, lo = true; front): W is normal, U and V tangential -----------------------

function z_side!(U, V, W, g::Grid3, bc::Union{NoSlip, FreeSlip}, lo::Bool, t)
    Nx, Ny, Nz, ax, ay = g.Nx, g.Ny, g.Nz, g.xaxis, g.yaxis
    f, gh, in = lo ? (1, 1, 2) : (Nz + 1, Nz + 2, Nz + 1)
    @inbounds for j in 1:Ny+2, i in 1:Nx+2
        W[i, j, f] = 0.0
    end
    @inbounds for j in 1:Ny+2, i in 1:Nx+1
        U[i, j, gh] = wall_ghost(bc, U[i, j, in], face_at(ax, i), cell_at(ay, j), t, 1)
    end
    @inbounds for j in 1:Ny+1, i in 1:Nx+2
        V[i, j, gh] = wall_ghost(bc, V[i, j, in], cell_at(ax, i), face_at(ay, j), t, 2)
    end
    return nothing
end

function z_side!(U, V, W, g::Grid3, ::Periodic, lo::Bool, t)
    Nx, Ny, Nz = g.Nx, g.Ny, g.Nz
    if lo
        @inbounds for j in 1:Ny+2, i in 1:Nx+2
            W[i, j, 1] = W[i, j, Nz+1]
        end
        @inbounds for j in 1:Ny+2, i in 1:Nx+1
            U[i, j, 1] = U[i, j, Nz+1]
        end
        @inbounds for j in 1:Ny+1, i in 1:Nx+2
            V[i, j, 1] = V[i, j, Nz+1]
        end
    else
        @inbounds for j in 1:Ny+2, i in 1:Nx+1
            U[i, j, Nz+2] = U[i, j, 2]
        end
        @inbounds for j in 1:Ny+1, i in 1:Nx+2
            V[i, j, Nz+2] = V[i, j, 2]
        end
    end
    return nothing
end
