# Boundary conditions on the MAC2 grid. Each side sets the normal velocity on the wall face and the
# tangential velocity's ghost cell; the type of condition determines what goes there.

function apply_bc!(U::AbstractMatrix, V::AbstractMatrix, g::Grid, bcs::NamedTuple, t)
    apply_south!(U, V, g, bcs.south, t)
    apply_north!(U, V, g, bcs.north, t)
    apply_west!(U, V, g, bcs.west, t)
    apply_east!(U, V, g, bcs.east, t)
    return nothing
end

# Backward-compatible form: ulid is the tangential velocity on the north wall (the lid).
function apply_bc!(U::AbstractMatrix, V::AbstractMatrix, g::Grid, ulid::Real)
    bcs = (south = NoSlip(), east = NoSlip(), north = NoSlip(ulid), west = NoSlip())
    apply_bc!(U, V, g, bcs, 0.0)
end

# --- South (y = 0): V is normal, U is tangential -------------------------------------------

function apply_south!(U, V, g::Grid, bc::NoSlip, t)
    Nx, Ny = g.Nx, g.Ny
    @inbounds V[:, 1] .= 0.0
    @inbounds for i in 1:Nx+1
        u_wall = bc.wall_velocity((i - 1) * g.dx, t)
        U[i, 1] = 2 * u_wall - U[i, 2]
    end
end

function apply_south!(U, V, g::Grid, ::FreeSlip, t)
    @inbounds V[:, 1] .= 0.0
    @inbounds for i in 1:g.Nx+1
        U[i, 1] = U[i, 2]
    end
end

function apply_south!(U, V, g::Grid, bc::Inflow, t)
    Nx, Ny = g.Nx, g.Ny
    @inbounds for i in 2:Nx+1
        u, v = bc.velocity((i - 1.5) * g.dx, t)
        V[i, 1] = v
    end
    @inbounds for i in 1:Nx+1
        u, _ = bc.velocity((i - 1) * g.dx, t)
        U[i, 1] = 2 * u - U[i, 2]
    end
end

function apply_south!(U, V, g::Grid, ::Outflow, t)
    Nx, Ny = g.Nx, g.Ny
    @inbounds for i in 2:Nx+1
        V[i, 1] = V[i, 2]
    end
    @inbounds for i in 1:Nx+1
        U[i, 1] = U[i, 2]
    end
end

function apply_south!(U, V, g::Grid, ::Periodic, t)
    Nx, Ny = g.Nx, g.Ny
    @inbounds for i in 1:Nx+1
        U[i, 1] = U[i, Ny+1]
    end
    @inbounds for i in 1:Nx+2
        V[i, 1] = V[i, Ny+1]
    end
end

# --- North (y = Ly): V is normal, U is tangential ------------------------------------------

function apply_north!(U, V, g::Grid, bc::NoSlip, t)
    Nx, Ny = g.Nx, g.Ny
    @inbounds V[:, Ny+1] .= 0.0
    @inbounds for i in 1:Nx+1
        u_wall = bc.wall_velocity((i - 1) * g.dx, t)
        U[i, Ny+2] = 2 * u_wall - U[i, Ny+1]
    end
end

function apply_north!(U, V, g::Grid, ::FreeSlip, t)
    Nx, Ny = g.Nx, g.Ny
    @inbounds V[:, Ny+1] .= 0.0
    @inbounds for i in 1:Nx+1
        U[i, Ny+2] = U[i, Ny+1]
    end
end

function apply_north!(U, V, g::Grid, bc::Inflow, t)
    Nx, Ny = g.Nx, g.Ny
    @inbounds for i in 2:Nx+1
        _, v = bc.velocity((i - 1.5) * g.dx, t)
        V[i, Ny+1] = v
    end
    @inbounds for i in 1:Nx+1
        u, _ = bc.velocity((i - 1) * g.dx, t)
        U[i, Ny+2] = 2 * u - U[i, Ny+1]
    end
end

function apply_north!(U, V, g::Grid, ::Outflow, t)
    Nx, Ny = g.Nx, g.Ny
    @inbounds for i in 2:Nx+1
        V[i, Ny+1] = V[i, Ny]
    end
    @inbounds for i in 1:Nx+1
        U[i, Ny+2] = U[i, Ny+1]
    end
end

function apply_north!(U, V, g::Grid, ::Periodic, t)
    Nx, Ny = g.Nx, g.Ny
    @inbounds for i in 1:Nx+1
        U[i, Ny+2] = U[i, 2]
    end
    @inbounds for i in 1:Nx+2
        V[i, Ny+1] = V[i, 1]
    end
end

# --- West (x = 0): U is normal, V is tangential --------------------------------------------

function apply_west!(U, V, g::Grid, bc::NoSlip, t)
    Nx, Ny = g.Nx, g.Ny
    @inbounds U[1, :] .= 0.0
    @inbounds for j in 1:Ny+1
        v_wall = bc.wall_velocity((j - 1) * g.dy, t)
        V[1, j] = 2 * v_wall - V[2, j]
    end
end

function apply_west!(U, V, g::Grid, ::FreeSlip, t)
    @inbounds U[1, :] .= 0.0
    @inbounds for j in 1:g.Ny+1
        V[1, j] = V[2, j]
    end
end

function apply_west!(U, V, g::Grid, bc::Inflow, t)
    Nx, Ny = g.Nx, g.Ny
    @inbounds for j in 2:Ny+1
        u, _ = bc.velocity((j - 1.5) * g.dy, t)
        U[1, j] = u
    end
    @inbounds for j in 1:Ny+1
        _, v = bc.velocity((j - 1) * g.dy, t)
        V[1, j] = 2 * v - V[2, j]
    end
end

function apply_west!(U, V, g::Grid, ::Outflow, t)
    Nx, Ny = g.Nx, g.Ny
    @inbounds for j in 2:Ny+1
        U[1, j] = U[2, j]
    end
    @inbounds for j in 1:Ny+1
        V[1, j] = V[2, j]
    end
end

function apply_west!(U, V, g::Grid, ::Periodic, t)
    Nx, Ny = g.Nx, g.Ny
    @inbounds for j in 1:Ny+2
        U[1, j] = U[Nx+1, j]
    end
    @inbounds for j in 1:Ny+1
        V[1, j] = V[Nx+1, j]
    end
end

# --- East (x = Lx): U is normal, V is tangential -------------------------------------------

function apply_east!(U, V, g::Grid, bc::NoSlip, t)
    Nx, Ny = g.Nx, g.Ny
    @inbounds U[Nx+1, :] .= 0.0
    @inbounds for j in 1:Ny+1
        v_wall = bc.wall_velocity((j - 1) * g.dy, t)
        V[Nx+2, j] = 2 * v_wall - V[Nx+1, j]
    end
end

function apply_east!(U, V, g::Grid, ::FreeSlip, t)
    Nx, Ny = g.Nx, g.Ny
    @inbounds U[Nx+1, :] .= 0.0
    @inbounds for j in 1:Ny+1
        V[Nx+2, j] = V[Nx+1, j]
    end
end

function apply_east!(U, V, g::Grid, bc::Inflow, t)
    Nx, Ny = g.Nx, g.Ny
    @inbounds for j in 2:Ny+1
        u, _ = bc.velocity((j - 1.5) * g.dy, t)
        U[Nx+1, j] = u
    end
    @inbounds for j in 1:Ny+1
        _, v = bc.velocity((j - 1) * g.dy, t)
        V[Nx+2, j] = 2 * v - V[Nx+1, j]
    end
end

function apply_east!(U, V, g::Grid, ::Outflow, t)
    Nx, Ny = g.Nx, g.Ny
    @inbounds for j in 2:Ny+1
        U[Nx+1, j] = U[Nx, j]
    end
    @inbounds for j in 1:Ny+1
        V[Nx+2, j] = V[Nx+1, j]
    end
end

function apply_east!(U, V, g::Grid, ::Periodic, t)
    Nx, Ny = g.Nx, g.Ny
    @inbounds for j in 1:Ny+2
        U[Nx+1, j] = U[1, j]
    end
    @inbounds for j in 1:Ny+1
        V[Nx+2, j] = V[2, j]
    end
end
