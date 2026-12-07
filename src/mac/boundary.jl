# Wall BCs: normal velocity is zero on the wall, tangential velocity via ghost cells.
function apply_bc!(U::AbstractMatrix, V::AbstractMatrix, g::Grid, ulid)
    Nx, Ny = g.Nx, g.Ny
    U[1, :] .= 0.0;  U[Nx+1, :] .= 0.0
    V[:, 1] .= 0.0;  V[:, Ny+1] .= 0.0
    @inbounds for i in 1:Nx+1
        U[i, 1]    = -U[i, 2]                 # bottom wall, u = 0
        U[i, Ny+2] = 2ulid - U[i, Ny+1]       # moving lid, u = ulid
    end
    @inbounds for j in 1:Ny+1
        V[1, j]    = -V[2, j]                 # left wall, v = 0
        V[Nx+2, j] = -V[Nx+1, j]              # right wall, v = 0
    end
    return nothing
end
