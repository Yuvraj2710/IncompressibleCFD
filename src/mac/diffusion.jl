# Five-point Laplacians of u and v (viscosity is applied by the caller), as
# (east + west + r² north + r² south - (2 + 2r²) centre) / Δx² with r = Δx / Δy.
function laplacian!(Lu, Lv, U, V, g::Grid)
    Nx, Ny = g.Nx, g.Ny
    ih2 = 1.0 / g.dx^2
    r2 = (g.dx / g.dy)^2
    c0 = 2 + 2r2
    @inbounds for j in 2:Ny+1, i in 2:Nx
        Lu[i, j] = (U[i+1, j] + U[i-1, j] + r2 * U[i, j+1] + r2 * U[i, j-1] - c0 * U[i, j]) * ih2
    end
    @inbounds for j in 2:Ny, i in 2:Nx+1
        Lv[i, j] = (V[i+1, j] + V[i-1, j] + r2 * V[i, j+1] + r2 * V[i, j-1] - c0 * V[i, j]) * ih2
    end
    return nothing
end
