# Five-point Laplacians of u and v (viscosity is applied by the caller), as
# (east + west + r² north + r² south - (2 + 2r²) centre) / Δx² with r = Δx / Δy, on the unknown faces.
function laplacian!(Lu, Lv, U, V, g::Grid)
    Nx, Ny = g.Nx, g.Ny
    ih2 = 1.0 / g.dx^2
    r2 = (g.dx / g.dy)^2
    c0 = 2 + 2r2
    (; west, east, south, north) = g.ends
    @inbounds for j in 2:Ny+1, i in unknown_faces(west, east, Nx)
        ie, iw = face_index(west, east, Nx, i + 1), face_index(west, east, Nx, i - 1)
        Lu[i, j] = (U[ie, j] + U[iw, j] + r2 * U[i, j+1] + r2 * U[i, j-1] - c0 * U[i, j]) * ih2
    end
    @inbounds for j in unknown_faces(south, north, Ny), i in 2:Nx+1
        jn, js = face_index(south, north, Ny, j + 1), face_index(south, north, Ny, j - 1)
        Lv[i, j] = (V[i+1, j] + V[i-1, j] + r2 * V[i, jn] + r2 * V[i, js] - c0 * V[i, j]) * ih2
    end
    return nothing
end
