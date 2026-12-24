# Five-point Laplacians of u and v (viscosity is applied by the caller), as
# (east + west + r² north + r² south - (2 + 2r²) centre) / Δx² with r = Δx / Δy, on the unknown faces.
function laplacian!(Lu, Lv, U, V, g::UniformGrid)
    Nx, Ny = g.Nx, g.Ny
    ih2 = 1.0 / g.dx^2
    r2 = (g.dx / g.dy)^2
    c0 = 2 + 2r2
    (; west, east, south, north) = g.ends
    threaded_for(2:Ny+1, Nx * Ny) do j
        @inbounds for i in unknown_faces(west, east, Nx)
            ie, iw = face_index(west, east, Nx, i + 1), face_index(west, east, Nx, i - 1)
            Lu[i, j] = (U[ie, j] + U[iw, j] + r2 * U[i, j+1] + r2 * U[i, j-1] - c0 * U[i, j]) * ih2
        end
    end
    threaded_for(unknown_faces(south, north, Ny), Nx * Ny) do j
        jn, js = face_index(south, north, Ny, j + 1), face_index(south, north, Ny, j - 1)
        @inbounds for i in 2:Nx+1
            Lv[i, j] = (V[i+1, j] + V[i-1, j] + r2 * V[i, jn] + r2 * V[i, js] - c0 * V[i, j]) * ih2
        end
    end
    return nothing
end

# On a stretched grid, the divergence of the gradient over each control volume: every difference
# over the distance it spans (a cell's width or the gap between two centres, grid.jl), every net
# flux over the control volume's width. Beyond an open side the face is the mirror image of the one
# inside, and the cell between them the ghost, of the width of the cell inside; across a wrapped
# side, a period away. This is the operator the solver layer inverts (line_operator, solvers.jl).
function laplacian!(Lu, Lv, U, V, g::Grid)
    Nx, Ny, ax, ay = g.Nx, g.Ny, g.xaxis, g.yaxis
    (; west, east, south, north) = g.ends
    threaded_for(2:Ny+1, Nx * Ny) do j
        @inbounds for i in unknown_faces(west, east, Nx)
            ie, iw = face_index(west, east, Nx, i + 1), face_index(west, east, Nx, i - 1)
            lx = ((U[ie, j] - U[i, j]) / width(ax, i + 1) - (U[i, j] - U[iw, j]) / width(ax, i)) / gap(ax, i)
            ly = ((U[i, j+1] - U[i, j]) / gap(ay, j) - (U[i, j] - U[i, j-1]) / gap(ay, j - 1)) / width(ay, j)
            Lu[i, j] = lx + ly
        end
    end
    threaded_for(unknown_faces(south, north, Ny), Nx * Ny) do j
        jn, js = face_index(south, north, Ny, j + 1), face_index(south, north, Ny, j - 1)
        @inbounds for i in 2:Nx+1
            lx = ((V[i+1, j] - V[i, j]) / gap(ax, i) - (V[i, j] - V[i-1, j]) / gap(ax, i - 1)) / width(ax, i)
            ly = ((V[i, jn] - V[i, j]) / width(ay, j + 1) - (V[i, j] - V[i, js]) / width(ay, j)) / gap(ay, j)
            Lv[i, j] = lx + ly
        end
    end
    return nothing
end
