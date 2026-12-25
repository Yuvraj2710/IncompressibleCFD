# MAC2's operators in 3D, the 2D ones (convection.jl, diffusion.jl, pressure.jl) with a third
# direction: each net flux over the control volume's width along its direction, each difference
# over the distance it spans. Across a wrapped side a stencil reads the faces a period away
# (face_index, boundary.jl); beyond a wall, the ghosts apply_bc! set.

# Central convection in flux form, ∇·(u u) at the unknown faces. As in 2D the velocity carrying a
# flux across a control volume's side is the mean of the two values either side weighted by their
# cells' widths (flux_mean, grid.jl), so that the control volume balances mass when its cells do,
# and the convected value is the plain mean: kinetic energy is conserved on stretched cells too
# (Verstappen & Veldman 2003).
function convection!(Cu::Array{Float64, 3}, Cv::Array{Float64, 3}, Cw::Array{Float64, 3}, U, V, W, g::Grid3)
    Nx, Ny, Nz, ax, ay, az = g.Nx, g.Ny, g.Nz, g.xaxis, g.yaxis, g.zaxis
    (; west, east, south, north, back, front) = g.ends
    @inbounds for k in 2:Nz+1, j in 2:Ny+1, i in unknown_faces(west, east, Nx)
        ie, iw = face_index(west, east, Nx, i + 1), face_index(west, east, Nx, i - 1)
        u = U[i, j, k]
        ue = 0.5 * (u + U[ie, j, k]);   uw = 0.5 * (U[iw, j, k] + u)
        vn = flux_mean(ax, i, V[i, j, k], V[i+1, j, k]);     vs = flux_mean(ax, i, V[i, j-1, k], V[i+1, j-1, k])
        wf = flux_mean(ax, i, W[i, j, k], W[i+1, j, k]);     wb = flux_mean(ax, i, W[i, j, k-1], W[i+1, j, k-1])
        fn = vn * 0.5 * (u + U[i, j+1, k]);   fs = vs * 0.5 * (U[i, j-1, k] + u)
        ff = wf * 0.5 * (u + U[i, j, k+1]);   fb = wb * 0.5 * (U[i, j, k-1] + u)
        Cu[i, j, k] = (ue * ue - uw * uw) / gap(ax, i) + (fn - fs) / width(ay, j) + (ff - fb) / width(az, k)
    end
    @inbounds for k in 2:Nz+1, j in unknown_faces(south, north, Ny), i in 2:Nx+1
        jn, js = face_index(south, north, Ny, j + 1), face_index(south, north, Ny, j - 1)
        v = V[i, j, k]
        vn = 0.5 * (v + V[i, jn, k]);   vs = 0.5 * (V[i, js, k] + v)
        ue = flux_mean(ay, j, U[i, j, k], U[i, j+1, k]);     uw = flux_mean(ay, j, U[i-1, j, k], U[i-1, j+1, k])
        wf = flux_mean(ay, j, W[i, j, k], W[i, j+1, k]);     wb = flux_mean(ay, j, W[i, j, k-1], W[i, j+1, k-1])
        fe = ue * 0.5 * (v + V[i+1, j, k]);   fw = uw * 0.5 * (V[i-1, j, k] + v)
        ff = wf * 0.5 * (v + V[i, j, k+1]);   fb = wb * 0.5 * (V[i, j, k-1] + v)
        Cv[i, j, k] = (fe - fw) / width(ax, i) + (vn * vn - vs * vs) / gap(ay, j) + (ff - fb) / width(az, k)
    end
    @inbounds for k in unknown_faces(back, front, Nz), j in 2:Ny+1, i in 2:Nx+1
        kf, kb = face_index(back, front, Nz, k + 1), face_index(back, front, Nz, k - 1)
        w = W[i, j, k]
        wf = 0.5 * (w + W[i, j, kf]);   wb = 0.5 * (W[i, j, kb] + w)
        ue = flux_mean(az, k, U[i, j, k], U[i, j, k+1]);     uw = flux_mean(az, k, U[i-1, j, k], U[i-1, j, k+1])
        vn = flux_mean(az, k, V[i, j, k], V[i, j, k+1]);     vs = flux_mean(az, k, V[i, j-1, k], V[i, j-1, k+1])
        fe = ue * 0.5 * (w + W[i+1, j, k]);   fw = uw * 0.5 * (W[i-1, j, k] + w)
        fn = vn * 0.5 * (w + W[i, j+1, k]);   fs = vs * 0.5 * (W[i, j-1, k] + w)
        Cw[i, j, k] = (fe - fw) / width(ax, i) + (fn - fs) / width(ay, j) + (wf * wf - wb * wb) / gap(az, k)
    end
    return nothing
end

# The seven-point Laplacian of each component at its unknown faces: the divergence of the gradient
# over the control volume, which is the operator the solver layer inverts (helmholtz3.jl). On
# uniform cells, the familiar (east + west - 2 centre)/Δx² + … with the inverse squares computed once.
function laplacian!(Lu::Array{Float64, 3}, Lv::Array{Float64, 3}, Lw::Array{Float64, 3}, U, V, W, g::UniformGrid3)
    Nx, Ny, Nz = g.Nx, g.Ny, g.Nz
    cx, cy, cz = 1 / g.dx^2, 1 / g.dy^2, 1 / g.dz^2
    (; west, east, south, north, back, front) = g.ends
    @inbounds for k in 2:Nz+1, j in 2:Ny+1, i in unknown_faces(west, east, Nx)
        ie, iw = face_index(west, east, Nx, i + 1), face_index(west, east, Nx, i - 1)
        u = U[i, j, k]
        Lu[i, j, k] = (U[ie, j, k] + U[iw, j, k] - 2u) * cx + (U[i, j+1, k] + U[i, j-1, k] - 2u) * cy +
                      (U[i, j, k+1] + U[i, j, k-1] - 2u) * cz
    end
    @inbounds for k in 2:Nz+1, j in unknown_faces(south, north, Ny), i in 2:Nx+1
        jn, js = face_index(south, north, Ny, j + 1), face_index(south, north, Ny, j - 1)
        v = V[i, j, k]
        Lv[i, j, k] = (V[i+1, j, k] + V[i-1, j, k] - 2v) * cx + (V[i, jn, k] + V[i, js, k] - 2v) * cy +
                      (V[i, j, k+1] + V[i, j, k-1] - 2v) * cz
    end
    @inbounds for k in unknown_faces(back, front, Nz), j in 2:Ny+1, i in 2:Nx+1
        kf, kb = face_index(back, front, Nz, k + 1), face_index(back, front, Nz, k - 1)
        w = W[i, j, k]
        Lw[i, j, k] = (W[i+1, j, k] + W[i-1, j, k] - 2w) * cx + (W[i, j+1, k] + W[i, j-1, k] - 2w) * cy +
                      (W[i, j, kf] + W[i, j, kb] - 2w) * cz
    end
    return nothing
end

# On stretched cells: along a direction where the component lies on faces, the differences span
# cells and the net flux the gap across the face; along the others, the differences span gaps and
# the net flux the cell.
@inline second_face(a, A1, A0, Am, i) = ((A1 - A0) / width(a, i + 1) - (A0 - Am) / width(a, i)) / gap(a, i)
@inline second_cell(a, A1, A0, Am, i) = ((A1 - A0) / gap(a, i) - (A0 - Am) / gap(a, i - 1)) / width(a, i)

function laplacian!(Lu::Array{Float64, 3}, Lv::Array{Float64, 3}, Lw::Array{Float64, 3}, U, V, W, g::Grid3)
    Nx, Ny, Nz, ax, ay, az = g.Nx, g.Ny, g.Nz, g.xaxis, g.yaxis, g.zaxis
    (; west, east, south, north, back, front) = g.ends
    @inbounds for k in 2:Nz+1, j in 2:Ny+1, i in unknown_faces(west, east, Nx)
        ie, iw = face_index(west, east, Nx, i + 1), face_index(west, east, Nx, i - 1)
        u = U[i, j, k]
        Lu[i, j, k] = second_face(ax, U[ie, j, k], u, U[iw, j, k], i) + second_cell(ay, U[i, j+1, k], u, U[i, j-1, k], j) +
                      second_cell(az, U[i, j, k+1], u, U[i, j, k-1], k)
    end
    @inbounds for k in 2:Nz+1, j in unknown_faces(south, north, Ny), i in 2:Nx+1
        jn, js = face_index(south, north, Ny, j + 1), face_index(south, north, Ny, j - 1)
        v = V[i, j, k]
        Lv[i, j, k] = second_cell(ax, V[i+1, j, k], v, V[i-1, j, k], i) + second_face(ay, V[i, jn, k], v, V[i, js, k], j) +
                      second_cell(az, V[i, j, k+1], v, V[i, j, k-1], k)
    end
    @inbounds for k in unknown_faces(back, front, Nz), j in 2:Ny+1, i in 2:Nx+1
        kf, kb = face_index(back, front, Nz, k + 1), face_index(back, front, Nz, k - 1)
        w = W[i, j, k]
        Lw[i, j, k] = second_cell(ax, W[i+1, j, k], w, W[i-1, j, k], i) + second_cell(ay, W[i, j+1, k], w, W[i, j-1, k], j) +
                      second_face(az, W[i, j, kf], w, W[i, j, kb], k)
    end
    return nothing
end

# The divergence of each cell, the net flux through its six sides over its volume.
function divergence!(D::Array{Float64, 3}, U, V, W, g::Grid3)
    Nx, Ny, Nz, ax, ay, az = g.Nx, g.Ny, g.Nz, g.xaxis, g.yaxis, g.zaxis
    @inbounds for ck in 1:Nz, cj in 1:Ny, ci in 1:Nx
        i, j, k = ci + 1, cj + 1, ck + 1
        D[ci, cj, ck] = (U[i, j, k] - U[i-1, j, k]) / width(ax, i) + (V[i, j, k] - V[i, j-1, k]) / width(ay, j) +
                        (W[i, j, k] - W[i, j, k-1]) / width(az, k)
    end
    return nothing
end

# u += c ∇p on the unknown faces: the interior ones, and across a wrapped side the face on it, between
# the last cell and the first.
function add_pressure_gradient!(U::Array{Float64, 3}, V::Array{Float64, 3}, W::Array{Float64, 3}, P, g::Grid3, c)
    Nx, Ny, Nz, ax, ay, az = g.Nx, g.Ny, g.Nz, g.xaxis, g.yaxis, g.zaxis
    (; east, north, front) = g.ends
    @inbounds for k in 2:Nz+1, j in 2:Ny+1
        for i in 2:Nx
            U[i, j, k] += c * (P[i, j-1, k-1] - P[i-1, j-1, k-1]) / gap(ax, i)
        end
        east isa Wrapped && (U[Nx+1, j, k] += c * (P[1, j-1, k-1] - P[Nx, j-1, k-1]) / gap(ax, Nx + 1))
    end
    @inbounds for k in 2:Nz+1
        for j in 2:Ny, i in 2:Nx+1
            V[i, j, k] += c * (P[i-1, j, k-1] - P[i-1, j-1, k-1]) / gap(ay, j)
        end
        if north isa Wrapped
            for i in 2:Nx+1
                V[i, Ny+1, k] += c * (P[i-1, 1, k-1] - P[i-1, Ny, k-1]) / gap(ay, Ny + 1)
            end
        end
    end
    @inbounds for k in 2:Nz, j in 2:Ny+1, i in 2:Nx+1
        W[i, j, k] += c * (P[i-1, j-1, k] - P[i-1, j-1, k-1]) / gap(az, k)
    end
    if front isa Wrapped
        @inbounds for j in 2:Ny+1, i in 2:Nx+1
            W[i, j, Nz+1] += c * (P[i-1, j-1, 1] - P[i-1, j-1, Nz]) / gap(az, Nz + 1)
        end
    end
    return nothing
end
