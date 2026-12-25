# The viscous term of large-eddy simulation on MAC2's grid in 3D, ∇·[2ν S(u)] at the unknown faces,
# ν being viscosity(pb) plus the eddy viscosity of the problem's LESModel (les.jl). As in 2D
# (stress.jl) the stresses sit where the differences of the velocity fall: the normal ones, 2ν u_x,
# 2ν v_y and 2ν w_z, at the cell centres, and the shear ones on the cells' edges,
#   ν (u_y + v_x) on the xy-edge (i, j, k), at x-face i and y-face j, along the centre of cell k,
#   ν (u_z + w_x) on the xz-edge (i, j, k), at x-face i and z-face k, along the centre of cell j,
#   ν (v_z + w_y) on the yz-edge (i, j, k), at y-face j and z-face k, along the centre of cell i,
# each with the mean ν of the edge's four cells. The model gives the eddy viscosity at the cell
# centres from the velocity gradient there (cell_gradient). Beyond a side the ghost cells repeat the
# cell next to them, or the cell a period away beyond a periodic side. With a constant ν this is
# ν(∇²u + ∇(∇·u)), which is ν∇²u once the velocity is projected.
struct EddyViscosity3{M<:LESModel, D}
    model::M
    νc::Array{Float64, 3}       # ν + ν_t at the cell centres, ghosts included, (Nx+2) x (Ny+2) x (Nz+2)
    τxy::Array{Float64, 3}      # the shear stresses on the edges, (Nx+1) x (Ny+1) x (Nz+2) (cells k = 2 … Nz+1),
    τxz::Array{Float64, 3}      # (Nx+1) x (Ny+2) x (Nz+1) (cells j = 2 … Ny+1)
    τyz::Array{Float64, 3}      # and (Nx+2) x (Ny+1) x (Nz+1) (cells i = 2 … Nx+1)
    dyn::D                      # DynamicFields for the dynamic model, otherwise nothing
end

function EddyViscosity3(g::Grid3, model::LESModel)
    Nx, Ny, Nz = g.Nx, g.Ny, g.Nz
    return EddyViscosity3(model, zeros(Nx + 2, Ny + 2, Nz + 2), zeros(Nx + 1, Ny + 1, Nz + 2), zeros(Nx + 1, Ny + 2, Nz + 1),
                          zeros(Nx + 2, Ny + 1, Nz + 1), dynamic_fields(g, model))
end
dynamic_fields(g::Grid3, ::LESModel) = nothing

# The ghost cells of A, shaped like the cells with ghosts, take the value of the cell next to them,
# or of the cell a period away: along x first, then y, then z, so that the edges and corners follow.
function repeat_ghosts!(A::AbstractArray{Float64, 3}, g::Grid3)
    Nx, Ny, Nz = g.Nx, g.Ny, g.Nz
    (; west, east, south, north, back, front) = g.ends
    @inbounds for k in 2:Nz+1, j in 2:Ny+1
        A[1, j, k] = west isa Wrapped ? A[Nx+1, j, k] : A[2, j, k]
        A[Nx+2, j, k] = east isa Wrapped ? A[2, j, k] : A[Nx+1, j, k]
    end
    @inbounds for k in 2:Nz+1, i in 1:Nx+2
        A[i, 1, k] = south isa Wrapped ? A[i, Ny+1, k] : A[i, 2, k]
        A[i, Ny+2, k] = north isa Wrapped ? A[i, 2, k] : A[i, Ny+1, k]
    end
    @inbounds for j in 1:Ny+2, i in 1:Nx+2
        A[i, j, 1] = back isa Wrapped ? A[i, j, Nz+1] : A[i, j, 2]
        A[i, j, Nz+2] = front isa Wrapped ? A[i, j, 2] : A[i, j, Nz+1]
    end
    return nothing
end

# The velocity gradient at the centre of cell (i, j, k), G[a][b] = ∂u_a/∂x_b: along a component's
# own direction the difference of the faces either side, along the others the mean of the
# differences on the four edges around the cell, which the velocity's ghosts close at a wall.
@inline function cell_gradient(U, V, W, g::Grid3, i, j, k)
    ax, ay, az = g.xaxis, g.yaxis, g.zaxis
    @inbounds begin
        gxe, gxw, gyn, gys, gzf, gzb = gap(ax, i), gap(ax, i - 1), gap(ay, j), gap(ay, j - 1), gap(az, k), gap(az, k - 1)
        ux = (U[i, j, k] - U[i-1, j, k]) / width(ax, i)
        uy = ((U[i-1, j+1, k] - U[i-1, j, k] + U[i, j+1, k] - U[i, j, k]) / gyn +
              (U[i-1, j, k] - U[i-1, j-1, k] + U[i, j, k] - U[i, j-1, k]) / gys) / 4
        uz = ((U[i-1, j, k+1] - U[i-1, j, k] + U[i, j, k+1] - U[i, j, k]) / gzf +
              (U[i-1, j, k] - U[i-1, j, k-1] + U[i, j, k] - U[i, j, k-1]) / gzb) / 4
        vx = ((V[i+1, j-1, k] - V[i, j-1, k] + V[i+1, j, k] - V[i, j, k]) / gxe +
              (V[i, j-1, k] - V[i-1, j-1, k] + V[i, j, k] - V[i-1, j, k]) / gxw) / 4
        vy = (V[i, j, k] - V[i, j-1, k]) / width(ay, j)
        vz = ((V[i, j-1, k+1] - V[i, j-1, k] + V[i, j, k+1] - V[i, j, k]) / gzf +
              (V[i, j-1, k] - V[i, j-1, k-1] + V[i, j, k] - V[i, j, k-1]) / gzb) / 4
        wx = ((W[i+1, j, k-1] - W[i, j, k-1] + W[i+1, j, k] - W[i, j, k]) / gxe +
              (W[i, j, k-1] - W[i-1, j, k-1] + W[i, j, k] - W[i-1, j, k]) / gxw) / 4
        wy = ((W[i, j+1, k-1] - W[i, j, k-1] + W[i, j+1, k] - W[i, j, k]) / gyn +
              (W[i, j, k-1] - W[i, j-1, k-1] + W[i, j, k] - W[i, j-1, k]) / gys) / 4
        wz = (W[i, j, k] - W[i, j, k-1]) / width(az, k)
    end
    return ((ux, uy, uz), (vx, vy, vz), (wx, wy, wz))
end

@inline cell_widths(g::Grid3, i, j, k) = (width(g.xaxis, i), width(g.yaxis, j), width(g.zaxis, k))

# ν + ν_t at the cell centres from the velocity's ghosts as apply_bc! sets them; returns the largest.
function eddy_viscosity!(ev::EddyViscosity3, U, V, W, g::Grid3, ν)
    model, νc = ev.model, ev.νc
    @inbounds for k in 2:g.Nz+1, j in 2:g.Ny+1, i in 2:g.Nx+1
        νc[i, j, k] = ν + eddy_viscosity(model, cell_gradient(U, V, W, g, i, j, k), cell_widths(g, i, j, k), centre(g, i, j, k))
    end
    repeat_ghosts!(νc, g)
    return maximum(νc)
end

# Su, Sv, Sw = ∇·[2ν S(u)] at the unknown faces, the net flux of each component's stresses over its
# control volume, from the viscosity eddy_viscosity! left in ev.
function viscous_stress!(Su, Sv, Sw, ev::EddyViscosity3, U, V, W, g::Grid3)
    Nx, Ny, Nz, ax, ay, az = g.Nx, g.Ny, g.Nz, g.xaxis, g.yaxis, g.zaxis
    (; west, east, south, north, back, front) = g.ends
    (; νc, τxy, τxz, τyz) = ev
    @inbounds for k in 2:Nz+1, j in 1:Ny+1, i in 1:Nx+1
        ν = (νc[i, j, k] + νc[i+1, j, k] + νc[i, j+1, k] + νc[i+1, j+1, k]) / 4
        τxy[i, j, k] = ν * ((U[i, j+1, k] - U[i, j, k]) / gap(ay, j) + (V[i+1, j, k] - V[i, j, k]) / gap(ax, i))
    end
    @inbounds for k in 1:Nz+1, j in 2:Ny+1, i in 1:Nx+1
        ν = (νc[i, j, k] + νc[i+1, j, k] + νc[i, j, k+1] + νc[i+1, j, k+1]) / 4
        τxz[i, j, k] = ν * ((U[i, j, k+1] - U[i, j, k]) / gap(az, k) + (W[i+1, j, k] - W[i, j, k]) / gap(ax, i))
    end
    @inbounds for k in 1:Nz+1, j in 1:Ny+1, i in 2:Nx+1
        ν = (νc[i, j, k] + νc[i, j+1, k] + νc[i, j, k+1] + νc[i, j+1, k+1]) / 4
        τyz[i, j, k] = ν * ((V[i, j, k+1] - V[i, j, k]) / gap(az, k) + (W[i, j+1, k] - W[i, j, k]) / gap(ay, j))
    end
    @inbounds for k in 2:Nz+1, j in 2:Ny+1, i in unknown_faces(west, east, Nx)
        ie, iw = face_index(west, east, Nx, i + 1), face_index(west, east, Nx, i - 1)
        u = U[i, j, k]
        fe = 2νc[i+1, j, k] * (U[ie, j, k] - u) / width(ax, i + 1)
        fw = 2νc[i, j, k] * (u - U[iw, j, k]) / width(ax, i)
        Su[i, j, k] = (fe - fw) / gap(ax, i) + (τxy[i, j, k] - τxy[i, j-1, k]) / width(ay, j) +
                      (τxz[i, j, k] - τxz[i, j, k-1]) / width(az, k)
    end
    @inbounds for k in 2:Nz+1, j in unknown_faces(south, north, Ny), i in 2:Nx+1
        jn, js = face_index(south, north, Ny, j + 1), face_index(south, north, Ny, j - 1)
        v = V[i, j, k]
        fn = 2νc[i, j+1, k] * (V[i, jn, k] - v) / width(ay, j + 1)
        fs = 2νc[i, j, k] * (v - V[i, js, k]) / width(ay, j)
        Sv[i, j, k] = (τxy[i, j, k] - τxy[i-1, j, k]) / width(ax, i) + (fn - fs) / gap(ay, j) +
                      (τyz[i, j, k] - τyz[i, j, k-1]) / width(az, k)
    end
    @inbounds for k in unknown_faces(back, front, Nz), j in 2:Ny+1, i in 2:Nx+1
        kf, kb = face_index(back, front, Nz, k + 1), face_index(back, front, Nz, k - 1)
        w = W[i, j, k]
        ff = 2νc[i, j, k+1] * (W[i, j, kf] - w) / width(az, k + 1)
        fb = 2νc[i, j, k] * (w - W[i, j, kb]) / width(az, k)
        Sw[i, j, k] = (τxz[i, j, k] - τxz[i-1, j, k]) / width(ax, i) + (τyz[i, j, k] - τyz[i, j-1, k]) / width(ay, j) +
                      (ff - fb) / gap(az, k)
    end
    return nothing
end

# The dynamic model's fields (les.jl). The test filter is the box filter of twice the cells' width,
# along each direction the weights (1/4, 1/2, 1/4) on a cell and its two neighbours (whatever their
# widths), the ghosts standing beyond the sides; Ŝ is the filtered S. All live at the cell centres.
struct DynamicFields
    u::Array{Float64, 4}        # the velocity at the cell centres, ghosts included, by component
    S::Array{Float64, 4}        # the rate of strain there, S11, S22, S33, S12, S13, S23
    D::Array{Float64, 3}        # Δ²|S|
    F::Array{Float64, 4}        # the filtered velocity (1:3) and rate of strain (4:9) at the interior cells
    A::Array{Float64, 3}        # a product to filter, ghosts included
    T1::Array{Float64, 3}       # the filter's passes along x and y
    T2::Array{Float64, 3}
    Luu::Array{Float64, 3}      # the filtered products u_a u_b and Δ²|S| S_ab, interior
    Mss::Array{Float64, 3}
    H::Array{Float64, 3}        # 2Δ̂²|Ŝ|, interior
    ML::Array{Float64, 3}       # M:L, M:M and the traces of M and L, interior
    MM::Array{Float64, 3}
    trM::Array{Float64, 3}
    trL::Array{Float64, 3}
end
function dynamic_fields(g::Grid3, ::DynamicSmagorinsky)
    n, m = (g.Nx + 2, g.Ny + 2, g.Nz + 2), (g.Nx, g.Ny, g.Nz)
    return DynamicFields(zeros(n..., 3), zeros(n..., 6), zeros(n), zeros(m..., 9), zeros(n), zeros(n), zeros(n),
                         zeros(m), zeros(m), zeros(m), zeros(m), zeros(m), zeros(m), zeros(m))
end

# B = the test filter of A at the interior cells (B indexed from 1), A's ghosts set.
function test_filter!(B, A, T1, T2, g::Grid3)
    Nx, Ny, Nz = g.Nx, g.Ny, g.Nz
    @inbounds for k in 1:Nz+2, j in 1:Ny+2, i in 2:Nx+1
        T1[i, j, k] = (A[i-1, j, k] + 2A[i, j, k] + A[i+1, j, k]) / 4
    end
    @inbounds for k in 1:Nz+2, j in 2:Ny+1, i in 2:Nx+1
        T2[i, j, k] = (T1[i, j-1, k] + 2T1[i, j, k] + T1[i, j+1, k]) / 4
    end
    @inbounds for k in 2:Nz+1, j in 2:Ny+1, i in 2:Nx+1
        B[i-1, j-1, k-1] = (T2[i, j, k-1] + 2T2[i, j, k] + T2[i, j, k+1]) / 4
    end
    return nothing
end

# Replace A by its mean along each dimension d with averaged[d].
function average_along!(A, averaged)
    n1, n2, n3 = size(A)
    if averaged[1]
        @inbounds for k in 1:n3, j in 1:n2
            m = 0.0
            for i in 1:n1; m += A[i, j, k]; end
            for i in 1:n1; A[i, j, k] = m / n1; end
        end
    end
    if averaged[2]
        @inbounds for k in 1:n3, i in 1:n1
            m = 0.0
            for j in 1:n2; m += A[i, j, k]; end
            for j in 1:n2; A[i, j, k] = m / n2; end
        end
    end
    if averaged[3]
        @inbounds for j in 1:n2, i in 1:n1
            m = 0.0
            for k in 1:n3; m += A[i, j, k]; end
            for k in 1:n3; A[i, j, k] = m / n3; end
        end
    end
    return nothing
end

# The pairs (a, b) of the rate of strain's components in DynamicFields.S, and their weights in a
# double contraction (the off-diagonal ones count twice).
const STRAIN_PAIRS = ((1, 1), (2, 2), (3, 3), (1, 2), (1, 3), (2, 3))
const STRAIN_WEIGHTS = (1.0, 1.0, 1.0, 2.0, 2.0, 2.0)

function eddy_viscosity!(ev::EddyViscosity3{DynamicSmagorinsky}, U, V, W, g::Grid3, ν)
    Nx, Ny, Nz = g.Nx, g.Ny, g.Nz
    m, νc, f = ev.model, ev.νc, ev.dyn
    (; u, S, D, F, A, T1, T2, Luu, Mss, H, ML, MM, trM, trL) = f
    @inbounds for k in 2:Nz+1, j in 2:Ny+1, i in 2:Nx+1
        G = cell_gradient(U, V, W, g, i, j, k)
        for (s, (a, b)) in enumerate(STRAIN_PAIRS)
            S[i, j, k, s] = (G[a][b] + G[b][a]) / 2
        end
        D[i, j, k] = filter_width(cell_widths(g, i, j, k))^2 * sqrt(2 * strain_squared(G))
        u[i, j, k, 1] = (U[i-1, j, k] + U[i, j, k]) / 2
        u[i, j, k, 2] = (V[i, j-1, k] + V[i, j, k]) / 2
        u[i, j, k, 3] = (W[i, j, k-1] + W[i, j, k]) / 2
    end
    repeat_ghosts!(D, g)
    for c in 1:3
        repeat_ghosts!(view(u, :, :, :, c), g)
        test_filter!(view(F, :, :, :, c), view(u, :, :, :, c), T1, T2, g)
    end
    for s in 1:6
        repeat_ghosts!(view(S, :, :, :, s), g)
        test_filter!(view(F, :, :, :, 3 + s), view(S, :, :, :, s), T1, T2, g)
    end
    @inbounds for k in 1:Nz, j in 1:Ny, i in 1:Nx
        Ŝ2 = 0.0
        for s in 1:6
            Ŝ2 += STRAIN_WEIGHTS[s] * F[i, j, k, 3+s]^2
        end
        H[i, j, k] = 8 * filter_width(cell_widths(g, i + 1, j + 1, k + 1))^2 * sqrt(2Ŝ2)
    end
    fill!(ML, 0.0); fill!(MM, 0.0); fill!(trM, 0.0); fill!(trL, 0.0)
    for (s, (a, b)) in enumerate(STRAIN_PAIRS)
        A .= view(u, :, :, :, a) .* view(u, :, :, :, b)
        test_filter!(Luu, A, T1, T2, g)
        A .= D .* view(S, :, :, :, s)
        test_filter!(Mss, A, T1, T2, g)
        w = STRAIN_WEIGHTS[s]
        @inbounds for k in 1:Nz, j in 1:Ny, i in 1:Nx
            M = 2Mss[i, j, k] - H[i, j, k] * F[i, j, k, 3+s]
            L = Luu[i, j, k] - F[i, j, k, a] * F[i, j, k, b]
            ML[i, j, k] += w * M * L
            MM[i, j, k] += w * M^2
            if a == b
                trM[i, j, k] += M
                trL[i, j, k] += L
            end
        end
    end
    @. ML -= trM * trL / 3              # M:L^d = M:L - tr(M) tr(L)/3
    average_along!(ML, m.averaged)
    average_along!(MM, m.averaged)
    @inbounds for k in 2:Nz+1, j in 2:Ny+1, i in 2:Nx+1
        mm, ml = MM[i-1, j-1, k-1], ML[i-1, j-1, k-1]
        C = mm > 0 ? clamp(ml / mm, 0.0, m.max_coefficient) : 0.0
        νc[i, j, k] = ν + C * D[i, j, k]
    end
    repeat_ghosts!(νc, g)
    return maximum(νc)
end
