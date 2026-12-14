# The viscous term with a variable viscosity on the MAC2 grid, ∇·[2ν S(u)] at the unknown faces.
# The stresses sit where the differences of U and V fall: the normal ones, 2ν u_x and 2ν v_y, at
# the cell centres, and the shear stress ν (u_y + v_x) at the nodes, the cells' corners,
#   node (i, j) at faces i and j, ((i-1)Δx, (j-1)Δy) on a uniform grid, i = 1 … Nx+1, j = 1 … Ny+1,
# so that U[i, j] lies between the cells (i, j) and (i+1, j) and the nodes (i, j-1) and (i, j), and
# V[i, j] between the cells (i, j) and (i, j+1) and the nodes (i-1, j) and (i, j). The viscosity at
# each of these places is the model's, with the strain rate γ̇ = √(2u_x² + 2v_y² + s²), s = u_y + v_x:
# at a cell, s² is the mean over its four corners; at a node, 2u_x² + 2v_y² is the mean over its
# four cells. Beyond a side the ghost cells repeat the cell next to them (the cell a period away
# beyond a periodic side), both for that mean and for the viscosity of the normal stress on an
# outflow, where the velocity beyond is its mirror image, as for the Laplacian (face_index). With a
# constant ν this is ν(∇²u + ∇(∇·u)), which is ν∇²u once the velocity is projected, but at the
# faces on an outflow.
struct ViscosityFields
    νc::Matrix{Float64}         # ν at the cell centres, ghosts included, (Nx+2) x (Ny+2)
    νn::Matrix{Float64}         # ν at the nodes, (Nx+1) x (Ny+1)
    q::Matrix{Float64}          # 2u_x² + 2v_y² at the cell centres, ghosts included
    s::Matrix{Float64}          # u_y + v_x at the nodes
end
ViscosityFields(g::Grid) = ViscosityFields(zeros(g.Nx + 2, g.Ny + 2), zeros(g.Nx + 1, g.Ny + 1),
                                           zeros(g.Nx + 2, g.Ny + 2), zeros(g.Nx + 1, g.Ny + 1))

# The ghost cells of A (shaped like a scalar, (Nx+2) x (Ny+2)) take the value of the cell next to
# them, or of the cell a period away; west and east first, so that the corners follow.
function repeat_ghosts!(A, g::Grid)
    Nx, Ny = g.Nx, g.Ny
    (; west, east, south, north) = g.ends
    @inbounds for j in 2:Ny+1
        A[1, j] = west isa Wrapped ? A[Nx+1, j] : A[2, j]
        A[Nx+2, j] = east isa Wrapped ? A[2, j] : A[Nx+1, j]
    end
    @inbounds for i in 1:Nx+2
        A[i, 1] = south isa Wrapped ? A[i, Ny+1] : A[i, 2]
        A[i, Ny+2] = north isa Wrapped ? A[i, 2] : A[i, Ny+1]
    end
    return nothing
end

# The viscosity of `model` at time t at the cell centres and the nodes, from the velocity's ghosts
# as apply_bc! sets them; returns the largest.
function viscosity!(vf::ViscosityFields, U, V, g::Grid, model, t)
    Nx, Ny, ax, ay = g.Nx, g.Ny, g.xaxis, g.yaxis
    (; νc, νn, q, s) = vf
    @inbounds for j in 1:Ny+1, i in 1:Nx+1
        s[i, j] = (U[i, j+1] - U[i, j]) / gap(ay, j) + (V[i+1, j] - V[i, j]) / gap(ax, i)
    end
    @inbounds for j in 2:Ny+1, i in 2:Nx+1
        ux, vy = (U[i, j] - U[i-1, j]) / width(ax, i), (V[i, j] - V[i, j-1]) / width(ay, j)
        q[i, j] = 2ux^2 + 2vy^2
        s2 = (s[i-1, j-1]^2 + s[i, j-1]^2 + s[i-1, j]^2 + s[i, j]^2) / 4
        νc[i, j] = model(centre(g, i, j)..., t, sqrt(q[i, j] + s2))
    end
    repeat_ghosts!(q, g)
    repeat_ghosts!(νc, g)
    @inbounds for j in 1:Ny+1, i in 1:Nx+1
        q4 = (q[i, j] + q[i+1, j] + q[i, j+1] + q[i+1, j+1]) / 4
        νn[i, j] = model(face_at(ax, i), face_at(ay, j), t, sqrt(q4 + s[i, j]^2))
    end
    return max(maximum(νc), maximum(νn))
end

# Su, Sv = ∇·[2ν S(u)] at the unknown faces, as (fe - fw + r fn - r fs) / Δx with Δx and Δy the
# control volume's widths, r = Δx / Δy, from the viscosity and shear rates viscosity! left in vf.
function viscous_stress!(Su, Sv, vf::ViscosityFields, U, V, g::Grid)
    Nx, Ny, ax, ay = g.Nx, g.Ny, g.xaxis, g.yaxis
    (; νc, νn, s) = vf
    (; west, east, south, north) = g.ends
    @inbounds for j in 2:Ny+1, i in unknown_faces(west, east, Nx)
        ie, iw = face_index(west, east, Nx, i + 1), face_index(west, east, Nx, i - 1)
        fe = 2νc[i+1, j] * (U[ie, j] - U[i, j]) / width(ax, i + 1)
        fw = 2νc[i, j] * (U[i, j] - U[iw, j]) / width(ax, i)
        dx = gap(ax, i)
        r = dx / width(ay, j)
        Su[i, j] = (fe - fw + r * (νn[i, j] * s[i, j]) - r * (νn[i, j-1] * s[i, j-1])) / dx
    end
    @inbounds for j in unknown_faces(south, north, Ny), i in 2:Nx+1
        jn, js = face_index(south, north, Ny, j + 1), face_index(south, north, Ny, j - 1)
        fn = 2νc[i, j+1] * (V[i, jn] - V[i, j]) / width(ay, j + 1)
        fs = 2νc[i, j] * (V[i, j] - V[i, js]) / width(ay, j)
        dx = width(ax, i)
        r = dx / gap(ay, j)
        Sv[i, j] = (νn[i, j] * s[i, j] - νn[i-1, j] * s[i-1, j] + r * fn - r * fs) / dx
    end
    return nothing
end
