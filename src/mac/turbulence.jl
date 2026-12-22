# The k-ε models (turbulence.jl) on the MAC2 grid. k and ε sit at the cell centres with a ghost
# layer, as the transported scalars do (scalar_transport.jl), the ghosts carrying each side's
# condition; the corner ghosts follow from the sides', so that every node has four cells around it.
#
# The momentum takes the stress of viscosity ν + ν_t (stress.jl): ν_t at every cell, ghosts
# included, and at a node the mean of the four cells around it. The standard model's ν_t is
# Cμ k²/ε at the ghosts too. On a no-slip wall with wall functions a node takes the wall's
# viscosity instead (wall_viscosity, from k at the node, the mean of the two cells either side of it
# along the wall), so that with the velocity's mirror ghosts the shear stress there is the log
# law's. Elsewhere a Dirichlet side's ghosts make the mean at its nodes the side's own value to
# second order. A low-Reynolds-number model's ν_t vanishes with k on a wall, where the ghosts' k and
# ε̃ are the negatives of the cells', so its ghosts take ν_t's mirror image instead (low_re_viscosity!).
#
# After each step of the flow, k and ε take a step of their own with the new velocity, of length dt
# or, where convection and diffusion would need less, in as many equal substeps as they need: their
# convection (the model's scheme, in the transported scalars' form), diffusion (with ν + ν_t/σ at a
# face the mean of the two cells either side) and production P = ν_t γ̇² explicit, γ̇² as for the
# viscosity models, and their destruction implicit at the rate ε/k of the substep's start,
#   k' = (k + h (-∇·(uk) + D_k + P)) / (1 + h ε/k),
#   ε' = (ε + h (-∇·(uε) + D_ε + C1 (ε/k) P)) / (1 + h C2 ε/k),
# which keeps both positive where the explicit part does. With wall functions the cells next to a
# no-slip wall take the log law's production, from the shear stress the momentum sees at the two
# wall nodes of the cell, and its ε, from their new k; a cell next to two walls takes the larger of
# each. A low-Reynolds-number model takes the same step with its damping functions, its D as a
# rate D/k of k's destruction and its E explicitly, except Chien's, -2ν (ε̃/d²) exp(-y⁺/2), which
# destroys ε̃ at the rate 2ν exp(-y⁺/2)/d² (near_wall_terms). Its grids are fine next to the walls,
# where explicit diffusion would need substeps of order Δy²/ν, so its diffusion across y is implicit
# along with the destruction, a tridiagonal system for each column (implicit_y!), and the substeps
# follow the rest. The turbulence lags the flow by a step and is first order in time: the models are
# for steady flows, for which simulate waits until k and ε are steady too.
#
# The sides of solid blocks (mac/solids.jl) are no-slip walls with wall functions, as the domain's
# are: k and ε have no flux through them (open_face; the solid cells next to the fluid hold ghosts
# for the convection's limiters, solid_ghosts!), the nodes along them take the wall's viscosity and
# the cells next to them the log law's production and ε. The solid cells take no step.

# The state's k and ε, each at the cells with their ghosts.
turbulence_arrays(g::Grid, ::AbstractKEpsilon) = (k = zeros(g.Nx + 2, g.Ny + 2), ε = zeros(g.Nx + 2, g.Ny + 2))

struct TurbulenceFields{BK, BE, L}
    bk::BK                      # the conditions of k on each side
    bε::BE                      # and of ε
    νt::Matrix{Float64}         # ν_t at the cells, ghosts included
    G::Matrix{Float64}          # γ̇² at the cells
    s::Matrix{Float64}          # u_y + v_x at the nodes
    P::Matrix{Float64}          # k's production at the cells
    εwall::Matrix{Float64}      # 1/(κ y_p) Cμ^(3/4) at a cell next to a wall with wall functions, else 0
    Kk::Matrix{Float64}         # convection of k and of ε
    Kε::Matrix{Float64}
    knew::Matrix{Float64}
    εnew::Matrix{Float64}
    kold::Matrix{Float64}       # k and ε before the step, for the residual
    εold::Matrix{Float64}
    Sk::Matrix{Float64}         # the model's sources of k and ε at the step's start, if it has any
    Sε::Matrix{Float64}
    B::Matrix{Float64}          # with a buoyant scalar, k's buoyant production per unit of ν_t and
    B3::Matrix{Float64}         # its part that ε takes (buoyancy_production!) at the cells, else empty
    extra::L                    # a low-Reynolds-number model's own arrays (model_fields), or nothing
end

turbulence_fields(g::Grid, m::AbstractKEpsilon, pb) = TurbulenceFields(g, m, boundary_conditions(pb), has_buoyancy(pb))

function TurbulenceFields(g::Grid, m::AbstractKEpsilon, flow, buoyant = false)
    bcs = turbulence_bcs(m, flow)
    z() = zeros(g.Nx + 2, g.Ny + 2)
    n = m.sources === nothing ? 0 : 1
    b = buoyant ? 1 : 0
    return TurbulenceFields(bcs.k, bcs.ε, z(), z(), zeros(g.Nx + 1, g.Ny + 1), z(), z(), z(), z(), z(), z(), z(), z(),
                            zeros(n * (g.Nx + 2), n * (g.Ny + 2)), zeros(n * (g.Nx + 2), n * (g.Ny + 2)),
                            zeros(b * (g.Nx + 2), b * (g.Ny + 2)), zeros(b * (g.Nx + 2), b * (g.Ny + 2)),
                            model_fields(g, m, flow))
end

model_fields(g::Grid, ::KEpsilon, flow) = nothing
# Launder and Sharma's model: √k with ghosts for D, |∇∇u|² at the cells for E, and the velocity at
# the cell centres, ghosts included, for |∇∇u|².
model_fields(g::Grid, ::LaunderSharmaKEpsilon, flow) =
    (rk = zeros(g.Nx + 2, g.Ny + 2), H = zeros(g.Nx + 2, g.Ny + 2), uc = zeros(g.Nx + 2, g.Ny + 2),
     vc = zeros(g.Nx + 2, g.Ny + 2), line_arrays(g)...)
# Chien's: the distance d from each cell's centre to the nearest no-slip wall (Inf without one), and
# which wall that is (1 to 4 for south, north, west and east; 0 for none), the friction velocity
# along each wall at the cells next to it (row 1 to 4 of uτ, by cell index along the wall), and y⁺.
function model_fields(g::Grid, ::ChienKEpsilon, flow)
    Nx, Ny = g.Nx, g.Ny
    ((flow.south isa NoSlip || flow.north isa NoSlip) && Ny < 4 || (flow.west isa NoSlip || flow.east isa NoSlip) && Nx < 4) &&
        throw(ArgumentError("Chien's model takes u_τ from the three cells nearest a wall: it needs at least 4 cells across " *
                            "the walls; got $Nx × $Ny"))
    d, near = fill(Inf, Nx + 2, Ny + 2), zeros(Int8, Nx + 2, Ny + 2)
    walls = (flow.south isa NoSlip, flow.north isa NoSlip, flow.west isa NoSlip, flow.east isa NoSlip)
    for j in 2:Ny+1, i in 2:Nx+1
        x, y = centre(g, i, j)
        for (w, dist) in enumerate((y, g.Ly - y, x, g.Lx - x))
            if walls[w] && dist < d[i, j]
                d[i, j], near[i, j] = dist, w
            end
        end
    end
    return (; d, near, uτ = zeros(4, max(Nx, Ny) + 2), yp = fill(Inf, Nx + 2, Ny + 2), line_arrays(g)...)
end
# Every low-Reynolds-number model's: the factors of k's and ε̃'s point-implicit destruction at the
# cells, and the columns' tridiagonal systems (implicit_y!).
line_arrays(g::Grid) = (ak = zeros(g.Nx + 2, g.Ny + 2), aε = zeros(g.Nx + 2, g.Ny + 2), lo = zeros(g.Ny + 2),
                        di = zeros(g.Ny + 2), up = zeros(g.Ny + 2), r = zeros(g.Ny + 2), d2 = zeros(g.Ny + 2),
                        z = zeros(g.Ny + 2))

# The ghosts of k (or ε): each side's condition (scalar_bc!), then the corners: a period away along a
# periodic side, otherwise extrapolated linearly from the three cells next to the corner; then those
# in the solid blocks.
function turbulence_bc!(C, g::Grid, bcs, t)
    scalar_bc!(C, g, bcs, t)
    Nx, Ny = g.Nx, g.Ny
    for (i, j, iin, jin, iw) in ((1, 1, 2, 2, Nx + 1), (Nx + 2, 1, Nx + 1, 2, 2), (1, Ny + 2, 2, Ny + 1, Nx + 1),
                                 (Nx + 2, Ny + 2, Nx + 1, Ny + 1, 2))
        jw = j == 1 ? Ny + 1 : 2
        if bcs.west isa Periodic
            C[i, j] = C[iw, j]
        elseif bcs.south isa Periodic
            C[i, j] = C[i, jw]
        else
            C[i, j] = C[i, jin] + C[iin, j] - C[iin, jin]
        end
    end
    solid_ghosts!(C, g.solids)
    return nothing
end

# A low-Reynolds-number model's ghosts beyond a no-slip wall where the field has a Dirichlet
# condition: the value at the ghost's centre of the parabola through the wall's value (the mean of
# the mirror ghost and the cell, as scalar_bc! leaves them) and the two cells nearest, at distances
# n₁ and n₂ from the wall. That is exact for the n² that k follows at a wall, where the mirror image
# would make the diffusive flux through the wall 2νk/h instead of zero: an error of order one in the
# cells next to the wall, which the models' terms there amplify. The corners stay as turbulence_bc!
# leaves them; nothing of a low-Reynolds-number model reads them.
function wall_ghosts!(C, g::Grid, bcs, flow)
    Nx, Ny, ax, ay = g.Nx, g.Ny, g.xaxis, g.yaxis
    ghost(c1, c2, cg, n1, n2) = 2(n1 + n2) / n2 * (cg + c1) / 2 - (n1 + n2) / (n2 - n1) * c1 + 2n1^2 / (n2 * (n2 - n1)) * c2
    if flow.south isa NoSlip && bcs.south isa Dirichlet
        n1, n2 = width(ay, 2) / 2, width(ay, 2) + width(ay, 3) / 2
        @inbounds for i in 2:Nx+1
            C[i, 1] = ghost(C[i, 2], C[i, 3], C[i, 1], n1, n2)
        end
    end
    if flow.north isa NoSlip && bcs.north isa Dirichlet
        n1, n2 = width(ay, Ny + 1) / 2, width(ay, Ny + 1) + width(ay, Ny) / 2
        @inbounds for i in 2:Nx+1
            C[i, Ny+2] = ghost(C[i, Ny+1], C[i, Ny], C[i, Ny+2], n1, n2)
        end
    end
    if flow.west isa NoSlip && bcs.west isa Dirichlet
        n1, n2 = width(ax, 2) / 2, width(ax, 2) + width(ax, 3) / 2
        @inbounds for j in 2:Ny+1
            C[1, j] = ghost(C[2, j], C[3, j], C[1, j], n1, n2)
        end
    end
    if flow.east isa NoSlip && bcs.east isa Dirichlet
        n1, n2 = width(ax, Nx + 1) / 2, width(ax, Nx + 1) + width(ax, Nx) / 2
        @inbounds for j in 2:Ny+1
            C[Nx+2, j] = ghost(C[Nx+1, j], C[Nx, j], C[Nx+2, j], n1, n2)
        end
    end
    return nothing
end

# The ghosts of k or ε as the model takes them.
model_bc!(C, g::Grid, bcs, flow, t, ::KEpsilon) = turbulence_bc!(C, g, bcs, t)
function model_bc!(C, g::Grid, bcs, flow, t, ::LowReKEpsilon)
    turbulence_bc!(C, g, bcs, t)
    wall_ghosts!(C, g, bcs, flow)
    return nothing
end

# Which sides are no-slip walls where wall functions apply.
wall_sides(m::KEpsilon, bcs) = map(bc -> m.wall_functions && bc isa NoSlip, bcs)

# ν_t at every cell from k and ε, and the viscosity of the momentum's stress at the cells and nodes:
# returns the largest.
function eddy_viscosity!(vf::ViscosityFields, tf::TurbulenceFields, st::Fields, m::KEpsilon, ν, bcs, t)
    g, U, V = st.grid, st.U, st.V
    k, ε = st.T.k, st.T.ε
    Nx, Ny, ax, ay = g.Nx, g.Ny, g.xaxis, g.yaxis
    (; νc, νn, s) = vf
    νt = tf.νt
    @inbounds for j in 1:Ny+2, i in 1:Nx+2
        νt[i, j] = cell_eddy_viscosity(m, k[i, j], ε[i, j])
        νc[i, j] = ν + νt[i, j]
    end
    @inbounds for j in 1:Ny+1, i in 1:Nx+1
        s[i, j] = (U[i, j+1] - U[i, j]) / gap(ay, j) + (V[i+1, j] - V[i, j]) / gap(ax, i)
        νn[i, j] = (νc[i, j] + νc[i+1, j] + νc[i, j+1] + νc[i+1, j+1]) / 4
    end
    walls = wall_sides(m, bcs)
    if walls.south || walls.north
        @inbounds for i in 1:Nx+1
            walls.south && (νn[i, 1] = wall_viscosity(m, ν, (k[i, 2] + k[i+1, 2]) / 2, width(ay, 2) / 2))
            walls.north && (νn[i, Ny+1] = wall_viscosity(m, ν, (k[i, Ny+1] + k[i+1, Ny+1]) / 2, width(ay, Ny + 1) / 2))
        end
    end
    if walls.west || walls.east
        @inbounds for j in 1:Ny+1
            walls.west && (νn[1, j] = wall_viscosity(m, ν, (k[2, j] + k[2, j+1]) / 2, width(ax, 2) / 2))
            walls.east && (νn[Nx+1, j] = wall_viscosity(m, ν, (k[Nx+1, j] + k[Nx+1, j+1]) / 2, width(ax, Nx + 1) / 2))
        end
    end
    block_wall_viscosity!(νn, k, m, ν, g, walls)
    return max(maximum(νc), maximum(νn))
end

# The nodes along the sides of the solid blocks that face the fluid take the wall's viscosity too,
# from k at the two fluid cells either side of each along the side; a node at a block's corner, or
# where a block meets a wall of the domain, takes the larger of its two walls'.
function block_wall_viscosity!(νn, k, m::KEpsilon, ν, g::Grid, walls)
    Nx, Ny, ax, ay = g.Nx, g.Ny, g.xaxis, g.yaxis
    set!(i, j, v, shared) = @inbounds (νn[i, j] = shared ? max(νn[i, j], v) : v)
    @inbounds for (ia, ib, ja, jb) in solid_blocks(g.solids)
        top, bottom, east, west = jb <= Ny, ja >= 3, ib <= Nx, ia >= 3   # its sides inside the domain
        for (on, j, jf) in ((top, jb, jb + 1), (bottom, ja - 1, ja - 1))
            on || continue
            yp = width(ay, jf) / 2
            for i in ia-1:ib
                set!(i, j, wall_viscosity(m, ν, (k[i, jf] + k[i+1, jf]) / 2, yp),
                     i == ia - 1 ? !west && walls.west : i == ib && !east && walls.east)
            end
        end
        for (on, i, iff) in ((east, ib, ib + 1), (west, ia - 1, ia - 1))
            on || continue
            yp = width(ax, iff) / 2
            for j in ja-1:jb
                set!(i, j, wall_viscosity(m, ν, (k[iff, j] + k[iff, j+1]) / 2, yp),
                     j == ja - 1 ? bottom || walls.south : j == jb && (top || walls.north))
            end
        end
    end
    return nothing
end

function eddy_viscosity!(vf::ViscosityFields, tf::TurbulenceFields, st::Fields, m::LowReKEpsilon, ν, bcs, t)
    g, U, V = st.grid, st.U, st.V
    Nx, Ny, ax, ay = g.Nx, g.Ny, g.xaxis, g.yaxis
    (; νc, νn, s) = vf
    uses_wall_distance(m) && yplus!(tf.extra, U, V, g, ν, bcs)
    low_re_viscosity!(tf, st.T.k, st.T.ε, m, ν, g, bcs, t)
    @inbounds for j in 1:Ny+2, i in 1:Nx+2
        νc[i, j] = ν + tf.νt[i, j]
    end
    @inbounds for j in 1:Ny+1, i in 1:Nx+1
        s[i, j] = (U[i, j+1] - U[i, j]) / gap(ay, j) + (V[i+1, j] - V[i, j]) / gap(ax, i)
        νn[i, j] = (νc[i, j] + νc[i+1, j] + νc[i, j+1] + νc[i+1, j+1]) / 4
    end
    return max(maximum(νc), maximum(νn))
end

# y⁺ at cell (i, j), which only Chien's model reads.
@inline cell_yplus(::ChienKEpsilon, ex, i, j) = @inbounds ex.yp[i, j]
@inline cell_yplus(::LowReKEpsilon, ex, i, j) = 0.0

# ν_t of a low-Reynolds-number model at every cell: from k, ε̃ and y⁺ inside; at a ghost the mirror
# image of the cell's through the side's own, 2ν_t(k_s, ε̃_s, y⁺_s) - ν_t, k_s and ε̃_s being the
# side's values by its conditions at time t and y⁺_s zero on a no-slip wall and the cell's
# elsewhere, so that the mean over the two is ν_t on the side: zero on a wall where k vanishes,
# which the stress at the wall's nodes and the diffusion through it then see. Across a periodic side
# a period away. A corner ghost between two sides that are not periodic takes the ν_t of the cell
# diagonally across, its mirror image through both sides where ν_t vanishes on them: only the corner
# nodes read it, and the momentum's stress does not read those.
function low_re_viscosity!(tf::TurbulenceFields, k, ε, m::LowReKEpsilon, ν, g::Grid, flow, t)
    Nx, Ny, ax, ay = g.Nx, g.Ny, g.xaxis, g.yaxis
    νt, ex, bk, bε = tf.νt, tf.extra, tf.bk, tf.bε
    side(νc, kb, εb, yp) = 2 * eddy_viscosity(m, kb, εb, ν, yp) - νc
    @inbounds for j in 2:Ny+1, i in 2:Nx+1
        νt[i, j] = eddy_viscosity(m, k[i, j], ε[i, j], ν, cell_yplus(m, ex, i, j))
    end
    @inbounds for j in 2:Ny+1
        if flow.west isa Periodic
            νt[1, j], νt[Nx+2, j] = νt[Nx+1, j], νt[2, j]
        else
            y = cell_at(ay, j)
            ypw = flow.west isa NoSlip ? 0.0 : cell_yplus(m, ex, 2, j)
            ype = flow.east isa NoSlip ? 0.0 : cell_yplus(m, ex, Nx + 1, j)
            νt[1, j] = side(νt[2, j], side_value(bk.west, k[2, j], gap(ax, 1), y, t),
                            side_value(bε.west, ε[2, j], gap(ax, 1), y, t), ypw)
            νt[Nx+2, j] = side(νt[Nx+1, j], side_value(bk.east, k[Nx+1, j], gap(ax, Nx + 1), y, t),
                               side_value(bε.east, ε[Nx+1, j], gap(ax, Nx + 1), y, t), ype)
        end
    end
    @inbounds for i in 2:Nx+1
        if flow.south isa Periodic
            νt[i, 1], νt[i, Ny+2] = νt[i, Ny+1], νt[i, 2]
        else
            x = cell_at(ax, i)
            yps = flow.south isa NoSlip ? 0.0 : cell_yplus(m, ex, i, 2)
            ypn = flow.north isa NoSlip ? 0.0 : cell_yplus(m, ex, i, Ny + 1)
            νt[i, 1] = side(νt[i, 2], side_value(bk.south, k[i, 2], gap(ay, 1), x, t),
                            side_value(bε.south, ε[i, 2], gap(ay, 1), x, t), yps)
            νt[i, Ny+2] = side(νt[i, Ny+1], side_value(bk.north, k[i, Ny+1], gap(ay, Ny + 1), x, t),
                               side_value(bε.north, ε[i, Ny+1], gap(ay, Ny + 1), x, t), ypn)
        end
    end
    @inbounds for (i, j, iin, jin, iw, jw) in ((1, 1, 2, 2, Nx + 1, Ny + 1), (Nx + 2, 1, Nx + 1, 2, 2, Ny + 1),
                                               (1, Ny + 2, 2, Ny + 1, Nx + 1, 2), (Nx + 2, Ny + 2, Nx + 1, Ny + 1, 2, 2))
        νt[i, j] = flow.west isa Periodic ? νt[iw, j] : flow.south isa Periodic ? νt[i, jw] : νt[iin, jin]
    end
    return nothing
end

# The friction velocity along each no-slip wall at the cells next to it, from the derivative at the
# wall of the parabola through the velocity along the wall at the three cells nearest, at distances
# n₁ < n₂ < n₃ from it. That is second order as the velocity is: a fit through the wall's own value
# would not be, the velocity's ghost leaving that value off by the velocity's error, O(h²), which a
# slope from cells h apart turns into O(h). Then y⁺ = u_τ d/ν at the cells, u_τ at the point of the
# nearest wall nearest (the cell's index along that wall).
function yplus!(ex, U, V, g::Grid, ν, flow)
    Nx, Ny, ax, ay = g.Nx, g.Ny, g.xaxis, g.yaxis
    uτ = ex.uτ
    friction(u1, u2, u3, (n1, n2, n3)) = sqrt(ν * abs(-(n2 + n3) / ((n1 - n2) * (n1 - n3)) * u1 -
                                                     (n1 + n3) / ((n2 - n1) * (n2 - n3)) * u2 -
                                                     (n1 + n2) / ((n3 - n1) * (n3 - n2)) * u3))
    distances(a, c1, c2, c3) = (width(a, c1) / 2, width(a, c1) + width(a, c2) / 2, width(a, c1) + width(a, c2) + width(a, c3) / 2)
    if flow.south isa NoSlip || flow.north isa NoSlip
        ns, nn = distances(ay, 2, 3, 4), distances(ay, Ny + 1, Ny, Ny - 1)
        @inbounds for i in 2:Nx+1
            flow.south isa NoSlip && (uτ[1, i] = friction((U[i-1, 2] + U[i, 2]) / 2, (U[i-1, 3] + U[i, 3]) / 2,
                                                         (U[i-1, 4] + U[i, 4]) / 2, ns))
            flow.north isa NoSlip && (uτ[2, i] = friction((U[i-1, Ny+1] + U[i, Ny+1]) / 2, (U[i-1, Ny] + U[i, Ny]) / 2,
                                                         (U[i-1, Ny-1] + U[i, Ny-1]) / 2, nn))
        end
    end
    if flow.west isa NoSlip || flow.east isa NoSlip
        nw, ne = distances(ax, 2, 3, 4), distances(ax, Nx + 1, Nx, Nx - 1)
        @inbounds for j in 2:Ny+1
            flow.west isa NoSlip && (uτ[3, j] = friction((V[2, j-1] + V[2, j]) / 2, (V[3, j-1] + V[3, j]) / 2,
                                                        (V[4, j-1] + V[4, j]) / 2, nw))
            flow.east isa NoSlip && (uτ[4, j] = friction((V[Nx+1, j-1] + V[Nx+1, j]) / 2, (V[Nx, j-1] + V[Nx, j]) / 2,
                                                        (V[Nx-1, j-1] + V[Nx-1, j]) / 2, ne))
        end
    end
    @inbounds for j in 2:Ny+1, i in 2:Nx+1
        w = ex.near[i, j]
        ex.yp[i, j] = w == 0 ? Inf : ex.d[i, j] * uτ[w, w <= 2 ? i : j] / ν
    end
    return nothing
end

# Launder and Sharma's |∇∇u|² at the cells, by central differences of the velocity at the cell
# centres (the mean of the two faces either side), whose ghost cells take the velocity's ghosts, or
# across a side that the velocity component crosses the mirror image of the cell's through the
# side's velocity (a period away across a periodic side).
function velocity_hessian!(ex, U, V, g::Grid)
    Nx, Ny, ax, ay = g.Nx, g.Ny, g.xaxis, g.yaxis
    uc, vc, H = ex.uc, ex.vc, ex.H
    wrapped_x, wrapped_y = g.ends.west isa Wrapped, g.ends.south isa Wrapped
    @inbounds for j in 1:Ny+2
        for i in 2:Nx+1
            uc[i, j] = (U[i-1, j] + U[i, j]) / 2
        end
        uc[1, j] = wrapped_x ? uc[Nx+1, j] : 2U[1, j] - uc[2, j]
        uc[Nx+2, j] = wrapped_x ? uc[2, j] : 2U[Nx+1, j] - uc[Nx+1, j]
    end
    @inbounds for i in 1:Nx+2
        for j in 2:Ny+1
            vc[i, j] = (V[i, j-1] + V[i, j]) / 2
        end
        vc[i, 1] = wrapped_y ? vc[i, Ny+1] : 2V[i, 1] - vc[i, 2]
        vc[i, Ny+2] = wrapped_y ? vc[i, 2] : 2V[i, Ny+1] - vc[i, Ny+1]
    end
    @inbounds for j in 2:Ny+1, i in 2:Nx+1
        H[i, j] = hessian2(uc, ax, ay, i, j) + hessian2(vc, ax, ay, i, j)
    end
    return nothing
end

# The sum of the squares of c's second derivatives at cell (i, j), c_xy counted twice.
@inline function hessian2(c, ax, ay, i, j)
    @inbounds begin
        hw, he, hs, hn = gap(ax, i - 1), gap(ax, i), gap(ay, j - 1), gap(ay, j)
        cxx = 2 * ((c[i+1, j] - c[i, j]) / he - (c[i, j] - c[i-1, j]) / hw) / (he + hw)
        cyy = 2 * ((c[i, j+1] - c[i, j]) / hn - (c[i, j] - c[i, j-1]) / hs) / (hn + hs)
        cxy = (c[i+1, j+1] - c[i+1, j-1] - c[i-1, j+1] + c[i-1, j-1]) / ((he + hw) * (hn + hs))
    end
    return cxx^2 + cyy^2 + 2cxy^2
end

# √k at the cells for Launder and Sharma's D; at a ghost the mirror image of the cell's through √k on
# the side, the root of k's value there by its condition at time t (zero on a wall where k
# vanishes), and across a periodic side a period away.
function root_k!(rk, k, g::Grid, bk, t)
    Nx, Ny, ax, ay = g.Nx, g.Ny, g.xaxis, g.yaxis
    side(kb, rc) = 2 * sqrt(max(kb, 0.0)) - rc
    @inbounds for j in 2:Ny+1, i in 2:Nx+1
        rk[i, j] = sqrt(k[i, j])
    end
    @inbounds for j in 2:Ny+1
        if bk.west isa Periodic
            rk[1, j], rk[Nx+2, j] = rk[Nx+1, j], rk[2, j]
        else
            y = cell_at(ay, j)
            rk[1, j] = side(side_value(bk.west, k[2, j], gap(ax, 1), y, t), rk[2, j])
            rk[Nx+2, j] = side(side_value(bk.east, k[Nx+1, j], gap(ax, Nx + 1), y, t), rk[Nx+1, j])
        end
    end
    @inbounds for i in 2:Nx+1
        if bk.south isa Periodic
            rk[i, 1], rk[i, Ny+2] = rk[i, Ny+1], rk[i, 2]
        else
            x = cell_at(ax, i)
            rk[i, 1] = side(side_value(bk.south, k[i, 2], gap(ay, 1), x, t), rk[i, 2])
            rk[i, Ny+2] = side(side_value(bk.north, k[i, Ny+1], gap(ay, Ny + 1), x, t), rk[i, Ny+1])
        end
    end
    return nothing
end

# |∇√k|² at cell (i, j), each component the mean of the differences across the cell's two faces.
@inline function root_k_gradient2(rk, g::Grid, i, j)
    ax, ay = g.xaxis, g.yaxis
    @inbounds begin
        gx = ((rk[i+1, j] - rk[i, j]) / gap(ax, i) + (rk[i, j] - rk[i-1, j]) / gap(ax, i - 1)) / 2
        gy = ((rk[i, j+1] - rk[i, j]) / gap(ay, j) + (rk[i, j] - rk[i, j-1]) / gap(ay, j - 1)) / 2
    end
    return gx^2 + gy^2
end

# γ̇² = 2u_x² + 2v_y² + s² at the cells, s² the mean over the four corners, as viscosity! takes it.
function strain_rate!(tf::TurbulenceFields, U, V, g::Grid)
    Nx, Ny, ax, ay = g.Nx, g.Ny, g.xaxis, g.yaxis
    s, G = tf.s, tf.G
    @inbounds for j in 1:Ny+1, i in 1:Nx+1
        s[i, j] = (U[i, j+1] - U[i, j]) / gap(ay, j) + (V[i+1, j] - V[i, j]) / gap(ax, i)
    end
    @inbounds for j in 2:Ny+1, i in 2:Nx+1
        ux, vy = (U[i, j] - U[i-1, j]) / width(ax, i), (V[i, j] - V[i, j-1]) / width(ay, j)
        G[i, j] = 2ux^2 + 2vy^2 + (s[i-1, j-1]^2 + s[i, j-1]^2 + s[i-1, j]^2 + s[i, j]^2) / 4
    end
    return nothing
end

# ∇·(D ∇c) at cell (i, j), D = ν + ν_t/σ at each cell and the mean of two cells at a face, none
# through the side of a solid block: its part along x, and the whole.
@inline function x_diffusion(c, νt, ν, σ, g::Grid, i, j)
    ax, sd = g.xaxis, g.solids
    @inbounds begin
        D = ν + νt[i, j] / σ
        De = (D + ν + νt[i+1, j] / σ) / 2 * open_face(sd, i + 1, j)
        Dw = (D + ν + νt[i-1, j] / σ) / 2 * open_face(sd, i - 1, j)
        return (De * (c[i+1, j] - c[i, j]) / gap(ax, i) - Dw * (c[i, j] - c[i-1, j]) / gap(ax, i - 1)) / width(ax, i)
    end
end
@inline function face_diffusion(c, νt, ν, σ, g::Grid, i, j)
    ay, sd = g.yaxis, g.solids
    @inbounds begin
        D = ν + νt[i, j] / σ
        Dn = (D + ν + νt[i, j+1] / σ) / 2 * open_face(sd, i, j + 1)
        Ds = (D + ν + νt[i, j-1] / σ) / 2 * open_face(sd, i, j - 1)
        ly = (Dn * (c[i, j+1] - c[i, j]) / gap(ay, j) - Ds * (c[i, j] - c[i, j-1]) / gap(ay, j - 1)) / width(ay, j)
    end
    return x_diffusion(c, νt, ν, σ, g, i, j) + ly
end

# The production in the cells next to the no-slip walls with wall functions, from the shear stress
# ν_w |s| at the cell's two wall nodes, and the factor that gives their ε from k (εwall).
function wall_cells!(tf::TurbulenceFields, k, m::KEpsilon, ν, g::Grid, walls)
    Nx, Ny, ax, ay = g.Nx, g.Ny, g.xaxis, g.yaxis
    P, εw, s = tf.P, tf.εwall, tf.s
    fill!(εw, 0.0)
    side!(i, j, kn1, kn2, s1, s2, yp) = @inbounds begin
        τw = (wall_viscosity(m, ν, kn1, yp) * abs(s1) + wall_viscosity(m, ν, kn2, yp) * abs(s2)) / 2
        p = wall_production(m, τw, k[i, j], yp)
        f = m.Cμ^0.75 / (m.κ * yp)
        P[i, j] = εw[i, j] > 0 ? max(P[i, j], p) : p
        εw[i, j] = max(εw[i, j], f)
    end
    @inbounds for i in 2:Nx+1
        if walls.south
            yp = width(ay, 2) / 2
            side!(i, 2, (k[i-1, 2] + k[i, 2]) / 2, (k[i, 2] + k[i+1, 2]) / 2, s[i-1, 1], s[i, 1], yp)
        end
        if walls.north
            yp = width(ay, Ny + 1) / 2
            side!(i, Ny + 1, (k[i-1, Ny+1] + k[i, Ny+1]) / 2, (k[i, Ny+1] + k[i+1, Ny+1]) / 2, s[i-1, Ny+1], s[i, Ny+1], yp)
        end
    end
    @inbounds for j in 2:Ny+1
        if walls.west
            yp = width(ax, 2) / 2
            side!(2, j, (k[2, j-1] + k[2, j]) / 2, (k[2, j] + k[2, j+1]) / 2, s[1, j-1], s[1, j], yp)
        end
        if walls.east
            yp = width(ax, Nx + 1) / 2
            side!(Nx + 1, j, (k[Nx+1, j-1] + k[Nx+1, j]) / 2, (k[Nx+1, j] + k[Nx+1, j+1]) / 2, s[Nx+1, j-1], s[Nx+1, j], yp)
        end
    end
    # The fluid cells along the sides of the solid blocks: row jf above or below a block, whose wall
    # nodes are in row j of s, and column iff beside one, its wall nodes in column i.
    @inbounds for (ia, ib, ja, jb) in solid_blocks(g.solids)
        for (on, j, jf) in ((jb <= Ny, jb, jb + 1), (ja >= 3, ja - 1, ja - 1))
            on || continue
            yp = width(ay, jf) / 2
            for i in ia:ib
                side!(i, jf, (k[i-1, jf] + k[i, jf]) / 2, (k[i, jf] + k[i+1, jf]) / 2, s[i-1, j], s[i, j], yp)
            end
        end
        for (on, i, iff) in ((ib <= Nx, ib, ib + 1), (ia >= 3, ia - 1, ia - 1))
            on || continue
            yp = width(ax, iff) / 2
            for j in ja:jb
                side!(iff, j, (k[iff, j-1] + k[iff, j]) / 2, (k[iff, j] + k[iff, j+1]) / 2, s[i, j-1], s[i, j], yp)
            end
        end
    end
    return nothing
end

# The substep that keeps the explicit part of k's and ε's step stable and positive: 0.4 over the
# largest rate (|u|/Δx + |v|/Δy + 2D (1/Δx² + 1/Δy²)) over the cells, D the larger diffusivity.
function turbulence_rate(tf::TurbulenceFields, U, V, m::AbstractKEpsilon, ν, g::Grid)
    Nx, Ny, ax, ay = g.Nx, g.Ny, g.xaxis, g.yaxis
    σ = min(m.σk, m.σε)
    λ = 0.0
    @inbounds for j in 2:Ny+1, i in 2:Nx+1
        is_solid(g.solids, i, j) && continue
        dx, dy = width(ax, i), width(ay, j)
        u = max(abs(U[i-1, j]), abs(U[i, j]))
        v = max(abs(V[i, j-1]), abs(V[i, j]))
        D = ν + max(tf.νt[i, j], tf.νt[i-1, j], tf.νt[i+1, j], tf.νt[i, j-1], tf.νt[i, j+1]) / σ
        λ = max(λ, u / dx + v / dy + 2D * (1 / dx^2 + 1 / dy^2))
    end
    return λ
end

# A low-Reynolds-number model's diffusion across y is implicit (implicit_y!), so its substep follows
# the rest: 0.4 over the largest |u|/Δx + |v|/Δy + 2D/Δx².
function turbulence_rate(tf::TurbulenceFields, U, V, m::LowReKEpsilon, ν, g::Grid)
    Nx, Ny, ax, ay = g.Nx, g.Ny, g.xaxis, g.yaxis
    σ = min(m.σk, m.σε)
    λ = 0.0
    @inbounds for j in 2:Ny+1, i in 2:Nx+1
        dx, dy = width(ax, i), width(ay, j)
        u = max(abs(U[i-1, j]), abs(U[i, j]))
        v = max(abs(V[i, j-1]), abs(V[i, j]))
        D = ν + max(tf.νt[i, j], tf.νt[i-1, j], tf.νt[i+1, j]) / σ
        λ = max(λ, u / dx + v / dy + 2D / dx^2)
    end
    return λ
end

# ν_t at every cell, ghosts included.
function cell_viscosity!(tf::TurbulenceFields, k, ε, m::KEpsilon, ν, g::Grid, flow, t)
    @inbounds for j in 1:g.Ny+2, i in 1:g.Nx+2
        tf.νt[i, j] = cell_eddy_viscosity(m, k[i, j], ε[i, j])
    end
    return nothing
end

# The standard model's ν_t at a cell, zero where ε is not positive: only at a ghost, the linear
# extrapolation through a Dirichlet side's value, where the cell inside holds more than twice it (as
# where an inflow meets a wall and the wall functions' ε of the cell in the corner exceeds the
# inflow's).
cell_eddy_viscosity(m::KEpsilon, k, ε) = ε > 0 ? eddy_viscosity(m, k, ε) : 0.0
cell_viscosity!(tf::TurbulenceFields, k, ε, m::LowReKEpsilon, ν, g::Grid, flow, t) =
    low_re_viscosity!(tf, k, ε, m, ν, g, flow, t)

# What a step of k and ε reads from the new velocity besides γ̇²: Launder and Sharma's |∇∇u|², and
# Chien's y⁺.
velocity_terms!(tf::TurbulenceFields, st::Fields, ::KEpsilon, ν, flow) = nothing
velocity_terms!(tf::TurbulenceFields, st::Fields, ::LaunderSharmaKEpsilon, ν, flow) =
    velocity_hessian!(tf.extra, st.U, st.V, st.grid)
velocity_terms!(tf::TurbulenceFields, st::Fields, ::ChienKEpsilon, ν, flow) = yplus!(tf.extra, st.U, st.V, st.grid, ν, flow)

# The buoyancy's production of k per unit of ν_t at the cells, B = -Σ b·∇c/σ_t over the scalars c that
# have a buoyancy, b being a scalar's force per unit of c (buoyancy_vector) and σ_t its turbulent
# Prandtl number, so that the production is G = ν_t B: the work of the buoyancy against the
# turbulent flux of c, -(ν_t/σ_t)∇c. It destroys k where the fluid is stably stratified. B3 holds
# the same sum with each scalar's term times C3 = tanh(|u_b|/|u_⊥|), u_b the velocity along b and u_⊥
# across it: near 1 in a layer rising or falling along a wall, near 0 in one flowing across b. ∇c and
# the velocity at the cell centres come from central differences and means of the faces either side.
function buoyancy_production!(B, B3, Cs, scalars, U, V, g::Grid)
    fill!(B, 0.0)
    fill!(B3, 0.0)
    map((C, s) -> add_buoyancy_production!(B, B3, C, s, U, V, g), Cs, scalars)
    return nothing
end
function add_buoyancy_production!(B, B3, C, s::Scalar, U, V, g::Grid)
    s.buoyancy === nothing && return nothing
    bx, by = buoyancy_vector(s.buoyancy)
    nb = hypot(bx, by)
    nb > 0 || return nothing
    ex, ey, σ = bx / nb, by / nb, s.turbulent_prandtl
    ax, ay = g.xaxis, g.yaxis
    @inbounds for j in 2:g.Ny+1, i in 2:g.Nx+1
        cx = (C[i+1, j] - C[i-1, j]) / (gap(ax, i) + gap(ax, i - 1))
        cy = (C[i, j+1] - C[i, j-1]) / (gap(ay, j) + gap(ay, j - 1))
        b = -(bx * cx + by * cy) / σ
        u, v = (U[i-1, j] + U[i, j]) / 2, (V[i, j-1] + V[i, j]) / 2
        along, across = abs(u * ex + v * ey), abs(u * ey - v * ex)
        B[i, j] += b
        B3[i, j] += tanh(along / max(across, floatmin())) * b
    end
    return nothing
end

# The buoyancy's terms at a cell, k's production G = ν_t B and the second field's (ε or ω, of value f
# there) c f (ν_t/k) X, each split by sign so that the fields stay positive: a positive term joins the
# field's explicit rate (rk, rf), and a negative one becomes a rate of destruction, the term over the
# field. The k-ε models' C1 (ε/k) C3 G has c = C1 and X = B3. Returns rk, k's rate of destruction, rf
# and the second field's.
@inline function add_buoyancy(rk, rf, νt, B, X, k, f, c)
    r = νt / max(k, floatmin())
    return rk + νt * max(B, 0.0), r * max(-B, 0.0), rf + c * f * r * max(X, 0.0), c * r * max(-X, 0.0)
end

# One substep of length h of k and ε at time t, the velocity's γ̇² in G and the sources in Sk and Sε.
function turbulence_substep!(k, ε, tf::TurbulenceFields, U, V, g::Grid, m::KEpsilon, ν, flow, h, t)
    Nx, Ny = g.Nx, g.Ny
    νt, P, G = tf.νt, tf.P, tf.G
    walls = wall_sides(m, flow)
    cell_viscosity!(tf, k, ε, m, ν, g, flow, t)
    @inbounds for j in 2:Ny+1, i in 2:Nx+1
        P[i, j] = νt[i, j] * G[i, j]
    end
    (any(walls) || has_blocks(g.solids)) && wall_cells!(tf, k, m, ν, g, walls)
    scalar_convection!(tf.Kk, k, U, V, g, tf.bk, m.scheme, t)
    scalar_convection!(tf.Kε, ε, U, V, g, tf.bε, m.scheme, t)
    src, buoyant = m.sources !== nothing, !isempty(tf.B)
    @inbounds for j in 2:Ny+1, i in 2:Nx+1
        is_solid(g.solids, i, j) && continue
        kc, εc = k[i, j], max(ε[i, j], floatmin())
        rate = εc / max(kc, floatmin())
        rk = -tf.Kk[i, j] + face_diffusion(k, νt, ν, m.σk, g, i, j) + P[i, j]
        rε = -tf.Kε[i, j] + face_diffusion(ε, νt, ν, m.σε, g, i, j) + m.C1 * rate * P[i, j]
        if src
            rk += tf.Sk[i, j]
            rε += tf.Sε[i, j]
        end
        bk, bε = 0.0, 0.0
        buoyant && ((rk, bk, rε, bε) = add_buoyancy(rk, rε, νt[i, j], tf.B[i, j], tf.B3[i, j], kc, εc, m.C1))
        tf.knew[i, j] = max(kc + h * rk, 0.0) / (1 + h * rate + h * bk)
        tf.εnew[i, j] = max(εc + h * rε, 0.0) / (1 + h * m.C2 * rate + h * bε)
    end
    @inbounds for j in 2:Ny+1, i in 2:Nx+1
        is_solid(g.solids, i, j) && continue
        k[i, j] = max(tf.knew[i, j], floatmin())
        f = tf.εwall[i, j]
        ε[i, j] = f > 0 ? max(f * k[i, j]^1.5, floatmin()) : max(tf.εnew[i, j], floatmin())
    end
    turbulence_bc!(k, g, tf.bk, t + h)
    turbulence_bc!(ε, g, tf.bε, t + h)
    return nothing
end

function turbulence_substep!(k, ε, tf::TurbulenceFields, U, V, g::Grid, m::LowReKEpsilon, ν, flow, h, t)
    Nx, Ny = g.Nx, g.Ny
    νt, G, ex = tf.νt, tf.G, tf.extra
    cell_viscosity!(tf, k, ε, m, ν, g, flow, t)
    m isa LaunderSharmaKEpsilon && root_k!(ex.rk, k, g, tf.bk, t)
    scalar_convection!(tf.Kk, k, U, V, g, tf.bk, m.scheme, t)
    scalar_convection!(tf.Kε, ε, U, V, g, tf.bε, m.scheme, t)
    src, buoyant = m.sources !== nothing, !isempty(tf.B)
    @inbounds for j in 2:Ny+1, i in 2:Nx+1
        kc, εc = k[i, j], max(ε[i, j], floatmin())
        rate = εc / max(kc, floatmin())
        P = νt[i, j] * G[i, j]
        sk, sε, e = near_wall_terms(m, ex, kc, νt[i, j], ν, g, i, j)
        rk = -tf.Kk[i, j] + x_diffusion(k, νt, ν, m.σk, g, i, j) + P
        rε = -tf.Kε[i, j] + x_diffusion(ε, νt, ν, m.σε, g, i, j) + m.C1 * rate * P + e
        if src
            rk += tf.Sk[i, j]
            rε += tf.Sε[i, j]
        end
        bk, bε = 0.0, 0.0
        buoyant && ((rk, bk, rε, bε) = add_buoyancy(rk, rε, νt[i, j], tf.B[i, j], tf.B3[i, j], kc, εc, m.C1))
        f2 = damping_2(m.damping, kc^2 / (ν * εc))
        tf.knew[i, j] = max(kc + h * rk, 0.0)
        tf.εnew[i, j] = max(εc + h * rε, 0.0)
        ex.ak[i, j] = 1 + h * (rate + sk) + h * bk
        ex.aε[i, j] = 1 + h * (m.C2 * f2 * rate + sε) + h * bε
    end
    implicit_y!(tf.knew, ex.ak, νt, ν, m.σk, g, tf.bk, flow, h, t + h, ex)
    implicit_y!(tf.εnew, ex.aε, νt, ν, m.σε, g, tf.bε, flow, h, t + h, ex)
    @inbounds for j in 2:Ny+1, i in 2:Nx+1
        k[i, j] = max(tf.knew[i, j], floatmin())
        ε[i, j] = max(tf.εnew[i, j], floatmin())
    end
    model_bc!(k, g, tf.bk, flow, t + h, m)
    model_bc!(ε, g, tf.bε, flow, t + h, m)
    return nothing
end

# A low-Reynolds-number model's diffusion across y, implicit by columns: for each column, solves
#   a c' - h ∂/∂y((ν + ν_t/σ) ∂c'/∂y) = b
# for c' at its cells, a and b given there and b overwritten by c', the faces' diffusivities as
# face_diffusion takes them and the sides' conditions at time t built in: on a no-slip wall with a
# Dirichlet condition the parabola's ghost (wall_ghosts!), on another Dirichlet side the mirror
# image, on a Neumann side the derivative, and across periodic sides a cyclic system. The systems
# are diagonally dominant with off-diagonal entries of one sign, so c' ≥ 0 where b and the sides'
# values are.
function implicit_y!(b, a, νt, ν, σ, g::Grid, bcs, flow, h, t, ex)
    Nx, Ny, ax, ay = g.Nx, g.Ny, g.xaxis, g.yaxis
    lo, di, up, r = ex.lo, ex.di, ex.up, ex.r
    @inbounds for i in 2:Nx+1
        x = cell_at(ax, i)
        for j in 2:Ny+1
            Dc = ν + νt[i, j] / σ
            cs = h * (Dc + ν + νt[i, j-1] / σ) / 2 / (gap(ay, j - 1) * width(ay, j))
            cn = h * (Dc + ν + νt[i, j+1] / σ) / 2 / (gap(ay, j) * width(ay, j))
            lo[j], up[j], di[j], r[j] = -cs, -cn, a[i, j] + cs + cn, b[i, j]
        end
        if bcs.south isa Periodic
            cyclic_solve!(ex, Ny)
        else
            boundary_row!(lo, di, up, r, 2, 3, bcs.south, flow.south isa NoSlip, width(ay, 2), width(ay, 3), x, t)
            boundary_row!(up, di, lo, r, Ny + 1, Ny, bcs.north, flow.north isa NoSlip, width(ay, Ny + 1), width(ay, Ny), x, t)
            thomas!(lo, di, up, r, 2, Ny + 1)
        end
        for j in 2:Ny+1
            b[i, j] = r[j]
        end
    end
    return nothing
end

# Builds a side's condition into row j of a column's system, j2 being the next row inward and out
# the entry of row j that reaches beyond the side (the other entry, in, reaches row j2); w1 and w2
# are the widths of cells j and j2, and s the position along the side. The ghost c_g enters as
# out c_g: mirror image 2v - c_j, parabola L0 v + L1 c_j + L2 c_j2 (n₁ = w1/2 and n₂ = w1 + w2/2
# from the wall), or c_j + w1 q for a derivative q along the outward normal.
@inline function boundary_row!(out, di, in, r, j, j2, bc, wall::Bool, w1, w2, s, t)
    @inbounds begin
        c = -out[j]
        out[j] = 0.0
        if bc isa Dirichlet
            v = bc.value(s, t)
            if wall
                n1, n2 = w1 / 2, w1 + w2 / 2
                di[j] += c * (n1 + n2) / (n2 - n1)
                in[j] -= c * 2n1^2 / (n2 * (n2 - n1))
                r[j] += c * 2(n1 + n2) / n2 * v
            else
                di[j] += c
                r[j] += 2c * v
            end
        else                                        # Neumann
            di[j] -= c
            r[j] += c * w1 * bc.derivative(s, t)
        end
    end
    return nothing
end

# The tridiagonal system lo[j] c[j-1] + di[j] c[j] + up[j] c[j+1] = r[j] for j in j1:j2, by Thomas's
# algorithm (no pivoting: the systems are diagonally dominant); the solution replaces r, and di is
# spent.
@inline function thomas!(lo, di, up, r, j1, j2)
    @inbounds begin
        for j in j1+1:j2
            f = lo[j] / di[j-1]
            di[j] -= f * up[j-1]
            r[j] -= f * r[j-1]
        end
        r[j2] /= di[j2]
        for j in j2-1:-1:j1
            r[j] = (r[j] - up[j] * r[j+1]) / di[j]
        end
    end
    return nothing
end

# The same system on rows 2 … Ny+1 made cyclic by lo[2] (row 2's entry for row Ny+1) and up[Ny+1]
# (row Ny+1's for row 2), by the Sherman–Morrison formula on two of Thomas's solves.
function cyclic_solve!(ex, Ny)
    lo, di, up, r, d2, z = ex.lo, ex.di, ex.up, ex.r, ex.d2, ex.z
    j1, j2 = 2, Ny + 1
    @inbounds begin
        β, α = lo[j1], up[j2]
        γ = -di[j1]
        di[j1] -= γ
        di[j2] -= α * β / γ
        lo[j1], up[j2] = 0.0, 0.0
        for j in j1:j2
            d2[j], z[j] = di[j], 0.0
        end
        z[j1], z[j2] = γ, α
        thomas!(lo, di, up, r, j1, j2)
        thomas!(lo, d2, up, z, j1, j2)
        f = (r[j1] + β * r[j2] / γ) / (1 + z[j1] + β * z[j2] / γ)
        for j in j1:j2
            r[j] -= f * z[j]
        end
    end
    return nothing
end

# The terms that carry a low-Reynolds-number model to the wall at cell (i, j): the rate D/k of k's
# destruction, ε̃'s rate besides C2 f2 ε̃/k, and ε̃'s explicit source.
@inline function near_wall_terms(::LaunderSharmaKEpsilon, ex, k, νt, ν, g::Grid, i, j)
    D = 2ν * root_k_gradient2(ex.rk, g, i, j)
    return (D / max(k, floatmin()), 0.0, @inbounds(2ν * νt * ex.H[i, j]))
end
@inline function near_wall_terms(::ChienKEpsilon, ex, k, νt, ν, g::Grid, i, j)
    @inbounds d, yp = ex.d[i, j], ex.yp[i, j]
    return (2ν / d^2, 2ν * exp(-yp / 2) / d^2, 0.0)
end

# The interface (interface.jl).
supports_turbulence(::MAC2, pb) = true

advance_turbulence!(d::MAC2, ws::MACWorkspace, st::Fields, pb::Problem, t, dt) =
    advance_model!(viscosity_model(pb), ws, st, pb, t, dt)

function advance_model!(m::AbstractKEpsilon, ws::MACWorkspace, st::Fields, pb::Problem, t, dt)
    tf, g = ws.turb, st.grid
    k, ε = st.T.k, st.T.ε
    ν = viscosity(pb)
    tf.kold .= k
    tf.εold .= ε
    strain_rate!(tf, st.U, st.V, g)
    velocity_terms!(tf, st, m, ν, ws.bcs)
    isempty(tf.B) || buoyancy_production!(tf.B, tf.B3, st.C, ws.scalars, st.U, st.V, g)
    t0 = t - dt
    if m.sources !== nothing                        # once a step: its substeps are first order in time anyway
        @inbounds for j in 2:g.Ny+1, i in 2:g.Nx+1
            x, y = centre(g, i, j)
            tf.Sk[i, j] = m.sources.k(x, y, t0)
            tf.Sε[i, j] = m.sources.ε(x, y, t0)
        end
    end
    cell_viscosity!(tf, k, ε, m, ν, g, ws.bcs, t0)
    n = max(1, ceil(Int, dt * turbulence_rate(tf, st.U, st.V, m, ν, g) / 0.4))
    h = dt / n
    for q in 1:n
        turbulence_substep!(k, ε, tf, st.U, st.V, g, m, ν, ws.bcs, h, t0 + (q - 1) * h)
    end
    rk = maxabsdiff(k, tf.kold) / maximum(k)
    rε = maxabsdiff(ε, tf.εold) / maximum(ε)
    return velocity_scale(pb) * max(rk, rε) / dt
end

initial_turbulence!(st::Fields, pb::Problem) = initial_model!(viscosity_model(pb), st, pb)

function initial_model!(m::AbstractKEpsilon, st::Fields, pb::Problem)
    fk, fε = initial_turbulence(m, pb)
    bcs = turbulence_bcs(m, boundary_conditions(pb))
    g = st.grid
    for j in 2:g.Ny+1, i in 2:g.Nx+1
        x, y = centre(g, i, j)
        st.T.k[i, j] = fk(x, y)
        st.T.ε[i, j] = fε(x, y)
    end
    flow = boundary_conditions(pb)
    model_bc!(st.T.k, g, bcs.k, flow, 0.0, m)
    model_bc!(st.T.ε, g, bcs.ε, flow, 0.0, m)
    return nothing
end

# Max errors of the model's fields at the cells against its exact solutions, named as the fields.
function turbulence_error(d::MAC2, st::Fields, pb::Problem, t)
    check_state_domain(st, pb)
    m = viscosity_model(pb)
    names = field_names(m)
    m.exact !== nothing || error("$(nameof(typeof(pb))) has no exact $(join(names, " and "))")
    g = st.grid
    errors = map(names) do f
        C, exact = st.T[f], m.exact[f]
        maximum(abs(C[i, j] - exact(centre(g, i, j)..., t)) for j in 2:g.Ny+1, i in 2:g.Nx+1)
    end
    return NamedTuple{names}(errors)
end

# ν_t at the cell centres, Nx × Ny.
eddy_viscosity(st::Fields, pb::Problem) = eddy_viscosity(viscosity_model(pb), st, pb)
eddy_viscosity(m::KEpsilon, st::Fields, pb::Problem) =
    [eddy_viscosity(m, st.T.k[i, j], st.T.ε[i, j]) for i in 2:st.grid.Nx+1, j in 2:st.grid.Ny+1]
function eddy_viscosity(m::LowReKEpsilon, st::Fields, pb::Problem)
    g, ν, flow = st.grid, viscosity(pb), boundary_conditions(pb)
    ex = model_fields(g, m, flow)
    uses_wall_distance(m) && yplus!(ex, st.U, st.V, g, ν, flow)
    return [eddy_viscosity(m, st.T.k[i, j], st.T.ε[i, j], ν, cell_yplus(m, ex, i, j)) for i in 2:g.Nx+1, j in 2:g.Ny+1]
end

# The shear stress the fluid exerts on a no-slip wall along it, at the wall's nodes between its
# cells (Nx - 1 or Ny - 1 of them, the two at its ends left out): ν_w (u_p - u_wall)/y_p with wall
# functions, the viscous one without, in the direction of the flow next to the wall.
function wall_shear_stress(st::Fields, pb::Problem, side::Symbol)
    m, ν, g = viscosity_model(pb), viscosity(pb), st.grid
    U, V = st.U, st.V
    Nx, Ny, ax, ay = g.Nx, g.Ny, g.xaxis, g.yaxis
    wf = m isa KEpsilon && m.wall_functions
    k = wf ? st.T.k : nothing
    νw(c1, c2, yp) = wf ? wall_viscosity(m, ν, (k[c1] + k[c2]) / 2, yp) : ν
    C(i, j) = CartesianIndex(i, j)
    if side === :south
        yp = width(ay, 2) / 2
        return [νw(C(i, 2), C(i + 1, 2), yp) * (U[i, 2] - U[i, 1]) / gap(ay, 1) for i in 2:Nx]
    elseif side === :north
        yp = width(ay, Ny + 1) / 2
        return [νw(C(i, Ny + 1), C(i + 1, Ny + 1), yp) * (U[i, Ny+1] - U[i, Ny+2]) / gap(ay, Ny + 1) for i in 2:Nx]
    elseif side === :west
        yp = width(ax, 2) / 2
        return [νw(C(2, j), C(2, j + 1), yp) * (V[2, j] - V[1, j]) / gap(ax, 1) for j in 2:Ny]
    elseif side === :east
        yp = width(ax, Nx + 1) / 2
        return [νw(C(Nx + 1, j), C(Nx + 1, j + 1), yp) * (V[Nx+1, j] - V[Nx+2, j]) / gap(ax, Nx + 1) for j in 2:Ny]
    end
    throw(ArgumentError("side must be :south, :east, :north or :west; got :$side"))
end

# The shear stress on side side of the n-th solid block of solids(pb), likewise at the nodes along
# the side between its cells (the grid lines strictly inside the block's extent along it).
function wall_shear_stress(st::Fields, pb::Problem, n::Integer, side::Symbol)
    m, ν, g = viscosity_model(pb), viscosity(pb), st.grid
    blocks = solid_blocks(g.solids)
    1 <= n <= length(blocks) || throw(ArgumentError("there is no solid block $n: the problem has $(length(blocks))"))
    side in SIDES || throw(ArgumentError("side must be :south, :east, :north or :west; got :$side"))
    ia, ib, ja, jb = blocks[n]
    U, V, Nx, Ny, ax, ay = st.U, st.V, g.Nx, g.Ny, g.xaxis, g.yaxis
    inside = side === :north ? jb <= Ny : side === :south ? ja >= 3 : side === :east ? ib <= Nx : ia >= 3
    inside || throw(ArgumentError("the $side side of solid block $n lies on the domain's boundary"))
    wf = m isa KEpsilon && m.wall_functions
    k = wf ? st.T.k : nothing
    νw(c1, c2, yp) = wf ? wall_viscosity(m, ν, (k[c1] + k[c2]) / 2, yp) : ν
    C(i, j) = CartesianIndex(i, j)
    if side === :north
        yp = width(ay, jb + 1) / 2
        return [νw(C(i, jb + 1), C(i + 1, jb + 1), yp) * (U[i, jb+1] - U[i, jb]) / gap(ay, jb) for i in ia:ib-1]
    elseif side === :south
        yp = width(ay, ja - 1) / 2
        return [νw(C(i, ja - 1), C(i + 1, ja - 1), yp) * (U[i, ja-1] - U[i, ja]) / gap(ay, ja - 1) for i in ia:ib-1]
    elseif side === :east
        yp = width(ax, ib + 1) / 2
        return [νw(C(ib + 1, j), C(ib + 1, j + 1), yp) * (V[ib+1, j] - V[ib, j]) / gap(ax, ib) for j in ja:jb-1]
    end
    yp = width(ax, ia - 1) / 2
    return [νw(C(ia - 1, j), C(ia - 1, j + 1), yp) * (V[ia-1, j] - V[ia, j]) / gap(ax, ia - 1) for j in ja:jb-1]
end
