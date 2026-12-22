# What the models that resolve the viscous sublayer share on the MAC2 grid: the k-ω models
# (mac/komega.jl) and Spalart–Allmaras (mac/spalart_allmaras.jl). Their fields sit at the cell
# centres with a ghost layer, as the k-ε models' do (mac/turbulence.jl), and take a step of their own
# after each step of the flow, in as many substeps as their explicit part needs: convection by the
# model's scheme, diffusion along x and the models' sources explicit, and diffusion along y implicit
# along with each field's destruction, a tridiagonal system for each column (implicit_columns!), as
# for the low-Reynolds-number k-ε models, whose grids are as fine next to the walls.
#
# A field that vanishes on a no-slip wall (k, ν̃) takes the parabola's ghost there (wall_ghosts!),
# and through the side of a solid block the flux of the same parabola, through its value on the side
# and the two cells nearest, whose values the solid cells next to the fluid hold (block_ghosts!), so
# that a block's side is to the fields what a no-slip side of the domain is. ω has no condition on a
# wall: with the wall treatment the cells next to one keep its sublayer value, which their implicit
# rows impose. The diffusivities D of the fields and ν_t sit at the cells, and at a ghost take the
# mirror image of the cell's through their values on the side (mirror_ghosts!), so that the mean over
# a side's faces is the side's own: ν on a no-slip wall, where ν_t vanishes. The momentum takes
# ν + ν_t at the cells and the mean of four at a node, and ν at the nodes along the sides of the
# solid blocks.

# The distance from each cell's centre to the nearest wall, Inf without one: the no-slip sides and
# the solid blocks (distance to the rectangle), or the problem's own function of (x, y).
function wall_distances(g::Grid, flow, f)
    Nx, Ny, ax, ay = g.Nx, g.Ny, g.xaxis, g.yaxis
    d = fill(Inf, Nx + 2, Ny + 2)
    rects = [(face_at(ax, ia - 1), face_at(ax, ib), face_at(ay, ja - 1), face_at(ay, jb))
             for (ia, ib, ja, jb) in solid_blocks(g.solids)]
    for j in 2:Ny+1, i in 2:Nx+1
        x, y = centre(g, i, j)
        if f !== nothing
            d[i, j] = f(x, y)
            continue
        end
        flow.south isa NoSlip && (d[i, j] = min(d[i, j], y))
        flow.north isa NoSlip && (d[i, j] = min(d[i, j], g.Ly - y))
        flow.west isa NoSlip && (d[i, j] = min(d[i, j], x))
        flow.east isa NoSlip && (d[i, j] = min(d[i, j], g.Lx - x))
        for (x0, x1, y0, y1) in rects
            d[i, j] = min(d[i, j], hypot(max(x0 - x, 0.0, x - x1), max(y0 - y, 0.0, y - y1)))
        end
    end
    return d
end

# The fluid cells next to a no-slip wall, a side of the domain or of a solid block inside it, and
# their distance from it, half their width across it (the nearer wall's at a corner); Inf elsewhere.
function wall_cell_distances(g::Grid, flow)
    Nx, Ny, ax, ay = g.Nx, g.Ny, g.xaxis, g.yaxis
    dn = fill(Inf, Nx + 2, Ny + 2)
    near!(i, j, h) = is_solid(g.solids, i, j) || (dn[i, j] = min(dn[i, j], h / 2))
    for i in 2:Nx+1
        flow.south isa NoSlip && near!(i, 2, width(ay, 2))
        flow.north isa NoSlip && near!(i, Ny + 1, width(ay, Ny + 1))
    end
    for j in 2:Ny+1
        flow.west isa NoSlip && near!(2, j, width(ax, 2))
        flow.east isa NoSlip && near!(Nx + 1, j, width(ax, Nx + 1))
    end
    for (ia, ib, ja, jb) in solid_blocks(g.solids)
        jb <= Ny && foreach(i -> near!(i, jb + 1, width(ay, jb + 1)), ia:ib)      # above the block
        ja >= 3 && foreach(i -> near!(i, ja - 1, width(ay, ja - 1)), ia:ib)       # below
        ib <= Nx && foreach(j -> near!(ib + 1, j, width(ax, ib + 1)), ja:jb)      # east of it
        ia >= 3 && foreach(j -> near!(ia - 1, j, width(ax, ia - 1)), ja:jb)       # west
    end
    return dn
end

# The rate of strain's γ̇² = 2u_x² + 2v_y² + s² and the vorticity's Ω² = w² at the cells, from s = u_y + v_x
# and w = v_x - u_y at the nodes: s² the mean over the cell's four corners, as viscosity! takes it,
# and w the mean, whose square would differ from the mean square by O(h) where w changes sign.
function strain_vorticity!(G, W, s, w, U, V, g::Grid)
    Nx, Ny, ax, ay = g.Nx, g.Ny, g.xaxis, g.yaxis
    @inbounds for j in 1:Ny+1, i in 1:Nx+1
        uy, vx = (U[i, j+1] - U[i, j]) / gap(ay, j), (V[i+1, j] - V[i, j]) / gap(ax, i)
        s[i, j], w[i, j] = uy + vx, vx - uy
    end
    @inbounds for j in 2:Ny+1, i in 2:Nx+1
        ux, vy = (U[i, j] - U[i-1, j]) / width(ax, i), (V[i, j] - V[i, j-1]) / width(ay, j)
        G[i, j] = 2ux^2 + 2vy^2 + (s[i-1, j-1]^2 + s[i, j-1]^2 + s[i-1, j]^2 + s[i, j]^2) / 4
        W[i, j] = ((w[i-1, j-1] + w[i, j-1] + w[i-1, j] + w[i, j]) / 4)^2
    end
    return nothing
end

# A field's condition on the sides of the solid blocks: its value there, which the parabola through
# it and the two cells nearest takes, with the diffusivity D on the side; or nothing, no flux.
struct BlockWall
    value::Float64
    D::Float64
end

# The slope at a wall of the parabola through the wall's value v and the values c1 and c2 at the
# distances n1 < n2 from it, along the normal into the fluid.
@inline wall_slope(v, c1, c2, n1, n2) = ((c1 - v) * n2^2 - (c2 - v) * n1^2) / (n1 * n2 * (n2 - n1))

# The diffusive flux D ∂c/∂n out of cell (i, j) through the side of the block beyond it in the
# direction (di, dj), n along the outward normal: from the parabola through the block's value and the
# cell and the next one away from the block.
@inline function block_flux(c, g::Grid, i, j, di, dj, wall::BlockWall)
    a = di != 0 ? g.xaxis : g.yaxis
    k = di != 0 ? i : j
    @inbounds begin
        w1, w2 = width(a, k), width(a, k - di - dj)
        c2 = c[i-di, j-dj]
    end
    @inbounds return -wall.D * wall_slope(wall.value, c[i, j], c2, w1 / 2, w1 + w2 / 2)
end
@inline block_flux(c, g::Grid, i, j, di, dj, ::Nothing) = 0.0

# ∂/∂x (D ∂c/∂x) at cell (i, j), D the mean of two cells at a face, and through the side of a solid
# block the flux of block_flux.
@inline function diffusion_x(c, D, g::Grid, i, j, wall)
    ax, sd = g.xaxis, g.solids
    @inbounds begin
        fe = open_face(sd, i + 1, j) ? (D[i, j] + D[i+1, j]) / 2 * (c[i+1, j] - c[i, j]) / gap(ax, i) :
                                       block_flux(c, g, i, j, 1, 0, wall)
        fw = open_face(sd, i - 1, j) ? (D[i, j] + D[i-1, j]) / 2 * (c[i, j] - c[i-1, j]) / gap(ax, i - 1) :
                                       -block_flux(c, g, i, j, -1, 0, wall)
        return (fe - fw) / width(ax, i)
    end
end

# The value at x of the parabola through v at 0, c1 at n1 and c2 at n2.
@inline parabola_at(v, c1, c2, n1, n2, x) =
    v * (x - n1) * (x - n2) / (n1 * n2) + c1 * x * (x - n2) / (n1 * (n1 - n2)) + c2 * x * (x - n1) / (n2 * (n2 - n1))

# The value at the distance x inside a solid block, beyond the fluid cell n next to it in the
# direction d, of the parabola through the block's value on the side and the cell and the next one
# away from the block, as wall_ghosts! takes it beyond a no-slip side of the domain; the line through
# the side's value and the cell's if the cell has no fluid neighbour away from the block.
@inline function wall_parabola(C, g::Grid, n::CartesianIndex{2}, d::CartesianIndex{2}, wall::BlockWall, x)
    along_x = d[1] != 0
    a, k, s = along_x ? (g.xaxis, n[1], d[1]) : (g.yaxis, n[2], d[2])
    w1, n2, v = width(a, k), n - d, wall.value
    if 2 <= n2[1] <= g.Nx + 1 && 2 <= n2[2] <= g.Ny + 1 && !is_solid(g.solids, n2[1], n2[2])
        @inbounds return parabola_at(v, C[n], C[n2], w1 / 2, w1 + width(a, k - s) / 2, -x)
    end
    @inbounds return v - (C[n] - v) * 2x / w1
end

# The solid cells next to the fluid hold, for a field with a value on the blocks' sides, the
# parabola's value at their centres (the mean of the two at a block's corner), which convection's
# limiter reads; solid_ghosts! has set those of a field without one to their neighbours' mean.
function block_ghosts!(C, g::Grid, wall::BlockWall)
    s = g.solids
    s isa Solids || return nothing
    @inbounds for (c, n1, n2) in s.cghost
        2 <= c[1] <= g.Nx + 1 && 2 <= c[2] <= g.Ny + 1 || continue
        x(n) = (c - n)[1] != 0 ? width(g.xaxis, c[1]) / 2 : width(g.yaxis, c[2]) / 2
        v = wall_parabola(C, g, n1, c - n1, wall, x(n1))
        C[c] = n1 == n2 ? v : (v + wall_parabola(C, g, n2, c - n2, wall, x(n2))) / 2
    end
    return nothing
end
block_ghosts!(C, g::Grid, ::Nothing) = nothing

# c's value beyond cell (i, j) in the direction (di, dj) along axis a, and its distance from the
# cell's centre, for c's gradient: the neighbour's; or across the side of a solid block the
# parabola's value at the mirror image of the cell's centre, as beyond a no-slip side of the domain,
# or c itself where the block takes no condition.
@inline function neighbour(c, a, g::Grid, i, j, di, dj, wall)
    n = di != 0 ? i : j
    open_face(g.solids, i + di, j + dj) && return (@inbounds c[i+di, j+dj]), gap(a, di + dj > 0 ? n : n - 1)
    wall === nothing && return (@inbounds c[i, j]), width(a, n)
    return wall_parabola(c, g, CartesianIndex(i, j), CartesianIndex(di, dj), wall, width(a, n) / 2), width(a, n)
end

# ∇c at cell (i, j) from the differences across its two neighbours each way.
@inline function cell_gradient(c, g::Grid, i, j, wall)
    ax, ay = g.xaxis, g.yaxis
    ce, he = neighbour(c, ax, g, i, j, 1, 0, wall)
    cw, hw = neighbour(c, ax, g, i, j, -1, 0, wall)
    cn, hn = neighbour(c, ay, g, i, j, 0, 1, wall)
    cs, hs = neighbour(c, ay, g, i, j, 0, -1, wall)
    return (ce - cw) / (he + hw), (cn - cs) / (hn + hs)
end

# A field's diffusion along y, implicit by columns as implicit_y! takes it for the low-Reynolds-number
# k-ε models (mac/turbulence.jl), with the diffusivity D at the cells: solves
#   a c' - h ∂/∂y (D ∂c'/∂y) = b
# along each column for c' at its cells, b overwritten by c'. A cell with fixed[i, j] > 0 keeps that
# value instead (ω's next to a wall). A column's cells in a solid block take no part: each stretch of
# fluid between blocks makes a system of its own, ended at a block's side as at a no-slip wall with
# the field's condition there (wall, a BlockWall or nothing for no flux), and by the domain's sides as
# implicit_y! ends a column. Across periodic sides a column without blocks makes a cyclic system.
function implicit_columns!(b, a, D, fixed, g::Grid, bcs, flow, wall, h, t, ex)
    Nx, Ny, ax, ay, sd = g.Nx, g.Ny, g.xaxis, g.yaxis, g.solids
    lo, di, up, r = ex.lo, ex.di, ex.up, ex.r
    @inbounds for i in 2:Nx+1
        x = cell_at(ax, i)
        j = 2
        while j <= Ny + 1
            if is_solid(sd, i, j)
                j += 1
                continue
            end
            ja = j
            while j <= Ny + 1 && !is_solid(sd, i, j)
                j += 1
            end
            jb = j - 1
            for jj in ja:jb
                w = width(ay, jj)
                cs = jj > ja || ja == 2 ? h * (D[i, jj] + D[i, jj-1]) / 2 / (gap(ay, jj - 1) * w) :
                     h * (wall === nothing ? 0.0 : wall.D) / (w * w)
                cn = jj < jb || jb == Ny + 1 ? h * (D[i, jj] + D[i, jj+1]) / 2 / (gap(ay, jj) * w) :
                     h * (wall === nothing ? 0.0 : wall.D) / (w * w)
                lo[jj], up[jj], di[jj], r[jj] = -cs, -cn, a[i, jj] + cs + cn, b[i, jj]
            end
            if ja == 2 && jb == Ny + 1 && bcs.south isa Periodic
                fix_rows!(lo, di, up, r, fixed, i, ja, jb)
                cyclic_solve!(ex, Ny)
            else
                one = ja == jb                              # a single cell: mirror images instead of parabolas
                if ja == 2
                    boundary_row!(lo, di, up, r, 2, 3, bcs.south, !one && flow.south isa NoSlip, width(ay, 2),
                                  width(ay, min(3, Ny + 1)), x, t)
                else
                    block_row!(lo, di, up, r, ja, ja + 1, wall, one, width(ay, ja), width(ay, min(ja + 1, jb)))
                end
                if jb == Ny + 1
                    boundary_row!(up, di, lo, r, Ny + 1, Ny, bcs.north, !one && flow.north isa NoSlip,
                                  width(ay, Ny + 1), width(ay, max(Ny, 2)), x, t)
                else
                    block_row!(up, di, lo, r, jb, jb - 1, wall, one, width(ay, jb), width(ay, max(jb - 1, ja)))
                end
                fix_rows!(lo, di, up, r, fixed, i, ja, jb)
                thomas!(lo, di, up, r, ja, jb)
            end
            for jj in ja:jb
                b[i, jj] = r[jj]
            end
        end
    end
    return nothing
end

# Rows of cells with a fixed value: c = fixed.
@inline function fix_rows!(lo, di, up, r, fixed, i, ja, jb)
    fixed === nothing && return nothing
    @inbounds for j in ja:jb
        if fixed[i, j] > 0
            lo[j], up[j], di[j], r[j] = 0.0, 0.0, 1.0, fixed[i, j]
        end
    end
    return nothing
end

# Builds a block's side into row j of a column's system as boundary_row! builds a wall's, j2 being
# the next row away from the block: the ghost of the parabola through the block's value and cells j
# and j2 (its mirror image if the stretch has a single cell), or no flux.
@inline function block_row!(out, di, in, r, j, j2, wall, one::Bool, w1, w2)
    @inbounds begin
        c = -out[j]
        out[j] = 0.0
        wall === nothing && return nothing
        v = wall.value
        if one
            di[j] += c
            r[j] += 2c * v
        else
            n1, n2 = w1 / 2, w1 + w2 / 2
            di[j] += c * (n1 + n2) / (n2 - n1)
            in[j] -= c * 2n1^2 / (n2 * (n2 - n1))
            r[j] += c * 2(n1 + n2) / n2 * v
        end
    end
    return nothing
end

# The ghosts of cell arrays such as ν_t and the diffusivities: across a periodic side a period away;
# beyond the other sides setghost!(ig, jg, i, j, sides, h, s), which sets the ghost (ig, jg) beyond
# cell (i, j) from the fields' conditions on that side (sides, one for each of bcs), h being the gap
# between the two centres and s the position along the side. At a corner, which only the corner node
# reads, beside a no-slip wall the mirror image across it of the ghost beyond the other side, so that
# the node takes the wall's value as the nodes along the wall do (a block's side gives ν there too)
# even where an inflow or outflow meets the wall; between two walls this is the cell diagonally
# across, which a corner between two open sides takes too.
function mirror_ghosts!(setghost!, arrays::Tuple, g::Grid, bcs::Tuple, flow)
    Nx, Ny, ax, ay = g.Nx, g.Ny, g.xaxis, g.yaxis
    @inbounds for j in 2:Ny+1
        if flow.west isa Periodic
            for A in arrays
                A[1, j], A[Nx+2, j] = A[Nx+1, j], A[2, j]
            end
        else
            y = cell_at(ay, j)
            setghost!(1, j, 2, j, map(b -> b.west, bcs), gap(ax, 1), y)
            setghost!(Nx + 2, j, Nx + 1, j, map(b -> b.east, bcs), gap(ax, Nx + 1), y)
        end
    end
    @inbounds for i in 2:Nx+1
        if flow.south isa Periodic
            for A in arrays
                A[i, 1], A[i, Ny+2] = A[i, Ny+1], A[i, 2]
            end
        else
            x = cell_at(ax, i)
            setghost!(i, 1, i, 2, map(b -> b.south, bcs), gap(ay, 1), x)
            setghost!(i, Ny + 2, i, Ny + 1, map(b -> b.north, bcs), gap(ay, Ny + 1), x)
        end
    end
    @inbounds for (i, j, iin, jin, iw, jw) in ((1, 1, 2, 2, Nx + 1, Ny + 1), (Nx + 2, 1, Nx + 1, 2, 2, Ny + 1),
                                               (1, Ny + 2, 2, Ny + 1, Nx + 1, 2), (Nx + 2, Ny + 2, Nx + 1, Ny + 1, 2, 2))
        if flow.west isa Periodic
            foreach(A -> A[i, j] = A[iw, j], arrays)
        elseif flow.south isa Periodic
            foreach(A -> A[i, j] = A[i, jw], arrays)
        elseif (j == 1 ? flow.south : flow.north) isa NoSlip      # across the wall below or above
            setghost!(i, j, i, jin, map(b -> j == 1 ? b.south : b.north, bcs), gap(ay, j == 1 ? 1 : Ny + 1),
                      face_at(ax, i == 1 ? 1 : Nx + 1))
        elseif (i == 1 ? flow.west : flow.east) isa NoSlip        # across the wall to the west or east
            setghost!(i, j, iin, j, map(b -> i == 1 ? b.west : b.east, bcs), gap(ax, i == 1 ? 1 : Nx + 1),
                      face_at(ay, j == 1 ? 1 : Ny + 1))
        else
            foreach(A -> A[i, j] = A[iin, jin], arrays)
        end
    end
    return nothing
end

# The ghosts of a field as these models take them: each side's condition, the corners and the solid
# cells next to the fluid (turbulence_bc!), the parabola's ghost beyond a no-slip wall where the
# field has a Dirichlet condition (wall_ghosts!), and the parabola's values in the solid cells next
# to the fluid where it has a value on the blocks' sides, wall (block_ghosts!).
function field_bc!(C, g::Grid, bcs, flow, wall, t)
    turbulence_bc!(C, g, bcs, t)
    wall_ghosts!(C, g, bcs, flow)
    block_ghosts!(C, g, wall)
    return nothing
end

# The momentum's viscosity from ν_t at the cells (ghosts included): ν + ν_t at the cells, the mean of
# the four around a node, and ν at the nodes along the sides of the solid blocks; u_y + v_x at the
# nodes, s, as eddy_viscosity! leaves it for the k-ε models. Returns the largest.
function momentum_viscosity!(vf::ViscosityFields, νt, U, V, g::Grid, ν)
    Nx, Ny, ax, ay = g.Nx, g.Ny, g.xaxis, g.yaxis
    (; νc, νn, s) = vf
    @inbounds for j in 1:Ny+2, i in 1:Nx+2
        νc[i, j] = ν + νt[i, j]
    end
    @inbounds for j in 1:Ny+1, i in 1:Nx+1
        s[i, j] = (U[i, j+1] - U[i, j]) / gap(ay, j) + (V[i+1, j] - V[i, j]) / gap(ax, i)
        νn[i, j] = (νc[i, j] + νc[i+1, j] + νc[i, j+1] + νc[i+1, j+1]) / 4
    end
    @inbounds for (ia, ib, ja, jb) in solid_blocks(g.solids)
        for i in ia-1:ib
            ja >= 3 && (νn[i, ja-1] = ν)
            jb <= Ny && (νn[i, jb] = ν)
        end
        for j in ja-1:jb
            ia >= 3 && (νn[ia-1, j] = ν)
            ib <= Nx && (νn[ib, j] = ν)
        end
    end
    return max(maximum(νc), maximum(νn))
end

# The substep that keeps the explicit part stable and positive: 0.4 over the largest
# |u|/Δx + |v|/Δy + 2D/Δx² over the fluid cells, D the largest diffusivity there and beside it along x.
function wall_resolved_rate(U, V, g::Grid, Ds::Tuple)
    Nx, Ny, ax, ay = g.Nx, g.Ny, g.xaxis, g.yaxis
    λ = 0.0
    @inbounds for j in 2:Ny+1, i in 2:Nx+1
        is_solid(g.solids, i, j) && continue
        dx, dy = width(ax, i), width(ay, j)
        u = max(abs(U[i-1, j]), abs(U[i, j]))
        v = max(abs(V[i, j-1]), abs(V[i, j]))
        D = 0.0
        for A in Ds
            D = max(D, A[i, j], A[i-1, j], A[i+1, j])
        end
        λ = max(λ, u / dx + v / dy + 2D / dx^2)
    end
    return λ
end
