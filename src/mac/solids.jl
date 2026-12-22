# Solid blocks (solids.jl) on the MAC2 grid. A block covers the cells between the grid lines at its
# edges, and its sides are no-slip walls at rest:
#   - every face of its cells carries no velocity, except a face inside the block next to a face of
#     the fluid across the block's side, a ghost whose velocity is the image of that face's, scaled
#     by their cells' widths so that it vanishes on the side (the mirror image of a ghost beyond a
#     no-slip side of the domain, where the widths are equal) (apply_solids!), and likewise a face
#     on a closed side of the domain next to the face of the fluid on that side across the block's
#     (close_solids!), which the shear rate at the node between them reads;
#   - the pressure solves the rectangle's problem with no flux through the blocks' sides, by the
#     capacitance-matrix method (Capacitance);
#   - with the k-ε model k and ε have no flux through them, and the cells next to them take the wall
#     functions (the ghosts of solid_ghosts!, open_face, and mac/turbulence.jl); with the models that
#     resolve the viscous sublayer each side is a wall to them as a no-slip side of the domain is
#     (mac/wall_resolved.jl).
# A block is at least two cells across each way, so that no face inside it has fluid on both sides,
# and blocks neither overlap nor touch, not even at a corner.
struct NoSolids end

struct Solids
    blocks::Vector{NTuple{4, Int}}                  # cells ia:ib along x and ja:jb along y of each block
    solid::Matrix{Bool}                             # (Nx+2) x (Ny+2): whether a cell is solid, ghosts included
    uzero::Vector{CartesianIndex{2}}                # the U faces of solid cells that carry no velocity
    ughost::Vector{Tuple{CartesianIndex{2}, CartesianIndex{2}, Float64}}    # the others, inside a block next to a
                                                    # fluid face: (face, that face, -w/w' of their cells' widths)
    vzero::Vector{CartesianIndex{2}}
    vghost::Vector{Tuple{CartesianIndex{2}, CartesianIndex{2}, Float64}}
    sghost::NTuple{2, Vector{Tuple{CartesianIndex{2}, CartesianIndex{2}, Float64}}}  # the ghost faces of U and of V
                                                    # on closed sides, as ughost
    cghost::Vector{NTuple{3, CartesianIndex{2}}}    # the solid cells next to fluid: (cell, the one or two fluid cells)
end

@inline is_solid(::NoSolids, i, j) = false
@inline is_solid(s::Solids, i, j) = @inbounds s.solid[i, j]
# Whether a field's flux reaches cell (i, j) from a fluid cell next to it: not if (i, j) is solid.
@inline open_face(::NoSolids, i, j) = true
@inline open_face(s::Solids, i, j) = @inbounds !s.solid[i, j]
# Each block's cells ia:ib along x and ja:jb along y.
solid_blocks(::NoSolids) = ()
solid_blocks(s::Solids) = s.blocks
has_blocks(::NoSolids) = false
has_blocks(::Solids) = true

solid_cells(::Tuple{}, xa, ya, Nx, Ny, Lx, Ly, ends) = NoSolids()

function solid_cells(blocks, xa, ya, Nx, Ny, Lx, Ly, ends)
    solid = zeros(Bool, Nx + 2, Ny + 2)
    ranges = NTuple{4, Int}[]
    for b in blocks
        b isa SolidBlock || throw(ArgumentError("solids(pb) lists SolidBlocks; got a $(typeof(b))"))
        ia, ib = block_cells(xa, Nx, Lx, b.x, "x")
        ja, jb = block_cells(ya, Ny, Ly, b.y, "y")
        ib > ia && jb > ja ||
            throw(ArgumentError("a solid block must be at least two cells across along x and along y; the block over " *
                                "x = $(b.x), y = $(b.y) is $(ib - ia + 1) × $(jb - ja + 1)"))
        any(@view solid[ia-1:ib+1, ja-1:jb+1]) &&
            throw(ArgumentError("solid blocks may neither overlap nor touch; the block over x = $(b.x), y = $(b.y) does"))
        solid[ia:ib, ja:jb] .= true
        push!(ranges, (ia, ib, ja, jb))
    end
    # Beyond an open side a block continues, as the flow does (and a period away beyond a wrapped
    # one), so that the faces on the side are those of the block's inside; a closed side's ghosts
    # are not fluid.
    beyond(e, inside, across) = e isa Open ? inside : e isa Wrapped ? across : false
    for j in 2:Ny+1
        solid[1, j] = beyond(ends.west, solid[2, j], solid[Nx+1, j])
        solid[Nx+2, j] = beyond(ends.east, solid[Nx+1, j], solid[2, j])
    end
    for i in 1:Nx+2
        solid[i, 1] = beyond(ends.south, solid[i, 2], solid[i, Ny+1])
        solid[i, Ny+2] = beyond(ends.north, solid[i, Ny+1], solid[i, 2])
    end
    flows(e) = !(e isa Closed)
    fluid(i, j) = 1 <= i <= Nx + 2 && 1 <= j <= Ny + 2 && !solid[i, j] &&
                  (2 <= i <= Nx + 1 || flows(i == 1 ? ends.west : ends.east)) &&
                  (2 <= j <= Ny + 1 || flows(j == 1 ? ends.south : ends.north))
    # A ghost face and the fluid's face across the side, a and b the widths of their cells across it.
    image(f, n, a, b) = (f, n, -a / b)
    uzero, ughost = CartesianIndex{2}[], Tuple{CartesianIndex{2}, CartesianIndex{2}, Float64}[]
    for j in 2:Ny+1, i in 1:Nx+1                    # U[i, j] lies between cells (i, j) and (i+1, j)
        solid[i, j] || solid[i+1, j] || continue
        f = CartesianIndex(i, j)
        if solid[i, j] && solid[i+1, j] && fluid(i, j + 1) && fluid(i + 1, j + 1)
            push!(ughost, image(f, CartesianIndex(i, j + 1), width(ya, j), width(ya, j + 1)))
        elseif solid[i, j] && solid[i+1, j] && fluid(i, j - 1) && fluid(i + 1, j - 1)
            push!(ughost, image(f, CartesianIndex(i, j - 1), width(ya, j), width(ya, j - 1)))
        else
            push!(uzero, f)
        end
    end
    vzero, vghost = CartesianIndex{2}[], Tuple{CartesianIndex{2}, CartesianIndex{2}, Float64}[]
    for j in 1:Ny+1, i in 2:Nx+1                    # V[i, j] lies between cells (i, j) and (i, j+1)
        solid[i, j] || solid[i, j+1] || continue
        f = CartesianIndex(i, j)
        if solid[i, j] && solid[i, j+1] && fluid(i + 1, j) && fluid(i + 1, j + 1)
            push!(vghost, image(f, CartesianIndex(i + 1, j), width(xa, i), width(xa, i + 1)))
        elseif solid[i, j] && solid[i, j+1] && fluid(i - 1, j) && fluid(i - 1, j + 1)
            push!(vghost, image(f, CartesianIndex(i - 1, j), width(xa, i), width(xa, i - 1)))
        else
            push!(vzero, f)
        end
    end
    # On a closed side, a face next to a solid cell whose neighbour along the side is next to a fluid
    # cell is that face's image (U's along x, at i = 1 and Nx + 1, and V's along y).
    usides, vsides = Tuple{CartesianIndex{2}, CartesianIndex{2}, Float64}[], Tuple{CartesianIndex{2}, CartesianIndex{2}, Float64}[]
    for (e, f, c) in ((ends.west, 1, 2), (ends.east, Nx + 1, Nx + 1)), j in 2:Ny+1
        e isa Closed && solid[c, j] || continue
        n = !solid[c, j+1] && j < Ny + 1 ? j + 1 : !solid[c, j-1] && j > 2 ? j - 1 : 0
        n > 0 && push!(usides, image(CartesianIndex(f, j), CartesianIndex(f, n), width(ya, j), width(ya, n)))
    end
    for (e, f, c) in ((ends.south, 1, 2), (ends.north, Ny + 1, Ny + 1)), i in 2:Nx+1
        e isa Closed && solid[i, c] || continue
        n = !solid[i+1, c] && i < Nx + 1 ? i + 1 : !solid[i-1, c] && i > 2 ? i - 1 : 0
        n > 0 && push!(vsides, image(CartesianIndex(i, f), CartesianIndex(n, f), width(xa, i), width(xa, n)))
    end
    filter!(f -> !any(s -> s[1] == f, usides), uzero)
    filter!(f -> !any(s -> s[1] == f, vsides), vzero)
    cghost = NTuple{3, CartesianIndex{2}}[]
    for j in 2:Ny+1, i in 2:Nx+1
        solid[i, j] || continue
        nb = [CartesianIndex(p, q) for (p, q) in ((i - 1, j), (i + 1, j), (i, j - 1), (i, j + 1)) if fluid(p, q)]
        isempty(nb) || push!(cghost, (CartesianIndex(i, j), first(nb), last(nb)))
    end
    return Solids(ranges, solid, uzero, ughost, vzero, vghost, (usides, vsides), cghost)
end

# What MAC2 takes along with solid blocks: the direct pressure solver, explicit viscosity, a constant
# viscosity, the k-ε model with wall functions, the k-ω models or Spalart–Allmaras, and neither
# scalars nor a variable density.
function check_solid_options(d, pb, ts)
    name = nameof(typeof(pb))
    d.psolver === :fft ||
        throw(ArgumentError("MAC2 takes solid blocks with the direct pressure solver only (psolver = :fft)"))
    uses_implicit_viscous(ts) &&
        throw(ArgumentError("MAC2 takes solid blocks with the explicit time schemes (Euler, AB2, RK3) only; " *
                            "$(nameof(typeof(ts))) solves for its viscous term, which the blocks' sides would change"))
    has_scalars(pb) && throw(ArgumentError("MAC2 does not yet transport scalars past solid blocks ($name has both)"))
    has_variable_density(pb) && throw(ArgumentError("MAC2 does not yet take a variable density with solid blocks ($name has both)"))
    if has_variable_viscosity(pb)
        m = viscosity_model(pb)
        m isa KEpsilon && m.wall_functions || m isa Union{AbstractKOmega, SpalartAllmaras} ||
            throw(ArgumentError("MAC2 takes solid blocks with a constant viscosity, the k-ε model with wall functions " *
                                "(KEpsilon()), the k-ω models or Spalart–Allmaras only; $name has a $(nameof(typeof(m)))" *
                                (m isa KEpsilon ? " without wall functions" : "")))
        # The wall functions and the wall distances see a block's sides inside the domain only.
        (Lx, Ly), flow = domain(pb), boundary_conditions(pb)
        for b in solids(pb)
            on = (south = b.y[1] <= 1e-9 * Ly, east = b.x[2] >= Lx - 1e-9 * Lx, north = b.y[2] >= Ly - 1e-9 * Ly,
                  west = b.x[1] <= 1e-9 * Lx)
            any(side -> on[side] && flow[side] isa Periodic, SIDES) &&
                throw(ArgumentError("MAC2 does not yet take a turbulence model with a solid block on a periodic side; the " *
                                    "block over x = $(b.x), y = $(b.y) is on one"))
        end
    end
    return nothing
end

# The cells of an axis between a block's edges x0 and x1, which must be faces of the axis.
function block_cells(a, n, L, (x0, x1), name)
    0 <= x0 && x1 <= L ||
        throw(ArgumentError("a solid block lies within the domain: its $name runs from $x0 to $x1, outside [0, $L]"))
    return grid_line(a, n, L, x0, name) + 1, grid_line(a, n, L, x1, name)
end
function grid_line(a, n, L, x, name)
    i = argmin(i -> abs(face_at(a, i) - x), 1:n+1)
    abs(face_at(a, i) - x) <= 1e-9 * L ||
        throw(ArgumentError("a solid block's edges lie on grid lines, but no grid line lies at $name = $x " *
                            "(the nearest is at $(face_at(a, i)))"))
    return i
end

# The blocks' velocity: zero on their faces, the image of the fluid's next to their sides.
apply_solids!(U, V, ::NoSolids) = nothing
function apply_solids!(U, V, s::Solids)
    zero_solid_faces!(U, V, s)
    @inbounds for (f, n, c) in s.ughost
        U[f] = c * U[n]
    end
    @inbounds for (f, n, c) in s.vghost
        V[f] = c * V[n]
    end
    return nothing
end
zero_solid_faces!(U, V, s::Solids) = begin
    @inbounds for f in s.uzero
        U[f] = 0.0
    end
    @inbounds for f in s.vzero
        V[f] = 0.0
    end
    return nothing
end
# After the sides' conditions, which set every face along a side (an inflow's inside a block, say):
# the zeros again, and the ghosts on the closed sides, from the sides' faces.
close_solids!(U, V, ::NoSolids) = nothing
function close_solids!(U, V, s::Solids)
    zero_solid_faces!(U, V, s)
    @inbounds for (f, n, c) in s.sghost[1]
        U[f] = c * U[n]
    end
    @inbounds for (f, n, c) in s.sghost[2]
        V[f] = c * V[n]
    end
    return nothing
end

# The ghosts of a cell field (k or ε) in the solid cells next to the fluid: the mean of their fluid
# neighbours, the mirror image that has no flux through the side between them. A cell at a block's
# corner has a fluid neighbour across each of two sides and takes the mean of both; the diffusion
# does not read it there (open_face), and convection only as the far-upwind value of its limiter.
solid_ghosts!(C, ::NoSolids) = nothing
function solid_ghosts!(C, s::Solids)
    @inbounds for (c, n1, n2) in s.cghost
        C[c] = (C[n1] + C[n2]) / 2
    end
    return nothing
end

# The pressure on the rectangle less the blocks, by the capacitance-matrix method (Buzbee, Dorr,
# George & Golub 1971). The rectangle's Laplacian L (the fast solver's) becomes the blocks' one
#   L_m = L + Σ_f (e_a/(w_a d_f) - e_b/(w_b d_f)) (e_a - e_b)ᵀ + Σ_blocks κ e_s e_sᵀ,
# the first sum over the faces f between a fluid cell a and a solid cell b, w being a cell's width
# across f and d_f the gap across it, which removes their fluxes, and the second anchoring one solid
# cell s of each block, whose cells would otherwise make a problem of their own without a Dirichlet
# end. With L_m = L + U Vᵀ, Woodbury's identity gives
#   L_m⁻¹ r = y - L⁻¹ U C⁻¹ Vᵀ y,   y = L⁻¹ r,   C = I + Vᵀ L⁻¹ U,
# two of the rectangle's solves and one with the capacitance matrix C, factorized once from as many
# of the rectangle's solves as it has columns. The solid cells take no right-hand side, so their
# pressure is zero. L must be regular: the domain needs an open side.
struct Capacitance{F}
    a::Vector{Int}              # linear index of each face's fluid cell (0 for an anchor), in the Nx × Ny pressure
    b::Vector{Int}              # and of its solid cell (the anchored cell)
    ca::Vector{Float64}         # U's entry at a, 1/(w_a d_f)
    cb::Vector{Float64}         # and at b, -1/(w_b d_f) (κ for an anchor)
    C::F                        # the factorized capacitance matrix
    solid::Matrix{Bool}         # Nx × Ny: the solid cells
    β::Vector{Float64}
    y::Matrix{Float64}
    w::Matrix{Float64}
end

capacitance(fd, g, ::NoSolids) = nothing

function capacitance(fd, g, s::Solids)
    fd.null == 0 ||
        throw(ArgumentError("a domain with solid blocks needs an open side (an outflow): its pressure is found from the " *
                            "rectangle's, which must then be regular"))
    Nx, Ny, ax, ay = g.Nx, g.Ny, g.xaxis, g.yaxis
    lin = LinearIndices((Nx, Ny))
    solid = s.solid[2:Nx+1, 2:Ny+1]
    a, b, ca, cb = Int[], Int[], Float64[], Float64[]
    face!(p, q, wp, wq, d) = begin                  # cells p and q (pressure indices) either side of a face
        solid[p] == solid[q] && return
        (f, sd, wf, ws) = solid[q] ? (p, q, wp, wq) : (q, p, wq, wp)
        push!(a, lin[f]); push!(b, lin[sd]); push!(ca, 1 / (wf * d)); push!(cb, -1 / (ws * d))
    end
    for j in 1:Ny, i in 1:Nx-1                      # pressure cells (i, j) and (i+1, j), axis cells i+1 and i+2
        face!(CartesianIndex(i, j), CartesianIndex(i + 1, j), width(ax, i + 1), width(ax, i + 2), gap(ax, i + 1))
    end
    for j in 1:Ny-1, i in 1:Nx
        face!(CartesianIndex(i, j), CartesianIndex(i, j + 1), width(ay, j + 1), width(ay, j + 2), gap(ay, j + 1))
    end
    for (ia, _, ja, _) in s.blocks
        push!(a, 0); push!(b, lin[ia-1, ja-1]); push!(ca, 0.0)
        push!(cb, 1 / (width(ax, ia) * gap(ax, ia)))
    end
    m = length(a)
    C = Matrix{Float64}(I, m, m)
    z = zeros(Nx, Ny)
    for c in 1:m
        fill!(z, 0.0)
        a[c] > 0 && (z[a[c]] = ca[c])
        z[b[c]] += cb[c]
        solve_poisson!(z, z, fd)
        for r in 1:m
            C[r, c] += a[r] > 0 ? z[a[r]] - z[b[r]] : z[b[r]]
        end
    end
    return Capacitance(a, b, ca, cb, lu!(C), solid, zeros(m), zeros(Nx, Ny), zeros(Nx, Ny))
end

# Φ solves L_m Φ = r (r is overwritten: zero in the solid cells).
solve_pressure!(Φ, r, fd, ::Nothing) = solve_poisson!(Φ, r, fd)
function solve_pressure!(Φ, r, fd, c::Capacitance)
    @inbounds for k in eachindex(r)
        c.solid[k] && (r[k] = 0.0)
    end
    y, w, β, a, b = c.y, c.w, c.β, c.a, c.b
    solve_poisson!(y, r, fd)
    @inbounds for k in eachindex(β)
        β[k] = a[k] > 0 ? y[a[k]] - y[b[k]] : y[b[k]]
    end
    ldiv!(c.C, β)
    fill!(w, 0.0)
    @inbounds for k in eachindex(β)
        a[k] > 0 && (w[a[k]] += c.ca[k] * β[k])
        w[b[k]] += c.cb[k] * β[k]
    end
    solve_poisson!(w, w, fd)
    @. Φ = y - w
    return Φ
end
