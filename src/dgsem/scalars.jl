# The DGSEM's transported scalars (src/scalars.jl), each of degree p at the velocity nodes, laid out
# as a velocity component, with its lines and side data in the state (DGScalar, dgsem.jl).
#
# The velocity that carries them is not the state's but its reconstruction (convecting_velocity!):
# each component normal to the faces it crosses made continuous across them, its value there the
# face's normal velocity as the projection's divergence takes it, and projected along the faces to
# degree p - 1 (Bastian & Rivière 2003 reconstruct a DG velocity in H(div) to carry a transported
# quantity). Its divergence is then the projection's (operators.jl), interpolated: zero at every
# node once the velocity is projected. The state's own velocity is divergence-free only against the
# pressures of degree p - 1, and its divergence at the nodes is not small on coarse meshes (0.5 on
# the manufactured flow with K = 2, p = 3): carried by it, a uniform scalar would drift, or the
# scalar would not be conserved, or it would grow (that flow's steady velocity made the scalar's
# operator unstable, an eigenvalue at +2.9). Carried by the reconstruction, it does none of these.
#
# Convection is ½[∇·(u c) + u·∇c] - ½ c ∇·u: along each line, for the velocity W normal to the
# line's faces, ½ Σ_m D_im (W_m + W_i)(c_m - c_i) in strong form, which keeps a uniform scalar
# uniform even where ∇·u is not zero, as at an impulsive start through an inflow (MAC2's
# div(u c) - c div(u) does the same, mac/scalar_transport.jl). Once the velocity is projected, the
# last term vanishes and with the SBP property of the LGL derivative the scalar is conserved but
# for what crosses the sides, and convection neither adds to ∫ c² nor takes from it but through
# the faces' upwind flux W c↑, which takes from it: on each face the strong form leaves W (c↑ - c)/ω
# times the outward normal at each trace, nothing where the flow leaves the element and |W| (c - c↑)/ω
# where it enters, c↑ being the trace across the face. Where the flow enters through a side, c↑ is
# a Dirichlet condition's value, or on a Neumann side the trace itself, which adds nothing.
#
# Diffusion is the velocity's SIPG Laplacian along the scalar's own lines (line.jl), with each
# side's data: Nitsche's terms, g lo or g hi, for a Dirichlet value g, and q/ω at the side's nodes
# for a Neumann derivative q, the flux ∫ q v through the side. RK3CN takes it implicitly, by fast
# diagonalization along the scalar's lines, as it does the velocity's.

# Each scalar's data on the sides at time t (DGScalar), from scs, the problem's scalars. The sides
# are written out, as in side_data! (operators.jl).
function scalar_side_data!(st::DGState, scs, t)
    each_scalar((c, s) -> scalar_side_data!(c, s.bcs, t), st.cs, scs)
    return nothing
end

function scalar_side_data!(c::DGScalar, bcs, t)
    side_values!(c.south, bcs.south, c.x.x, t)
    side_values!(c.east, bcs.east, c.y.x, t)
    side_values!(c.north, bcs.north, c.x.x, t)
    side_values!(c.west, bcs.west, c.y.x, t)
    return nothing
end

# The data of a condition at the nodes s along its side.
function side_values!(v, bc::Dirichlet, s, t)
    for I in eachindex(v)
        v[I] = bc.value(s[I], t)
    end
    return nothing
end
function side_values!(v, bc::Neumann, s, t)
    for I in eachindex(v)
        v[I] = bc.derivative(s[I], t)
    end
    return nothing
end
side_values!(v, ::Periodic, s, t) = nothing

# The conditions are weak: in the operators below, with the data each takes at its own time. The
# state's data are left at t, for wall_gradient.
apply_scalar_bc!(d::DGSEM, ws::DGWorkspace, st::DGState, pb, t) = scalar_side_data!(st, ws.scalars, t)

# --- Convection ------------------------------------------------------------------------------
function scalar_convection!(K, d::DGSEM, ws::DGWorkspace, st::DGState, pb, t)
    side_data!(ws, pb, t)
    scalar_side_data!(st, ws.scalars, t)
    convecting_velocity!(ws, st)
    each_scalar((Kc, C, c) -> convect_scalar!(Kc, C, ws.ur, ws.vr, c), K, st.C, st.cs)
    return nothing
end

# The velocity that carries the scalars, from the state's and the sides' data (side_data!), into
# ws.ur and ws.vr: u made continuous across the faces between elements along x and v along y
# (continuous_normal!), then projected to degree p - 1 along the other direction, u by y.Π y.R from
# the right and v by x.Π x.R from the left. Its u on a face is then R of the face's normal velocity
# along it, as in divergence! (operators.jl), whose terms it reproduces: the derivative along x of
# the first is x.R of x.Dv's strong form with its face terms (the polynomial differs from u by L_{p-1}
# and L_p, orthogonal to degree p - 2), so the divergence is x.Π D y.Πᵀ, D being divergence!'s.
function convecting_velocity!(ws::DGWorkspace, st::DGState)
    m, s = st.mesh, ws.sides
    continuous_normal!(ws.ur, st.U, m.x, s.west.n, s.east.n, ws.legendre, Val(1))
    mul!(ws.tu, ws.ur, transpose(m.y.R))
    mul!(ws.ur, ws.tu, transpose(m.y.Π))
    continuous_normal!(ws.vr, st.V, m.y, s.south.n, s.north.n, ws.legendre, Val(2))
    mul!(ws.tv, m.x.R, ws.vr)
    mul!(ws.vr, m.x.Π, ws.tv)
    return nothing
end

# R = W, the velocity normal to the faces of the line l along dimension k of W, with each element's
# end values moved to the faces' values: the mean of the two traces between elements, the side's
# data lo or hi where l ends in :dirichlet (the normal velocity given), the trace on an outflow.
# Each element adds α L_{p-1} + β L_p, which changes no moment against degree p - 2: with the
# corrections δa and δb at ξ = -1 and 1, α + β = δb and (-1)^p (β - α) = δa.
function continuous_normal!(R, W, l::DGLine, lo, hi, (Lm, Lp), ::Val{k}) where {k}
    n, N, K = l.n, l.N, l.K
    s = iseven(n - 1) ? 1.0 : -1.0                     # (-1)^p
    periodic = l.ends[1] === :periodic
    @inbounds for e in 1:K, I in axes(W, 3 - k)
        a, b = (e - 1) * n + 1, e * n                  # the element's end nodes
        w(i) = k == 1 ? W[i, I] : W[I, i]
        fa = e > 1 ? (w(a - 1) + w(a)) / 2 : periodic ? (w(N) + w(1)) / 2 : l.ends[1] === :dirichlet ? lo[I] : w(a)
        fb = e < K ? (w(b) + w(b + 1)) / 2 : periodic ? (w(N) + w(1)) / 2 : l.ends[2] === :dirichlet ? hi[I] : w(b)
        δa, δb = fa - w(a), fb - w(b)
        α, β = (δb - s * δa) / 2, (δb + s * δa) / 2
        for i in 1:n
            if k == 1
                R[a+i-1, I] = W[a+i-1, I] + α * Lm[i] + β * Lp[i]
            else
                R[I, a+i-1] = W[I, a+i-1] + α * Lm[i] + β * Lp[i]
            end
        end
    end
    return nothing
end

# K = ½[∇·(u c) + u·∇c] - ½ c ∇·u for the scalar C carried by (Ur, Vr).
function convect_scalar!(K, C, Ur, Vr, c::DGScalar)
    fill!(K, 0.0)
    scalar_convect_x!(K, Ur, C, c.x, c.west, c.east)
    scalar_convect_y!(K, Vr, C, c.y, c.south, c.north)
    return nothing
end

# K += the x part, W the velocity along x: l is the scalar's line along x, and glo and ghi its data
# on the sides x = 0 and x = Lx, its values where l ends in :dirichlet.
function scalar_convect_x!(K, W, C, l::DGLine, glo, ghi)
    n, N, Dj, ω = l.n, l.N, l.Dj, l.ω
    @inbounds for J in 1:size(K, 2)
        for o in 0:n:N-n, i in 1:n
            ci, wi, a, e = C[o+i, J], W[o+i, J], 0.0, o ÷ n + 1
            @simd for m in 1:n
                a += Dj[i, m, e] * (W[o+m, J] + wi) * (C[o+m, J] - ci)
            end
            K[o+i, J] += a / 2
        end
        for a in n:n:N-n
            upwind_x!(K, C, ω, (W[a, J] + W[a+1, J]) / 2, a, a + 1, J)
        end
        if l.ends[1] === :periodic                     # the face at Lx = 0
            upwind_x!(K, C, ω, (W[N, J] + W[1, J]) / 2, N, 1, J)
        else
            w = W[1, J]
            w > 0 && l.ends[1] === :dirichlet && (K[1, J] += w * (C[1, J] - glo[J]) / ω[1])
            w = W[N, J]
            w < 0 && l.ends[2] === :dirichlet && (K[N, J] -= w * (C[N, J] - ghi[J]) / ω[N])
        end
    end
    return nothing
end

# The face between the traces a (behind) and b of row J, with the normal velocity w along +x: the
# trace downstream gets |w| (c - c↑)/ω.
@inline function upwind_x!(K, C, ω, w, a, b, J)
    if w > 0
        K[b, J] += w * (C[b, J] - C[a, J]) / ω[b]
    else
        K[a, J] -= w * (C[a, J] - C[b, J]) / ω[a]
    end
    return nothing
end

# K += the y part, W the velocity along y, l the scalar's line along y: as scalar_convect_x! along
# the columns.
function scalar_convect_y!(K, W, C, l::DGLine, glo, ghi)
    n, N, Dj, ω, Nx = l.n, l.N, l.Dj, l.ω, size(K, 1)
    @inbounds for o in 0:n:N-n, j in 1:n, m in 1:n
        d, J, M = Dj[j, m, o ÷ n + 1] / 2, o + j, o + m
        @simd for I in 1:Nx
            K[I, J] += d * (W[I, M] + W[I, J]) * (C[I, M] - C[I, J])
        end
    end
    @inbounds for a in n:n:N-n, I in 1:Nx
        upwind_y!(K, C, ω, (W[I, a] + W[I, a+1]) / 2, I, a, a + 1)
    end
    if l.ends[1] === :periodic                         # the face at Ly = 0
        @inbounds for I in 1:Nx
            upwind_y!(K, C, ω, (W[I, N] + W[I, 1]) / 2, I, N, 1)
        end
    else
        @inbounds for I in 1:Nx
            w = W[I, 1]
            w > 0 && l.ends[1] === :dirichlet && (K[I, 1] += w * (C[I, 1] - glo[I]) / ω[1])
            w = W[I, N]
            w < 0 && l.ends[2] === :dirichlet && (K[I, N] -= w * (C[I, N] - ghi[I]) / ω[N])
        end
    end
    return nothing
end

@inline function upwind_y!(K, C, ω, w, I, a, b)
    if w > 0
        K[I, b] += w * (C[I, b] - C[I, a]) / ω[b]
    else
        K[I, a] -= w * (C[I, a] - C[I, b]) / ω[a]
    end
    return nothing
end

# --- Diffusion -------------------------------------------------------------------------------
function scalar_laplacian!(L, d::DGSEM, ws::DGWorkspace, st::DGState, pb, t)
    scalar_side_data!(st, ws.scalars, t)
    each_scalar((Lc, C, c) -> (scalar_laplacian!(Lc, C, c); nothing), L, st.C, st.cs)
    return nothing
end

# A = Lv C along x plus along y with the scalar's lines, and the sides' data: Nitsche's terms of
# the Dirichlet values through lo and hi (which are zero at the other ends), and q/ω at the nodes of
# a Neumann side.
function scalar_laplacian!(A, C, c::DGScalar)
    x, y = c.x, c.y
    mul!(A, x.Lv, C)
    mul!(A, C, transpose(y.Lv), 1.0, 1.0)
    @inbounds for J in 1:y.N
        @simd for I in 1:x.N
            A[I, J] += c.south[I] * y.lo[J] + c.north[I] * y.hi[J] + x.lo[I] * c.west[J] + x.hi[I] * c.east[J]
        end
    end
    @inbounds if y.ends[1] === :neumann
        for I in 1:x.N
            A[I, 1] += c.south[I] / y.ω[1]
        end
    end
    @inbounds if y.ends[2] === :neumann
        for I in 1:x.N
            A[I, y.N] += c.north[I] / y.ω[y.N]
        end
    end
    @inbounds if x.ends[1] === :neumann
        for J in 1:y.N
            A[1, J] += c.west[J] / x.ω[1]
        end
    end
    @inbounds if x.ends[2] === :neumann
        for J in 1:y.N
            A[x.N, J] += c.east[J] / x.ω[x.N]
        end
    end
    return A
end

# (I - c L) C = C for each scalar, c its coefficient (named as the scalars), the sides' data at t:
# C += δ with (I - c L₀) δ = c L(C), as implicit_viscous! does (operators.jl).
function implicit_scalar_diffusion!(d::DGSEM, ws::DGWorkspace, st::DGState, c, pb, t)
    scalar_side_data!(st, ws.scalars, t)
    each_scalar(st.C, st.cs, ws.sd, c) do C, cs, fd, ck
        ck == 0 || add_increment!(C, scalar_laplacian!(ws.R, C, cs), fd, ck)
        return nothing
    end
    return nothing
end

# --- Sources and buoyancy --------------------------------------------------------------------
add_scalar_sources!(F, d::DGSEM, ws::DGWorkspace, pb, t) =
    each_scalar((Fc, s) -> add_scalar_source!(Fc, ws.mesh, s, t), F, ws.scalars)

function add_scalar_source!(F, m::DGMesh, s::Scalar, t)
    s.source === nothing && return nothing
    for I in CartesianIndices(F)
        F[I] += s.source(nodexy(m, Tuple(I)...)..., t)
    end
    return nothing
end

# At the velocity nodes, where the scalars are: exact, with no averaging.
add_buoyancy!(F::Tuple, d::DGSEM, ws::DGWorkspace, st::DGState, pb, t) =
    each_scalar((C, s) -> add_nodal_buoyancy!(F[1], F[2], C, s.buoyancy), st.C, ws.scalars)

# The buoyancy of one scalar, (bx, by)(c - c₀).
function add_nodal_buoyancy!(Fu, Fv, C, b::Buoyancy)
    bx, by = buoyancy_vector(b)
    c0 = b.reference
    bx != 0 && (@. Fu += bx * (C - c0))
    by != 0 && (@. Fv += by * (C - c0))
    return nothing
end
add_nodal_buoyancy!(Fu, Fv, C, ::Nothing) = nothing

# --- Measures --------------------------------------------------------------------------------
# The derivative of the scalar `name` along the outward normal of `side`, at the nodes along it in
# order: the flux through the side that the scalar's Laplacian takes (line.jl). On a Dirichlet side
# it is the derivative of the trace less τ times its departure from the side's value (Nitsche's
# penalty, τ = (p + 1)²/h, h the size across the side of the elements there), on a Neumann side the
# side's data.
# Each is exact for a linear scalar, and what the Laplacian takes out of the scalar is their
# integral along the sides, Σ ω q (the weights along the side): so at a steady state of a scalar
# without sources that crosses the sides only by diffusion, as through a box's walls, the fluxes
# through them balance to rounding. The side data must be up to date, as simulate leaves them.
function wall_gradient(st::DGState, name::Symbol, side::Symbol)
    side in SIDES || throw(ArgumentError("side must be :south, :east, :north or :west; got :$side"))
    C, c = st.C[name], st.cs[name]
    across = side === :west || side === :east            # the side lies across x
    hi = side === :east || side === :north
    l = across ? c.x : c.y
    kind = l.ends[hi ? 2 : 1]
    kind === :periodic && throw(ArgumentError("scalar $name is periodic across the $side side, which is no wall"))
    g = getfield(c, side)
    kind === :neumann && return copy(g)
    n, N = l.n, l.N
    k, r, s = hi ? (N, N-n+1:N, 1.0) : (1, 1:n, -1.0)      # the end node, its element's nodes, the normal
    D, τ = view(l.Dj, hi ? n : 1, :, hi ? l.K : 1), hi ? l.τ1 : l.τ0
    return [s * dot(D, across ? view(C, r, j) : view(C, j, r)) - τ * ((across ? C[k, j] : C[j, k]) - g[j])
            for j in eachindex(g)]
end

# At the velocity nodes.
function scalar_error(d::DGSEM, st::DGState, pb, t)
    check_state_domain(st, pb)
    check_exact_scalars(pb)
    m = st.mesh
    return map(st.C, scalars(pb)) do C, s
        e = 0.0
        for I in CartesianIndices(C)
            e = max(e, abs(C[I] - s.exact(nodexy(m, Tuple(I)...)..., t)))
        end
        e
    end
end
