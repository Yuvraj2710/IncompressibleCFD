# The DGSEM's operators. Conventions (time derivatives with the mass matrix applied, boundary data
# at the time passed, arrays shaped like the state's) are in interface.jl and the README section
# "Adding a discretization". Every linear operator is a 1D operator of line.jl along x plus one
# along y: with the state's layout, A[I, J] at (x.x[I], y.x[J]) for the mesh's lines x and y
# (dgsem.jl), the one along x multiplies A from the left and the one along y from the right, by its
# transpose. The operators take the mesh from the state, and the methods that get no state from the
# workspace.
#
# The projection is exact: its operator is the divergence of the gradient, Dv G along x plus along
# y, with the central fluxes of line.jl, inverted by fast diagonalization. The projected velocity
# is discretely divergence-free to rounding (its divergence, the jumps of the normal velocity across
# element faces included, vanishes against every pressure of degree p - 1), as on the staggered
# grids, so the time schemes run as they do there: incremental pressure correction with an
# orthogonal projection. Fehn, Wall & Kronbichler (2017, 2018) instead solve an SIPG Poisson
# problem, which is not Dv G, and need divergence and continuity penalty terms to keep the
# splitting stable at small steps; with Dv G there is no splitting error of that kind to stabilize.
#
# The boundary conditions are weak, in the fluxes and Nitsche's terms of the operators below, with
# the data that side_data! sets at the time each is taken.
apply_bc!(d::DGSEM, st, pb, t) = nothing

# Each side's data at time t (DGSide, dgsem.jl): a wall's tangential velocity, an inflow's two
# components; zero normal velocity on walls, and nothing on the other sides. (The sides are written
# out: a loop over them would see a different type of condition at each, and allocate.)
function side_data!(ws::DGWorkspace, pb, t)
    bcs, s, x, y = boundary_conditions(pb), ws.sides, ws.mesh.x.x, ws.mesh.y.x
    side_data!(s.south, bcs.south, x, t, false)
    side_data!(s.east, bcs.east, y, t, true)
    side_data!(s.north, bcs.north, x, t, false)
    side_data!(s.west, bcs.west, y, t, true)
    return nothing
end

# along: the nodes x along the side; across_x: whether the side lies across x (west and east), so
# that u is its normal velocity.
function side_data!(s::DGSide, bc::NoSlip, x, t, across_x)
    for I in eachindex(s.t)
        s.t[I] = bc.wall_velocity(x[I], t)
    end
    return nothing
end

function side_data!(s::DGSide, bc::Inflow, x, t, across_x)
    for I in eachindex(s.t)
        u, v = bc.velocity(x[I], t)
        s.n[I], s.t[I] = across_x ? (u, v) : (v, u)
    end
    return nothing
end

side_data!(s::DGSide, ::Union{FreeSlip, Outflow, Periodic}, x, t, across_x) = nothing

# --- Convection --------------------------------------------------------------------------------
# C = ∇·(u ⊗ u) in the skew-symmetric form ½[∇·(u ⊗ u) + (u·∇)u], equal to it where ∇·u = 0: along
# each line, for the component Q carried by the velocity W normal to the line's faces, ½[∂(WQ) +
# W ∂Q] in strong form with the face values {WQ} of WQ and {Q} of Q. With the SBP property of the
# LGL derivative it conserves kinetic energy whatever W's divergence, which matters here: the
# projection makes the divergence vanish against pressures of degree p - 1 only. The split form
# ½[∇·(u ⊗ u) + (u·∇)u + u(∇·u)], which conserves it only where the divergence vanishes at the
# velocity nodes, let coarse manufactured flows oscillate for good where this form settles
# (generic, Re = 100, K = 4 at p = 2 and K = 2 at p = 4). The faces add the local
# Lax–Friedrichs dissipation λ/2 [Q], λ = max |W|. On a side the exterior state is set by its
# condition (exterior_coefficients): on a wall it mirrors the interior about the wall's velocity,
# so {W} is the wall's normal velocity, zero, and {Q} the wall's Q; an inflow's is the data
# itself, the upwind state of the flow coming in; an outflow repeats the interior, adding nothing
# to the strong form, so that the kinetic energy that reaches it leaves.
function convection!(C, d::DGSEM, ws, st, pb, t)
    side_data!(ws, pb, t)
    m, U, V, s = st.mesh, st.U, st.V, ws.sides
    CU, CV = C
    fill!(CU, 0.0)
    fill!(CV, 0.0)
    convect_x!(CU, U, U, m.x, normal_state(s.west), normal_state(s.east))
    convect_y!(CU, V, U, m.y, tangential_state(s.south), tangential_state(s.north))
    convect_x!(CV, U, V, m.x, tangential_state(s.west), tangential_state(s.east))
    convect_y!(CV, V, V, m.y, normal_state(s.south), normal_state(s.north))
    return nothing
end

# A side's exterior state s Q + c g for each component Q with the side's data g (DGSide): the
# normal component's (sn, cn) and the tangential one's (st, ct). Mirrored about the data where a
# wall gives a component, repeated where the side leaves it free (the tangential velocity on a
# free-slip wall, both on an outflow), the data on an inflow: the upwind state of the flow coming
# in. Mirrored there too, as Fehn, Wall & Kronbichler (2017) mirror every side with a given
# velocity, the jump the Lax–Friedrichs term sees doubles, and with it the inflow's penalty: with a
# uniform flow entering through one side, the spectral radius of the convection's Jacobian was then
# 2.9 to 4.1 times the periodic one along the flow for p = 2 to 6, beyond the default step's,
# against 0.7 to 1.06 times with the data (test_dgsem.jl), and Kovasznay's flow diverged at the
# default step (p = 4). On a wall, whose normal velocity is zero, there is no penalty to double.
exterior_coefficients(::NoSlip) = (-1.0, 2.0, -1.0, 2.0)
exterior_coefficients(::FreeSlip) = (-1.0, 2.0, 1.0, 0.0)
exterior_coefficients(::Inflow) = (0.0, 1.0, 0.0, 1.0)
exterior_coefficients(::Union{Outflow, Periodic}) = (1.0, 0.0, 1.0, 0.0)

# The exterior states of W, the normal velocity, and of Q on a side: (sW, cW, gW, sQ, cQ, gQ).
normal_state(s::DGSide) = (s.sn, s.cn, s.n, s.sn, s.cn, s.n)
tangential_state(s::DGSide) = (s.sn, s.cn, s.n, s.st, s.ct, s.t)
@inline exterior(q, s, c, g) = s * q + c * g

# The corrections, times ω, at the traces a (behind the face) and b of a face: ½(f* - WQ) + ½W(Q* - Q)
# with f* = {WQ} and Q* = {Q}, and the Lax–Friedrichs term, on the side of each.
@inline function face_terms(Wa, Wb, Qa, Qb)
    f, q = (Wa * Qa + Wb * Qb) / 2, (Qa + Qb) / 2
    lf = max(abs(Wa), abs(Wb)) * (Qa - Qb) / 2
    return f / 2 + Wa * q / 2 - Wa * Qa + lf, -(f / 2 + Wb * q / 2 - Wb * Qb + lf)
end

# C += the x part, W = U, with the exterior states of the sides x = 0 (lo) and x = Lx (hi); l is
# the line along x.
function convect_x!(C, W, Q, l::DGLine, lo, hi)
    n, N, Dj, ω = l.n, l.N, l.Dj, l.ω
    periodic = l.ends[1] === :periodic
    @inbounds for J in 1:size(C, 2)
        for o in 0:n:N-n, m in 1:n
            Wm, Qm, e = W[o+m, J], Q[o+m, J], o ÷ n + 1
            @simd for i in 1:n                         # ½ Σ_m D_im (W_m Q_m + W_i Q_m)
                C[o+i, J] += 0.5 * Dj[i, m, e] * Qm * (Wm + W[o+i, J])
            end
        end
        for a in n:n:N-n
            ca, cb = face_terms(W[a, J], W[a+1, J], Q[a, J], Q[a+1, J])
            C[a, J] += ca / ω[a]
            C[a+1, J] += cb / ω[a+1]
        end
        if periodic                                    # the face at Lx = 0
            ca, cb = face_terms(W[N, J], W[1, J], Q[N, J], Q[1, J])
            C[N, J] += ca / ω[N]
            C[1, J] += cb / ω[1]
        else
            C[1, J] += face_terms(exterior(W[1, J], lo[1], lo[2], lo[3][J]), W[1, J],
                                  exterior(Q[1, J], lo[4], lo[5], lo[6][J]), Q[1, J])[2] / ω[1]
            C[N, J] += face_terms(W[N, J], exterior(W[N, J], hi[1], hi[2], hi[3][J]), Q[N, J],
                                  exterior(Q[N, J], hi[4], hi[5], hi[6][J]))[1] / ω[N]
        end
    end
    return nothing
end

# C += the y part, W = V, with the exterior states of the sides y = 0 (lo) and y = Ly (hi); l is
# the line along y.
function convect_y!(C, W, Q, l::DGLine, lo, hi)
    n, N, Dj, ω, Nx = l.n, l.N, l.Dj, l.ω, size(C, 1)
    @inbounds for o in 0:n:N-n, j in 1:n, m in 1:n
        c = 0.5 * Dj[j, m, o ÷ n + 1]
        J, M = o + j, o + m
        @simd for I in 1:Nx
            C[I, J] += c * Q[I, M] * (W[I, M] + W[I, J])
        end
    end
    @inbounds for a in n:n:N-n, I in 1:Nx
        ca, cb = face_terms(W[I, a], W[I, a+1], Q[I, a], Q[I, a+1])
        C[I, a] += ca / ω[a]
        C[I, a+1] += cb / ω[a+1]
    end
    if l.ends[1] === :periodic                         # the face at Ly = 0
        @inbounds for I in 1:Nx
            ca, cb = face_terms(W[I, N], W[I, 1], Q[I, N], Q[I, 1])
            C[I, N] += ca / ω[N]
            C[I, 1] += cb / ω[1]
        end
    else
        @inbounds for I in 1:Nx
            C[I, 1] += face_terms(exterior(W[I, 1], lo[1], lo[2], lo[3][I]), W[I, 1],
                                  exterior(Q[I, 1], lo[4], lo[5], lo[6][I]), Q[I, 1])[2] / ω[1]
            C[I, N] += face_terms(W[I, N], exterior(W[I, N], hi[1], hi[2], hi[3][I]), Q[I, N],
                                  exterior(Q[I, N], hi[4], hi[5], hi[6][I]))[1] / ω[N]
        end
    end
    return nothing
end

# --- Viscous terms ----------------------------------------------------------------------------
# The SIPG Laplacian of each component, Lv along x plus along y with the component's ends (u's along
# x and yt, v's along xt and y), and the sides' data: each side's normal velocity in the line across
# it of the normal component, its tangential one in the other's.
function laplacian!(L, d::DGSEM, ws, st, pb, t)
    side_data!(ws, pb, t)
    laplacian_u!(L[1], st.mesh, ws, st.U)
    laplacian_v!(L[2], st.mesh, ws, st.V)
    return nothing
end

function laplacian_u!(A, m::DGMesh, ws, U)
    x, yt, s = m.x, m.yt, ws.sides
    mul!(A, x.Lv, U)
    mul!(A, U, transpose(yt.Lv), 1.0, 1.0)
    @inbounds for J in 1:yt.N
        @simd for I in 1:x.N
            A[I, J] += s.south.t[I] * yt.lo[J] + s.north.t[I] * yt.hi[J] + x.lo[I] * s.west.n[J] + x.hi[I] * s.east.n[J]
        end
    end
    return A
end

function laplacian_v!(A, m::DGMesh, ws, V)
    xt, y, s = m.xt, m.y, ws.sides
    mul!(A, xt.Lv, V)
    mul!(A, V, transpose(y.Lv), 1.0, 1.0)
    @inbounds for J in 1:y.N
        @simd for I in 1:xt.N
            A[I, J] += xt.lo[I] * s.west.t[J] + xt.hi[I] * s.east.t[J] + s.south.n[I] * y.lo[J] + s.north.n[I] * y.hi[J]
        end
    end
    return A
end

# (I - c L) u = r with the sides' data at t: u = r + δ, where (I - c L₀) δ = c L(r) and L₀ is L
# without the data, inverted exactly by fast diagonalization for any c.
function implicit_viscous!(d::DGSEM, ws, st, c, pb, t)
    side_data!(ws, pb, t)
    add_increment!(st.U, laplacian_u!(ws.R, st.mesh, ws, st.U), ws.vu, c)
    add_increment!(st.V, laplacian_v!(ws.R, st.mesh, ws, st.V), ws.vv, c)
    return nothing
end

# X += δ, (I - c L₀) δ = c L with the solver fd of X's L₀, L holding the Laplacian L(X); L is
# overwritten.
function add_increment!(X, L, fd, c)
    L .*= c
    X .+= solve_helmholtz!(L, L, fd, c)
    return nothing
end

# --- Pressure ---------------------------------------------------------------------------------
# U += c ∂p/∂x and V += c ∂p/∂y at the velocity nodes: x.G P y.Πᵀ and x.Π P y.Gᵀ (line.jl), through
# the buffer T.
function add_gradient!(U, V, m::DGMesh, P, c, T)
    x, y = m.x, m.y
    mul!(T, P, transpose(y.Π))
    mul!(U, x.G, T, c, 1.0)
    mul!(T, P, transpose(y.G))
    mul!(V, x.Π, T, c, 1.0)
    return nothing
end

# D = ∇·u at the pressure nodes, x.Dv U y.Rᵀ + x.R V y.Dvᵀ plus the normal velocity given on the
# sides (DGSide): the divergence with the central flux, including the jumps of the normal velocity
# across element faces, projected onto the pressure's degree. A side's data g add (g - 0) n / ω at
# the end node of the line across it (-g/ωx₁ on the west, g/ωx_N on the east), which R takes to
# the pressure nodes along both lines.
function divergence!(D, m::DGMesh, U, V, T, s)
    x, y = m.x, m.y
    mul!(T, x.Dv, U)
    mul!(D, T, transpose(y.R))
    mul!(T, x.R, V)
    mul!(D, T, transpose(y.Dv), 1.0, 1.0)
    fw, fe = mul!(s.west.f, y.R, s.west.n), mul!(s.east.f, y.R, s.east.n)
    fs, fn = mul!(s.south.f, x.R, s.south.n), mul!(s.north.f, x.R, s.north.n)
    cw, ce, cs, cn = -1 / x.ω[1], 1 / x.ω[x.N], -1 / y.ω[1], 1 / y.ω[y.N]
    @inbounds for J in 1:y.Np
        @simd for I in 1:x.Np
            D[I, J] += x.R[I, 1] * cw * fw[J] + x.R[I, x.N] * ce * fe[J] + fs[I] * cs * y.R[J, 1] + fn[I] * cn * y.R[J, y.N]
        end
    end
    return D
end

add_pressure_gradient!(d::DGSEM, st, c) = add_gradient!(st.U, st.V, st.mesh, st.P, c, st.T)

# Φ solves (Dv G) Φ = ∇·u*/dt, Dv G along x plus along y (R Π = I), with the constant mode dropped
# when there is one (no outflow): it is the net flow in through the sides, zero unless an inflow
# brings one, which the velocity keeps as a uniform divergence. Then u -= dt G Φ, after which ∇·u = 0
# to rounding. The divergence takes the sides' data at t, and max_divergence the last ones taken.
function project!(d::DGSEM, ws, st, dt, pb, t)
    side_data!(ws, pb, t)
    divergence!(ws.div, st.mesh, st.U, st.V, st.T, ws.sides)
    @. ws.b = ws.div / dt
    solve_poisson!(ws.Φ, ws.b, ws.p)
    add_gradient!(st.U, st.V, st.mesh, ws.Φ, -dt, st.T)
    return nothing
end

max_divergence(d::DGSEM, ws, st) = maximum(abs, divergence!(ws.b, st.mesh, st.U, st.V, st.T, ws.sides))
