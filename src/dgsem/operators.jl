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
# orthogonal projection. Fehn, Wall & Kronbichler
# (2017, 2018) instead solve an SIPG Poisson problem, which is not Dv G, and need divergence and
# continuity penalty terms to keep the splitting stable at small steps; with Dv G there is no
# splitting error of that kind to stabilize.
#
# The boundary conditions are weak, in the fluxes and Nitsche's terms of the operators below: the
# walls' normal velocity is zero and their tangential one is wall_velocity!'s.
apply_bc!(d::DGSEM, st, pb, t) = nothing

# The tangential velocity of each wall at the nodes along it, at time t: x along the south and
# north walls, y along the west and east ones.
# (The sides are written out: a loop over them would see a different type of wall at each, and
# allocate.)
function wall_velocity!(ws::DGWorkspace, d::DGSEM, pb, t)
    bcs, x, y = boundary_conditions(pb), ws.mesh.x.x, ws.mesh.y.x
    tangential!(ws.ut.south, bcs.south, x, t)
    tangential!(ws.ut.east, bcs.east, y, t)
    tangential!(ws.ut.north, bcs.north, x, t)
    tangential!(ws.ut.west, bcs.west, y, t)
    return nothing
end

function tangential!(g, bc::NoSlip, x, t)
    for I in eachindex(g)
        g[I] = bc.wall_velocity(x[I], t)
    end
    return nothing
end

# --- Convection --------------------------------------------------------------------------------
# C = ∇·(u ⊗ u) in the skew-symmetric form ½[∇·(u ⊗ u) + (u·∇)u], equal to it where ∇·u = 0: along
# each line, for the component Q carried by the velocity W normal to the line's faces, ½[∂(WQ) +
# W ∂Q] in strong form with the face values {WQ} of WQ and {Q} of Q. With the SBP property of the
# LGL derivative it conserves kinetic energy whatever W's divergence, which matters here: the
# projection makes the divergence vanish against pressures of degree p - 1 only. The split form
# ½[∇·(u ⊗ u) + (u·∇)u + u(∇·u)], which conserves it only where the divergence vanishes at the
# velocity nodes, let coarse manufactured flows oscillate for good where this form settles
# (generic, Re = 100, K = 4 at p = 2 and K = 2 at p = 4). The faces add the local
# Lax–Friedrichs dissipation λ/2 [Q], λ = max |W|. On a wall the exterior state mirrors the interior
# about the wall's velocity, so {W} is the wall's normal velocity, zero, and {Q} the wall's Q.
function convection!(C, d::DGSEM, ws, st, pb, t)
    wall_velocity!(ws, d, pb, t)
    m, U, V, ut = st.mesh, st.U, st.V, ws.ut
    CU, CV = C
    fill!(CU, 0.0)
    fill!(CV, 0.0)
    convect_x!(CU, U, U, m.x, ws.zero, ws.zero)        # u's wall values: normal on the west and east walls
    convect_y!(CU, V, U, m.y, ut.south, ut.north)      # and tangential on the south and north ones
    convect_x!(CV, U, V, m.x, ut.west, ut.east)
    convect_y!(CV, V, V, m.y, ws.zero, ws.zero)
    return nothing
end

# The corrections, times ω, at the traces a (behind the face) and b of a face: ½(f* - WQ) + ½W(Q* - Q)
# with f* = {WQ} and Q* = {Q}, and the Lax–Friedrichs term, on the side of each.
@inline function face_terms(Wa, Wb, Qa, Qb)
    f, q = (Wa * Qa + Wb * Qb) / 2, (Qa + Qb) / 2
    lf = max(abs(Wa), abs(Wb)) * (Qa - Qb) / 2
    return f / 2 + Wa * q / 2 - Wa * Qa + lf, -(f / 2 + Wb * q / 2 - Wb * Qb + lf)
end

# C += the x part, W = U, with Q's values g0[J] on the wall x = 0 and g1[J] on x = Lx; l is the line
# along x.
function convect_x!(C, W, Q, l::DGLine, g0, g1)
    n, N, Dj, ω = l.n, l.N, l.Dj, l.ω
    @inbounds for J in 1:size(C, 2)
        for o in 0:n:N-n, m in 1:n
            Wm, Qm = W[o+m, J], Q[o+m, J]
            @simd for i in 1:n                         # ½ Σ_m D_im (W_m Q_m + W_i Q_m)
                C[o+i, J] += 0.5 * Dj[i, m] * Qm * (Wm + W[o+i, J])
            end
        end
        for a in n:n:N-n
            ca, cb = face_terms(W[a, J], W[a+1, J], Q[a, J], Q[a+1, J])
            C[a, J] += ca / ω[a]
            C[a+1, J] += cb / ω[a+1]
        end
        C[1, J] += face_terms(-W[1, J], W[1, J], 2g0[J] - Q[1, J], Q[1, J])[2] / ω[1]
        C[N, J] += face_terms(W[N, J], -W[N, J], Q[N, J], 2g1[J] - Q[N, J])[1] / ω[N]
    end
    return nothing
end

# C += the y part, W = V, with Q's values g0[I] on the wall y = 0 and g1[I] on y = Ly; l is the line
# along y.
function convect_y!(C, W, Q, l::DGLine, g0, g1)
    n, N, Dj, ω, Nx = l.n, l.N, l.Dj, l.ω, size(C, 1)
    @inbounds for o in 0:n:N-n, j in 1:n, m in 1:n
        c = 0.5 * Dj[j, m]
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
    @inbounds for I in 1:Nx
        C[I, 1] += face_terms(-W[I, 1], W[I, 1], 2g0[I] - Q[I, 1], Q[I, 1])[2] / ω[1]
        C[I, N] += face_terms(W[I, N], -W[I, N], Q[I, N], 2g1[I] - Q[I, N])[1] / ω[N]
    end
    return nothing
end

# --- Viscous terms ----------------------------------------------------------------------------
# The SIPG Laplacian of each component, Lv along x plus along y, with the walls' values: u's
# tangential ones on the south and north walls, v's on the west and east ones; the normal ones are
# zero.
function laplacian!(L, d::DGSEM, ws, st, pb, t)
    wall_velocity!(ws, d, pb, t)
    laplacian_u!(L[1], st.mesh, ws, st.U)
    laplacian_v!(L[2], st.mesh, ws, st.V)
    return nothing
end

function laplacian_u!(A, m::DGMesh, ws, U)
    x, y, ut = m.x, m.y, ws.ut
    mul!(A, x.Lv, U)
    mul!(A, U, transpose(y.Lv), 1.0, 1.0)
    @inbounds for J in 1:y.N
        @simd for I in 1:x.N
            A[I, J] += ut.south[I] * y.lo[J] + ut.north[I] * y.hi[J]
        end
    end
    return A
end

function laplacian_v!(A, m::DGMesh, ws, V)
    x, y, ut = m.x, m.y, ws.ut
    mul!(A, x.Lv, V)
    mul!(A, V, transpose(y.Lv), 1.0, 1.0)
    @inbounds for J in 1:y.N
        @simd for I in 1:x.N
            A[I, J] += x.lo[I] * ut.west[J] + x.hi[I] * ut.east[J]
        end
    end
    return A
end

# (I - c L) u = r with the walls' values at t: u = r + δ, where (I - c L₀) δ = c L(r) and L₀ is L
# with the walls at rest, inverted exactly by fast diagonalization for any c.
function implicit_viscous!(d::DGSEM, ws, st, c, pb, t)
    wall_velocity!(ws, d, pb, t)
    add_increment!(st.U, laplacian_u!(ws.R, st.mesh, ws, st.U), ws, c)
    add_increment!(st.V, laplacian_v!(ws.R, st.mesh, ws, st.V), ws, c)
    return nothing
end

# X += δ, (I - c L₀) δ = c L, L holding the Laplacian L(X); L is overwritten.
function add_increment!(X, L, ws, c)
    L .*= c
    X .+= solve_helmholtz!(L, L, ws.v, c)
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

# D = ∇·u at the pressure nodes, x.Dv U y.Rᵀ + x.R V y.Dvᵀ: the divergence with the central flux
# and the walls' normal velocity, zero, including the jumps of the normal velocity across element
# faces, projected onto the pressure's degree.
function divergence!(D, m::DGMesh, U, V, T)
    x, y = m.x, m.y
    mul!(T, x.Dv, U)
    mul!(D, T, transpose(y.R))
    mul!(T, x.R, V)
    mul!(D, T, transpose(y.Dv), 1.0, 1.0)
    return D
end

add_pressure_gradient!(d::DGSEM, st, c) = add_gradient!(st.U, st.V, st.mesh, st.P, c, st.T)

# Φ solves (Dv G) Φ = ∇·u*/dt, Dv G along x plus along y (R Π = I), with the constant mode dropped:
# the right-hand side has none, as ωp Dv = -(ω G)ᵀ and G 1 = 0. Then u -= dt G Φ, after which
# ∇·u = 0 to rounding.
function project!(d::DGSEM, ws, st, dt, pb, t)
    divergence!(ws.div, st.mesh, st.U, st.V, st.T)
    @. ws.b = ws.div / dt
    solve_poisson!(ws.Φ, ws.b, ws.p)
    add_gradient!(st.U, st.V, st.mesh, ws.Φ, -dt, st.T)
    return nothing
end

max_divergence(d::DGSEM, ws, st) = maximum(abs, divergence!(ws.b, st.mesh, st.U, st.V, st.T))
