# A variable viscosity and a variable density on the DGSEM (viscosity.jl, density.jl), at the
# velocity nodes.
#
# The viscous stress ∇·[2ν S(u)] is built as the Laplacian is, along the lines (operators.jl):
# each velocity component's gradient q = ∇u in strong form with the central flux, the boundary
# data on a :dirichlet end (Dc of line.jl and the data's terms, as Bassi & Rebay (1997) take it),
# the stresses 2ν u_x, ν (u_y + v_x) and 2ν v_y at the nodes, ν the model's there, and their
# divergence in strong form with the central flux, the inner stress on a :dirichlet end and on a
# :neumann one the stress the condition leaves: there the component's own derivative across the
# side vanishes, so that on an outflow at x = Lx, say, 2ν u_x vanishes and ν (u_y + v_x) is ν u_y.
# With the LGL nodes as quadrature, these two strong forms are each other's adjoint (ω Dc = -(ω Dc)ᵀ but at
# the ends), so the stress is symmetric in the nodes' weights. Written as a bilinear form it is the
# symmetric interior penalty method's, with the penalty ν/(4ω) on [u]² from each side of a face
# (ν/ω on a :dirichlet end) that the lifting of the jumps into q adds, ω being the weight of the
# node on it. The penalty added to it makes the whole that of the SIPG Laplacian (line.jl), c ν̄ τ
# on a face, τ the line's penalty there, ν̄ the mean of ν either side and c = 2 for the component
# normal to the face (whose 2ν u_x takes the jump twice) and 1 for the other, and c ν τ on a
# :dirichlet end, less what the lifting adds: with τ = (p + 1)²/h, (p + 1)²/h - p(p + 1)/(2h) > 0 on
# a face between elements of size h, and on unequal ones the same from each side, and (p + 1)/h > 0
# on an end. With a constant ν the stress is then ν Lv u, the DGSEM's viscous term, plus the part
# ν ∇(∇·u) takes, so that RK3CN, which solves for ν₀ Lv implicitly and takes the rest explicitly,
# stays as stable as it does on MAC2 (timestepping.jl). The viscosity model takes the strain rate γ̇ = √(2u_x² + 2v_y² + (u_y +
# v_x)²) from the same gradients.
struct DGViscosity
    ν::Matrix{Float64}          # at the velocity nodes, from the last stress_divergence!
    ux::Matrix{Float64}         # u's gradient, then (ux) its stress 2ν u_x
    uy::Matrix{Float64}
    vx::Matrix{Float64}         # v's
    vy::Matrix{Float64}         # then its stress 2ν v_y
    sxy::Matrix{Float64}        # the shear stress ν (u_y + v_x)
    νp::Matrix{Float64}         # ν at the pressure nodes, for update_pressure_variable!
end
DGViscosity(m::DGMesh) = DGViscosity((field(m) for _ in 1:6)..., pressure_field(m))

# The density at the velocity nodes, where the scalars are, from the last update and the one before;
# the pressure term takes their mean, 1/ρ̄ in iρ, and the projection the constant ρ0, the least ρ̄
# (density.jl, timestepping.jl).
struct DGDensity
    ρ::Matrix{Float64}
    ρold::Matrix{Float64}
    iρ::Matrix{Float64}         # 1/ρ̄, ρ̄ = (ρold + ρ)/2
    ρ0::Base.RefValue{Float64}
    gu::Matrix{Float64}         # buffers of the pressure term's gradient
    gv::Matrix{Float64}
    ρp::Matrix{Float64}         # ρ at the pressure nodes, for update_pressure_variable!
end
DGDensity(m::DGMesh) = DGDensity(ones(m.x.N, m.y.N), ones(m.x.N, m.y.N), ones(m.x.N, m.y.N), Ref(1.0), field(m), field(m),
                                 pressure_field(m))

supports_variable_viscosity(::DGSEM, pb) = !has_turbulence(pb)
supports_variable_density(::DGSEM, pb) = true

# --- Viscosity ---------------------------------------------------------------------------------
function stress_divergence!(S::Tuple, d::DGSEM, ws::DGWorkspace, st::DGState, pb, t)
    side_data!(ws, pb, t)
    vf, m, s = ws.visc, st.mesh, ws.sides
    x, y, xt, yt = m.x, m.y, m.xt, m.yt
    U, V = st.U, st.V
    (; ν, ux, uy, vx, vy, sxy) = vf
    # the gradients, with the sides' data where the lines end in :dirichlet
    mul!(ux, x.Dc, U)
    end_data_x!(ux, U, x, s.west.n, s.east.n)
    mul!(uy, U, transpose(yt.Dc))
    end_data_y!(uy, U, yt, s.south.t, s.north.t)
    mul!(vx, xt.Dc, V)
    end_data_x!(vx, V, xt, s.west.t, s.east.t)
    mul!(vy, V, transpose(y.Dc))
    end_data_y!(vy, V, y, s.south.n, s.north.n)
    model, νmax = viscosity_model(pb), 0.0
    @inbounds for J in 1:y.N, I in 1:x.N
        a, b, c, e = ux[I, J], vy[I, J], uy[I, J], vx[I, J]
        n = model(x.x[I], y.x[J], t, sqrt(2a^2 + 2b^2 + (c + e)^2))
        ν[I, J], νmax = n, max(νmax, n)
        sxy[I, J] = n * (c + e)
        ux[I, J], vy[I, J] = 2n * a, 2n * b
    end
    Su, Sv = S
    # the divergences: Su = ∂x(2ν u_x) + ∂y(ν (u_y + v_x)), Sv = ∂x(ν (u_y + v_x)) + ∂y(2ν v_y)
    mul!(Su, x.Dc, ux)
    mul!(Su, sxy, transpose(yt.Dc), 1.0, 1.0)
    mul!(Sv, xt.Dc, sxy)
    mul!(Sv, vy, transpose(y.Dc), 1.0, 1.0)
    # on a :neumann end, the flux the condition leaves: none of 2ν u_x, ν v_x of ν (u_y + v_x)
    # across x = 0 or Lx, and so on
    neumann_x!(Su, ux, x, ν, nothing)
    neumann_y!(Su, sxy, yt, ν, vx)
    neumann_x!(Sv, sxy, xt, ν, uy)
    neumann_y!(Sv, vy, y, ν, nothing)
    # the penalties
    penalty_x!(Su, U, x, ν, 2.0, s.west.n, s.east.n)
    penalty_y!(Su, U, yt, ν, 1.0, s.south.t, s.north.t)
    penalty_x!(Sv, V, xt, ν, 1.0, s.west.t, s.east.t)
    penalty_y!(Sv, V, y, ν, 2.0, s.south.n, s.north.n)
    return νmax
end

# The gradient's terms at the ends of the lines along x: (g - u) n / ω on a :dirichlet end, g the
# data along the side (lo at x = 0, hi at x = Lx).
function end_data_x!(Q, A, l::DGLine, lo, hi)
    N, ω = l.N, l.ω
    @inbounds for J in axes(Q, 2)
        l.ends[1] === :dirichlet && (Q[1, J] -= (lo[J] - A[1, J]) / ω[1])
        l.ends[2] === :dirichlet && (Q[N, J] += (hi[J] - A[N, J]) / ω[N])
    end
    return Q
end

# and along y
function end_data_y!(Q, A, l::DGLine, lo, hi)
    N, ω = l.N, l.ω
    @inbounds for I in axes(Q, 1)
        l.ends[1] === :dirichlet && (Q[I, 1] -= (lo[I] - A[I, 1]) / ω[1])
        l.ends[2] === :dirichlet && (Q[I, N] += (hi[I] - A[I, N]) / ω[N])
    end
    return Q
end

# On a :neumann end of the line along x, the divergence's flux is the stress τ less the part from
# the component's own derivative across the side: (τ* - τ) n / ω with τ* = ν Q for the cross
# derivative Q (u_y in ν (u_y + v_x) across x = 0 or Lx), or zero for the normal stress (Q nothing).
function neumann_x!(S, τ, l::DGLine, ν, Q)
    N, ω = l.N, l.ω
    @inbounds for J in axes(S, 2)
        if l.ends[1] === :neumann
            f = Q === nothing ? 0.0 : ν[1, J] * Q[1, J]
            S[1, J] -= (f - τ[1, J]) / ω[1]
        end
        if l.ends[2] === :neumann
            f = Q === nothing ? 0.0 : ν[N, J] * Q[N, J]
            S[N, J] += (f - τ[N, J]) / ω[N]
        end
    end
    return S
end

function neumann_y!(S, τ, l::DGLine, ν, Q)
    N, ω = l.N, l.ω
    @inbounds for I in axes(S, 1)
        if l.ends[1] === :neumann
            f = Q === nothing ? 0.0 : ν[I, 1] * Q[I, 1]
            S[I, 1] -= (f - τ[I, 1]) / ω[1]
        end
        if l.ends[2] === :neumann
            f = Q === nothing ? 0.0 : ν[I, N] * Q[I, N]
            S[I, N] += (f - τ[I, N]) / ω[N]
        end
    end
    return S
end

# The penalty on the jumps of the component A along the line l along x, c times SIPG's less what the
# lifting adds (above), with the data lo and hi on :dirichlet ends.
function penalty_x!(S, A, l::DGLine, ν, c, lo, hi)
    N, n, ω = l.N, l.n, l.ω
    σ0, σ1 = c * (l.τ0 - 1 / ω[1]), c * (l.τ1 - 1 / ω[N])
    @inbounds for J in axes(S, 2)
        for (a, b) in faces(l.K, n, l.ends)
            σ = face_penalty(l, a, b, c) * (ν[a, J] + ν[b, J]) / 2
            jump = A[a, J] - A[b, J]
            S[a, J] -= σ * jump / ω[a]
            S[b, J] += σ * jump / ω[b]
        end
        l.ends[1] === :dirichlet && (S[1, J] -= σ0 * ν[1, J] * (A[1, J] - lo[J]) / ω[1])
        l.ends[2] === :dirichlet && (S[N, J] -= σ1 * ν[N, J] * (A[N, J] - hi[J]) / ω[N])
    end
    return S
end

# c times the penalty of the face between the traces a and b, less what the lifting adds from
# either side, 1/(4ω) with the weight of its trace; on equal elements c (τ - 1/(2ω)).
@inline face_penalty(l::DGLine, a, b, c) =
    @inbounds(l.ω[a] == l.ω[b] ? c * (l.τ[cld(a, l.n)] - 1 / (2l.ω[a])) : c * (l.τ[cld(a, l.n)] - 1 / (4l.ω[a]) - 1 / (4l.ω[b])))

function penalty_y!(S, A, l::DGLine, ν, c, lo, hi)
    N, n, ω = l.N, l.n, l.ω
    σ0, σ1 = c * (l.τ0 - 1 / ω[1]), c * (l.τ1 - 1 / ω[N])
    for (a, b) in faces(l.K, n, l.ends)
        σf = face_penalty(l, a, b, c)
        @inbounds for I in axes(S, 1)
            σ = σf * (ν[I, a] + ν[I, b]) / 2
            jump = A[I, a] - A[I, b]
            S[I, a] -= σ * jump / ω[a]
            S[I, b] += σ * jump / ω[b]
        end
    end
    @inbounds for I in axes(S, 1)
        l.ends[1] === :dirichlet && (S[I, 1] -= σ0 * ν[I, 1] * (A[I, 1] - lo[I]) / ω[1])
        l.ends[2] === :dirichlet && (S[I, N] -= σ1 * ν[I, N] * (A[I, N] - hi[I]) / ω[N])
    end
    return S
end

# --- Density ------------------------------------------------------------------------------------
@inline density_at(model, m::DGMesh, C, I, J, t) = model(m.x.x[I], m.y.x[J], t, map(c -> @inbounds(c[I, J]), C))

function update_density!(d::DGSEM, ws::DGWorkspace, st::DGState, pb, t)
    df, m, model = ws.dens, st.mesh, density_model(pb)
    (; ρ, ρold, iρ) = df
    copyto!(ρold, ρ)
    ρmin, ρ0 = Inf, Inf
    @inbounds for J in axes(ρ, 2), I in axes(ρ, 1)
        r = density_at(model, m, st.C, I, J, t)
        ρ̄ = (ρold[I, J] + r) / 2
        ρ[I, J], iρ[I, J] = r, 1 / ρ̄
        ρmin, ρ0 = min(ρmin, r), min(ρ0, ρ̄)
    end
    ρmin > 0 || error("the density must be positive, but it reaches $ρmin at t = $t")
    df.ρ0[] = ρ0
    return ρmin
end

function divide_by_density!(F::Tuple, d::DGSEM, ws::DGWorkspace, st::DGState)
    F[1] ./= ws.dens.ρ
    F[2] ./= ws.dens.ρ
    return nothing
end

# U += c (1/ρ̄) ∂P/∂x, V += c (1/ρ̄) ∂P/∂y at the velocity nodes, the gradient of add_gradient!
# (operators.jl) node by node over the pressure term's density.
function add_pressure_acceleration!(U, V, m::DGMesh, P, c, df::DGDensity, T)
    (; gu, gv, iρ) = df
    fill!(gu, 0.0)
    fill!(gv, 0.0)
    add_gradient!(gu, gv, m, P, 1.0, T)
    @. U += c * iρ * gu
    @. V += c * iρ * gv
    return nothing
end
add_pressure_acceleration!(d::DGSEM, ws::DGWorkspace, st::DGState, c) =
    add_pressure_acceleration!(st.U, st.V, st.mesh, st.P, c, ws.dens, st.T)

# As MAC2's (mac/mac2.jl): repeat the projection, the velocity taking the last increment over the
# density 1/ρ̄ rather than over ρ0, until the increments vanish, to rtol of the pressure or of the
# pressure ρ0 |u| δ/dt whose increment moves the velocity by about |u|, δ the least distance between
# nodes; returns the repetitions.
function settle_pressure!(d::DGSEM, ws::DGWorkspace, st::DGState, dt, pb, t; rtol = 1e-11, maxit = 2000)
    df, m = ws.dens, st.mesh
    ρ0 = df.ρ0[]
    δ = min(minimum(m.x.jac), minimum(m.y.jac)) * (m.x.ξ[2] - m.x.ξ[1])              # the LGL nodes are closest at the ends
    scale = ρ0 * max(maximum(abs, st.U), maximum(abs, st.V)) * δ / dt
    for k in 1:maxit
        ρ0 * maximum(abs, ws.Φ) <= rtol * max(maximum(abs, st.P), scale) && return k - 1
        add_gradient!(st.U, st.V, m, ws.Φ, dt, st.T)
        add_pressure_acceleration!(st.U, st.V, m, ws.Φ, -dt * ρ0, df, st.T)
        project!(d, ws, st, dt, pb, t)
        @. st.P += ρ0 * ws.Φ
    end
    @warn "a projection did not settle in $maxit repetitions, each shrinking its error by at least " *
          "1 - ρmin/ρmax: with so large a density ratio the step it ends is first-order accurate in time"
    return maxit
end

# The viscous term's coefficient on a gradient at the pressure nodes: 2ν/ρ for the stress, ν being
# the last stress_divergence!'s, and ν/ρ for (ν/ρ)∇²u, ρ being the last update_density!'s, both
# taken to the pressure nodes by R (line.jl).
function update_pressure_variable!(d::DGSEM, ws::DGWorkspace, st::DGState, pb)
    m, P, Φ, D = st.mesh, st.P, ws.Φ, ws.div
    ρ0 = ws.dens === nothing ? 1.0 : ws.dens.ρ0[]
    ws.visc === nothing || to_pressure_nodes!(ws.visc.νp, ws.visc.ν, m, st.T)
    ws.dens === nothing || to_pressure_nodes!(ws.dens.ρp, ws.dens.ρ, m, st.T)
    ν = viscosity(pb)
    @inbounds for J in axes(P, 2), I in axes(P, 1)
        θ = ws.visc === nothing ? ν : 2 * ws.visc.νp[I, J]
        ws.dens === nothing || (θ /= ws.dens.ρp[I, J])
        P[I, J] += ρ0 * (Φ[I, J] - 0.5 * θ * D[I, J])
    end
    return nothing
end

# B = x.R A y.Rᵀ, A at the velocity nodes, B at the pressure nodes, through T (x.Np x y.N).
function to_pressure_nodes!(B, A, m::DGMesh, T)
    mul!(T, m.x.R, A)
    mul!(B, T, transpose(m.y.R))
    return B
end
