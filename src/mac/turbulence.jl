# The k-ε model (turbulence.jl) on the MAC2 grid. k and ε sit at the cell centres with a ghost layer,
# as the transported scalars do (scalar_transport.jl), the ghosts carrying each side's condition;
# the corner ghosts follow from the sides', so that every node has four cells around it.
#
# The momentum takes the stress of viscosity ν + ν_t (stress.jl): ν_t = Cμ k²/ε at every cell,
# ghosts included, and at a node the mean of the four cells around it. On a no-slip wall with wall
# functions a node takes the wall's viscosity instead (wall_viscosity, from k at the node, the mean
# of the two cells either side of it along the wall), so that with the velocity's mirror ghosts the
# shear stress there is the log law's. Elsewhere a Dirichlet side's ghosts make the mean at its nodes
# the side's own value to second order.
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
# each. The turbulence lags the flow by a step and is first order in time: the model is for steady
# flows, for which simulate waits until k and ε are steady too.

struct TurbulenceFields{BK, BE}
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
end

function TurbulenceFields(g::Grid, m::KEpsilon, flow)
    bcs = turbulence_bcs(m, flow)
    z() = zeros(g.Nx + 2, g.Ny + 2)
    n = m.sources === nothing ? 0 : 1
    return TurbulenceFields(bcs.k, bcs.ε, z(), z(), zeros(g.Nx + 1, g.Ny + 1), z(), z(), z(), z(), z(), z(), z(), z(),
                            zeros(n * (g.Nx + 2), n * (g.Ny + 2)), zeros(n * (g.Nx + 2), n * (g.Ny + 2)))
end

# The ghosts of k (or ε): each side's condition (scalar_bc!), then the corners: a period away along a
# periodic side, otherwise extrapolated linearly from the three cells next to the corner.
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
    return nothing
end

# Which sides are no-slip walls where wall functions apply.
wall_sides(m::KEpsilon, bcs) = map(bc -> m.wall_functions && bc isa NoSlip, bcs)

# ν_t at every cell from k and ε, and the viscosity of the momentum's stress at the cells and nodes:
# returns the largest.
function eddy_viscosity!(vf::ViscosityFields, tf::TurbulenceFields, st::Fields, m::KEpsilon, ν, bcs)
    g, U, V = st.grid, st.U, st.V
    k, ε = st.T.k, st.T.ε
    Nx, Ny, ax, ay = g.Nx, g.Ny, g.xaxis, g.yaxis
    (; νc, νn, s) = vf
    νt = tf.νt
    @inbounds for j in 1:Ny+2, i in 1:Nx+2
        νt[i, j] = eddy_viscosity(m, k[i, j], max(ε[i, j], floatmin()))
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
    return max(maximum(νc), maximum(νn))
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

# ∇·(D ∇c) at cell (i, j), D = ν + ν_t/σ at each cell and the mean of two cells at a face.
@inline function face_diffusion(c, νt, ν, σ, g::Grid, i, j)
    ax, ay = g.xaxis, g.yaxis
    @inbounds begin
        D = ν + νt[i, j] / σ
        De, Dw = (D + ν + νt[i+1, j] / σ) / 2, (D + ν + νt[i-1, j] / σ) / 2
        Dn, Ds = (D + ν + νt[i, j+1] / σ) / 2, (D + ν + νt[i, j-1] / σ) / 2
        lx = (De * (c[i+1, j] - c[i, j]) / gap(ax, i) - Dw * (c[i, j] - c[i-1, j]) / gap(ax, i - 1)) / width(ax, i)
        ly = (Dn * (c[i, j+1] - c[i, j]) / gap(ay, j) - Ds * (c[i, j] - c[i, j-1]) / gap(ay, j - 1)) / width(ay, j)
    end
    return lx + ly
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
    return nothing
end

# The substep that keeps the explicit part of k's and ε's step stable and positive: 0.4 over the
# largest rate (|u|/Δx + |v|/Δy + 2D (1/Δx² + 1/Δy²)) over the cells, D the larger diffusivity.
function turbulence_rate(tf::TurbulenceFields, U, V, m::KEpsilon, ν, g::Grid)
    Nx, Ny, ax, ay = g.Nx, g.Ny, g.xaxis, g.yaxis
    σ = min(m.σk, m.σε)
    λ = 0.0
    @inbounds for j in 2:Ny+1, i in 2:Nx+1
        dx, dy = width(ax, i), width(ay, j)
        u = max(abs(U[i-1, j]), abs(U[i, j]))
        v = max(abs(V[i, j-1]), abs(V[i, j]))
        D = ν + max(tf.νt[i, j], tf.νt[i-1, j], tf.νt[i+1, j], tf.νt[i, j-1], tf.νt[i, j+1]) / σ
        λ = max(λ, u / dx + v / dy + 2D * (1 / dx^2 + 1 / dy^2))
    end
    return λ
end

# One substep of length h of k and ε at time t, the velocity's γ̇² in G and the sources in Sk and Sε.
function turbulence_substep!(k, ε, tf::TurbulenceFields, U, V, g::Grid, m::KEpsilon, ν, walls, h, t)
    Nx, Ny = g.Nx, g.Ny
    νt, P, G = tf.νt, tf.P, tf.G
    @inbounds for j in 1:Ny+2, i in 1:Nx+2
        νt[i, j] = eddy_viscosity(m, k[i, j], max(ε[i, j], floatmin()))
    end
    @inbounds for j in 2:Ny+1, i in 2:Nx+1
        P[i, j] = νt[i, j] * G[i, j]
    end
    any(walls) && wall_cells!(tf, k, m, ν, g, walls)
    scalar_convection!(tf.Kk, k, U, V, g, tf.bk, m.scheme, t)
    scalar_convection!(tf.Kε, ε, U, V, g, tf.bε, m.scheme, t)
    src = m.sources !== nothing
    @inbounds for j in 2:Ny+1, i in 2:Nx+1
        kc, εc = k[i, j], max(ε[i, j], floatmin())
        rate = εc / max(kc, floatmin())
        rk = -tf.Kk[i, j] + face_diffusion(k, νt, ν, m.σk, g, i, j) + P[i, j]
        rε = -tf.Kε[i, j] + face_diffusion(ε, νt, ν, m.σε, g, i, j) + m.C1 * rate * P[i, j]
        if src
            rk += tf.Sk[i, j]
            rε += tf.Sε[i, j]
        end
        tf.knew[i, j] = max(kc + h * rk, 0.0) / (1 + h * rate)
        tf.εnew[i, j] = max(εc + h * rε, 0.0) / (1 + h * m.C2 * rate)
    end
    @inbounds for j in 2:Ny+1, i in 2:Nx+1
        k[i, j] = max(tf.knew[i, j], floatmin())
        f = tf.εwall[i, j]
        ε[i, j] = f > 0 ? max(f * k[i, j]^1.5, floatmin()) : max(tf.εnew[i, j], floatmin())
    end
    turbulence_bc!(k, g, tf.bk, t + h)
    turbulence_bc!(ε, g, tf.bε, t + h)
    return nothing
end

# The interface (interface.jl).
supports_turbulence(::MAC2, pb) = true

function advance_turbulence!(d::MAC2, ws::MACWorkspace, st::Fields, pb::Problem, t, dt)
    m, tf, g = viscosity_model(pb), ws.turb, st.grid
    k, ε = st.T.k, st.T.ε
    ν = viscosity(pb)
    walls = wall_sides(m, ws.bcs)
    tf.kold .= k
    tf.εold .= ε
    strain_rate!(tf, st.U, st.V, g)
    t0 = t - dt
    if m.sources !== nothing                        # once a step: its substeps are first order in time anyway
        @inbounds for j in 2:g.Ny+1, i in 2:g.Nx+1
            x, y = centre(g, i, j)
            tf.Sk[i, j] = m.sources.k(x, y, t0)
            tf.Sε[i, j] = m.sources.ε(x, y, t0)
        end
    end
    @inbounds for j in 1:g.Ny+2, i in 1:g.Nx+2
        tf.νt[i, j] = eddy_viscosity(m, k[i, j], max(ε[i, j], floatmin()))
    end
    n = max(1, ceil(Int, dt * turbulence_rate(tf, st.U, st.V, m, ν, g) / 0.4))
    h = dt / n
    for q in 1:n
        turbulence_substep!(k, ε, tf, st.U, st.V, g, m, ν, walls, h, t0 + (q - 1) * h)
    end
    rk = maxabsdiff(k, tf.kold) / maximum(k)
    rε = maxabsdiff(ε, tf.εold) / maximum(ε)
    return velocity_scale(pb) * max(rk, rε) / dt
end

function initial_turbulence!(st::Fields, pb::Problem)
    m = viscosity_model(pb)
    fk, fε = initial_turbulence(m, pb)
    bcs = turbulence_bcs(m, boundary_conditions(pb))
    g = st.grid
    for j in 2:g.Ny+1, i in 2:g.Nx+1
        x, y = centre(g, i, j)
        st.T.k[i, j] = fk(x, y)
        st.T.ε[i, j] = fε(x, y)
    end
    turbulence_bc!(st.T.k, g, bcs.k, 0.0)
    turbulence_bc!(st.T.ε, g, bcs.ε, 0.0)
    return nothing
end

# Max errors of k and ε at the cells against the model's exact solutions.
function turbulence_error(d::MAC2, st::Fields, pb::Problem, t)
    check_state_domain(st, pb)
    m = viscosity_model(pb)
    m isa KEpsilon && m.exact !== nothing || error("$(nameof(typeof(pb))) has no exact k and ε")
    g = st.grid
    ek = maximum(abs(st.T.k[i, j] - m.exact.k(centre(g, i, j)..., t)) for j in 2:g.Ny+1, i in 2:g.Nx+1)
    eε = maximum(abs(st.T.ε[i, j] - m.exact.ε(centre(g, i, j)..., t)) for j in 2:g.Ny+1, i in 2:g.Nx+1)
    return (k = ek, ε = eε)
end

# ν_t at the cell centres, Nx × Ny.
eddy_viscosity(st::Fields, pb::Problem) =
    [eddy_viscosity(viscosity_model(pb), st.T.k[i, j], st.T.ε[i, j]) for i in 2:st.grid.Nx+1, j in 2:st.grid.Ny+1]

# The shear stress the fluid exerts on a no-slip wall along it, at the wall's nodes between its
# cells (Nx - 1 or Ny - 1 of them, the two at its ends left out): ν_w (u_p - u_wall)/y_p with wall
# functions, the viscous one without, in the direction of the flow next to the wall.
function wall_shear_stress(st::Fields, pb::Problem, side::Symbol)
    m, ν, g = viscosity_model(pb), viscosity(pb), st.grid
    k, U, V = st.T.k, st.U, st.V
    Nx, Ny, ax, ay = g.Nx, g.Ny, g.xaxis, g.yaxis
    wf = m isa KEpsilon && m.wall_functions
    νw(kn, yp) = wf ? wall_viscosity(m, ν, kn, yp) : ν
    if side === :south
        yp = width(ay, 2) / 2
        return [νw((k[i, 2] + k[i+1, 2]) / 2, yp) * (U[i, 2] - U[i, 1]) / gap(ay, 1) for i in 2:Nx]
    elseif side === :north
        yp = width(ay, Ny + 1) / 2
        return [νw((k[i, Ny+1] + k[i+1, Ny+1]) / 2, yp) * (U[i, Ny+1] - U[i, Ny+2]) / gap(ay, Ny + 1) for i in 2:Nx]
    elseif side === :west
        yp = width(ax, 2) / 2
        return [νw((k[2, j] + k[2, j+1]) / 2, yp) * (V[2, j] - V[1, j]) / gap(ax, 1) for j in 2:Ny]
    elseif side === :east
        yp = width(ax, Nx + 1) / 2
        return [νw((k[Nx+1, j] + k[Nx+1, j+1]) / 2, yp) * (V[Nx+1, j] - V[Nx+2, j]) / gap(ax, Nx + 1) for j in 2:Ny]
    end
    throw(ArgumentError("side must be :south, :east, :north or :west; got :$side"))
end
