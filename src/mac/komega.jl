# The k-ω models (komega.jl) on the MAC2 grid, as the models that resolve the viscous sublayer take
# them (mac/wall_resolved.jl). Each substep of length h takes ν_t, the diffusivities and SST's F1
# from its start, and
#   k' = (k + h (-∇·(uk) + ∇·(D_k ∇k) + P_k)) / (1 + h β* ω),
#   ω' = (ω + h (-∇·(uω) + ∇·(D_ω ∇ω) + P_ω + C⁺)) / (1 + h (β ω + C⁻/ω)),
# the diffusion along y implicit (implicit_columns!): P_k is k's production, P_ω = γ (ω/ω̂) γ̇² for
# Wilcox's model and γ γ̇² for SST, and C⁺ - C⁻ the cross-diffusion split by sign, its negative part
# (SST's) a rate of destruction, so that ω stays positive. ∇k·∇ω comes from central differences.
# With the wall treatment the cells next to a wall keep ω's sublayer value, 6ν/(β y_p²) at their
# centres' distance y_p from the wall, as their rows of the implicit systems impose.

# The state's k and ω, each at the cells with their ghosts.
turbulence_arrays(g::Grid, ::AbstractKOmega) = (k = zeros(g.Nx + 2, g.Ny + 2), ω = zeros(g.Nx + 2, g.Ny + 2))

struct KOmegaFields{BK, BW}
    bk::BK                      # the conditions of k on each side
    bω::BW                      # and of ω
    νt::Matrix{Float64}         # ν_t at the cells, ghosts included
    Dk::Matrix{Float64}         # the diffusivities of k and ω at the cells, ghosts included
    Dω::Matrix{Float64}
    F1::Matrix{Float64}         # SST's F1 at the cells
    kω::Matrix{Float64}         # ∇k·∇ω at the cells
    G::Matrix{Float64}          # γ̇² and Ω² at the cells
    W::Matrix{Float64}
    s::Matrix{Float64}          # u_y + v_x and v_x - u_y at the nodes
    w::Matrix{Float64}
    d::Matrix{Float64}          # the distance from the cells to the nearest wall
    ωwall::Matrix{Float64}      # ω at the cells next to a wall with the wall treatment, else 0
    kwall::BlockWall            # k's condition on the sides of the solid blocks
    Kk::Matrix{Float64}         # convection of k and of ω
    Kω::Matrix{Float64}
    knew::Matrix{Float64}
    ωnew::Matrix{Float64}
    kold::Matrix{Float64}       # k and ω before the step, for the residual
    ωold::Matrix{Float64}
    Sk::Matrix{Float64}         # the model's sources of k and ω at the step's start, if it has any
    Sω::Matrix{Float64}
    B::Matrix{Float64}          # with a buoyant scalar, k's buoyant production per unit of ν_t and
    B3::Matrix{Float64}         # its part that ω takes (buoyancy_production!) at the cells, else empty
    ak::Matrix{Float64}         # the factors of k's and ω's implicit destruction at the cells
    aω::Matrix{Float64}
    lo::Vector{Float64}         # a column's tridiagonal system (implicit_columns!)
    di::Vector{Float64}
    up::Vector{Float64}
    r::Vector{Float64}
    d2::Vector{Float64}
    z::Vector{Float64}
end

function turbulence_fields(g::Grid, m::AbstractKOmega, pb)
    flow, ν = boundary_conditions(pb), viscosity(pb)
    bcs = turbulence_bcs(m, flow)
    Nx, Ny = g.Nx, g.Ny
    c() = zeros(Nx + 2, Ny + 2)
    n() = zeros(Nx + 1, Ny + 1)
    l() = zeros(Ny + 2)
    q = m.sources === nothing ? 0 : 1
    b = has_buoyancy(pb) ? 1 : 0
    return KOmegaFields(bcs.k, bcs.ω, c(), c(), c(), c(), c(), c(), c(), n(), n(), wall_distances(g, flow, wall_distance(pb)),
                        wall_omega(g, m, flow, ν), BlockWall(0.0, ν), c(), c(), c(), c(), c(), c(),
                        zeros(q * (Nx + 2), q * (Ny + 2)), zeros(q * (Nx + 2), q * (Ny + 2)),
                        zeros(b * (Nx + 2), b * (Ny + 2)), zeros(b * (Nx + 2), b * (Ny + 2)), c(), c(), l(), l(), l(), l(),
                        l(), l())
end

# ω at the cells next to a wall with the wall treatment, 6ν/(β y_p²); zero elsewhere.
function wall_omega(g::Grid, m::AbstractKOmega, flow, ν)
    ωw = zeros(g.Nx + 2, g.Ny + 2)
    m.wall_treatment || return ωw
    dn = wall_cell_distances(g, flow)
    for i in eachindex(dn)
        isfinite(dn[i]) && (ωw[i] = 6ν / (wall_β(m) * dn[i]^2))
    end
    return ωw
end

# ν_t at cell (i, j) from values k and ω there, or on a side beside it, with the cell's γ̇², Ω² and d.
@inline point_viscosity(m::KOmega, tf::KOmegaFields, k, ω, i, j, ν) = eddy_viscosity(m, k, ω, @inbounds tf.G[i, j])
@inline function point_viscosity(m::KOmegaSST, tf::KOmegaFields, k, ω, i, j, ν)
    @inbounds d, Ω = tf.d[i, j], sqrt(tf.W[i, j])
    return eddy_viscosity(m, k, ω, Ω, sst_F2(m, k, ω, d, ν))
end

# The diffusivities of k and ω at cell (i, j) from values k and ω there or beside it: Wilcox's
# ν + σ k/ω, SST's ν + σ ν_t with the cell's F1.
@inline function point_diffusivities(m::KOmega, tf::KOmegaFields, k, ω, i, j, ν)
    r = max(k, 0.0) / max(ω, floatmin())
    return ν + m.σk * r, ν + m.σω * r
end
@inline function point_diffusivities(m::KOmegaSST, tf::KOmegaFields, k, ω, i, j, ν)
    F1, νt = (@inbounds tf.F1[i, j]), point_viscosity(m, tf, k, ω, i, j, ν)
    return ν + blend(F1, m.σk1, m.σk2) * νt, ν + blend(F1, m.σω1, m.σω2) * νt
end

# ν_t at every cell from k and ω (and γ̇² and Ω² in G and W), zero in the solid blocks; at a ghost the
# mirror image of the cell's through its value on the side, from the fields' values there by their
# conditions at time t: zero on a no-slip wall, where k vanishes.
function cell_viscosity!(tf::KOmegaFields, k, ω, m::AbstractKOmega, ν, g::Grid, flow, t)
    νt = tf.νt
    @inbounds for j in 2:g.Ny+1, i in 2:g.Nx+1
        νt[i, j] = is_solid(g.solids, i, j) ? 0.0 : point_viscosity(m, tf, k[i, j], ω[i, j], i, j, ν)
    end
    setghost!(ig, jg, i, j, (bck, bcω), h, s) = @inbounds begin
        ks, ωs = side_value(bck, k[i, j], h, s, t), side_value(bcω, ω[i, j], h, s, t)
        νt[ig, jg] = 2 * point_viscosity(m, tf, ks, ωs, i, j, ν) - νt[i, j]
    end
    mirror_ghosts!(setghost!, (νt,), g, (tf.bk, tf.bω), flow)
    return nothing
end

# What a substep reads at the cells besides ν_t: ∇k·∇ω, SST's F1, and the diffusivities, ghosts
# included as ν_t's.
function diffusivities!(tf::KOmegaFields, k, ω, m::AbstractKOmega, ν, g::Grid, flow, t)
    Dk, Dω = tf.Dk, tf.Dω
    @inbounds for j in 2:g.Ny+1, i in 2:g.Nx+1
        is_solid(g.solids, i, j) && continue
        kx, ky = cell_gradient(k, g, i, j, tf.kwall)
        ωx, ωy = cell_gradient(ω, g, i, j, nothing)
        tf.kω[i, j] = kx * ωx + ky * ωy
        m isa KOmegaSST && (tf.F1[i, j] = sst_F1(m, k[i, j], ω[i, j], tf.d[i, j], ν, tf.kω[i, j]))
        Dk[i, j], Dω[i, j] = point_diffusivities(m, tf, k[i, j], ω[i, j], i, j, ν)
    end
    setghost!(ig, jg, i, j, (bck, bcω), h, s) = @inbounds begin
        ks, ωs = side_value(bck, k[i, j], h, s, t), side_value(bcω, ω[i, j], h, s, t)
        Dks, Dωs = point_diffusivities(m, tf, ks, ωs, i, j, ν)
        Dk[ig, jg], Dω[ig, jg] = 2Dks - Dk[i, j], 2Dωs - Dω[i, j]
    end
    mirror_ghosts!(setghost!, (Dk, Dω), g, (tf.bk, tf.bω), flow)
    return nothing
end

# ω's production, its β and the cross-diffusion at cell (i, j), from k, ω and γ̇² there.
@inline function omega_terms(m::KOmega, tf::KOmegaFields, k, ω, G, i, j)
    ω̂ = max(ω, m.Clim * sqrt(G / m.βstar))
    return m.γ * ω / ω̂ * G, m.β0, m.σd0 * max(@inbounds(tf.kω[i, j]), 0.0) / ω
end
@inline function omega_terms(m::KOmegaSST, tf::KOmegaFields, k, ω, G, i, j)
    @inbounds F1, kω = tf.F1[i, j], tf.kω[i, j]
    return blend(F1, m.γ1, m.γ2) * G, blend(F1, m.β1, m.β2), 2(1 - F1) * m.σω2 * kω / ω
end

# ω's coefficient of production γ at cell (i, j), SST's blended by F1.
@inline omega_gamma(m::KOmega, tf::KOmegaFields, i, j) = m.γ
@inline omega_gamma(m::KOmegaSST, tf::KOmegaFields, i, j) = blend(@inbounds(tf.F1[i, j]), m.γ1, m.γ2)

# One substep of length h of k and ω at time t, the velocity's γ̇² and Ω² in G and W and the sources
# in Sk and Sω.
function turbulence_substep!(k, ω, tf::KOmegaFields, U, V, g::Grid, m::AbstractKOmega, ν, flow, h, t)
    Nx, Ny = g.Nx, g.Ny
    cell_viscosity!(tf, k, ω, m, ν, g, flow, t)
    diffusivities!(tf, k, ω, m, ν, g, flow, t)
    scalar_convection!(tf.Kk, k, U, V, g, tf.bk, m.scheme, t)
    scalar_convection!(tf.Kω, ω, U, V, g, tf.bω, m.scheme, t)
    src, buoyant = m.sources !== nothing, !isempty(tf.B)
    @inbounds for j in 2:Ny+1, i in 2:Nx+1
        is_solid(g.solids, i, j) && continue
        kc, ωc, G = max(k[i, j], 0.0), max(ω[i, j], floatmin()), tf.G[i, j]
        P = tf.νt[i, j] * G
        Pk = m.production_limiter ? min(P, 20 * m.βstar * ωc * kc) : P
        Pω, β, C = omega_terms(m, tf, kc, ωc, G, i, j)
        rk = -tf.Kk[i, j] + diffusion_x(k, tf.Dk, g, i, j, tf.kwall) + Pk
        rω = -tf.Kω[i, j] + diffusion_x(ω, tf.Dω, g, i, j, nothing) + Pω + max(C, 0.0)
        if src
            rk += tf.Sk[i, j]
            rω += tf.Sω[i, j]
        end
        bk, bω = 0.0, 0.0
        if buoyant
            X = (omega_gamma(m, tf, i, j) + 1) * tf.B3[i, j] - tf.B[i, j]
            rk, bk, rω, bω = add_buoyancy(rk, rω, tf.νt[i, j], tf.B[i, j], X, kc, ωc, 1.0)
        end
        tf.knew[i, j] = max(kc + h * rk, 0.0)
        tf.ωnew[i, j] = max(ωc + h * rω, 0.0)
        tf.ak[i, j] = 1 + h * m.βstar * ωc + h * bk
        tf.aω[i, j] = 1 + h * (β * ωc + max(-C, 0.0) / ωc) + h * bω
    end
    implicit_columns!(tf.knew, tf.ak, tf.Dk, nothing, g, tf.bk, flow, tf.kwall, h, t + h, tf)
    implicit_columns!(tf.ωnew, tf.aω, tf.Dω, tf.ωwall, g, tf.bω, flow, nothing, h, t + h, tf)
    @inbounds for j in 2:Ny+1, i in 2:Nx+1
        is_solid(g.solids, i, j) && continue
        k[i, j] = max(tf.knew[i, j], floatmin())
        ω[i, j] = max(tf.ωnew[i, j], floatmin())
    end
    field_bc!(k, g, tf.bk, flow, tf.kwall, t + h)
    field_bc!(ω, g, tf.bω, flow, nothing, t + h)
    return nothing
end

# The momentum's viscosity from the stage's velocity and the state's k and ω.
function eddy_viscosity!(vf::ViscosityFields, tf::KOmegaFields, st::Fields, m::AbstractKOmega, ν, bcs, t)
    g = st.grid
    strain_vorticity!(tf.G, tf.W, tf.s, tf.w, st.U, st.V, g)
    cell_viscosity!(tf, st.T.k, st.T.ω, m, ν, g, bcs, t)
    return momentum_viscosity!(vf, tf.νt, st.U, st.V, g, ν)
end

function advance_model!(m::AbstractKOmega, ws::MACWorkspace, st::Fields, pb::Problem, t, dt)
    tf, g = ws.turb, st.grid
    k, ω = st.T.k, st.T.ω
    ν = viscosity(pb)
    tf.kold .= k
    tf.ωold .= ω
    strain_vorticity!(tf.G, tf.W, tf.s, tf.w, st.U, st.V, g)
    isempty(tf.B) || buoyancy_production!(tf.B, tf.B3, st.C, ws.scalars, st.U, st.V, g)
    t0 = t - dt
    if m.sources !== nothing                        # once a step: its substeps are first order in time anyway
        @inbounds for j in 2:g.Ny+1, i in 2:g.Nx+1
            x, y = centre(g, i, j)
            tf.Sk[i, j] = m.sources.k(x, y, t0)
            tf.Sω[i, j] = m.sources.ω(x, y, t0)
        end
    end
    cell_viscosity!(tf, k, ω, m, ν, g, ws.bcs, t0)
    diffusivities!(tf, k, ω, m, ν, g, ws.bcs, t0)
    n = max(1, ceil(Int, dt * wall_resolved_rate(st.U, st.V, g, (tf.Dk, tf.Dω)) / 0.4))
    h = dt / n
    for q in 1:n
        turbulence_substep!(k, ω, tf, st.U, st.V, g, m, ν, ws.bcs, h, t0 + (q - 1) * h)
    end
    rk = maxabsdiff(k, tf.kold) / maximum(k)
    rω = maxabsdiff(ω, tf.ωold) / maximum(ω)
    return velocity_scale(pb) * max(rk, rω) / dt
end

function initial_model!(m::AbstractKOmega, st::Fields, pb::Problem)
    fk, fω = initial_turbulence(m, pb)
    flow, g = boundary_conditions(pb), st.grid
    bcs = turbulence_bcs(m, flow)
    ωw = wall_omega(g, m, flow, viscosity(pb))
    for j in 2:g.Ny+1, i in 2:g.Nx+1
        x, y = centre(g, i, j)
        st.T.k[i, j] = fk(x, y)
        st.T.ω[i, j] = ωw[i, j] > 0 ? ωw[i, j] : fω(x, y)
    end
    field_bc!(st.T.k, g, bcs.k, flow, BlockWall(0.0, 0.0), 0.0)
    field_bc!(st.T.ω, g, bcs.ω, flow, nothing, 0.0)
    return nothing
end

# ν_t at the cell centres, Nx × Ny.
function eddy_viscosity(m::AbstractKOmega, st::Fields, pb::Problem)
    g = st.grid
    tf = turbulence_fields(g, m, pb)
    strain_vorticity!(tf.G, tf.W, tf.s, tf.w, st.U, st.V, g)
    cell_viscosity!(tf, st.T.k, st.T.ω, m, viscosity(pb), g, boundary_conditions(pb), 0.0)
    return tf.νt[2:g.Nx+1, 2:g.Ny+1]
end
