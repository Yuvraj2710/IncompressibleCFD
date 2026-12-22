# Spalart–Allmaras (spalart_allmaras.jl) on the MAC2 grid, as the models that resolve the viscous
# sublayer take it (mac/wall_resolved.jl). Each substep of length h takes ν_t, the diffusivity
# D = (ν + ν̃)/σ and the model's terms from its start:
#   ν̃' = (ν̃ + h (-∇·(uν̃) + ∇·(D ∇ν̃) + (cb2/σ) |∇ν̃|² + (P - E + A) ν̃)) / (1 + h A),
# the diffusion along y implicit (implicit_columns!), P = cb1 (1 - ft2) S̃ the production's rate and
# E = (cw1 fw - (cb1/κ²) ft2) ν̃/d² the destruction's. A is the larger of P⁻ + E⁺, the rates that
# destroy (a negative production where ft2 exceeds 1, a positive destruction), which keeps ν̃
# positive, and -dQ/dν̃, the slope of the terms Q = (P - E) ν̃ (sa_slope), which keeps ν̃ from
# flipping between two values every step near the walls: there the destruction grows like a high
# power of ν̃ (S̃ falls as ν̃ grows in the buffer layer, where fv2 < 0, and fw rises with r), and
# its rate alone, enough for ω's destruction βω² in the k-ω models, falls several times short of
# the slope. ∇ν̃ comes from central differences, Ω from the vorticity at the cell's four corners.

# The state's ν̃ at the cells with its ghosts.
turbulence_arrays(g::Grid, ::SpalartAllmaras) = (ν̃ = zeros(g.Nx + 2, g.Ny + 2),)

struct SAFields{B}
    b::B                        # the conditions of ν̃ on each side
    νt::Matrix{Float64}         # ν_t at the cells, ghosts included
    D::Matrix{Float64}          # the diffusivity (ν + ν̃)/σ at the cells, ghosts included
    G::Matrix{Float64}          # γ̇² and Ω² at the cells
    W::Matrix{Float64}
    s::Matrix{Float64}          # u_y + v_x and v_x - u_y at the nodes
    w::Matrix{Float64}
    d::Matrix{Float64}          # the distance from the cells to the nearest wall
    wall::BlockWall             # ν̃'s condition on the sides of the solid blocks
    K::Matrix{Float64}          # convection of ν̃
    new::Matrix{Float64}
    old::Matrix{Float64}        # ν̃ before the step, for the residual
    S::Matrix{Float64}          # the model's source at the step's start, if it has one
    a::Matrix{Float64}          # the factor of ν̃'s implicit destruction at the cells
    lo::Vector{Float64}         # a column's tridiagonal system (implicit_columns!)
    di::Vector{Float64}
    up::Vector{Float64}
    r::Vector{Float64}
    d2::Vector{Float64}
    z::Vector{Float64}
end

function turbulence_fields(g::Grid, m::SpalartAllmaras, pb)
    flow, ν = boundary_conditions(pb), viscosity(pb)
    bcs = turbulence_bcs(m, flow)
    Nx, Ny = g.Nx, g.Ny
    c() = zeros(Nx + 2, Ny + 2)
    n() = zeros(Nx + 1, Ny + 1)
    l() = zeros(Ny + 2)
    q = m.sources === nothing ? 0 : 1
    return SAFields(bcs.ν̃, c(), c(), c(), c(), n(), n(), wall_distances(g, flow, wall_distance(pb)), BlockWall(0.0, ν / m.σ),
                    c(), c(), c(), zeros(q * (Nx + 2), q * (Ny + 2)), c(), l(), l(), l(), l(), l(), l())
end

# ν_t and D at every cell from ν̃, zero in the solid blocks; at a ghost the mirror images of the
# cell's through their values on the side, from ν̃'s value there by its condition at time t.
function coefficients!(tf::SAFields, ν̃, m::SpalartAllmaras, ν, g::Grid, flow, t)
    νt, D = tf.νt, tf.D
    @inbounds for j in 2:g.Ny+1, i in 2:g.Nx+1
        solid = is_solid(g.solids, i, j)
        νt[i, j] = solid ? 0.0 : eddy_viscosity(m, ν̃[i, j], ν)
        D[i, j] = solid ? ν / m.σ : (ν + max(ν̃[i, j], 0.0)) / m.σ
    end
    setghost!(ig, jg, i, j, (bc,), h, s) = @inbounds begin
        νs = side_value(bc, ν̃[i, j], h, s, t)
        νt[ig, jg] = 2 * eddy_viscosity(m, νs, ν) - νt[i, j]
        D[ig, jg] = 2 * (ν + max(νs, 0.0)) / m.σ - D[i, j]
    end
    mirror_ghosts!(setghost!, (νt, D), g, (tf.b,), flow)
    return nothing
end

# One substep of length h of ν̃ at time t, the velocity's Ω² in W and the source in S.
function turbulence_substep!(ν̃, tf::SAFields, U, V, g::Grid, m::SpalartAllmaras, ν, flow, h, t)
    Nx, Ny = g.Nx, g.Ny
    coefficients!(tf, ν̃, m, ν, g, flow, t)
    scalar_convection!(tf.K, ν̃, U, V, g, tf.b, m.scheme, t)
    src = m.sources !== nothing
    @inbounds for j in 2:Ny+1, i in 2:Nx+1
        is_solid(g.solids, i, j) && continue
        c = max(ν̃[i, j], 0.0)
        Ω, d = sqrt(tf.W[i, j]), tf.d[i, j]
        P, E = sa_rates(m, c, Ω, d, ν)
        A = max(max(-P, 0.0) + max(E, 0.0), -sa_slope(m, c, Ω, d, ν))
        cx, cy = cell_gradient(ν̃, g, i, j, tf.wall)
        r = -tf.K[i, j] + diffusion_x(ν̃, tf.D, g, i, j, tf.wall) + m.cb2 / m.σ * (cx^2 + cy^2) + (P - E + A) * c
        src && (r += tf.S[i, j])
        tf.new[i, j] = max(c + h * r, 0.0)
        tf.a[i, j] = 1 + h * A
    end
    implicit_columns!(tf.new, tf.a, tf.D, nothing, g, tf.b, flow, tf.wall, h, t + h, tf)
    @inbounds for j in 2:Ny+1, i in 2:Nx+1
        is_solid(g.solids, i, j) && continue
        ν̃[i, j] = max(tf.new[i, j], 0.0)
    end
    field_bc!(ν̃, g, tf.b, flow, tf.wall, t + h)
    return nothing
end

# The momentum's viscosity from the state's ν̃.
function eddy_viscosity!(vf::ViscosityFields, tf::SAFields, st::Fields, m::SpalartAllmaras, ν, bcs, t)
    coefficients!(tf, st.T.ν̃, m, ν, st.grid, bcs, t)
    return momentum_viscosity!(vf, tf.νt, st.U, st.V, st.grid, ν)
end

function advance_model!(m::SpalartAllmaras, ws::MACWorkspace, st::Fields, pb::Problem, t, dt)
    tf, g = ws.turb, st.grid
    ν̃ = st.T.ν̃
    ν = viscosity(pb)
    tf.old .= ν̃
    strain_vorticity!(tf.G, tf.W, tf.s, tf.w, st.U, st.V, g)
    t0 = t - dt
    if m.sources !== nothing                        # once a step: its substeps are first order in time anyway
        @inbounds for j in 2:g.Ny+1, i in 2:g.Nx+1
            tf.S[i, j] = m.sources.ν̃(centre(g, i, j)..., t0)
        end
    end
    coefficients!(tf, ν̃, m, ν, g, ws.bcs, t0)
    n = max(1, ceil(Int, dt * wall_resolved_rate(st.U, st.V, g, (tf.D,)) / 0.4))
    h = dt / n
    for q in 1:n
        turbulence_substep!(ν̃, tf, st.U, st.V, g, m, ν, ws.bcs, h, t0 + (q - 1) * h)
    end
    return velocity_scale(pb) * maxabsdiff(ν̃, tf.old) / max(maximum(ν̃), floatmin()) / dt
end

function initial_model!(m::SpalartAllmaras, st::Fields, pb::Problem)
    (f,) = initial_turbulence(m, pb)
    flow, g = boundary_conditions(pb), st.grid
    for j in 2:g.Ny+1, i in 2:g.Nx+1
        st.T.ν̃[i, j] = f(centre(g, i, j)...)
    end
    field_bc!(st.T.ν̃, g, turbulence_bcs(m, flow).ν̃, flow, BlockWall(0.0, 0.0), 0.0)
    return nothing
end

# ν_t at the cell centres, Nx × Ny.
eddy_viscosity(m::SpalartAllmaras, st::Fields, pb::Problem) =
    [eddy_viscosity(m, st.T.ν̃[i, j], viscosity(pb)) for i in 2:st.grid.Nx+1, j in 2:st.grid.Ny+1]
