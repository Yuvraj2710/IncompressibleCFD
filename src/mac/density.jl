# A variable density on the MAC2 grid. The density lives at the cell centres, where the scalars do,
# and the momentum of a face takes the mean of the two cells either side; beyond an open or a
# periodic side, whose faces are unknowns, the ghost cells take the model's density there (the
# scalars' ghost values as their boundary conditions set them, or a prescribed density beyond the
# side), so the mean is second order on those faces too. Each update keeps the one before: the time
# schemes update the density at the start and at the end of each (sub)step, the viscous term takes
# the latest, and the pressure term the mean of the two, the density halfway through the (sub)step,
# which keeps the steps second order when the density changes in time (one carried by the flow).
# The conjugate gradients' arrays of settle_pressure_cg!, so that the first step allocates nothing:
# the cells' areas, seven pressure-sized arrays and a velocity's two.
struct SettleBuffers
    area::Matrix{Float64}
    q::Matrix{Float64}
    e::Matrix{Float64}
    r::Matrix{Float64}
    z::Matrix{Float64}
    p::Matrix{Float64}
    Ap::Matrix{Float64}
    b::Matrix{Float64}
    Wu::Matrix{Float64}
    Wv::Matrix{Float64}
end
function SettleBuffers(g::Grid)
    Nx, Ny = g.Nx, g.Ny
    area = [width(g.xaxis, i + 1) * width(g.yaxis, j + 1) for i in 1:Nx, j in 1:Ny]
    return SettleBuffers(area, (zeros(Nx, Ny) for _ in 1:7)..., zeros(Nx + 1, Ny + 2), zeros(Nx + 2, Ny + 1))
end

struct DensityFields
    ρc::Matrix{Float64}             # ρ at the cell centres, ghosts included, (Nx+2) x (Ny+2)
    ρu::Matrix{Float64}             # ρ at the unknown U faces, from the last update
    ρv::Matrix{Float64}             # and at the unknown V faces
    ρu0::Matrix{Float64}            # the same from the update before
    ρv0::Matrix{Float64}
    iu::Matrix{Float64}             # 1/ρ of the pressure term at the U faces, 2/(ρu0 + ρu)
    iv::Matrix{Float64}
    ρ0::Base.RefValue{Float64}      # the pressure equation's constant density: the least of the pressure term's
    cg::SettleBuffers
end
DensityFields(g::Grid) = DensityFields(ones(g.Nx + 2, g.Ny + 2), ones(g.Nx + 1, g.Ny + 2), ones(g.Nx + 2, g.Ny + 1),
                                       ones(g.Nx + 1, g.Ny + 2), ones(g.Nx + 2, g.Ny + 1),
                                       ones(g.Nx + 1, g.Ny + 2), ones(g.Nx + 2, g.Ny + 1), Ref(1.0), SettleBuffers(g))

@inline density_at(model, g::Grid, C, i, j, t) = model(centre(g, i, j)..., t, map(c -> @inbounds(c[i, j]), C))

# The density of `model` at time t from the scalars C (a NamedTuple of cell arrays with ghosts): at
# the cell centres, the unknown faces, and the pressure term's, with ρ0 the least of these. Returns
# the least density at the faces, after checking that it is positive.
function update_density!(df::DensityFields, g::Grid, model, t, C)
    Nx, Ny = g.Nx, g.Ny
    (; ρc, ρu, ρv, ρu0, ρv0, iu, iv) = df
    (; west, east, south, north) = g.ends
    copyto!(ρu0, ρu)
    copyto!(ρv0, ρv)
    @inbounds for j in 2:Ny+1, i in 2:Nx+1
        ρc[i, j] = density_at(model, g, C, i, j, t)
    end
    @inbounds for j in 2:Ny+1
        west isa Closed || (ρc[1, j] = density_at(model, g, C, 1, j, t))
        east isa Closed || (ρc[Nx+2, j] = density_at(model, g, C, Nx + 2, j, t))
    end
    @inbounds for i in 2:Nx+1
        south isa Closed || (ρc[i, 1] = density_at(model, g, C, i, 1, t))
        north isa Closed || (ρc[i, Ny+2] = density_at(model, g, C, i, Ny + 2, t))
    end
    ρmin, ρ0 = Inf, Inf
    @inbounds for j in 2:Ny+1, i in u_unknowns(g)
        ρ = (ρc[i, j] + ρc[i+1, j]) / 2
        ρ̄ = (ρu0[i, j] + ρ) / 2
        ρu[i, j], iu[i, j] = ρ, 1 / ρ̄
        ρmin, ρ0 = min(ρmin, ρ), min(ρ0, ρ̄)
    end
    @inbounds for j in v_unknowns(g), i in 2:Nx+1
        ρ = (ρc[i, j] + ρc[i, j+1]) / 2
        ρ̄ = (ρv0[i, j] + ρ) / 2
        ρv[i, j], iv[i, j] = ρ, 1 / ρ̄
        ρmin, ρ0 = min(ρmin, ρ), min(ρ0, ρ̄)
    end
    ρmin > 0 || error("the density must be positive, but it reaches $ρmin at t = $t")
    df.ρ0[] = ρ0
    return ρmin
end

# Su, Sv ./= ρ on the unknown faces, ρ being the last update's. (The arrays' types keep this method
# apart from the interface's divide_by_density!(F, d::Discretization, ws, st).)
function divide_by_density!(Su::AbstractMatrix, Sv::AbstractMatrix, df::DensityFields, g::Grid)
    @inbounds for j in 2:g.Ny+1, i in u_unknowns(g)
        Su[i, j] /= df.ρu[i, j]
    end
    @inbounds for j in v_unknowns(g), i in 2:g.Nx+1
        Sv[i, j] /= df.ρv[i, j]
    end
    return nothing
end

# U += c (1/ρ) dp/dx, V += c (1/ρ) dp/dy on the unknown faces, 1/ρ being iu and iv: the pressure
# gradient of add_pressure_gradient! (pressure.jl), face by face over the density there.
function add_pressure_gradient!(U, V, P, g::Grid, c, iu, iv)
    Nx, Ny, ax, ay = g.Nx, g.Ny, g.xaxis, g.yaxis
    threaded_for(2:Ny+1, Nx * Ny) do j
        @inbounds for i in 2:Nx
            U[i, j] += c * iu[i, j] * (P[i, j-1] - P[i-1, j-1]) / gap(ax, i)
        end
    end
    threaded_for(2:Ny, Nx * Ny) do j
        @inbounds for i in 2:Nx+1
            V[i, j] += c * iv[i, j] * (P[i-1, j] - P[i-1, j-1]) / gap(ay, j)
        end
    end
    (; west, east, south, north) = g.ends
    @inbounds for j in 2:Ny+1
        west isa Open && (U[1, j] += c * iu[1, j] * 2 * P[1, j-1] / gap(ax, 1))
        east isa Open && (U[Nx+1, j] -= c * iu[Nx+1, j] * 2 * P[Nx, j-1] / gap(ax, Nx + 1))
        east isa Wrapped && (U[Nx+1, j] += c * iu[Nx+1, j] * (P[1, j-1] - P[Nx, j-1]) / gap(ax, Nx + 1))
    end
    @inbounds for i in 2:Nx+1
        south isa Open && (V[i, 1] += c * iv[i, 1] * 2 * P[i-1, 1] / gap(ay, 1))
        north isa Open && (V[i, Ny+1] -= c * iv[i, Ny+1] * 2 * P[i-1, Ny] / gap(ay, Ny + 1))
        north isa Wrapped && (V[i, Ny+1] += c * iv[i, Ny+1] * (P[i-1, 1] - P[i-1, Ny]) / gap(ay, Ny + 1))
    end
    return nothing
end

# settle_pressure!'s start by preconditioned conjugate gradients (MAC2 with the fast pressure
# solve and no solid blocks): rather than repeat the projection, solve for the pressure q of the
# projection with the variable coefficient, ∇·(β∇q) = ∇·u*/dt, β = 1/ρ̄ (df.iu, df.iv), u* the
# velocity before the projection just made, and set u = u* - dt β∇q. The operator -∇·(β∇·) is
# symmetric in the inner product weighted by the cells' areas; preconditioned by -ρ0 times the
# fast solve of the constant coefficient's Laplacian, it needs of the order of √(ρmax/ρ0) times
# fewer iterations than the repetitions, whose error shrinks only by 1 - ρ0/ρmax each: some 25 000
# for densities 1000:1. Where no side fixes the pressure, the residual's mean, which inflows that
# do not balance leave and no pressure removes, is taken out. It starts from the constant
# coefficient's pressure ρ0Φ and stops when the preconditioned residual, the increment a repetition
# would make, is within rtol of the pressure or of ρ0 |u| h/dt; settle_pressure! then repeats the
# projection until its increments vanish, which takes a repetition or two. Returns the iterations.
function settle_pressure_cg!(ws, st, dt, t; rtol = 1e-11, maxit = 5000)
    df, g, s = ws.dens, st.grid, ws.solver
    (; area, q, e, r, z, p, Ap, b, Wu, Wv) = df.cg
    ρ0, Nx, Ny, iu, iv = df.ρ0[], g.Nx, g.Ny, df.iu, df.iv
    (; west, east, south, north) = g.ends
    fixed = west isa Open || east isa Open || south isa Open || north isa Open
    add_pressure_gradient!(st.U, st.V, ws.Φ, g, dt)        # back to u*
    @. q = ρ0 * ws.Φ                                        # in st.P already
    copyto!(Wu, st.U); copyto!(Wv, st.V)
    add_pressure_gradient!(Wu, Wv, q, g, -dt, iu, iv)
    copy_wrapped_faces!(Wu, Wv, g)
    divergence!(r, Wu, Wv, g)
    @. r = -r / dt                                          # the residual of A e = r for q + e
    fixed || (r .-= weighted_dot(area, r) / sum(area))
    scale = ρ0 * max(maximum(abs, st.U), maximum(abs, st.V)) * min(min_width(g.xaxis), min_width(g.yaxis)) / dt
    fill!(e, 0.0)
    settle_precondition!(z, r, b, s, ρ0)
    p .= z
    rz = weighted_dot(area, r, z)
    m = 0
    while m < maxit && maximum(abs, z) > rtol * max(maximum(abs, st.P), scale)
        m += 1
        settle_operator!(Ap, p, Wu, Wv, g, iu, iv)
        α = rz / weighted_dot(area, p, Ap)
        cg_update!(e, r, p, Ap, α)
        settle_precondition!(z, r, b, s, ρ0)
        rz_new = weighted_dot(area, r, z)
        cg_direction!(p, z, rz_new / rz)
        rz = rz_new
    end
    m == maxit && @warn "a projection did not settle in $maxit conjugate-gradient iterations"
    @. q += e
    st.P .+= e
    add_pressure_gradient!(st.U, st.V, q, g, -dt, iu, iv)
    apply_bc!(st.U, st.V, g, ws.bcs, t)
    return m
end

# -∇·(β∇x), through the velocity-sized arrays Wu and Wv
function settle_operator!(out, x, Wu, Wv, g, iu, iv)
    fill!(Wu, 0.0); fill!(Wv, 0.0)
    add_pressure_gradient!(Wu, Wv, x, g, -1.0, iu, iv)
    copy_wrapped_faces!(Wu, Wv, g)
    divergence!(out, Wu, Wv, g)
    return nothing
end

# Across periodic sides the first face is the last one's copy, which the gradient leaves alone
function copy_wrapped_faces!(Wu, Wv, g)
    g.ends.west isa Wrapped && @views(Wu[1, :] .= Wu[g.Nx+1, :])
    g.ends.south isa Wrapped && @views(Wv[:, 1] .= Wv[:, g.Ny+1])
    return nothing
end

# -ρ0 L⁻¹ x, L the constant coefficient's Laplacian, through b
function settle_precondition!(out, x, b, s, ρ0)
    b .= x
    solve_pressure!(out, b, s.fd, s.cap)
    scale!(out, -ρ0)
    return nothing
end

# The conjugate gradients' update of the solution e and the residual r along the direction p, and
# their next direction, z + βp: the entries on the threads (threads.jl), the sums on one.
function cg_update!(e, r, p, Ap, α)
    threaded_entries(length(e)) do k
        @inbounds e[k] += α * p[k]
        @inbounds r[k] -= α * Ap[k]
    end
    return nothing
end

function cg_direction!(p, z, β)
    threaded_entries(length(p)) do k
        @inbounds p[k] = z[k] + β * p[k]
    end
    return nothing
end

weighted_dot(w, x) = sum(k -> @inbounds(w[k] * x[k]), eachindex(x))
weighted_dot(w, x, y) = sum(k -> @inbounds(w[k] * x[k] * y[k]), eachindex(x))
