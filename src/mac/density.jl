# A variable density on the MAC2 grid. The density lives at the cell centres, where the scalars do,
# and the momentum of a face takes the mean of the two cells either side; beyond an open or a
# periodic side, whose faces are unknowns, the ghost cells take the model's density there (the
# scalars' ghost values as their boundary conditions set them, or a prescribed density beyond the
# side), so the mean is second order on those faces too. Each update keeps the one before: the time
# schemes update the density at the start and at the end of each (sub)step, the viscous term takes
# the latest, and the pressure term the mean of the two, the density halfway through the (sub)step,
# which keeps the steps second order when the density changes in time (one carried by the flow).
struct DensityFields
    ρc::Matrix{Float64}             # ρ at the cell centres, ghosts included, (Nx+2) x (Ny+2)
    ρu::Matrix{Float64}             # ρ at the unknown U faces, from the last update
    ρv::Matrix{Float64}             # and at the unknown V faces
    ρu0::Matrix{Float64}            # the same from the update before
    ρv0::Matrix{Float64}
    iu::Matrix{Float64}             # 1/ρ of the pressure term at the U faces, 2/(ρu0 + ρu)
    iv::Matrix{Float64}
    ρ0::Base.RefValue{Float64}      # the pressure equation's constant density: the least of the pressure term's
end
DensityFields(g::Grid) = DensityFields(ones(g.Nx + 2, g.Ny + 2), ones(g.Nx + 1, g.Ny + 2), ones(g.Nx + 2, g.Ny + 1),
                                       ones(g.Nx + 1, g.Ny + 2), ones(g.Nx + 2, g.Ny + 1),
                                       ones(g.Nx + 1, g.Ny + 2), ones(g.Nx + 2, g.Ny + 1), Ref(1.0))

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
    @inbounds for j in 2:Ny+1, i in 2:Nx
        U[i, j] += c * iu[i, j] * (P[i, j-1] - P[i-1, j-1]) / gap(ax, i)
    end
    @inbounds for j in 2:Ny, i in 2:Nx+1
        V[i, j] += c * iv[i, j] * (P[i-1, j] - P[i-1, j-1]) / gap(ay, j)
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
