# MAC2 in 3D: the Discretization interface (interface.jl) on the grid of grid3.jl, for a problem in
# 3D (problems3.jl). The time schemes are those of 2D, unchanged: they reach the state only through
# velocity(st), now (U, V, W). The pressure and the implicit viscous step are solved directly by
# fast diagonalization (solvers3.jl), the convection is central (operators3.jl), and a viscosity
# model, an eddy viscosity of large-eddy simulation, enters through the stresses of stress3.jl.
# Transported scalars, a variable density, solid blocks, immersed bodies and RANS models stay in 2D.

function grid3(d::MAC2, pb::Problem)
    d.Nz > 0 || throw(ArgumentError("MAC2(Nx, Ny) covers a problem in 2D; for one in 3D give three cell counts, " *
                                    "MAC2(Nx, Ny, Nz), or MAC2(N) for N³ cells"))
    return Grid3(d.Nx, d.Ny, d.Nz, domain(pb)..., grid_ends3(boundary_conditions(pb)); x = d.x, y = d.y, z = d.z)
end

function check3(d::MAC2, pb::Problem)
    length(domain(pb)) == 3 || error("a problem in 3D has a domain (Lx, Ly, Lz); $(nameof(typeof(pb))) has $(domain(pb))")
    d.scheme isa Central ||
        throw(ArgumentError("MAC2 in 3D convects by central differences only (scheme = Central()); got $(nameof(typeof(d.scheme)))"))
    d.psolver === :fft || throw(ArgumentError("MAC2 in 3D solves for the pressure directly only (psolver = :fft)"))
    has_scalars(pb) && error("MAC2 in 3D does not transport scalars")
    has_variable_density(pb) && error("MAC2 in 3D does not support a variable density")
    has_solids(pb) && error("MAC2 in 3D does not support solid blocks")
    has_bodies(pb) && error("MAC2 in 3D does not immerse bodies")
    has_turbulence(pb) && error("MAC2 in 3D does not support RANS models; its eddy viscosities are large-eddy simulation's (les.jl)")
    has_variable_viscosity(pb) && !(viscosity_model(pb) isa LESModel) &&
        error("MAC2 in 3D takes a viscosity model of large-eddy simulation (an LESModel, les.jl); got $(nameof(typeof(viscosity_model(pb))))")
    return nothing
end

struct MAC3Workspace{G, S, H, BC, VF}
    grid::G
    solver::S                   # FFTSolver3; project! leaves div(u*) in solver.D
    hz::H                       # Helmholtz3 for implicit viscosity, otherwise nothing
    Φ::Array{Float64, 3}        # pressure increment
    bcs::BC
    visc::VF                    # EddyViscosity3 with a viscosity model (stress3.jl), otherwise nothing
end

function workspace3(d::MAC2, pb::Problem, ts::TimeScheme)
    check3(d, pb)
    g = grid3(d, pb)
    bcs = boundary_conditions(pb)
    check_ends(g, bcs)
    hz = uses_implicit_viscous(ts) ? Helmholtz3(g, bcs) : nothing
    visc = has_variable_viscosity(pb) ? EddyViscosity3(g, viscosity_model(pb)) : nothing
    return MAC3Workspace(g, FFTSolver3(g), hz, zeros(g.Nx, g.Ny, g.Nz), bcs, visc)
end

function initial_state3(d::MAC2, pb::Problem)
    check3(d, pb)
    g = grid3(d, pb)
    f = Fields3(g)
    if has_initial_velocity(pb)
        for k in 2:g.Nz+1, j in 2:g.Ny+1, i in u_unknowns(g)
            f.U[i, j, k] = initial_velocity(pb, uface(g, i, j, k)...)[1]
        end
        for k in 2:g.Nz+1, j in v_unknowns(g), i in 2:g.Nx+1
            f.V[i, j, k] = initial_velocity(pb, vface(g, i, j, k)...)[2]
        end
        for k in w_unknowns(g), j in 2:g.Ny+1, i in 2:g.Nx+1
            f.W[i, j, k] = initial_velocity(pb, wface(g, i, j, k)...)[3]
        end
    end
    return f
end

velocity(f::Fields3) = (f.U, f.V, f.W)
pressure(f::Fields3) = f.P

apply_bc!(d::MAC2, st::Fields3, pb::Problem, t) = apply_bc!(st.U, st.V, st.W, st.grid, boundary_conditions(pb), t)
convection!(C::Tuple, d::MAC2, ws, st::Fields3, pb::Problem, t) = convection!(C[1], C[2], C[3], st.U, st.V, st.W, st.grid)
laplacian!(L::Tuple, d::MAC2, ws, st::Fields3, pb::Problem, t) = laplacian!(L[1], L[2], L[3], st.U, st.V, st.W, st.grid)
add_pressure_gradient!(d::MAC2, st::Fields3, c) = add_pressure_gradient!(st.U, st.V, st.W, st.P, st.grid, c)
implicit_viscous!(d::MAC2, ws::MAC3Workspace, st::Fields3, c, pb::Problem, t) =
    helmholtz!(st.U, st.V, st.W, ws.hz, st.grid, c, ws.bcs, t)

function stress_divergence!(S::Tuple, d::MAC2, ws::MAC3Workspace, st::Fields3, pb::Problem, t)
    νmax = eddy_viscosity!(ws.visc, st.U, st.V, st.W, st.grid, viscosity(pb))
    viscous_stress!(S[1], S[2], S[3], ws.visc, st.U, st.V, st.W, st.grid)
    return νmax
end

function add_forcing!(F::Tuple, d::MAC2, ws::MAC3Workspace, pb::Problem, t)
    g = ws.grid
    @inbounds for k in 2:g.Nz+1, j in 2:g.Ny+1, i in u_unknowns(g)
        F[1][i, j, k] += forcing(pb, uface(g, i, j, k)..., t)[1]
    end
    @inbounds for k in 2:g.Nz+1, j in v_unknowns(g), i in 2:g.Nx+1
        F[2][i, j, k] += forcing(pb, vface(g, i, j, k)..., t)[2]
    end
    @inbounds for k in w_unknowns(g), j in 2:g.Ny+1, i in 2:g.Nx+1
        F[3][i, j, k] += forcing(pb, wface(g, i, j, k)..., t)[3]
    end
    return nothing
end

function project!(d::MAC2, ws::MAC3Workspace, st::Fields3, dt, pb::Problem, t)
    project!(st.U, st.V, st.W, ws.Φ, ws.solver, st.grid, dt, ws.bcs, t)
    return nothing
end

function update_pressure!(d::MAC2, ws::MAC3Workspace, st::Fields3, nu_cn)
    if iszero(nu_cn)
        st.P .+= ws.Φ
    else
        @. st.P += ws.Φ - 0.5 * nu_cn * ws.solver.D
    end
    return nothing
end

# With an eddy viscosity, RK3CN's correction of the pressure takes 2ν at the cell centres, ν being
# the last stress_divergence!'s (update_pressure_variable!, interface.jl).
function update_pressure_variable!(d::MAC2, ws::MAC3Workspace, st::Fields3, pb::Problem)
    P, Φ, D, νc = st.P, ws.Φ, ws.solver.D, ws.visc.νc
    @inbounds for k in 1:st.grid.Nz, j in 1:st.grid.Ny, i in 1:st.grid.Nx
        P[i, j, k] += Φ[i, j, k] - νc[i+1, j+1, k+1] * D[i, j, k]
    end
    return nothing
end

# The default steps of 2D (stepsize.jl) with the lengths of 3D: the convective bound
# |u|/Δx + |v|/Δy + |w|/Δz ≤ U(1/Δx + 1/Δy + 1/Δz) = 2U/h_c, and the seven-point Laplacian's
# spectral radius 4(1/Δx² + 1/Δy² + 1/Δz²) = 8/h_ν², each Δ the narrowest cells' width.
hconv(g::Grid3) = 2 / (1 / min_width(g.xaxis) + 1 / min_width(g.yaxis) + 1 / min_width(g.zaxis))
hvisc2(g::Grid3) = 2 / (1 / min_width(g.xaxis)^2 + 1 / min_width(g.yaxis)^2 + 1 / min_width(g.zaxis)^2)

function stable_dt3(d::MAC2, pb::Problem, ts::TimeScheme)
    U, (νlo, νhi) = velocity_scale(pb), viscosity_bounds(pb)
    g = grid3(d, pb)
    dt = stable_dt(g, Params(U / νhi, U, νhi), ts, d.scheme)
    νlo == νhi || (dt = min(dt, stable_dt(g, Params(U / νlo, U, νlo), ts, d.scheme)))
    return dt
end

# u along the vertical centreline x = Lx/2, z = Lz/2 at the cells' heights, and v along the
# horizontal one y = Ly/2, z = Lz/2 at the cells' abscissae: as in 2D (mac2.jl), each the mean of
# the planes either side of z = Lz/2 weighted by their distances to it.
function centerlines(d::AbstractMAC, st::Fields3)
    g = st.grid
    Nx, Ny, Nz = g.Nx, g.Ny, g.Nz
    k, w = mid_cells(g.zaxis, Nz, g.Lz)
    Um = (1 - w) .* view(st.U, :, :, k) .+ w .* view(st.U, :, :, k + 1)
    Vm = (1 - w) .* view(st.V, :, :, k) .+ w .* view(st.V, :, :, k + 1)
    return (; yu   = [cell_at(g.yaxis, j) for j in 2:Ny+1],
              u_cl = midline(Um, g.xaxis, Nx, g.Lx, 2:Ny+1, 1),
              xv   = [cell_at(g.xaxis, i) for i in 2:Nx+1],
              v_cl = midline(Vm, g.yaxis, Ny, g.Ly, 2:Nx+1, 2))
end

# The cells k and k+1 whose centres bracket the middle of an axis of n cells and length L, and the
# weight of the second.
function mid_cells(a::Axis, n, L)
    k = findlast(i -> cell_at(a, i) <= L / 2, 1:n+2)
    return k, (L / 2 - cell_at(a, k)) / (cell_at(a, k + 1) - cell_at(a, k))
end

function max_divergence(d::MAC2, ws, st::Fields3)
    g = st.grid
    D = zeros(g.Nx, g.Ny, g.Nz)
    divergence!(D, st.U, st.V, st.W, g)
    return maximum(abs, D)
end

function check_state_domain(st::Fields3, pb::Problem)
    g = st.grid
    (g.Lx, g.Ly, g.Lz) == domain(pb) || error("the state covers $(g.Lx) × $(g.Ly) × $(g.Lz), but the problem's domain is $(domain(pb))")
    return nothing
end

function velocity_error(d::AbstractMAC, st::Fields3, pb::Problem, t)
    check_exact(pb)
    check_state_domain(st, pb)
    g = st.grid
    e = 0.0
    for k in 2:g.Nz+1, j in 2:g.Ny+1, i in u_unknowns(g)
        e = max(e, abs(st.U[i, j, k] - exact_solution(pb, uface(g, i, j, k)..., t)[1]))
    end
    for k in 2:g.Nz+1, j in v_unknowns(g), i in 2:g.Nx+1
        e = max(e, abs(st.V[i, j, k] - exact_solution(pb, vface(g, i, j, k)..., t)[2]))
    end
    for k in w_unknowns(g), j in 2:g.Ny+1, i in 2:g.Nx+1
        e = max(e, abs(st.W[i, j, k] - exact_solution(pb, wface(g, i, j, k)..., t)[3]))
    end
    return e
end

function pressure_error(d::AbstractMAC, st::Fields3, pb::Problem, t)
    check_exact(pb)
    check_state_domain(st, pb)
    g = st.grid
    pex = [exact_solution(pb, centre(g, i + 1, j + 1, k + 1)..., t)[4] for i in 1:g.Nx, j in 1:g.Ny, k in 1:g.Nz]
    n = length(pex)
    return maximum(abs, (st.P .- sum(st.P) / n) .- (pex .- sum(pex) / n))
end
