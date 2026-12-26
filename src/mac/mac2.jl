# Staggered discretizations on the MAC layout of grid.jl: MAC2 (here) and MAC4 (mac4.jl). They share
# the state (Fields, which carries its Grid) and the methods below typed AbstractMAC; they differ in
# what the outer rows of U and V hold (ghost values for MAC2, wall values for MAC4) and in their
# operators. Each defines grid(d, pb), the grid of a run of problem pb.
abstract type AbstractMAC <: Discretization end

# The second-order staggered (MAC) finite-volume discretization behind the Discretization interface
# (interface.jl), with Nx x Ny cells on the problem's domain [0, Lx] x [0, Ly] (domain(pb)), spaced
# along x and along y as x and y say (uniform by default, so the cells are Lx/Nx by Ly/Ny; grid.jl).
# Its state is Fields (U, V, P with one ghost layer and the transported scalars, grid.jl); boundary
# conditions are imposed strongly on the known faces and through ghost cells (boundary.jl,
# scalar_transport.jl). The scalars are convected with scalar_scheme, by default the velocity's
# scheme, and those with a buoyancy push the flow at its faces (scalar_transport.jl). A variable
# viscosity enters through the stresses of stress.jl, and a variable density through density.jl.
# On a problem in 3D (problems3.jl) MAC2 covers the box with Nx x Ny x Nz cells (mac2_3d.jl):
# MAC2(N) is N³ cells there, MAC2(Nx, Ny, Nz) any count, spaced along z as z says; MAC2(Nx, Ny)
# leaves Nz = 0, for problems in 2D only.
struct MAC2{S<:ConvectionScheme, T<:ConvectionScheme, X<:Spacing, Y<:Spacing, Z<:Spacing} <: AbstractMAC
    Nx::Int                     # cells along x
    Ny::Int                     # cells along y
    Nz::Int                     # and along z, in 3D (0 if not given)
    scheme::S
    scalar_scheme::T
    psolver::Symbol             # :fft (direct solve) or :cg
    x::X                        # spacing of the cells along x
    y::Y                        # along y
    z::Z                        # and along z
end

function MAC2(Nx::Int, Ny::Int; scheme::ConvectionScheme = Central(), scalar_scheme::ConvectionScheme = scheme,
              psolver::Symbol = :fft, x::Spacing = UniformSpacing(), y::Spacing = UniformSpacing(), z::Spacing = UniformSpacing(),
              Nz::Int = 0)
    psolver in (:fft, :cg) || throw(ArgumentError("psolver must be :fft (direct) or :cg (conjugate gradient)"))
    psolver === :fft || x isa UniformSpacing && y isa UniformSpacing ||
        throw(ArgumentError("the conjugate-gradient pressure solver (psolver = :cg) takes uniform cells only"))
    Grid(Nx, Ny; x, y)          # checks the cell counts and the spacings
    Nz == 0 || Grid3(Nx, Ny, Nz; x, y, z)
    return MAC2(Nx, Ny, Nz, scheme, scalar_scheme, psolver, x, y, z)
end
MAC2(N::Int; kw...) = MAC2(N, N; Nz = N, kw...)
MAC2(Nx::Int, Ny::Int, Nz::Int; kw...) = MAC2(Nx, Ny; Nz, kw...)

grid(d::MAC2, pb::Problem) =
    Grid(d.Nx, d.Ny, domain(pb)..., grid_ends(boundary_conditions(pb)); x = d.x, y = d.y, solids = solids(pb))
supports_domain(::MAC2, Lx, Ly) = true
supports_3d(::MAC2) = true
# Every condition, but the conjugate-gradient solver's operator (neglap!) has a Neumann end on every
# side, so with it walls and inflow only; in 3D, walls and periodic sides (boundary_conditions.jl).
supports_boundary_conditions(d::MAC2, pb) =
    is3d(pb) || d.psolver === :fft || all(e -> e isa Closed, grid_ends(boundary_conditions(pb)))
supports_scalars(::MAC2, pb) = !is3d(pb) || !has_scalars(pb)
supports_buoyancy(::MAC2, pb) = !is3d(pb) || !has_buoyancy(pb)
supports_variable_viscosity(::MAC2, pb) = true
supports_variable_density(::MAC2, pb) = !is3d(pb) || !has_variable_density(pb)
supports_solids(::MAC2, pb) = !is3d(pb) || !has_solids(pb)

struct MACWorkspace{G, S, H, BC, SC, SH, VF, DF, TF, PF, VA, BA}
    grid::G                     # the run's grid, for the methods that take no state
    solver::S                   # FFTSolver or PressureWS; project! leaves div(u*) in solver.D
    hz::H                       # Helmholtz for implicit viscosity, otherwise nothing
    Φ::Matrix{Float64}          # pressure increment, kept between steps (CG warm-starts from it)
    bcs::BC                     # boundary conditions from the problem
    scalars::SC                 # the problem's scalars
    shz::SH                     # each scalar's FastDiag for its implicit terms, otherwise nothing
    sr::Matrix{Float64}         # right-hand side and solution of a scalar's implicit solve
    visc::VF                    # ViscosityFields for a variable viscosity, otherwise nothing
    dens::DF                    # DensityFields for a variable density, otherwise nothing
    turb::TF                    # TurbulenceFields for a turbulence model, otherwise nothing
    phase::PF                   # the phase fields' work arrays (phase_field_arrays), otherwise nothing
    vof::VA                     # the volume fraction's VOFArrays (mac/volume_of_fluid.jl) or LevelSetArrays (mac/level_set.jl), otherwise nothing
    bodies::BA                  # the immersed bodies' BodyArrays (mac/bodies.jl), otherwise nothing
end

function workspace(d::MAC2, pb::Problem, ts::TimeScheme)
    is3d(pb) && return workspace3(d, pb, ts)
    check_boundary_conditions(d, pb)
    check_scalars(d, pb)
    check_turbulence(d, pb)                         # before the viscosity's: a turbulence model is one
    check_viscosity(d, pb)
    check_density(d, pb)
    check_solids(d, pb)
    has_solids(pb) && check_solid_options(d, pb, ts)
    check_bodies(d, pb)
    has_bodies(pb) && check_body_options(d, pb, ts)
    g = grid(d, pb)
    bcs = boundary_conditions(pb)
    solver = d.psolver === :fft ? FFTSolver(g) : PressureWS(g)
    hz = uses_implicit_viscous(ts) ? Helmholtz(g, bcs) : nothing
    sc = scalars(pb)
    implicit = (uses_implicit_viscous(ts) || has_phase_field(pb)) && !isempty(sc)   # a phase field is, whatever ts
    shz = implicit ? map(s -> scalar_fastdiag(g, s.bcs), sc) : nothing
    visc = has_variable_viscosity(pb) ? ViscosityFields(g) : nothing
    dens = has_variable_density(pb) ? DensityFields(g) : nothing
    turb = has_turbulence(pb) ? turbulence_fields(g, viscosity_model(pb), pb) : nothing
    has_volume_of_fluid(pb) && check_volume_of_fluid(d, pb, g)
    return MACWorkspace(g, solver, hz, zeros(g.Nx, g.Ny), bcs, sc, shz, implicit ? zeros(g.Nx, g.Ny) : zeros(0, 0), visc,
                        dens, turb, has_phase_field(pb) ? phase_field_arrays(g) : nothing,
                        has_volume_of_fluid(pb) ? interface_arrays(g, sc) : nothing,
                        has_bodies(pb) ? body_arrays(g, bodies(pb), solver.fd) : nothing)
end

velocity(f::Fields) = (f.U, f.V)
pressure(f::Fields) = f.P
scalar_fields(f::Fields) = f.C
# The immersed bodies' forces are found with the pressure, in the same projection (mac/bodies.jl).
multipliers(f::Fields{<:Grid, <:NamedTuple, <:Any, Nothing}) = (f.P,)
multipliers(f::Fields) = (f.P, f.B.F)

uface(g::Grid, i, j) = (face_at(g.xaxis, i), cell_at(g.yaxis, j))     # position of U[i, j]
vface(g::Grid, i, j) = (cell_at(g.xaxis, i), face_at(g.yaxis, j))     # position of V[i, j]
centre(g::Grid, i, j) = (cell_at(g.xaxis, i), cell_at(g.yaxis, j))    # position of C[i, j], a scalar

initial_state(d::AbstractMAC, pb::Problem) = mac_initial_state(d, pb)
initial_state(d::MAC2, pb::Problem) = is3d(pb) ? initial_state3(d, pb) : mac_initial_state(d, pb)

function mac_initial_state(d::AbstractMAC, pb::Problem)
    g = grid(d, pb)
    sc = scalars(pb)
    f = Fields(g, sc, has_turbulence(pb) ? turbulence_arrays(g, viscosity_model(pb)) : nothing,
               has_bodies(pb) ? body_forces(g, bodies(pb)) : nothing)
    if has_initial_velocity(pb)
        for j in 2:g.Ny+1, i in u_unknowns(g)
            f.U[i, j] = initial_velocity(pb, uface(g, i, j)...)[1]
        end
        for j in v_unknowns(g), i in 2:g.Nx+1
            f.V[i, j] = initial_velocity(pb, vface(g, i, j)...)[2]
        end
    end
    for (C, s) in zip(f.C, sc)
        s.initial === nothing && continue
        if s.volume_tracking === nothing
            for j in 2:g.Ny+1, i in 2:g.Nx+1
                C[i, j] = s.initial(centre(g, i, j)...)
            end
        else                                        # a volume fraction: each cell's share of the shape, or a level set's profile
            check_vof_grid(g)
            initial_fraction!(C, g, s.initial.f, s.volume_tracking.method)
        end
    end
    has_turbulence(pb) && initial_turbulence!(f, pb)
    return f
end

apply_bc!(d::MAC2, st::Fields, pb::Problem, t) = apply_bc!(st.U, st.V, st.grid, boundary_conditions(pb), t)
convection!(C::Tuple, d::MAC2, ws, st::Fields, pb::Problem, t) = convection!(C[1], C[2], st.U, st.V, st.grid, d.scheme)
laplacian!(L::Tuple, d::MAC2, ws, st::Fields, pb::Problem, t) = laplacian!(L[1], L[2], st.U, st.V, st.grid)

function stress_divergence!(S::Tuple, d::MAC2, ws::MACWorkspace, st::Fields, pb::Problem, t)
    νmax = model_viscosity!(ws, st, pb, viscosity_model(pb), t)
    viscous_stress!(S[1], S[2], ws.visc, st.U, st.V, st.grid)
    return νmax
end
model_viscosity!(ws::MACWorkspace, st::Fields, pb, model::ViscosityModel, t) = viscosity!(ws.visc, st.U, st.V, st.grid, model, t)
model_viscosity!(ws::MACWorkspace, st::Fields, pb, model::TurbulenceModel, t) =
    eddy_viscosity!(ws.visc, ws.turb, st, model, viscosity(pb), ws.bcs, t)

# MAC2 takes the run's grid from its workspace: building a stretched grid allocates.
add_forcing!(F::Tuple, d::AbstractMAC, ws, pb::Problem, t) = add_forcing!(F, grid(d, pb), pb, t)
add_forcing!(F::Tuple, d::MAC2, ws::MACWorkspace, pb::Problem, t) = add_forcing!(F, ws.grid, pb, t)

function add_forcing!(F::Tuple, g::Grid, pb::Problem, t)
    @inbounds for j in 2:g.Ny+1, i in u_unknowns(g)
        F[1][i, j] += forcing(pb, uface(g, i, j)..., t)[1]
    end
    @inbounds for j in v_unknowns(g), i in 2:g.Nx+1
        F[2][i, j] += forcing(pb, vface(g, i, j)..., t)[2]
    end
    return nothing
end

# The predictor's pressure term, and the immersed bodies' forces with it (mac/bodies.jl).
function add_pressure_gradient!(d::MAC2, st::Fields, c)
    add_pressure_gradient!(st.U, st.V, st.P, st.grid, c)
    add_body_forces!(st.U, st.V, st.B, -c)
    return nothing
end

update_density!(d::MAC2, ws::MACWorkspace, st::Fields, pb::Problem, t) =
    update_density!(ws.dens, st.grid, density_model(pb), t, density_scalars(ws, st))
divide_by_density!(F::Tuple, d::MAC2, ws::MACWorkspace, st::Fields) = divide_by_density!(F[1], F[2], ws.dens, st.grid)
add_pressure_acceleration!(d::MAC2, ws::MACWorkspace, st::Fields, c) =
    add_pressure_gradient!(st.U, st.V, st.P, st.grid, c, ws.dens.iu, ws.dens.iv)

function project!(d::MAC2, ws::MACWorkspace, st::Fields, dt, pb::Problem, t)
    if ws.bodies === nothing
        project!(st.U, st.V, ws.Φ, ws.solver, st.grid, dt, ws.bcs, t)
    else
        project_bodies!(st.U, st.V, ws.Φ, ws.solver, ws.bodies, st.grid, dt, ws.bcs, t)
    end
    return nothing
end

function update_pressure!(d::MAC2, ws::MACWorkspace, st::Fields, nu_cn)
    if ws.dens !== nothing
        ρ0 = ws.dens.ρ0[]
        if iszero(nu_cn)
            @. st.P += ρ0 * ws.Φ
        else
            @. st.P += ρ0 * (ws.Φ - 0.5 * nu_cn * ws.solver.D)
        end
    else
        add_pressure_increment!(st.P, ws.Φ, ws.solver.D, 0.5 * nu_cn)
    end
    ws.bodies === nothing || (st.B.F .+= ws.bodies.δF)
    return nothing
end

# P += Φ - c D entry by entry, on the threads in use; with c = 0, P += Φ.
function add_pressure_increment!(P, Φ, D, c)
    if iszero(c)
        threaded_entries(length(P)) do k
            @inbounds P[k] += Φ[k]
        end
    else
        threaded_entries(length(P)) do k
            @inbounds P[k] += Φ[k] - c * D[k]
        end
    end
    return nothing
end

# The viscous term's coefficient on a gradient at the cell centres, where the pressure lives: 2ν/ρ
# for the stress, ν being the last stress_divergence!'s there, and ν/ρ for (ν/ρ)∇²u, ρ being the
# last update_density!'s there.
function update_pressure_variable!(d::MAC2, ws::MACWorkspace, st::Fields, pb::Problem)
    P, Φ, D, ν = st.P, ws.Φ, ws.solver.D, viscosity(pb)
    ρ0 = ws.dens === nothing ? 1.0 : ws.dens.ρ0[]
    @inbounds for j in 1:st.grid.Ny, i in 1:st.grid.Nx
        θ = ws.visc === nothing ? ν : 2 * ws.visc.νc[i+1, j+1]
        ws.dens === nothing || (θ /= ws.dens.ρc[i+1, j+1])
        P[i, j] += ρ0 * (Φ[i, j] - 0.5 * θ * D[i, j])
    end
    return nothing
end

# The first projection of a run with a variable density has no earlier increment to extrapolate the
# pressure by, so Dodd and Ferrante's split leaves the velocity off by dt (1/ρ - 1/ρ0) ∇δ, δ being
# the whole pressure from zero (with RK3CN, the increment from the initial state's), and with a
# volume fraction every projection is settled (pressure_corrector!, timestepping.jl): repeat the
# projection, the velocity taking the last increment over the density (1/ρ) rather than over
# ρ0, until the increments vanish. That converges to the projection with the variable coefficient,
# the error shrinking at least as 1 - ρ0/ρmax per repetition. The increments vanish to rtol of the
# pressure, or of the pressure ρ0 |u| h/dt whose increment moves the velocity by about |u| (a flow
# needing no pressure has one of rounding size); returns how many repetitions it took. With the
# fast pressure solve and no solid blocks, conjugate gradients first find nearly the same
# projection in far fewer iterations (settle_pressure_cg!, mac/density.jl), and the repetitions,
# a projection and its increment over ρ0 started from it, finish it; the count is then theirs and
# the iterations'.
function settle_pressure!(d::MAC2, ws::MACWorkspace, st::Fields, dt, pb::Problem, t; rtol = 1e-11, maxit = 2000)
    df, g = ws.dens, st.grid
    ρ0 = df.ρ0[]
    its = 0
    if ws.solver isa FFTSolver && g.solids isa NoSolids
        its = settle_pressure_cg!(ws, st, dt, t; rtol)
        project!(d, ws, st, dt, pb, t)
        @. st.P += ρ0 * ws.Φ
    end
    scale = ρ0 * max(maximum(abs, st.U), maximum(abs, st.V)) * min(min_width(g.xaxis), min_width(g.yaxis)) / dt
    for m in 1:maxit
        ρ0 * maximum(abs, ws.Φ) <= rtol * max(maximum(abs, st.P), scale) && return its + m - 1
        add_pressure_gradient!(st.U, st.V, ws.Φ, g, dt)
        add_pressure_gradient!(st.U, st.V, ws.Φ, g, -dt * ρ0, df.iu, df.iv)
        apply_bc!(st.U, st.V, g, ws.bcs, t)
        project!(d, ws, st, dt, pb, t)
        @. st.P += ρ0 * ws.Φ
    end
    @warn "a projection did not settle in $maxit repetitions, each shrinking its error by at least " *
          "1 - ρmin/ρmax: with so large a density ratio the step it ends is first-order accurate in time"
    return its + maxit
end

implicit_viscous!(d::MAC2, ws::MACWorkspace, st::Fields, c, pb::Problem, t) =
    helmholtz!(st.U, st.V, ws.hz, st.grid, c, ws.bcs, t)

# The velocity's step, and each scalar's with its diffusivity and convection scheme, whichever is
# smallest. A small diffusivity can bind as well as a large one: Euler and AB2 with central
# convection need diffusion to be stable, dt <= 2κ/U² and κ/U² (a scalar convected by a TVD
# limiter does not, scalar_stable_dt). So the velocity's step with a variable viscosity is the
# smaller of those for the bounds of its model, and with a variable density, whose viscous term
# has the coefficient ν/ρ, for the bounds of ν/ρ. A phase field's step is phase_field_stable_dt's,
# a volume fraction's volume_fraction_dt's.
function stable_dt(d::MAC2, pb::Problem, ts::TimeScheme)
    is3d(pb) && return stable_dt3(d, pb, ts)
    U, (νlo, νhi) = velocity_scale(pb), viscosity_bounds(pb)
    if two_fluids(pb)
        νlo, νhi = kinematic_bounds(density_model(pb), viscosity_model(pb))
    elseif has_variable_density(pb)
        ρlo, ρhi = density_bounds(pb)
        νlo, νhi = νlo / ρhi, νhi / ρlo
    end
    g = grid(d, pb)
    dt = stable_dt(g, Params(U / νhi, U, νhi), ts, d.scheme)
    νlo == νhi || (dt = min(dt, stable_dt(g, Params(U / νlo, U, νlo), ts, d.scheme)))
    for s in scalars(pb)
        κ = s.diffusivity
        dt = min(dt, s.cahn_hilliard !== nothing ? phase_field_stable_dt(g, s, U, νlo, ts, d.scalar_scheme) :
                     s.volume_tracking !== nothing ? volume_fraction_dt(g, s, U, νlo, ts) :
                     scalar_stable_dt(g, Params(U / κ, U, κ), ts, d.scalar_scheme))
    end
    return dt
end

# u along x = Lx/2 and v along y = Ly/2 at the cell centres: on a uniform grid, or one clustered
# alike toward both sides, these are grid lines because Nx and Ny are even; on another stretched
# grid, linear interpolation between the faces either side of the line.
function centerlines(U, V, g::Grid)
    Nx, Ny = g.Nx, g.Ny
    return (; yu   = [cell_at(g.yaxis, j) for j in 2:Ny+1],
              u_cl = midline(U, g.xaxis, Nx, g.Lx, 2:Ny+1, 1),     # u along x = Lx/2
              xv   = [cell_at(g.xaxis, i) for i in 2:Nx+1],
              v_cl = midline(V, g.yaxis, Ny, g.Ly, 2:Nx+1, 2))     # v along y = Ly/2
end

# A's values along the middle of an axis of n cells and length L, A's faces running along dimension
# dim of A, at the indices r along the other dimension.
pick(A, f, r, dim) = dim == 1 ? A[f, r] : A[r, f]
midline(A, ::UniformAxis, n, L, r, dim) = pick(A, n ÷ 2 + 1, r, dim)
function midline(A, a::StretchedAxis, n, L, r, dim)
    k = searchsortedlast(a.f, L / 2)
    a.f[k] == L / 2 && return pick(A, k, r, dim)
    w = (L / 2 - a.f[k]) / (a.f[k+1] - a.f[k])
    return (1 - w) .* pick(A, k, r, dim) .+ w .* pick(A, k + 1, r, dim)
end
centerlines(d::AbstractMAC, st::Fields) = centerlines(st.U, st.V, st.grid)

function max_divergence(d::MAC2, ws, st::Fields)
    g = st.grid
    D = zeros(g.Nx, g.Ny)
    divergence!(D, st.U, st.V, g)
    return maximum(abs(D[i, j]) for j in 1:g.Ny, i in 1:g.Nx if !is_solid(g.solids, i + 1, j + 1))
end

# The state's grid must cover the problem's domain for the errors to mean anything.
function check_state_domain(st::Fields, pb::Problem)
    g, (Lx, Ly) = st.grid, domain(pb)
    (g.Lx, g.Ly) == (Lx, Ly) ||
        error("the state covers $(g.Lx) × $(g.Ly), but the problem's domain is $Lx × $Ly")
    return nothing
end

function velocity_error(d::AbstractMAC, st::Fields, pb::Problem, t)
    check_exact(pb)
    check_state_domain(st, pb)
    g = st.grid
    e = 0.0
    for j in 2:g.Ny+1, i in u_unknowns(g)
        e = max(e, abs(st.U[i, j] - exact_solution(pb, uface(g, i, j)..., t)[1]))
    end
    for j in v_unknowns(g), i in 2:g.Nx+1
        e = max(e, abs(st.V[i, j] - exact_solution(pb, vface(g, i, j)..., t)[2]))
    end
    return e
end

function pressure_error(d::AbstractMAC, st::Fields, pb::Problem, t)
    check_exact(pb)
    check_state_domain(st, pb)
    g = st.grid
    Nx, Ny = g.Nx, g.Ny
    pex = [exact_solution(pb, centre(g, i + 1, j + 1)..., t)[3] for i in 1:Nx, j in 1:Ny]
    return maximum(abs, (st.P .- sum(st.P) / (Nx * Ny)) .- (pex .- sum(pex) / (Nx * Ny)))
end
