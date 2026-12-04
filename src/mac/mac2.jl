# Staggered discretizations on the MAC layout of grid.jl: MAC2 (here) and MAC4 (mac4.jl). They share
# the state (Fields) and the methods below typed AbstractMAC; they differ in what the outer rows of
# U and V hold (ghost values for MAC2, wall values for MAC4) and in their operators.
abstract type AbstractMAC <: Discretization end

# The second-order staggered (MAC) finite-volume discretization behind the Discretization interface
# (interface.jl). Its state is Fields (U, V, P with one ghost layer, grid.jl); boundary conditions
# are imposed strongly on the wall faces and through ghost cells (boundary.jl).
struct MAC2{S<:ConvectionScheme} <: AbstractMAC
    grid::Grid
    scheme::S
    psolver::Symbol             # :fft (DCT direct solve) or :cg
end

function MAC2(N::Int; scheme::ConvectionScheme = Central(), psolver::Symbol = :fft)
    psolver in (:fft, :cg) || throw(ArgumentError("psolver must be :fft (DCT direct) or :cg (conjugate gradient)"))
    return MAC2(Grid(N), scheme, psolver)
end

struct MACWorkspace{S, H}
    solver::S                   # FFTSolver or PressureWS; project! leaves div(u*) in solver.D
    hz::H                       # Helmholtz for implicit viscosity, otherwise nothing
    Φ::Matrix{Float64}          # pressure increment, kept between steps (CG warm-starts from it)
end

function workspace(d::MAC2, pb::Problem, ts::TimeScheme)
    g = d.grid
    solver = d.psolver === :fft ? FFTSolver(g) : PressureWS(g)
    hz = uses_implicit_viscous(ts) ? Helmholtz(g) : nothing
    return MACWorkspace(solver, hz, zeros(g.N, g.N))
end

velocity(f::Fields) = (f.U, f.V)
pressure(f::Fields) = f.P

uface(g::Grid, i, j) = ((i - 1) * g.h, (j - 1.5) * g.h)      # position of U[i, j]
vface(g::Grid, i, j) = ((i - 1.5) * g.h, (j - 1) * g.h)      # position of V[i, j]

function initial_state(d::AbstractMAC, pb::Problem)
    g = d.grid
    f = Fields(g)
    if has_initial_velocity(pb)
        N = g.N
        for j in 2:N+1, i in 2:N
            f.U[i, j] = initial_velocity(pb, uface(g, i, j)...)[1]
        end
        for j in 2:N, i in 2:N+1
            f.V[i, j] = initial_velocity(pb, vface(g, i, j)...)[2]
        end
    end
    return f
end

apply_bc!(d::MAC2, st::Fields, pb::Problem, t) = apply_bc!(st.U, st.V, d.grid, lid_speed(pb, t))
convection!(C::Tuple, d::MAC2, ws, st::Fields, pb::Problem, t) = convection!(C[1], C[2], st.U, st.V, d.grid, d.scheme)
laplacian!(L::Tuple, d::MAC2, ws, st::Fields, pb::Problem, t) = laplacian!(L[1], L[2], st.U, st.V, d.grid)

function add_forcing!(F::Tuple, d::AbstractMAC, ws, pb::Problem, t)
    g = d.grid
    N = g.N
    @inbounds for j in 2:N+1, i in 2:N
        F[1][i, j] += forcing(pb, uface(g, i, j)..., t)[1]
    end
    @inbounds for j in 2:N, i in 2:N+1
        F[2][i, j] += forcing(pb, vface(g, i, j)..., t)[2]
    end
    return nothing
end

add_pressure_gradient!(d::MAC2, st::Fields, c) = add_pressure_gradient!(st.U, st.V, st.P, d.grid, c)

function project!(d::MAC2, ws::MACWorkspace, st::Fields, dt, pb::Problem, t)
    project!(st.U, st.V, ws.Φ, ws.solver, d.grid, dt, lid_speed(pb, t))
    return nothing
end

function update_pressure!(d::MAC2, ws::MACWorkspace, st::Fields, nu_cn)
    if iszero(nu_cn)
        st.P .+= ws.Φ
    else
        @. st.P += ws.Φ - 0.5 * nu_cn * ws.solver.D
    end
    return nothing
end

implicit_viscous!(d::MAC2, ws::MACWorkspace, st::Fields, c, pb::Problem, t) =
    helmholtz!(st.U, st.V, ws.hz, d.grid, c, lid_speed(pb, t))

function stable_dt(d::MAC2, pb::Problem, ts::TimeScheme)
    U, nu = velocity_scale(pb), viscosity(pb)
    return stable_dt(d.grid, Params(U / nu, U, nu), ts, d.scheme)
end

function centerlines(U, V, g::Grid)
    N, h = g.N, g.h
    m = N ÷ 2
    return (; yu   = [(j - 0.5) * h for j in 1:N],
              u_cl = U[m+1, 2:N+1],              # u along x = 0.5
              xv   = [(i - 0.5) * h for i in 1:N],
              v_cl = V[2:N+1, m+1])              # v along y = 0.5
end
centerlines(d::AbstractMAC, st::Fields) = centerlines(st.U, st.V, d.grid)

function max_divergence(d::MAC2, ws, st::Fields)
    D = zeros(d.grid.N, d.grid.N)
    divergence!(D, st.U, st.V, d.grid)
    return maximum(abs, D)
end

function velocity_error(d::AbstractMAC, st::Fields, pb::Problem, t)
    check_exact(pb)
    g = d.grid
    N = g.N
    e = 0.0
    for j in 2:N+1, i in 2:N
        e = max(e, abs(st.U[i, j] - exact_solution(pb, uface(g, i, j)..., t)[1]))
    end
    for j in 2:N, i in 2:N+1
        e = max(e, abs(st.V[i, j] - exact_solution(pb, vface(g, i, j)..., t)[2]))
    end
    return e
end

function pressure_error(d::AbstractMAC, st::Fields, pb::Problem, t)
    check_exact(pb)
    g = d.grid
    N = g.N
    pex = [exact_solution(pb, (i - 0.5) * g.h, (j - 0.5) * g.h, t)[3] for i in 1:N, j in 1:N]
    return maximum(abs, (st.P .- sum(st.P) / N^2) .- (pex .- sum(pex) / N^2))
end
