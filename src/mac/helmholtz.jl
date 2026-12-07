# Direct solver for the implicit viscous step of Crank–Nicolson-type schemes: (I - c L) u = r on the
# interior u and v faces of the MAC grid, with L the five-point Laplacian of laplacian! under the
# boundary conditions of the problem. On each velocity component L is separable, and the solver layer
# (solvers.jl) inverts it exactly:
#   - U: x-direction (normal) uses faces with the ends from west/east BCs;
#        y-direction (tangential) uses cells with the ends from south/north BCs.
#   - V: x-direction (tangential) uses cells with the ends from west/east BCs;
#        y-direction (normal) uses faces with the ends from south/north BCs.
# Nonzero Dirichlet values (a moving wall, an inflow profile) are added to the right-hand side
# before the solve and subtracted from the result.
struct Helmholtz{FU, FV}
    u::FU                       # FastDiag of L on the U unknowns
    v::FV                       # and on the V unknowns
    ru::Matrix{Float64}         # right-hand sides and solutions
    rv::Matrix{Float64}
    u_xr::UnitRange{Int}        # U row range in the full U array
    u_yr::UnitRange{Int}        # U column range
    v_xr::UnitRange{Int}        # V row range
    v_yr::UnitRange{Int}        # V column range
end

function face_range(n, left, right)
    start = left == :dirichlet ? 2 : 1
    stop = right == :dirichlet ? n : n + 1
    left == :periodic && return 1:n
    return start:stop
end

Helmholtz(g::Grid) = Helmholtz(g, _NOSLIP_BCS)

function Helmholtz(g::Grid, bcs)
    Nx, Ny, dx, dy = g.Nx, g.Ny, g.dx, g.dy
    ux_left, ux_right = normal_end(bcs.west), normal_end(bcs.east)
    uy_left, uy_right = tangential_end(bcs.south), tangential_end(bcs.north)
    vx_left, vx_right = tangential_end(bcs.west), tangential_end(bcs.east)
    vy_left, vy_right = normal_end(bcs.south), normal_end(bcs.north)
    u_x = FFTLine(Nx, dx, :face, ux_left, ux_right)
    u_y = FFTLine(Ny, dy, :cell, uy_left, uy_right)
    v_x = FFTLine(Nx, dx, :cell, vx_left, vx_right)
    v_y = FFTLine(Ny, dy, :face, vy_left, vy_right)
    u_xr = face_range(Nx, ux_left, ux_right)
    u_yr = 2:Ny+1
    v_xr = 2:Nx+1
    v_yr = face_range(Ny, vy_left, vy_right)
    nu_x, nu_y = length(u_x.λ), length(u_y.λ)
    nv_x, nv_y = length(v_x.λ), length(v_y.λ)
    return Helmholtz(FastDiag(u_x, u_y), FastDiag(v_x, v_y), zeros(nu_x, nu_y), zeros(nv_x, nv_y),
                     u_xr, u_yr, v_xr, v_yr)
end

# Replace the unknowns of U and V (which hold the right-hand side r on entry) by the solution of
# (I - c L) u = r. Ghost cells are not updated: call apply_bc! afterwards.
# Nonzero Dirichlet boundary values (from NoSlip with a moving wall, Inflow) are moved to the
# right-hand side. For cell unknowns, the ghost holds 2*u_wall - u_interior, so the Laplacian stencil
# picks up 2*u_wall/h^2 from the ghost. For face unknowns, the wall face is prescribed.
function helmholtz!(U, V, hz::Helmholtz, g::Grid, c, bcs::NamedTuple, t)
    extract_and_solve_u!(U, hz, g, c, bcs, t)
    extract_and_solve_v!(V, hz, g, c, bcs, t)
    return nothing
end

function helmholtz!(U, V, hz::Helmholtz, g::Grid, c, ulid::Real)
    bcs = (south = NoSlip(), east = NoSlip(), north = NoSlip(ulid), west = NoSlip())
    helmholtz!(U, V, hz, g, c, bcs, 0.0)
end

function extract_and_solve_u!(U, hz, g, c, bcs, t)
    ru, u_xr, u_yr = hz.ru, hz.u_xr, hz.u_yr
    @inbounds for (jj, j) in enumerate(u_yr), (ii, i) in enumerate(u_xr)
        ru[ii, jj] = U[i, j]
    end
    add_wall_source_u!(ru, hz, g, c, bcs, t)
    solve_helmholtz!(ru, ru, hz.u, c)
    @inbounds for (jj, j) in enumerate(u_yr), (ii, i) in enumerate(u_xr)
        U[i, j] = ru[ii, jj]
    end
end

function extract_and_solve_v!(V, hz, g, c, bcs, t)
    rv, v_xr, v_yr = hz.rv, hz.v_xr, hz.v_yr
    @inbounds for (jj, j) in enumerate(v_yr), (ii, i) in enumerate(v_xr)
        rv[ii, jj] = V[i, j]
    end
    add_wall_source_v!(rv, hz, g, c, bcs, t)
    solve_helmholtz!(rv, rv, hz.v, c)
    @inbounds for (jj, j) in enumerate(v_yr), (ii, i) in enumerate(v_xr)
        V[i, j] = rv[ii, jj]
    end
end

# Source terms for U's Helmholtz solve from Dirichlet tangential BCs (south and north walls).
# The ghost cell for a no-slip wall with tangential velocity u_wall gives a Laplacian contribution
# of 2*u_wall/h^2 at the adjacent row of unknowns.
function add_wall_source_u!(ru, hz, g, c, bcs, t)
    nu_x = size(ru, 1)
    if tangential_end(bcs.south) == :dirichlet
        for ii in 1:nu_x
            x = (hz.u_xr[ii] - 1) * g.dx
            ru[ii, 1] += c * 2 * u_wall_velocity(bcs.south, x, t) / g.dy^2
        end
    end
    nu_y = size(ru, 2)
    if tangential_end(bcs.north) == :dirichlet
        for ii in 1:nu_x
            x = (hz.u_xr[ii] - 1) * g.dx
            ru[ii, nu_y] += c * 2 * u_wall_velocity(bcs.north, x, t) / g.dy^2
        end
    end
end

# Source terms for V's Helmholtz solve from Dirichlet tangential BCs (west and east walls).
function add_wall_source_v!(rv, hz, g, c, bcs, t)
    nv_y = size(rv, 2)
    if tangential_end(bcs.west) == :dirichlet
        for jj in 1:nv_y
            y = (hz.v_yr[jj] - 1) * g.dy
            rv[1, jj] += c * 2 * v_wall_velocity(bcs.west, y, t) / g.dx^2
        end
    end
    nv_x = size(rv, 1)
    if tangential_end(bcs.east) == :dirichlet
        for jj in 1:nv_y
            y = (hz.v_yr[jj] - 1) * g.dy
            rv[nv_x, jj] += c * 2 * v_wall_velocity(bcs.east, y, t) / g.dx^2
        end
    end
end

# Tangential wall velocity of U (south/north walls) and V (west/east walls).
u_wall_velocity(bc::NoSlip, s, t) = bc.wall_velocity(s, t)
u_wall_velocity(bc::Inflow, s, t) = bc.velocity(s, t)[1]
u_wall_velocity(::BoundaryCondition, s, t) = 0.0

v_wall_velocity(bc::NoSlip, s, t) = bc.wall_velocity(s, t)
v_wall_velocity(bc::Inflow, s, t) = bc.velocity(s, t)[2]
v_wall_velocity(::BoundaryCondition, s, t) = 0.0
