# Direct solver for the implicit viscous step of Crank–Nicolson-type schemes: (I - c L) u = r on the
# unknown u and v faces of the MAC grid, with L the five-point Laplacian of laplacian! under the
# boundary conditions of the problem. On each velocity component L is separable, and the solver layer
# (solvers.jl) inverts it exactly with one line per direction (normal_end, tangential_end, boundary.jl):
#   U  along x a face line ending as the grid does, along y a cell line ending as the south and north
#      conditions say;
#   V  along x a cell line ending as the west and east conditions say, along y a face line.
# The known values next to the unknowns (a sliding wall's velocity, an inflow) are moved to the
# right-hand side.
struct Helmholtz{FU, FV}
    u::FU                       # FastDiag of L on the U unknowns
    v::FV                       # and on the V unknowns
    ru::Matrix{Float64}         # right-hand sides and solutions
    rv::Matrix{Float64}
    u_xr::UnitRange{Int}        # the U unknowns are U[u_xr, u_yr]
    u_yr::UnitRange{Int}
    v_xr::UnitRange{Int}        # and the V unknowns V[v_xr, v_yr]
    v_yr::UnitRange{Int}
end

function Helmholtz(g::Grid, bcs)
    check_ends(g, bcs)
    Nx, Ny, dx, dy = g.Nx, g.Ny, g.dx, g.dy
    (; west, east, south, north) = g.ends
    u_x = FFTLine(Nx, dx, :face, normal_end(west), normal_end(east))
    u_y = FFTLine(Ny, dy, :cell, tangential_end(bcs.south), tangential_end(bcs.north))
    v_x = FFTLine(Nx, dx, :cell, tangential_end(bcs.west), tangential_end(bcs.east))
    v_y = FFTLine(Ny, dy, :face, normal_end(south), normal_end(north))
    u_xr, v_yr = u_unknowns(g), v_unknowns(g)
    return Helmholtz(FastDiag(u_x, u_y), FastDiag(v_x, v_y), zeros(length(u_xr), Ny), zeros(Nx, length(v_yr)),
                     u_xr, 2:Ny+1, 2:Nx+1, v_yr)
end

# Replace the unknowns of U and V (which hold the right-hand side r on entry) by the solution of
# (I - c L) u = r, the boundary values taken at t. Ghost cells are not updated: call apply_bc!
# afterwards.
function helmholtz!(U, V, hz::Helmholtz, g::Grid, c, bcs::NamedTuple, t)
    extract_and_solve_u!(U, hz, g, c, bcs, t)
    extract_and_solve_v!(V, hz, g, c, bcs, t)
    return nothing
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

# U's sources: a ghost below a south (above a north) side of tangential velocity u_b holds
# 2 u_b - u, which adds c 2 u_b / Δy² to the row of unknowns next to it; an inflow's normal velocity
# u_b on the west (east) faces adds c u_b / Δx² to the column next to them.
function add_wall_source_u!(ru, hz, g, c, bcs, t)
    nx, ny = size(ru)
    if tangential_end(bcs.south) == :dirichlet
        for ii in 1:nx
            x = (hz.u_xr[ii] - 1) * g.dx
            ru[ii, 1] += c * 2 * u_wall_velocity(bcs.south, x, t) / g.dy^2
        end
    end
    if tangential_end(bcs.north) == :dirichlet
        for ii in 1:nx
            x = (hz.u_xr[ii] - 1) * g.dx
            ru[ii, ny] += c * 2 * u_wall_velocity(bcs.north, x, t) / g.dy^2
        end
    end
    if bcs.west isa Inflow
        for jj in 1:ny
            ru[1, jj] += c * bcs.west.velocity((hz.u_yr[jj] - 1.5) * g.dy, t)[1] / g.dx^2
        end
    end
    if bcs.east isa Inflow
        for jj in 1:ny
            ru[nx, jj] += c * bcs.east.velocity((hz.u_yr[jj] - 1.5) * g.dy, t)[1] / g.dx^2
        end
    end
end

# V's sources, likewise: tangential velocities on the west and east sides, an inflow's normal one on
# the south and north sides.
function add_wall_source_v!(rv, hz, g, c, bcs, t)
    nx, ny = size(rv)
    if tangential_end(bcs.west) == :dirichlet
        for jj in 1:ny
            y = (hz.v_yr[jj] - 1) * g.dy
            rv[1, jj] += c * 2 * v_wall_velocity(bcs.west, y, t) / g.dx^2
        end
    end
    if tangential_end(bcs.east) == :dirichlet
        for jj in 1:ny
            y = (hz.v_yr[jj] - 1) * g.dy
            rv[nx, jj] += c * 2 * v_wall_velocity(bcs.east, y, t) / g.dx^2
        end
    end
    if bcs.south isa Inflow
        for ii in 1:nx
            rv[ii, 1] += c * bcs.south.velocity((hz.v_xr[ii] - 1.5) * g.dx, t)[2] / g.dy^2
        end
    end
    if bcs.north isa Inflow
        for ii in 1:nx
            rv[ii, ny] += c * bcs.north.velocity((hz.v_xr[ii] - 1.5) * g.dx, t)[2] / g.dy^2
        end
    end
end

# Tangential velocity of U on the south and north sides and of V on the west and east sides.
u_wall_velocity(bc::NoSlip, s, t) = bc.wall_velocity(s, t)
u_wall_velocity(bc::Inflow, s, t) = bc.velocity(s, t)[1]
u_wall_velocity(::BoundaryCondition, s, t) = 0.0

v_wall_velocity(bc::NoSlip, s, t) = bc.wall_velocity(s, t)
v_wall_velocity(bc::Inflow, s, t) = bc.velocity(s, t)[2]
v_wall_velocity(::BoundaryCondition, s, t) = 0.0
