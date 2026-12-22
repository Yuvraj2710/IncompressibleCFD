# MAC2's direct pressure solver. The cell-centred Laplacian of the pressure increment is, along x and
# along y, a cell line of the solver layer (solvers.jl) that ends as the grid does (pressure_end,
# boundary.jl): Neumann on a closed side, Dirichlet (p = 0) on an open one, periodic across a
# wrapped one. Along a uniform direction its fast transforms solve lap(Φ) = div(u*)/dt exactly in
# O(Nx Ny log(Nx Ny)), along a stretched one its dense eigenvectors (solver_line); on a closed uniform
# grid this is a direct replacement for the conjugate-gradient iteration cg!, with the same operator
# (neglap! = -lap).
struct FFTSolver{F, C}
    fd::F                       # FastDiag of the pressure Laplacian
    b::Matrix{Float64}          # right-hand side div(u*)/dt
    D::Matrix{Float64}          # div(u*)
    cap::C                      # nothing, or the Capacitance of the grid's solid blocks (solids.jl)
end

function FFTSolver(g::Grid)
    (; west, east, south, north) = g.ends
    px = solver_line(g.xaxis, g.Nx, :cell, pressure_end(west), pressure_end(east))
    py = solver_line(g.yaxis, g.Ny, :cell, pressure_end(south), pressure_end(north))
    fd = FastDiag(px, py)
    return FFTSolver(fd, zeros(g.Nx, g.Ny), zeros(g.Nx, g.Ny), capacitance(fd, g, g.solids))
end

# Solve lap(Φ) = div(u*)/dt, then u = u* - dt grad(Φ). Without an open side the Laplacian is
# singular and Φ the solution without the null mode: the mean of the right-hand side, the net
# inflow through the sides (zero for walls), is dropped with it (on a stretched grid the mean
# weighted by the cells' areas). With solid blocks the solve has no flux through their sides
# (solve_pressure!, solids.jl). Mirrors the conjugate-gradient project! in pressure.jl; returns 1
# (a single direct solve).
function project!(U, V, Φ, s::FFTSolver, g::Grid, dt, bcs, t)
    divergence!(s.D, U, V, g)
    @. s.b = s.D / dt
    solve_pressure!(Φ, s.b, s.fd, s.cap)
    add_pressure_gradient!(U, V, Φ, g, -dt)
    apply_bc!(U, V, g, bcs, t)
    return 1
end
