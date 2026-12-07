# MAC2's direct pressure solver. The cell-centred pressure Laplacian under the boundary conditions
# of the problem is, along x and along y, a cell line of the solver layer (solvers.jl) whose ends
# are determined by the BC on each side (Neumann for walls and inflow, Dirichlet for outflow,
# periodic for periodic). The fast transforms solve lap(Φ) = div(u*)/dt exactly in
# O(Nx Ny log(Nx Ny)), a direct replacement for the conjugate-gradient iteration cg!.
struct FFTSolver{F}
    fd::F                       # FastDiag of the pressure Laplacian
    b::Matrix{Float64}          # right-hand side div(u*)/dt
    D::Matrix{Float64}          # div(u*)
end

const _NOSLIP_BCS = (south = NoSlip(), east = NoSlip(), north = NoSlip(), west = NoSlip())
FFTSolver(g::Grid) = FFTSolver(g, _NOSLIP_BCS)

function FFTSolver(g::Grid, bcs)
    px = FFTLine(g.Nx, g.dx, :cell, pressure_end(bcs.west), pressure_end(bcs.east))
    py = FFTLine(g.Ny, g.dy, :cell, pressure_end(bcs.south), pressure_end(bcs.north))
    fd = FastDiag(px, py)
    return FFTSolver(fd, zeros(g.Nx, g.Ny), zeros(g.Nx, g.Ny))
end

# Solve lap(Φ) = div(u*)/dt for the zero-mean Φ (the mean of the right-hand side, rounding error, is
# dropped with the null mode), then u = u* - dt*grad(Φ). Mirrors the conjugate-gradient project! in
# pressure.jl; returns 1 (a single direct solve).
function project!(U, V, Φ, s::FFTSolver, g::Grid, dt, bcs, t)
    divergence!(s.D, U, V, g)
    @. s.b = s.D / dt
    solve_poisson!(Φ, s.b, s.fd)
    add_pressure_gradient!(U, V, Φ, g, -dt)
    apply_bc!(U, V, g, bcs, t)
    return 1
end
