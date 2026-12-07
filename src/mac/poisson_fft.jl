# MAC2's direct pressure solver. The cell-centred Laplacian under the homogeneous Neumann condition of
# the pressure increment is, along x and along y, the Neumann–Neumann cell line of the solver layer
# (solvers.jl), whose cosine transforms solve lap(Φ) = div(u*)/dt exactly in O(Nx Ny log(Nx Ny)): a
# direct replacement for the conjugate-gradient iteration cg!, with the same operator (neglap! = -lap).
struct FFTSolver{F}
    fd::F                       # FastDiag of the pressure Laplacian
    b::Matrix{Float64}          # right-hand side div(u*)/dt
    D::Matrix{Float64}          # div(u*)
end

function FFTSolver(g::Grid)
    fd = FastDiag(FFTLine(g.Nx, g.dx, :cell, :neumann, :neumann), FFTLine(g.Ny, g.dy, :cell, :neumann, :neumann))
    return FFTSolver(fd, zeros(g.Nx, g.Ny), zeros(g.Nx, g.Ny))
end

# Solve lap(Φ) = div(u*)/dt for the zero-mean Φ (the mean of the right-hand side, rounding error, is
# dropped with the null mode), then u = u* - dt grad(Φ). Mirrors the conjugate-gradient project! in
# pressure.jl; returns 1 (a single direct solve).
function project!(U, V, Φ, s::FFTSolver, g::Grid, dt, ulid)
    divergence!(s.D, U, V, g)
    @. s.b = s.D / dt
    solve_poisson!(Φ, s.b, s.fd)
    add_pressure_gradient!(U, V, Φ, g, -dt)
    apply_bc!(U, V, g, ulid)
    return 1
end
