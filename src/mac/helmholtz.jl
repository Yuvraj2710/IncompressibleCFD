# Direct solver for the implicit viscous step of Crank–Nicolson-type schemes: (I - c L) u = r on the
# interior u and v faces of the MAC grid, with L the five-point Laplacian of laplacian! under the wall
# conditions of apply_bc!. On each velocity component L is separable, and the solver layer
# (solvers.jl) inverts it exactly with Dirichlet lines:
#   - normal to the component's own faces (x for u, y for v) the walls hold the value on a face, so the
#     unknowns are the n-1 interior faces (face D–D);
#   - along the other direction the walls lie half a cell beyond the first unknown and act through the
#     ghost value 2 u_wall - u (cell D–D), the moving lid's 2 ulid on the right-hand side.
struct Helmholtz{FU, FV}
    u::FU                       # FastDiag of L on the U interior, (Nx-1) x Ny
    v::FV                       # and on the V interior, Nx x (Ny-1)
    ru::Matrix{Float64}         # right-hand sides and solutions
    rv::Matrix{Float64}
end

function Helmholtz(g::Grid)
    Nx, Ny, dx, dy = g.Nx, g.Ny, g.dx, g.dy
    u = FastDiag(FFTLine(Nx, dx, :face, :dirichlet, :dirichlet), FFTLine(Ny, dy, :cell, :dirichlet, :dirichlet))
    v = FastDiag(FFTLine(Nx, dx, :cell, :dirichlet, :dirichlet), FFTLine(Ny, dy, :face, :dirichlet, :dirichlet))
    return Helmholtz(u, v, zeros(Nx - 1, Ny), zeros(Nx, Ny - 1))
end

# Replace the interior of U and V (which holds the right-hand side r on entry) by the solution of
# (I - c L) u = r, for walls at rest and a lid moving at ulid. Ghost cells are not updated: call
# apply_bc! afterwards.
function helmholtz!(U, V, hz::Helmholtz, g::Grid, c, ulid)
    Nx, Ny = g.Nx, g.Ny
    ru, rv = hz.ru, hz.rv
    @inbounds for j in 1:Ny, i in 1:Nx-1
        ru[i, j] = U[i+1, j+1]
    end
    lid = c * 2 * ulid / g.dy^2           # lid ghost 2 ulid - u moved to the right-hand side
    @inbounds for i in 1:Nx-1
        ru[i, Ny] += lid
    end
    solve_helmholtz!(ru, ru, hz.u, c)
    @inbounds for j in 1:Ny, i in 1:Nx-1
        U[i+1, j+1] = ru[i, j]
    end
    @inbounds for j in 1:Ny-1, i in 1:Nx
        rv[i, j] = V[i+1, j+1]
    end
    solve_helmholtz!(rv, rv, hz.v, c)
    @inbounds for j in 1:Ny-1, i in 1:Nx
        V[i+1, j+1] = rv[i, j]
    end
    return nothing
end
