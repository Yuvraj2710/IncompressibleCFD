# Direct solver for the implicit viscous step of Crank–Nicolson-type schemes:
# (I - c L) u = r on the interior u and v faces of the MAC grid, with L the five-point
# Laplacian of laplacian! under the wall conditions of apply_bc!. Each velocity component
# separates into 1D Dirichlet problems that sine transforms diagonalise exactly, so the
# solve costs O(Nx Ny log(Nx Ny)) via FFTW:
#   - normal to its own faces (x for u, y for v) the walls hold the value at grid points,
#     so the n-1 interior faces use DST-I (RODFT00), which is its own inverse;
#   - along the other direction the walls lie half a cell beyond the first unknown and act
#     through the ghost value 2 u_wall - u, so the n unknowns use DST-II (RODFT10) with
#     DST-III (RODFT01) as inverse.
# Along a direction with n cells of size Δ, both families have the eigenvalues
# (2 - 2cos(π m / n)) / Δ² of -L and a round-trip factor of 2n, hence the 1 / (4 Nx Ny)
# normalisation.

struct Helmholtz{FU, IU, FV, IV}
    fu::FU                      # forward transform of the U interior ((Nx-1) x Ny)
    iu::IU                      # its inverse
    fv::FV                      # forward transform of the V interior (Nx x (Ny-1))
    iv::IV                      # its inverse
    Λu::Matrix{Float64}         # eigenvalues of -L for the U modes
    Λv::Matrix{Float64}         # eigenvalues of -L for the V modes
    ru::Matrix{Float64}         # U-shaped physical and spectral buffers
    su::Matrix{Float64}
    rv::Matrix{Float64}         # V-shaped physical and spectral buffers
    sv::Matrix{Float64}
    norm::Float64               # 1 / (4 Nx Ny)
end

function Helmholtz(g::Grid)
    Nx, Ny = g.Nx, g.Ny
    λ(m) = (2 - 2cos(π * m / Nx)) / g.dx^2      # along x
    μ(m) = (2 - 2cos(π * m / Ny)) / g.dy^2      # along y
    ru = zeros(Nx - 1, Ny); su = zeros(Nx - 1, Ny)
    rv = zeros(Nx, Ny - 1); sv = zeros(Nx, Ny - 1)
    fu = FFTW.plan_r2r(ru, (FFTW.RODFT00, FFTW.RODFT10))
    iu = FFTW.plan_r2r(su, (FFTW.RODFT00, FFTW.RODFT01))
    fv = FFTW.plan_r2r(rv, (FFTW.RODFT10, FFTW.RODFT00))
    iv = FFTW.plan_r2r(sv, (FFTW.RODFT01, FFTW.RODFT00))
    Λu = [λ(i) + μ(j) for i in 1:Nx-1, j in 1:Ny]
    Λv = [λ(i) + μ(j) for i in 1:Nx, j in 1:Ny-1]
    return Helmholtz(fu, iu, fv, iv, Λu, Λv, ru, su, rv, sv, 1 / (4 * Nx * Ny))
end

# Replace the interior of U and V (which holds the right-hand side r on entry) by the
# solution of (I - c L) u = r, for walls at rest and a lid moving at ulid. Ghost cells are
# not updated: call apply_bc! afterwards.
function helmholtz!(U, V, hz::Helmholtz, g::Grid, c, ulid)
    Nx, Ny = g.Nx, g.Ny
    ru, su, rv, sv = hz.ru, hz.su, hz.rv, hz.sv
    @inbounds for j in 1:Ny, i in 1:Nx-1
        ru[i, j] = U[i+1, j+1]
    end
    lid = c * 2 * ulid / g.dy^2           # lid ghost 2 ulid - u moved to the right-hand side
    @inbounds for i in 1:Nx-1
        ru[i, Ny] += lid
    end
    mul!(su, hz.fu, ru)
    @. su /= 1 + c * hz.Λu
    mul!(ru, hz.iu, su)
    @inbounds for j in 1:Ny, i in 1:Nx-1
        U[i+1, j+1] = ru[i, j] * hz.norm
    end
    @inbounds for j in 1:Ny-1, i in 1:Nx
        rv[i, j] = V[i+1, j+1]
    end
    mul!(sv, hz.fv, rv)
    @. sv /= 1 + c * hz.Λv
    mul!(rv, hz.iv, sv)
    @inbounds for j in 1:Ny-1, i in 1:Nx
        V[i+1, j+1] = rv[i, j] * hz.norm
    end
    return nothing
end
