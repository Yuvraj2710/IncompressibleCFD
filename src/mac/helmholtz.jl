# Direct solver for the implicit viscous step of Crank–Nicolson-type schemes:
# (I - c L) u = r on the interior u and v faces of the MAC grid, with L the five-point
# Laplacian of laplacian! under the wall conditions of apply_bc!. Each velocity component
# separates into 1D Dirichlet problems that sine transforms diagonalise exactly, so the
# solve costs O(N^2 log N) via FFTW:
#   - normal to its own faces (x for u, y for v) the walls hold the value at grid points,
#     so the N-1 interior faces use DST-I (RODFT00), which is its own inverse;
#   - along the other direction the walls lie half a cell beyond the first unknown and act
#     through the ghost value 2 u_wall - u, so the N unknowns use DST-II (RODFT10) with
#     DST-III (RODFT01) as inverse.
# Both families have eigenvalues (2 - 2cos(pi m / N)) / h^2 of -L and a round-trip factor
# of 2N per dimension, hence the 1 / (2N)^2 normalisation.

struct Helmholtz{FU, IU, FV, IV}
    fu::FU                      # forward transform of the U interior ((N-1) x N)
    iu::IU                      # its inverse
    fv::FV                      # forward transform of the V interior (N x (N-1))
    iv::IV                      # its inverse
    Λu::Matrix{Float64}         # eigenvalues of -L for the U modes
    Λv::Matrix{Float64}         # eigenvalues of -L for the V modes
    ru::Matrix{Float64}         # U-shaped physical and spectral buffers
    su::Matrix{Float64}
    rv::Matrix{Float64}         # V-shaped physical and spectral buffers
    sv::Matrix{Float64}
    norm::Float64               # 1 / (2N)^2
end

function Helmholtz(g::Grid)
    N, h = g.N, g.h
    λ(m) = (2 - 2cos(π * m / N)) / h^2
    ru = zeros(N - 1, N); su = zeros(N - 1, N)
    rv = zeros(N, N - 1); sv = zeros(N, N - 1)
    fu = FFTW.plan_r2r(ru, (FFTW.RODFT00, FFTW.RODFT10))
    iu = FFTW.plan_r2r(su, (FFTW.RODFT00, FFTW.RODFT01))
    fv = FFTW.plan_r2r(rv, (FFTW.RODFT10, FFTW.RODFT00))
    iv = FFTW.plan_r2r(sv, (FFTW.RODFT01, FFTW.RODFT00))
    Λu = [λ(i) + λ(j) for i in 1:N-1, j in 1:N]
    Λv = [λ(i) + λ(j) for i in 1:N, j in 1:N-1]
    return Helmholtz(fu, iu, fv, iv, Λu, Λv, ru, su, rv, sv, 1 / (2N)^2)
end

# Replace the interior of U and V (which holds the right-hand side r on entry) by the
# solution of (I - c L) u = r, for walls at rest and a lid moving at ulid. Ghost cells are
# not updated: call apply_bc! afterwards.
function helmholtz!(U, V, hz::Helmholtz, g::Grid, c, ulid)
    N, h = g.N, g.h
    ru, su, rv, sv = hz.ru, hz.su, hz.rv, hz.sv
    @inbounds for j in 1:N, i in 1:N-1
        ru[i, j] = U[i+1, j+1]
    end
    lid = c * 2 * ulid / h^2              # lid ghost 2 ulid - u moved to the right-hand side
    @inbounds for i in 1:N-1
        ru[i, N] += lid
    end
    mul!(su, hz.fu, ru)
    @. su /= 1 + c * hz.Λu
    mul!(ru, hz.iu, su)
    @inbounds for j in 1:N, i in 1:N-1
        U[i+1, j+1] = ru[i, j] * hz.norm
    end
    @inbounds for j in 1:N-1, i in 1:N
        rv[i, j] = V[i+1, j+1]
    end
    mul!(sv, hz.fv, rv)
    @. sv /= 1 + c * hz.Λv
    mul!(rv, hz.iv, sv)
    @inbounds for j in 1:N-1, i in 1:N
        V[i+1, j+1] = rv[i, j] * hz.norm
    end
    return nothing
end
