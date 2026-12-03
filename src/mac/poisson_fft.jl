# Fast direct pressure-Poisson solver for the uniform cell-centred grid with
# homogeneous Neumann BCs. The negative Laplacian assembled by `neglap!` is
# diagonalised by the DCT-II (cosine) basis, so neglap(Φ) = b is solved exactly
# (to round-off) in O(N^2 log N) via FFTW — a direct replacement for the
# conjugate-gradient iteration `cg!`.
#
# Eigenvalues of the cell-centred Neumann -Laplacian are λ_k = (2 - 2cos(πk/N))/h²
# for k = 0..N-1, with λ_0 = 0 (the constant null mode). FFTW's REDFT10 is the
# forward DCT-II and REDFT01 its unnormalised inverse, with REDFT01 ∘ REDFT10 = 2N
# per dimension — hence the 1/(2N)² normalisation in 2D.

struct FFTPoisson{F, I}
    fwd::F                      # DCT-II (REDFT10) along both dimensions
    inv::I                      # DCT-III (REDFT01) along both dimensions, its inverse
    denom::Matrix{Float64}      # λ_k + λ_l, with the (1,1) entry guarded against 0/0
    scratch::Matrix{Float64}    # spectral workspace
    norm::Float64               # 1 / (2N)²
end

function FFTPoisson(g::Grid)
    N, h = g.N, g.h
    scratch = zeros(N, N)
    fwd = FFTW.plan_r2r(scratch, FFTW.REDFT10)
    invp = FFTW.plan_r2r(scratch, FFTW.REDFT01)
    λ = Float64[(2 - 2cos(π * k / N)) / h^2 for k in 0:N-1]
    denom = Float64[λ[i] + λ[j] for i in 1:N, j in 1:N]
    denom[1, 1] = 1.0           # avoid 0/0; the constant mode is zeroed in solve_fft!
    return FFTPoisson(fwd, invp, denom, scratch, 1 / (2N)^2)
end

# Solve neglap(Φ) = b for the zero-mean Φ. `b` need not be mean-free: its mean is
# projected out together with the constant null mode.
function solve_fft!(Φ, b, fp::FFTPoisson)
    mul!(fp.scratch, fp.fwd, b)     # forward DCT-II
    fp.scratch ./= fp.denom         # divide by eigenvalues
    fp.scratch[1, 1] = 0.0          # drop the constant mode -> zero-mean solution
    mul!(Φ, fp.inv, fp.scratch)     # inverse DCT-III (unnormalised)
    Φ .*= fp.norm                   # normalise
    return Φ
end

# Pressure solver bundling the DCT workspace with divergence/RHS buffers, so it
# plugs into `project!` exactly like a `PressureWS` (conjugate-gradient) does.
struct FFTSolver{P}
    fp::P
    b::Matrix{Float64}
    D::Matrix{Float64}
end

FFTSolver(g::Grid) = FFTSolver(FFTPoisson(g), zeros(g.N, g.N), zeros(g.N, g.N))

# Solve lap(Φ) = div(u*)/dt directly, then u = u* - dt*grad(Φ). Mirrors the
# conjugate-gradient `project!` in pressure.jl; returns 1 (a single direct solve).
function project!(U, V, Φ, s::FFTSolver, g::Grid, dt, ulid)
    divergence!(s.D, U, V, g)
    @. s.b = -s.D / dt
    solve_fft!(Φ, s.b, s.fp)
    add_pressure_gradient!(U, V, Φ, g, -dt)
    apply_bc!(U, V, g, ulid)
    return 1
end
