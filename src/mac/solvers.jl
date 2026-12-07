# The solver layer: direct solvers for the separable operators of the staggered grids,
# L = A_x ⊗ I + I ⊗ A_y with A_x and A_y 1D operators along x and along y (the pressure Laplacian, the
# viscous operator of each velocity component). Each 1D operator is diagonalized once, A = S Λ S⁻¹, by
# a line solver; a 2D solve applies S_x⁻¹ ⊗ S_y⁻¹, divides by the eigenvalues λx_i + λy_j of L and
# applies S_x ⊗ S_y (fast diagonalization; Lynch, Rice & Thomas 1964). A line solver is
#   FFTLine    the three-point second difference on a uniform line, with S⁻¹ and S fast real
#              transforms (FFTW) chosen by where the unknowns sit and how the line ends: O(n log n);
#   DenseLine  any 1D operator with real eigenvalues (MAC4's wider stencils, stretched lines), with S
#              and S⁻¹ dense matrices: O(n²).

# Unknowns at cell centres (:cell) have the ends of the line half a cell beyond the first and the last;
# unknowns on faces (:face) have them on the first and the last face. An end makes the line symmetric
# about it (:neumann) or antisymmetric, zero on it (:dirichlet); :periodic, at both ends, closes the
# line on itself. With n cells of size h the eigenvalues are -(2 - 2cos θ)/h²:
#   unknowns  ends   forward / inverse   θ_k                                 null mode
#   cell      N–N    REDFT10 / REDFT01   πk/n,      k = 0…n-1                k = 0
#   cell      D–D    RODFT10 / RODFT01   π(k+1)/n,  k = 0…n-1
#   cell      N–D    REDFT11 / REDFT11   π(k+½)/n,  k = 0…n-1
#   cell      D–N    RODFT11 / RODFT11   π(k+½)/n,  k = 0…n-1
#   face      D–D    RODFT00 / RODFT00   π(k+1)/n,  k = 0…n-2 (faces 1…n-1)
#   face      D–N    RODFT01 / RODFT10   π(k+½)/n,  k = 0…n-1 (faces 1…n)
#   face      N–D    REDFT01 / REDFT10   π(k+½)/n,  k = 0…n-1 (faces 0…n-1)
#   face      N–N    REDFT00 / REDFT00   πk/n,      k = 0…n   (faces 0…n)    k = 0
#   either    P–P    R2HC / HC2R         2π min(k, n-k)/n, k = 0…n-1          k = 0
# (the coefficients of R2HC are in FFTW's halfcomplex order). FFTW's transforms are unnormalized: the
# inverse of the forward one returns its input times 2n (n for P–P).
struct FFTLine
    fwd::Int                    # FFTW r2r kind of the forward transform, S⁻¹ up to scaling
    bwd::Int                    # and of the inverse, S
    λ::Vector{Float64}          # eigenvalues of A, in the order of the transform's coefficients
    scale::Float64              # bwd ∘ fwd = scale · identity
    null::Int                   # index of the null mode (the constant), 0 if A is regular
end

const LINE_ENDS = (:neumann, :dirichlet, :periodic)

function FFTLine(n::Integer, h::Real, at::Symbol, left::Symbol, right::Symbol)
    n >= 2 || throw(ArgumentError("a line needs at least 2 cells; got $n"))
    isfinite(h) && h > 0 || throw(ArgumentError("the cell size must be positive and finite; got $h"))
    at in (:cell, :face) || throw(ArgumentError("the unknowns sit at cell centres (:cell) or on faces (:face), not at :$at"))
    left in LINE_ENDS && right in LINE_ENDS ||
        throw(ArgumentError("a line ends in :neumann, :dirichlet or :periodic; got :$left and :$right"))
    (left === :periodic) == (right === :periodic) ||
        throw(ArgumentError("a periodic line is periodic at both ends; got :$left and :$right"))
    fwd, bwd, p, q = line_transform(n, at, left, right)
    λ = [-(2 - 2cos(π * pk / q)) / Float64(h)^2 for pk in p]          # θ_k = π p_k / q
    singular = left === right && left !== :dirichlet
    return FFTLine(fwd, bwd, λ, left === :periodic ? n : 2n, singular ? 1 : 0)
end

# The transforms of the table above, with θ_k = π p_k / q for the integers p_k (one per unknown) and q.
function line_transform(n, at, left, right)
    left === :periodic && return (FFTW.R2HC, FFTW.HC2R, [2min(k, n - k) for k in 0:n-1], n)
    ends, half = (left, right), (1:2:2n-1, 2n)
    if at === :cell
        ends == (:neumann, :neumann)     && return (FFTW.REDFT10, FFTW.REDFT01, 0:n-1, n)
        ends == (:dirichlet, :dirichlet) && return (FFTW.RODFT10, FFTW.RODFT01, 1:n, n)
        ends == (:neumann, :dirichlet)   && return (FFTW.REDFT11, FFTW.REDFT11, half...)
        return (FFTW.RODFT11, FFTW.RODFT11, half...)                                  # D–N
    end
    ends == (:dirichlet, :dirichlet) && return (FFTW.RODFT00, FFTW.RODFT00, 1:n-1, n)
    ends == (:dirichlet, :neumann)   && return (FFTW.RODFT01, FFTW.RODFT10, half...)
    ends == (:neumann, :dirichlet)   && return (FFTW.REDFT01, FFTW.REDFT10, half...)
    return (FFTW.REDFT00, FFTW.REDFT00, 0:n, n)                                       # N–N
end

struct DenseLine
    S::Matrix{Float64}          # eigenvectors of A
    Si::Matrix{Float64}         # S⁻¹
    λ::Vector{Float64}          # eigenvalues of A
    null::Int                   # index of the null mode, 0 if A is regular
end

# Pass singular = true for a singular A: its null mode, the eigenvalue nearest zero, is then dropped by
# solve_poisson! instead of divided by a rounding error. MAC4's operators are not symmetric, but their
# eigenvalues are real and their eigenvector matrices have condition numbers below 2 (test_mac4.jl).
function DenseLine(A::AbstractMatrix{<:Real}; singular::Bool = false)
    E = eigen(Matrix{Float64}(A))
    isreal(E.values) || throw(ArgumentError("the 1D operator has complex eigenvalues, so it has no real diagonalization"))
    S = real(E.vectors)
    λ = real(E.values)
    return DenseLine(S, inv(S), λ, singular ? argmin(abs.(λ)) : 0)
end

scale(l::FFTLine) = l.scale
scale(::DenseLine) = 1.0

struct FastDiag{X, Y, PF, PB}
    x::X                        # line solver along dimension 1 (x)
    y::Y                        # and along dimension 2 (y)
    fwd::PF                     # FFTW plan of the forward fast transforms (nothing for two dense lines)
    bwd::PB                     # and of the inverse ones
    Λ::Matrix{Float64}          # eigenvalues of L, λx_i + λy_j
    S::Matrix{Float64}          # coefficients of the right-hand side
    T::Matrix{Float64}          # intermediate products
    norm::Float64               # 1 / (scale_x scale_y), undoing the transforms' scaling
    null::Int                   # linear index of the null mode of L, 0 if L is regular
end

function FastDiag(x, y)
    nx, ny = length(x.λ), length(y.λ)
    S = zeros(nx, ny)
    fwd, bwd = plans(x, y, S)
    null = x.null > 0 && y.null > 0 ? LinearIndices(S)[x.null, y.null] : 0
    return FastDiag(x, y, fwd, bwd, [x.λ[i] + y.λ[j] for i in 1:nx, j in 1:ny], S, zero(S),
                    1 / (scale(x) * scale(y)), null)
end

plans(x::FFTLine, y::FFTLine, A) = (FFTW.plan_r2r(A, (x.fwd, y.fwd)), FFTW.plan_r2r(A, (x.bwd, y.bwd)))
plans(x::FFTLine, ::DenseLine, A) = (FFTW.plan_r2r(A, x.fwd, 1), FFTW.plan_r2r(A, x.bwd, 1))
plans(::DenseLine, y::FFTLine, A) = (FFTW.plan_r2r(A, y.fwd, 2), FFTW.plan_r2r(A, y.bwd, 2))
plans(::DenseLine, ::DenseLine, _) = (nothing, nothing)

# fd.S = (S_x⁻¹ ⊗ S_y⁻¹) R up to the scaling. An FFTW plan applies only to arrays with the strides it was
# made for, here contiguous ones, so with a fast transform R must be contiguous (dense lines take any
# strided matrix, views included); likewise X below.
analyze!(fd::FastDiag{FFTLine, FFTLine}, R) = mul!(fd.S, fd.fwd, R)
analyze!(fd::FastDiag{FFTLine, DenseLine}, R) = mul!(fd.S, mul!(fd.T, fd.fwd, R), transpose(fd.y.Si))
analyze!(fd::FastDiag{DenseLine, FFTLine}, R) = mul!(fd.S, fd.fwd, mul!(fd.T, fd.x.Si, R))
analyze!(fd::FastDiag{DenseLine, DenseLine}, R) = mul!(fd.S, mul!(fd.T, fd.x.Si, R), transpose(fd.y.Si))

# X = (S_x ⊗ S_y) fd.S with the scaling undone; fd.S and fd.T are overwritten.
synthesize!(X, fd::FastDiag{FFTLine, FFTLine}) = (mul!(X, fd.bwd, fd.S); X .*= fd.norm)
synthesize!(X, fd::FastDiag{FFTLine, DenseLine}) = mul!(X, mul!(fd.T, fd.bwd, fd.S), transpose(fd.y.S), fd.norm, false)
synthesize!(X, fd::FastDiag{DenseLine, FFTLine}) = (mul!(X, fd.bwd, mul!(fd.T, fd.x.S, fd.S)); X .*= fd.norm)
synthesize!(X, fd::FastDiag{DenseLine, DenseLine}) = mul!(X, mul!(fd.T, fd.x.S, fd.S), transpose(fd.y.S))

# X solves L X = R (X may be R itself). If L is singular, the component of R along the null mode is
# dropped and X has none; for the fast transforms that component is the mean, so X has zero mean
# whatever the mean of R.
function solve_poisson!(X, R, fd::FastDiag)
    analyze!(fd, R)
    fd.S ./= fd.Λ
    fd.null > 0 && (fd.S[fd.null] = 0.0)
    return synthesize!(X, fd)
end

# X solves (I - c L) X = R (X may be R itself).
function solve_helmholtz!(X, R, fd::FastDiag, c)
    analyze!(fd, R)
    @. fd.S /= 1 - c * fd.Λ
    return synthesize!(X, fd)
end
