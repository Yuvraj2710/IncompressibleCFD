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

# An operator that the diagonal weights ω make symmetric, ω .* A = (ω .* A)ᵀ, as the second difference
# of a stretched line is with the widths of its control volumes: A is then similar to the symmetric
# B = W^½ A W^-½, whose orthonormal eigenvectors Q give S = W^-½ Q and S⁻¹ = Qᵀ W^½. The eigenvalues
# are real by construction and cond(S) = √(max ω / min ω). A general eigendecomposition of A finds
# them real only to rounding, and picks an arbitrary basis where eigenvalues nearly coincide, as a
# periodic line's do in pairs (cond(S) up to 4 on nearly uniform periodic lines, against 1 here).
function DenseLine(A::AbstractMatrix{<:Real}, ω::AbstractVector{<:Real}; singular::Bool = false)
    r = sqrt.(ω)
    B = r .* A ./ r'
    maximum(abs, B - B') <= 1e-12 * maximum(abs, B) ||
        throw(ArgumentError("the weights do not make the 1D operator symmetric"))
    E = eigen(Symmetric((B + B') / 2))
    return DenseLine(E.vectors ./ r, E.vectors' .* r', E.values, singular ? argmin(abs.(E.values)) : 0)
end

# The line solver of an axis of n cells (grid.jl) for unknowns `at` its cells or faces, ending at
# `left` and `right` as for FFTLine: the fast transforms on a uniform axis, the dense eigenvectors
# of the same operator on a stretched one.
solver_line(a::UniformAxis, n, at, left, right) = FFTLine(n, a.h, at, left, right)
solver_line(a::StretchedAxis, n, at, left, right) =
    DenseLine(line_operator(a, n, at, left, right)...; singular = left === right && left !== :dirichlet)

# The second difference of a stretched axis, as MAC2's kernels take it, and the weights that make it
# symmetric. At cells (cells 2 … n+1 with the axis's ghost-cell numbering): row k is
# ((φ[k+1] - φ[k])/gap[k] - (φ[k] - φ[k-1])/gap[k-1]) / w[k], the ghost beyond a :neumann end
# repeating the cell inside, beyond a :dirichlet end its negative; weights w. On faces (the unknown
# faces of unknown_faces): row i is ((u[i+1] - u[i])/w[i+1] - (u[i] - u[i-1])/w[i]) / gap[i], a
# :dirichlet end's face being known (zero), the face beyond a :neumann end the mirror image of the
# one inside; weights gap, halved on the face of a :neumann end, whose control volume lies half
# inside. Across :periodic ends the line closes on itself.
function line_operator(a::StretchedAxis, n, at::Symbol, left::Symbol, right::Symbol)
    w, d = a.w, a.d
    if at === :cell
        A = zeros(n, n)
        for m in 1:n
            k = m + 1
            e, o = 1 / (d[k] * w[k]), 1 / (d[k-1] * w[k])
            A[m, m] -= e + o
            beyond!(A, m, m + 1, e, n, right, 1)
            beyond!(A, m, m - 1, o, n, left, n)
        end
        return A, w[2:n+1]
    end
    lo = left === :neumann ? 1 : 2
    hi = right === :dirichlet ? n : n + 1
    faces = lo:hi
    A = zeros(length(faces), length(faces))
    col(i) = i - lo + 1
    for (m, i) in enumerate(faces)
        e, o = 1 / (w[i+1] * d[i]), 1 / (w[i] * d[i])
        A[m, m] -= e + o
        if i + 1 <= hi
            A[m, col(i + 1)] += e
        elseif right === :neumann
            A[m, col(n)] += e                   # face n+2 is the mirror image of face n
        elseif right === :periodic
            A[m, col(2)] += e                   # face n+2 is face 2
        end
        if i - 1 >= lo
            A[m, col(i - 1)] += o
        elseif left === :neumann
            A[m, col(2)] += o                   # face 0 is the mirror image of face 2
        elseif left === :periodic
            A[m, col(n + 1)] += o               # face 1 is face n+1
        end
    end
    ω = [d[i] for i in faces]
    left === :neumann && (ω[1] /= 2)
    right === :neumann && (ω[end] /= 2)
    return A, ω
end

# Cell m's neighbour m2 of coefficient c: inside the line, or the ghost beyond its end.
function beyond!(A, m, m2, c, n, kind, wrap)
    if 1 <= m2 <= n
        A[m, m2] += c
    elseif kind === :neumann
        A[m, m] += c
    elseif kind === :dirichlet
        A[m, m] -= c
    else
        A[m, wrap] += c
    end
    return nothing
end

scale(l::FFTLine) = l.scale
scale(::DenseLine) = 1.0

struct FastDiag{X, Y, PF, PB, BP}
    x::X                        # line solver along dimension 1 (x)
    y::Y                        # and along dimension 2 (y)
    fwd::PF                     # FFTW plan of the forward fast transforms (nothing for two dense lines)
    bwd::PB                     # and of the inverse ones
    passes::BP                  # the fast transforms cut into blocks for the threads (Pass); nothing for two dense lines
    Λ::Matrix{Float64}          # eigenvalues of L, λx_i + λy_j
    S::Matrix{Float64}          # coefficients of the right-hand side
    T::Matrix{Float64}          # intermediate products
    norm::Float64               # 1 / (scale_x scale_y), undoing the transforms' scaling
    null::Int                   # linear index of the null mode of L, 0 if L is regular
end

function FastDiag(x, y)
    nx, ny = length(x.λ), length(y.λ)
    S, T = zeros(nx, ny), zeros(nx, ny)
    fwd, bwd = plans(x, y, S)
    null = x.null > 0 && y.null > 0 ? LinearIndices(S)[x.null, y.null] : 0
    return FastDiag(x, y, fwd, bwd, block_passes(x, y, S, T), [x.λ[i] + y.λ[j] for i in 1:nx, j in 1:ny], S, T,
                    1 / (scale(x) * scale(y)), null)
end

plans(x::FFTLine, y::FFTLine, A) = (FFTW.plan_r2r(A, (x.fwd, y.fwd)), FFTW.plan_r2r(A, (x.bwd, y.bwd)))
plans(x::FFTLine, ::DenseLine, A) = (FFTW.plan_r2r(A, x.fwd, 1), FFTW.plan_r2r(A, x.bwd, 1))
plans(::DenseLine, y::FFTLine, A) = (FFTW.plan_r2r(A, y.fwd, 2), FFTW.plan_r2r(A, y.bwd, 2))
plans(::DenseLine, ::DenseLine, _) = (nothing, nothing)

# On several threads (threads.jl) the fast transforms are cut into blocks, one per thread: the
# transforms along x (D = 1) of a block of consecutive columns of a matrix A, or along y (D = 2) of
# a block of rows, each block in place with a plan of its own, made for that block of A. A 2D
# transform is then two parallel loops, along x and then along y. FFTW's own threaded plans split
# some kinds and sizes into hundreds of parallel loops per transform (a thousand and more on 440 ×
# 82 cells), each a round trip to the threads, which costs more than the transform. The passes give
# the bits of the plans above whatever the blocks: FFTW's 2D plans transform along x first, and the
# arithmetic of each line does not depend on which others it is done with (test_solvers.jl).
struct Pass{D, P}
    blocks::Vector{UnitRange{Int}}
    plans::Vector{P}
end

function Pass(A, kind, ::Val{D}, m) where {D}
    n = size(A, 3 - D)                          # the columns (D = 1) or the rows (D = 2)
    m = min(m, n)
    blocks = [div((b - 1) * n, m)+1:div(b * n, m) for b in 1:m]
    plans = [FFTW.plan_r2r!(block(A, Val(D), r), kind, D) for r in blocks]
    return Pass{D, eltype(plans)}(blocks, plans)
end

block(A, ::Val{1}, r) = view(A, :, r)
block(A, ::Val{2}, r) = view(A, r, :)

# Block b of the pass p on A, the matrix its plans were made for.
@inline function transform_block!(A, p::Pass{D}, b) where {D}
    v = block(A, Val(D), p.blocks[b])
    mul!(v, p.plans[b], v)
    return nothing
end

# The passes of each fast transform, on the arrays the solves apply them to, a block per thread. They
# are made on one thread too, where the plans above do the work, so that the solver's type, and the
# workspace's, does not depend on the threads (Julia 1.10 would call a step dynamically).
block_passes(x::FFTLine, y::FFTLine, S, T, m = Threads.nthreads()) =
    (fx = Pass(S, x.fwd, Val(1), m), fy = Pass(S, y.fwd, Val(2), m), bx = Pass(S, x.bwd, Val(1), m), by = Pass(S, y.bwd, Val(2), m))
block_passes(x::FFTLine, ::DenseLine, S, T, m = Threads.nthreads()) = (fx = Pass(T, x.fwd, Val(1), m), bx = Pass(T, x.bwd, Val(1), m))
block_passes(::DenseLine, y::FFTLine, S, T, m = Threads.nthreads()) = (fy = Pass(S, y.fwd, Val(2), m), by = Pass(T, y.bwd, Val(2), m))
block_passes(::DenseLine, ::DenseLine, S, T, m = Threads.nthreads()) = nothing

in_blocks(fd::FastDiag) = threaded(length(fd.S))

# fd.S = (S_x⁻¹ ⊗ S_y⁻¹) R up to the scaling. An FFTW plan applies only to arrays with the strides it was
# made for, here contiguous ones, so with a fast transform R must be contiguous (dense lines take any
# strided matrix, views included); likewise X below. On the threads the fast transforms go block by
# block (Pass), each block copied in and transformed in place.
function analyze!(fd::FastDiag{FFTLine, FFTLine}, R)
    in_blocks(fd) || return mul!(fd.S, fd.fwd, R)
    S, (; fx, fy) = fd.S, fd.passes
    threaded_for(eachindex(fx.blocks), length(S)) do b
        c = fx.blocks[b]
        copyto!(view(S, :, c), view(R, :, c))
        transform_block!(S, fx, b)
    end
    threaded_for(eachindex(fy.blocks), length(S)) do b
        transform_block!(S, fy, b)
    end
    return S
end

function analyze!(fd::FastDiag{FFTLine, DenseLine}, R)
    if in_blocks(fd)
        T, fx = fd.T, fd.passes.fx
        threaded_for(eachindex(fx.blocks), length(T)) do b
            c = fx.blocks[b]
            copyto!(view(T, :, c), view(R, :, c))
            transform_block!(T, fx, b)
        end
    else
        mul!(fd.T, fd.fwd, R)
    end
    return mul!(fd.S, fd.T, transpose(fd.y.Si))
end

function analyze!(fd::FastDiag{DenseLine, FFTLine}, R)
    mul!(fd.T, fd.x.Si, R)
    in_blocks(fd) || return mul!(fd.S, fd.fwd, fd.T)
    S, T, fy = fd.S, fd.T, fd.passes.fy
    threaded_for(eachindex(fy.blocks), length(S)) do b
        r = fy.blocks[b]
        copyto!(view(S, r, :), view(T, r, :))
        transform_block!(S, fy, b)
    end
    return S
end

analyze!(fd::FastDiag{DenseLine, DenseLine}, R) = mul!(fd.S, mul!(fd.T, fd.x.Si, R), transpose(fd.y.Si))

# X = (S_x ⊗ S_y) fd.S with the scaling undone; fd.S and fd.T are overwritten.
function synthesize!(X, fd::FastDiag{FFTLine, FFTLine})
    in_blocks(fd) || return scale!(mul!(X, fd.bwd, fd.S), fd.norm)
    S, (; bx, by), a = fd.S, fd.passes, fd.norm
    threaded_for(eachindex(bx.blocks), length(S)) do b
        transform_block!(S, bx, b)
    end
    threaded_for(eachindex(by.blocks), length(S)) do b
        transform_block!(S, by, b)
        @inbounds for j in axes(S, 2), i in by.blocks[b]
            X[i, j] = S[i, j] * a
        end
    end
    return X
end

function synthesize!(X, fd::FastDiag{FFTLine, DenseLine})
    if in_blocks(fd)
        S, T, bx = fd.S, fd.T, fd.passes.bx
        threaded_for(eachindex(bx.blocks), length(T)) do b
            c = bx.blocks[b]
            copyto!(view(T, :, c), view(S, :, c))
            transform_block!(T, bx, b)
        end
    else
        mul!(fd.T, fd.bwd, fd.S)
    end
    return mul!(X, fd.T, transpose(fd.y.S), fd.norm, false)
end

function synthesize!(X, fd::FastDiag{DenseLine, FFTLine})
    mul!(fd.T, fd.x.S, fd.S)
    in_blocks(fd) || return scale!(mul!(X, fd.bwd, fd.T), fd.norm)
    T, by, a = fd.T, fd.passes.by, fd.norm
    threaded_for(eachindex(by.blocks), length(T)) do b
        transform_block!(T, by, b)
        @inbounds for j in axes(T, 2), i in by.blocks[b]
            X[i, j] = T[i, j] * a
        end
    end
    return X
end

synthesize!(X, fd::FastDiag{DenseLine, DenseLine}) = mul!(X, mul!(fd.T, fd.x.S, fd.S), transpose(fd.y.S))

# X solves L X = R (X may be R itself). If L is singular, the component of R along the null mode is
# dropped and X has none; for the fast transforms that component is the mean, so X has zero mean
# whatever the mean of R.
function solve_poisson!(X, R, fd::FastDiag)
    analyze!(fd, R)
    S, Λ = fd.S, fd.Λ
    threaded_entries(length(S)) do k
        @inbounds S[k] /= Λ[k]
    end
    fd.null > 0 && (fd.S[fd.null] = 0.0)
    return synthesize!(X, fd)
end

# X solves (I - c L) X = R (X may be R itself).
function solve_helmholtz!(X, R, fd::FastDiag, c)
    analyze!(fd, R)
    S, Λ = fd.S, fd.Λ
    threaded_entries(length(S)) do k
        @inbounds S[k] /= 1 - c * Λ[k]
    end
    return synthesize!(X, fd)
end

# X .*= a, on the threads in use.
function scale!(X, a)
    threaded_entries(length(X)) do k
        @inbounds X[k] *= a
    end
    return X
end

# X solves (I - a L + b L²) X = R (X may be R itself), L² being L applied twice, each time ending as
# its lines do: the implicit part of the Cahn–Hilliard equation (phase_field.jl). It is regular
# while 1 - aλ + bλ² > 0 at every eigenvalue λ ≤ 0 of L, which for b > 0 holds if a ≥ 0 or a² < 4b.
function solve_biharmonic!(X, R, fd::FastDiag, a, b)
    analyze!(fd, R)
    @. fd.S /= 1 - a * fd.Λ + b * fd.Λ^2
    return synthesize!(X, fd)
end
