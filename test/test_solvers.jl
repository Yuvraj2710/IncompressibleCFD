# The solver layer (src/mac/solvers.jl): each line solver diagonalizes its 1D operator, and the 2D solves
# invert L = A_x ⊗ I + I ⊗ A_y, I - cL and I - aL + bL² for every pair of lines, fast or dense.
using Random
const LA = IncompressibleCFD.LinearAlgebra

const LINE_CASES = ((:cell, :neumann, :neumann), (:cell, :dirichlet, :dirichlet), (:cell, :neumann, :dirichlet),
                    (:cell, :dirichlet, :neumann), (:face, :dirichlet, :dirichlet), (:face, :dirichlet, :neumann),
                    (:face, :neumann, :dirichlet), (:face, :neumann, :neumann), (:cell, :periodic, :periodic),
                    (:face, :periodic, :periodic))

# The three-point second difference on a line of n cells of size h, as a matrix on its unknowns, assembled
# from the closures: a cell line has a ghost beyond each end, u₀ = u₁ (Neumann) or -u₁ (Dirichlet); a face
# line drops a Dirichlet end face (zero) and keeps a Neumann one, with the mirror value u₋₁ = u₁.
function line_operator(n, h, at, left, right)
    if left === :periodic
        A = zeros(n, n)
        for k in 1:n
            A[k, k] -= 2; A[k, mod1(k - 1, n)] += 1; A[k, mod1(k + 1, n)] += 1
        end
        return A ./ h^2
    end
    if at === :cell
        A = LA.diagm(0 => fill(-2.0, n), 1 => ones(n - 1), -1 => ones(n - 1))
        A[1, 1] += left === :neumann ? 1 : -1
        A[n, n] += right === :neumann ? 1 : -1
        return A ./ h^2
    end
    A = LA.diagm(0 => fill(-2.0, n + 1), 1 => ones(n), -1 => ones(n))         # faces 0..n
    A[1, 2] = A[n+1, n] = 2
    keep = (left === :neumann ? 1 : 2):(right === :neumann ? n + 1 : n)
    return A[keep, keep] ./ h^2
end

singular_line(_, left, right) = left === right && left !== :dirichlet

@testset "each line solver diagonalizes its 1D operator" begin
    r2r = IncompressibleCFD.FFTW.r2r
    rng = MersenneTwister(1)
    @testset "$at $(left)–$(right)" for (at, left, right) in LINE_CASES
        einv = eop = eλ = 0.0
        sizes = nulls = true
        for n in (2, 3, 8, 17), h in (1.0, 0.3)
            l = IncompressibleCFD.FFTLine(n, h, at, left, right)
            A = line_operator(n, h, at, left, right)
            x = randn(rng, size(A, 1))
            Ax = A * x
            sizes &= length(l.λ) == length(x)
            einv = max(einv, maximum(abs, r2r(r2r(x, l.fwd), l.bwd) ./ l.scale .- x) / maximum(abs, x))         # S S⁻¹ = I
            eop = max(eop, maximum(abs, r2r(l.λ .* r2r(x, l.fwd), l.bwd) ./ l.scale .- Ax) / maximum(abs, Ax))   # S Λ S⁻¹ = A
            eλ = max(eλ, maximum(abs, sort(l.λ) .- sort(real(LA.eigvals(A)))) * h^2)
            nulls &= l.null == (singular_line(at, left, right) ? 1 : 0) && (l.null == 0 || l.λ[l.null] == 0)
        end
        @test sizes
        @test einv < 1e-14
        @test eop < 1e-13
        @test eλ < 1e-12
        @test nulls
    end
end

# L acts on X (mx × my) as A_x X + X A_yᵀ, so vec(L X) = (I ⊗ A_x + A_y ⊗ I) vec(X). If both lines are
# singular, so is L, and the solution of L X = L Y is Y without its null component, Y - v (w⋅Y)/(w⋅v)
# with v and w the right and left null vectors of L.
@testset "2D solves invert every pair of lines, fast or dense" begin
    rng = MersenneTwister(2)
    hx, hy = 0.3, 0.7
    @testset "$cx × $cy" for cx in LINE_CASES, cy in LINE_CASES
        eh = ep = eb = 0.0
        nulls = true
        for (nx, ny) in ((6, 5), (4, 8))
            Ax, Ay = line_operator(nx, hx, cx...), line_operator(ny, hy, cy...)
            mx, my = size(Ax, 1), size(Ay, 1)
            L = kron(Matrix(1.0LA.I, my, my), Ax) + kron(Ay, Matrix(1.0LA.I, mx, mx))
            v, w = LA.nullspace(L), LA.nullspace(Matrix(L'))
            Y, R = randn(rng, mx, my), randn(rng, mx, my)
            Ynull = isempty(v) ? vec(Y) : vec(Y) .- v * (LA.dot(w, vec(Y)) / LA.dot(w, v))
            c = 0.37 * min(hx, hy)^2
            a, b = -0.3 * min(hx, hy)^2, 0.04 * min(hx, hy)^4         # a < 0 with a² < 4b, as a phase field's
            fx, fy = IncompressibleCFD.FFTLine(nx, hx, cx...), IncompressibleCFD.FFTLine(ny, hy, cy...)
            dx = IncompressibleCFD.DenseLine(Ax; singular = singular_line(cx...))
            dy = IncompressibleCFD.DenseLine(Ay; singular = singular_line(cy...))
            for (x, y) in ((fx, fy), (fx, dy), (dx, fy), (dx, dy))
                fd = IncompressibleCFD.FastDiag(x, y)
                X = IncompressibleCFD.solve_helmholtz!(zeros(mx, my), R, fd, c)
                eh = max(eh, maximum(abs, vec(X) .- c .* (L * vec(X)) .- vec(R)))
                B = IncompressibleCFD.solve_biharmonic!(zeros(mx, my), R, fd, a, b)
                eb = max(eb, maximum(abs, vec(B) .- a .* (L * vec(B)) .+ b .* (L * (L * vec(B))) .- vec(R)))
                P = IncompressibleCFD.solve_poisson!(zeros(mx, my), reshape(L * vec(Y), mx, my), fd)
                ep = max(ep, maximum(abs, vec(P) .- Ynull))
                nulls &= (fd.null > 0) == !isempty(v)
            end
        end
        @test eh < 1e-12
        @test eb < 1e-12
        @test ep < 1e-11
        @test nulls
    end
end

# The time loop must not allocate (interface.jl), and the solves run in it.
@testset "the solves do not allocate" begin
    Ax, Ay = line_operator(8, 0.5, :cell, :neumann, :neumann), line_operator(6, 0.25, :face, :dirichlet, :neumann)
    fx, fy = IncompressibleCFD.FFTLine(8, 0.5, :cell, :neumann, :neumann), IncompressibleCFD.FFTLine(6, 0.25, :face, :dirichlet, :neumann)
    dx, dy = IncompressibleCFD.DenseLine(Ax; singular = true), IncompressibleCFD.DenseLine(Ay)
    R = randn(MersenneTwister(3), 8, 6)
    for (x, y) in ((fx, fy), (fx, dy), (dx, fy), (dx, dy))
        fd = IncompressibleCFD.FastDiag(x, y)
        @test allocs(IncompressibleCFD.solve_poisson!, zero(R), R, fd) == 0
        @test allocs(IncompressibleCFD.solve_helmholtz!, zero(R), R, fd, 0.1) == 0
        @test allocs(IncompressibleCFD.solve_biharmonic!, zero(R), R, fd, -0.1, 0.01) == 0
    end
end

# On several threads the fast transforms go block by block (Pass, solvers.jl): along x over blocks
# of columns, then along y over blocks of rows, each block in place with a plan of its own. Whatever
# the blocks, that gives the bits of FFTW's 2D plans, and a pass alone those of its 1D plan, for
# every kind; the passes run here one block after another, so this holds on one thread too.
@testset "fast transforms in blocks give the bits of whole ones" begin
    F = IncompressibleCFD.FFTW
    kinds = (F.REDFT10, F.REDFT01, F.RODFT10, F.RODFT01, F.REDFT11, F.RODFT11, F.RODFT00, F.REDFT00, F.R2HC, F.HC2R)
    pass!(A, p) = foreach(b -> IncompressibleCFD.transform_block!(A, p, b), eachindex(p.blocks))
    rng = MersenneTwister(4)
    same2 = same1 = true
    for (nx, ny) in ((12, 10), (41, 82)), kx in kinds, ky in kinds, m in (1, 3, 7)
        X = randn(rng, nx, ny)
        A, B, C = copy(X), copy(X), copy(X)
        pass!(A, IncompressibleCFD.Pass(A, kx, Val(1), m))
        pass!(A, IncompressibleCFD.Pass(A, ky, Val(2), m))
        same2 &= isequal(A, F.plan_r2r(X, (kx, ky)) * X)
        pass!(B, IncompressibleCFD.Pass(B, kx, Val(1), m))
        pass!(C, IncompressibleCFD.Pass(C, ky, Val(2), m))
        same1 &= isequal(B, F.plan_r2r(X, kx, 1) * X) && isequal(C, F.plan_r2r(X, ky, 2) * X)
    end
    @test same2
    @test same1
end

@testset "line solvers refuse what they cannot solve" begin
    F = IncompressibleCFD.FFTLine
    @test_throws ArgumentError F(1, 1.0, :cell, :neumann, :neumann)               # fewer than 2 cells
    @test_throws ArgumentError F(8, 0.0, :cell, :neumann, :neumann)
    @test_throws ArgumentError F(8, NaN, :cell, :neumann, :neumann)
    @test_throws ArgumentError F(8, 1.0, :corner, :neumann, :neumann)
    @test_throws ArgumentError F(8, 1.0, :cell, :robin, :neumann)
    @test_throws ArgumentError F(8, 1.0, :cell, :periodic, :neumann)              # periodic at one end only
    @test_throws ArgumentError F(8, 1.0, :face, :dirichlet, :periodic)
    @test_throws ArgumentError IncompressibleCFD.DenseLine([0.0 1.0; -1.0 0.0])   # eigenvalues ±i
end
