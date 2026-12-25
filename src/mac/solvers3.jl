# The solver layer in 3D: L = A_x ⊗ I ⊗ I + I ⊗ A_y ⊗ I + I ⊗ I ⊗ A_z, each 1D operator a line solver of
# solvers.jl (FFTLine on a uniform direction, DenseLine on a stretched one), inverted by fast
# diagonalization as in 2D. The fast directions are transformed together by one FFTW plan, in place;
# each dense direction by a matrix product along its dimension.
struct FastDiag3{X, Y, Z, PF, PB}
    x::X                        # line solvers along dimensions 1, 2 and 3
    y::Y
    z::Z
    fwd::PF                     # FFTW plan of the forward fast transforms, in place on S (nothing without any)
    bwd::PB                     # and of the inverse ones
    Λ::Array{Float64, 3}        # eigenvalues of L, λx_i + λy_j + λz_k
    S::Array{Float64, 3}        # coefficients of the right-hand side
    T::Array{Float64, 3}        # intermediate products
    S1::Matrix{Float64}         # S and T seen as nx x (ny nz) and (nx ny) x nz matrices (shared memory)
    T1::Matrix{Float64}
    S3::Matrix{Float64}
    T3::Matrix{Float64}
    norm::Float64               # 1 / (scale_x scale_y scale_z)
    null::Int                   # linear index of the null mode of L, 0 if L is regular
end

function FastDiag3(x, y, z)
    nx, ny, nz = length(x.λ), length(y.λ), length(z.λ)
    S, T = zeros(nx, ny, nz), zeros(nx, ny, nz)
    fwd, bwd = fft_plans(S, (fast_line(x, 1)..., fast_line(y, 2)..., fast_line(z, 3)...))
    null = x.null > 0 && y.null > 0 && z.null > 0 ? LinearIndices(S)[x.null, y.null, z.null] : 0
    return FastDiag3(x, y, z, fwd, bwd, [x.λ[i] + y.λ[j] + z.λ[k] for i in 1:nx, j in 1:ny, k in 1:nz], S, T,
                     reshape(S, nx, ny * nz), reshape(T, nx, ny * nz), reshape(S, nx * ny, nz), reshape(T, nx * ny, nz),
                     1 / (scale(x) * scale(y) * scale(z)), null)
end

# The fast lines, each with its dimension, gathered by dispatch so that the tuple's length, and so the
# plans' types, follow from the lines' types (Julia 1.10 cannot infer them from a filtered tuple);
# and the in-place FFTW plans that transform those dimensions of S together, forward and back.
fast_line(l::FFTLine, d) = ((l, d),)
fast_line(::DenseLine, d) = ()
fft_plans(S, ::Tuple{}) = (nothing, nothing)
function fft_plans(S, fast)
    dims = map(last, fast)
    return FFTW.plan_r2r!(S, map(f -> first(f).fwd, fast), dims), FFTW.plan_r2r!(S, map(f -> first(f).bwd, fast), dims)
end

fast!(::Nothing, S) = nothing
fast!(p, S) = (p * S; nothing)

# S ← M applied along dimension 1, 2 or 3 of S, for a dense line (a fast one is transformed by the plan).
along1!(fd, ::FFTLine, M) = nothing
along2!(fd, ::FFTLine, M) = nothing
along3!(fd, ::FFTLine, M) = nothing
along1!(fd, ::DenseLine, M) = (mul!(fd.T1, M, fd.S1); copyto!(fd.S, fd.T); nothing)
function along2!(fd, ::DenseLine, M)
    for k in axes(fd.S, 3)
        mul!(view(fd.T, :, :, k), view(fd.S, :, :, k), transpose(M))
    end
    copyto!(fd.S, fd.T)
    return nothing
end
along3!(fd, ::DenseLine, M) = (mul!(fd.T3, fd.S3, transpose(M)); copyto!(fd.S, fd.T); nothing)

# fd.S = (S_x⁻¹ ⊗ S_y⁻¹ ⊗ S_z⁻¹) R up to the scaling, and X = (S_x ⊗ S_y ⊗ S_z) fd.S with it undone.
function analyze!(fd::FastDiag3, R)
    copyto!(fd.S, R)
    fast!(fd.fwd, fd.S)
    along1!(fd, fd.x, transform_inverse(fd.x))
    along2!(fd, fd.y, transform_inverse(fd.y))
    along3!(fd, fd.z, transform_inverse(fd.z))
    return nothing
end
function synthesize!(X, fd::FastDiag3)
    along1!(fd, fd.x, transform(fd.x))
    along2!(fd, fd.y, transform(fd.y))
    along3!(fd, fd.z, transform(fd.z))
    fast!(fd.bwd, fd.S)
    X .= fd.S .* fd.norm
    return X
end
transform(l::DenseLine) = l.S
transform_inverse(l::DenseLine) = l.Si
transform(::FFTLine) = nothing
transform_inverse(::FFTLine) = nothing

# X solves L X = R, without the null mode if L is singular (X may be R itself).
function solve_poisson!(X, R, fd::FastDiag3)
    analyze!(fd, R)
    fd.S ./= fd.Λ
    fd.null > 0 && (fd.S[fd.null] = 0.0)
    return synthesize!(X, fd)
end

# X solves (I - c L) X = R (X may be R itself).
function solve_helmholtz!(X, R, fd::FastDiag3, c)
    analyze!(fd, R)
    @. fd.S /= 1 - c * fd.Λ
    return synthesize!(X, fd)
end

# MAC2's pressure solver in 3D: the cell-centred Laplacian of the increment, each direction a cell
# line ending as the grid does (Neumann at a wall, periodic across wrapped sides; pressure_end).
struct FFTSolver3{F}
    fd::F                       # FastDiag3 of the pressure Laplacian
    b::Array{Float64, 3}        # right-hand side div(u*)/dt
    D::Array{Float64, 3}        # div(u*)
end

function FFTSolver3(g::Grid3)
    (; west, east, south, north, back, front) = g.ends
    fd = FastDiag3(solver_line(g.xaxis, g.Nx, :cell, pressure_end(west), pressure_end(east)),
                   solver_line(g.yaxis, g.Ny, :cell, pressure_end(south), pressure_end(north)),
                   solver_line(g.zaxis, g.Nz, :cell, pressure_end(back), pressure_end(front)))
    return FFTSolver3(fd, zeros(g.Nx, g.Ny, g.Nz), zeros(g.Nx, g.Ny, g.Nz))
end

# Solve ∇²Φ = div(u*)/dt, then u = u* - dt ∇Φ, as in 2D (poisson_fft.jl): with walls or periodic
# sides all round the Laplacian is singular, and Φ has no null mode, the net inflow being dropped.
function project!(U, V, W, Φ, s::FFTSolver3, g::Grid3, dt, bcs, t)
    divergence!(s.D, U, V, W, g)
    @. s.b = s.D / dt
    solve_poisson!(Φ, s.b, s.fd)
    add_pressure_gradient!(U, V, W, Φ, g, -dt)
    apply_bc!(U, V, W, g, bcs, t)
    return 1
end

# The implicit viscous step in 3D, (I - c L) u = r on the unknown faces of each component, as in 2D
# (helmholtz.jl): along its own direction a face line ending as the grid does, along the others a
# cell line ending as the sides' conditions say; a moving wall's velocity, which its ghosts carry,
# moves to the right-hand side.
struct Helmholtz3{FU, FV, FW}
    u::FU
    v::FV
    w::FW
    ru::Array{Float64, 3}       # right-hand sides and solutions
    rv::Array{Float64, 3}
    rw::Array{Float64, 3}
    ur::NTuple{3, UnitRange{Int}}       # the U unknowns are U[ur...]
    vr::NTuple{3, UnitRange{Int}}
    wr::NTuple{3, UnitRange{Int}}
end

function Helmholtz3(g::Grid3, bcs)
    check_ends(g, bcs)
    Nx, Ny, Nz, ax, ay, az = g.Nx, g.Ny, g.Nz, g.xaxis, g.yaxis, g.zaxis
    (; west, east, south, north, back, front) = g.ends
    tx = solver_line(ax, Nx, :cell, tangential_end(bcs.west), tangential_end(bcs.east))
    ty = solver_line(ay, Ny, :cell, tangential_end(bcs.south), tangential_end(bcs.north))
    tz = solver_line(az, Nz, :cell, tangential_end(bcs.back), tangential_end(bcs.front))
    u = FastDiag3(solver_line(ax, Nx, :face, normal_end(west), normal_end(east)), ty, tz)
    v = FastDiag3(tx, solver_line(ay, Ny, :face, normal_end(south), normal_end(north)), tz)
    w = FastDiag3(tx, ty, solver_line(az, Nz, :face, normal_end(back), normal_end(front)))
    ur, vr, wr = (u_unknowns(g), 2:Ny+1, 2:Nz+1), (2:Nx+1, v_unknowns(g), 2:Nz+1), (2:Nx+1, 2:Ny+1, w_unknowns(g))
    return Helmholtz3(u, v, w, zeros(length.(ur)), zeros(length.(vr)), zeros(length.(wr)), ur, vr, wr)
end

# Replace the unknowns of U, V and W (holding the right-hand side on entry) by the solution of
# (I - c L) u = r, the walls' velocities taken at t; call apply_bc! afterwards for the ghosts.
function helmholtz!(U, V, W, hz::Helmholtz3, g::Grid3, c, bcs::NamedTuple, t)
    solve_component!(U, hz.ru, hz.u, hz.ur, c, g, bcs, t, Val(1))
    solve_component!(V, hz.rv, hz.v, hz.vr, c, g, bcs, t, Val(2))
    solve_component!(W, hz.rw, hz.w, hz.wr, c, g, bcs, t, Val(3))
    return nothing
end

function solve_component!(A, r, fd, (xr, yr, zr), c, g, bcs, t, comp)
    @inbounds for (kk, k) in enumerate(zr), (jj, j) in enumerate(yr), (ii, i) in enumerate(xr)
        r[ii, jj, kk] = A[i, j, k]
    end
    wall_sources!(r, (xr, yr, zr), c, g, bcs, t, comp)
    solve_helmholtz!(r, r, fd, c)
    @inbounds for (kk, k) in enumerate(zr), (jj, j) in enumerate(yr), (ii, i) in enumerate(xr)
        A[i, j, k] = r[ii, jj, kk]
    end
    return nothing
end

# A no-slip wall moving along a component's direction sets that component's ghost beyond it to
# 2 u_wall - u, whose 2 u_wall adds c 2 u_wall / (w gap) to the unknowns next to it, w being their
# cells' width and gap the distance to the ghost's centre. Component m of the velocity lies along
# the side's first or second direction: u along x is the first on the y and z sides, v the first
# on the x sides and the second on the z sides, w the second on the x and y sides.
function wall_sources!(r, ranges, c, g::Grid3, bcs, t, ::Val{m}) where {m}
    (xr, yr, zr) = ranges
    ax, ay, az = g.xaxis, g.yaxis, g.zaxis
    if m != 1                                   # V and W: the x sides, whose directions are y and z
        x_source!(r, 1, bcs.west, c / (width(ax, 2) * gap(ax, 1)), yr, zr, g, t, m - 1)
        x_source!(r, size(r, 1), bcs.east, c / (width(ax, g.Nx + 1) * gap(ax, g.Nx + 1)), yr, zr, g, t, m - 1)
    end
    if m != 2                                   # U and W: the y sides, directions x and z
        y_source!(r, 1, bcs.south, c / (width(ay, 2) * gap(ay, 1)), xr, zr, g, t, m == 1 ? 1 : 2)
        y_source!(r, size(r, 2), bcs.north, c / (width(ay, g.Ny + 1) * gap(ay, g.Ny + 1)), xr, zr, g, t, m == 1 ? 1 : 2)
    end
    if m != 3                                   # U and V: the z sides, directions x and y
        z_source!(r, 1, bcs.back, c / (width(az, 2) * gap(az, 1)), xr, yr, g, t, m)
        z_source!(r, size(r, 3), bcs.front, c / (width(az, g.Nz + 1) * gap(az, g.Nz + 1)), xr, yr, g, t, m)
    end
    return nothing
end

# The position of a component's unknown along a direction: on a face along its own, at a cell along
# the others.
@inline at(a, i, onface) = onface ? face_at(a, i) : cell_at(a, i)

x_source!(r, ii, bc, f, yr, zr, g, t, c) = nothing
function x_source!(r, ii, bc::NoSlip, f, yr, zr, g, t, c)
    @inbounds for (kk, k) in enumerate(zr), (jj, j) in enumerate(yr)
        r[ii, jj, kk] += f * 2 * bc.wall_velocity(at(g.yaxis, j, c == 1), at(g.zaxis, k, c == 2), t)[c]
    end
    return nothing
end
y_source!(r, jj, bc, f, xr, zr, g, t, c) = nothing
function y_source!(r, jj, bc::NoSlip, f, xr, zr, g, t, c)
    @inbounds for (kk, k) in enumerate(zr), (ii, i) in enumerate(xr)
        r[ii, jj, kk] += f * 2 * bc.wall_velocity(at(g.xaxis, i, c == 1), at(g.zaxis, k, c == 2), t)[c]
    end
    return nothing
end
z_source!(r, kk, bc, f, xr, yr, g, t, c) = nothing
function z_source!(r, kk, bc::NoSlip, f, xr, yr, g, t, c)
    @inbounds for (jj, j) in enumerate(yr), (ii, i) in enumerate(xr)
        r[ii, jj, kk] += f * 2 * bc.wall_velocity(at(g.xaxis, i, c == 1), at(g.yaxis, j, c == 2), t)[c]
    end
    return nothing
end
