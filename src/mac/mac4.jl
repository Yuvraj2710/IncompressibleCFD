# The fourth-order staggered discretization: the MAC layout of MAC2 with fourth-order finite
# differences (the staggered stencils of Morinishi et al. 1998) and one-sided closures at the walls.
# Convection is in divergence form, which conserves momentum but not kinetic energy (Morinishi's
# skew-symmetric forms would); with it the cavity runs stably at Re = 1000 from N = 32 on.
#
# State: Fields as for MAC2, but the outer rows of U and V hold the WALL values (no ghosts):
#   U[i, 1] and U[i, N+2] are u on the walls y = 0 and y = 1 (the lid), and V[1, j], V[N+2, j] are
#   v on x = 0 and x = 1; U[1, :], U[N+1, :], V[:, 1], V[:, N+1] are the wall faces (zero).
# So each line of unknowns, together with its wall values, is a 1D grid that is uniform in the
# interior and ends on the walls: faces 0, h, ..., 1 across the faces, and 0, h/2, 3h/2, ..., 1
# along them. Every operator is a 1D stencil applied along x or y (stencils.jl):
#   interior   d/dx between faces and cells (1, -27, 27, -1)/24h, interpolation (-1, 9, 9, -1)/16,
#              d²/dx² (-1, 16, -30, 16, -1)/12h²: fourth order;
#   walls      where a centred stencil would leave the domain, the polynomial through the nearest
#              nodes, wall values included (Fornberg weights): 4 nodes for the interpolations
#              (fourth order) and first derivatives (third order), 5 nodes for d²/dx² (third order)
#              and for the divergence (fourth order). No pressure boundary condition is imposed:
#              the pressure gradient next to a wall is one-sided.
# A closure error of order h³ in a layer of cells at the wall costs nothing globally for the
# momentum operators (Gustafsson 1975; Svärd & Nordström 2006), but in the divergence it would:
# the normal velocity has to absorb it in that layer, and the viscous stress of the resulting kink
# shifts the pressure by O(ν h³). Hence the fourth-order divergence closure; with it the velocity
# and the pressure are both fourth order (test/test_mac4.jl, studies/mms.jl).
#
# The pressure operator D G is then not symmetric (the one-sided closures are not each other's
# transposes), so neither CG nor the cosine transform applies. But it is separable, a sum of the same
# 1D operator along x and along y, and so is the viscous operator of RK3CN: both are inverted exactly
# by fast diagonalization with the eigenvectors of the 1D operators (see "Linear solves" below).
# Along each line D has more cells than interior faces, hence a left null vector w, to which every
# D u* is orthogonal: D G φ = D u* is always solvable, and the projected velocity is discretely
# divergence-free.
struct MAC4{O} <: AbstractMAC
    grid::Grid
    ops::O
end

function MAC4(N::Int)
    N >= 8 || throw(ArgumentError("MAC4 needs N >= 8 cells per side"))
    return MAC4(Grid(N), mac4_ops())
end

# MAC4 covers the unit square only (the default of supports_domain), with N x N cells: Nx = Ny = N
# and Δx = Δy = h below. initial_state, workspace, add_forcing! and stable_dt get the grid through
# grid(d, pb), which refuses any other domain; the per-step methods (apply_bc!, convection!,
# laplacian!, project!, implicit_viscous!) use d.grid and rely on that check, as simulate does.
function grid(d::MAC4, pb::Problem)
    check_domain(d, pb)
    return d.grid
end

# Node positions, in units of h, of the 1D grids (index m), from the wall at 0:
pos_face(m) = m - 1.0                       # faces 0, 1, ..., N (walls included)
pos_cellwall(m) = m == 1 ? 0.0 : m - 1.5    # wall, cell centres 1/2, 3/2, ..., wall
pos_cell(m) = m - 0.5                       # cell centres (pressure: no wall values)

mac4_ops() = (
    lapF = Op1D(2, pos_face,     k -> Float64(k), -1, 5, 1, 5),   # d²/dx², faces -> interior faces
    lapC = Op1D(2, pos_cellwall, k -> k - 0.5,    -1, 5, 2, 5),   # d²/dx², cells and walls -> cells
    dFC  = Op1D(1, pos_face,     k -> k - 0.5,    -1, 4, 1, 5),   # d/dx, faces -> cells (divergence, d(uv)/dy)
    gCF  = Op1D(1, pos_cell,     k -> Float64(k), -1, 4, 1, 4),   # d/dx, cells -> interior faces
    iFC  = Op1D(0, pos_face,     k -> k - 0.5,    -1, 4, 1, 4),   # interpolation, faces -> cells
    iCF  = Op1D(0, pos_cellwall, k -> Float64(k),  0, 4, 1, 4),   # interpolation, cells and walls -> interior faces
    dCF  = Op1D(1, pos_cellwall, k -> Float64(k),  0, 4, 1, 4))   # d/dx, cells and walls -> interior faces

# A 1D operator diagonalized once, A = S Λ S⁻¹.
struct Diag1D
    S::Matrix{Float64}
    Si::Matrix{Float64}
    λ::Vector{Float64}
end

function Diag1D(A::Matrix{Float64})
    E = eigen(A)
    isreal(E.values) || error("MAC4: a 1D operator has complex eigenvalues")    # never seen; see the tests
    S = real(E.vectors)
    return Diag1D(S, inv(S), real(E.values))
end

# Matrix of a 1D operator acting on the n unknowns of a line, the first at input index `first`
# (the wall values in between and around them being zero).
line_matrix(op, nin, nout, first, n) =
    [apply_at(op, m -> Float64(m == first + j - 1), k, nout, nin) for k in 1:nout, j in 1:n]

struct MAC4Workspace
    pd::Diag1D                  # D₁G₁ / h² on the N cells of a line (pressure)
    fd::Diag1D                  # d²/dx² / h² on the N - 1 interior faces of a line
    cd::Diag1D                  # d²/dx² / h² on the N cells of a line, between wall values
    pinv::Matrix{Float64}       # 1 / (λᵢ + λⱼ) of the pressure operator, 0 for its null mode
    Λu::Matrix{Float64}         # eigenvalues of the viscous operator on U, (N-1) x N, and on V
    Λv::Matrix{Float64}
    Φ::Matrix{Float64}          # pressure increment
    div::Matrix{Float64}        # div(u*) before the projection
    T1::Matrix{Float64}         # products of the pressure solve
    T2::Matrix{Float64}
    Tu1::Matrix{Float64}        # products of the viscous solves, (N-1) x N and N x (N-1)
    Tu2::Matrix{Float64}
    Tv1::Matrix{Float64}
    Tv2::Matrix{Float64}
    Fxx::Matrix{Float64}        # u² at the cell centres, (N+2) x N with zero wall rows
    Fyy::Matrix{Float64}        # v², N x (N+2) with zero wall columns
    Fc::Matrix{Float64}         # uv at the cell corners, (N+1) x (N+1), zero on the walls
    Lu::Matrix{Float64}         # right-hand sides of the viscous solves, shaped like U and V
    Lv::Matrix{Float64}
end

function workspace(d::MAC4, pb::Problem, ts::TimeScheme)
    g = grid(d, pb)
    N, h, o = g.Nx, g.dx, d.ops
    G1 = line_matrix(o.gCF, N, N - 1, 1, N)                    # interior faces <- cells
    D1 = line_matrix(o.dFC, N + 1, N, 2, N - 1)                # cells <- interior faces
    pd = Diag1D(D1 * G1 ./ h^2)
    fd = Diag1D(line_matrix(o.lapF, N + 1, N - 1, 2, N - 1) ./ h^2)
    cd = Diag1D(line_matrix(o.lapC, N + 2, N, 2, N) ./ h^2)
    pinv = 1 ./ (pd.λ .+ pd.λ')
    k = argmin(abs.(pd.λ))                                     # the constant mode, λ = 0
    pinv[k, k] = 0.0
    P, Iu, Iv = zeros(N, N), zeros(N - 1, N), zeros(N, N - 1)
    return MAC4Workspace(pd, fd, cd, pinv, fd.λ .+ cd.λ', cd.λ .+ fd.λ', zero(P), zero(P), zero(P), zero(P),
                         zero(Iu), zero(Iu), zero(Iv), zero(Iv), zeros(N + 2, N), zeros(N, N + 2),
                         zeros(N + 1, N + 1), zeros(N + 1, N + 2), zeros(N + 2, N + 1))
end

function apply_bc!(d::MAC4, st::Fields, pb::Problem, t)
    U, V, N = st.U, st.V, d.grid.Nx
    ulid = lid_speed(pb, t)
    @inbounds for j in 1:N+2
        U[1, j] = 0.0;  U[N+1, j] = 0.0         # wall faces x = 0, 1
    end
    @inbounds for i in 2:N
        U[i, 1] = 0.0;  U[i, N+2] = ulid        # u on y = 0 and on the lid
    end
    @inbounds for i in 1:N+2
        V[i, 1] = 0.0;  V[i, N+1] = 0.0         # wall faces y = 0, 1
    end
    @inbounds for j in 2:N
        V[1, j] = 0.0;  V[N+2, j] = 0.0         # v on x = 0, 1
    end
    return nothing
end

# D = div(u) at the cell centres; the wall faces of U and V must be zero.
function divergence4!(D, U, V, d::MAC4)
    N, h, op = d.grid.Nx, d.grid.dx, d.ops.dFC
    @inbounds for j in 1:N, i in 1:N
        D[i, j] = (apply_at(op, m -> U[m, j+1], i, N, N + 1) + apply_at(op, m -> V[i+1, m], j, N, N + 1)) / h
    end
    return nothing
end

# U += c dp/dx, V += c dp/dy on the interior faces.
function add_gradient4!(U, V, P, d::MAC4, c)
    N, h, op = d.grid.Nx, d.grid.dx, d.ops.gCF
    @inbounds for j in 2:N+1, i in 2:N
        U[i, j] += c * apply_at(op, m -> P[m, j-1], i - 1, N - 1, N) / h
    end
    @inbounds for j in 2:N, i in 2:N+1
        V[i, j] += c * apply_at(op, m -> P[i-1, m], j - 1, N - 1, N) / h
    end
    return nothing
end

function lap4_u!(L, U, d::MAC4)
    N, h, o = d.grid.Nx, d.grid.dx, d.ops
    @inbounds for j in 2:N+1, i in 2:N
        L[i, j] = (apply_at(o.lapF, m -> U[m, j], i - 1, N - 1, N + 1) +
                   apply_at(o.lapC, m -> U[i, m], j - 1, N, N + 2)) / h^2
    end
    return nothing
end

function lap4_v!(L, V, d::MAC4)
    N, h, o = d.grid.Nx, d.grid.dx, d.ops
    @inbounds for j in 2:N, i in 2:N+1
        L[i, j] = (apply_at(o.lapC, m -> V[m, j], i - 1, N, N + 2) +
                   apply_at(o.lapF, m -> V[i, m], j - 1, N - 1, N + 1)) / h^2
    end
    return nothing
end

# Divergence form d(uu)/dx + d(uv)/dy and d(uv)/dx + d(vv)/dy: u² and v² at the cell centres and uv
# at the corners from fourth-order interpolation, then fourth-order differences. The fluxes through
# the walls vanish, and the wall nodes of the closures carry them as zeros.
function convection4!(Cu, Cv, U, V, d::MAC4, ws::MAC4Workspace)
    N, h, o = d.grid.Nx, d.grid.dx, d.ops
    Fxx, Fyy, Fc = ws.Fxx, ws.Fyy, ws.Fc
    @inbounds for k in 1:N, c in 1:N                 # cell c along the line k
        a = apply_at(o.iFC, m -> U[m, k+1], c, N, N + 1)
        Fxx[c+1, k] = a * a
        b = apply_at(o.iFC, m -> V[k+1, m], c, N, N + 1)
        Fyy[k, c+1] = b * b
    end
    @inbounds for j in 2:N, i in 2:N                 # interior corners (x = (i-1)h, y = (j-1)h)
        Fc[i, j] = apply_at(o.iCF, m -> U[i, m], j - 1, N - 1, N + 2) *
                   apply_at(o.iCF, m -> V[m, j], i - 1, N - 1, N + 2)
    end
    @inbounds for j in 2:N+1, i in 2:N
        Cu[i, j] = (apply_at(o.dCF, m -> Fxx[m, j-1], i - 1, N - 1, N + 2) +
                    apply_at(o.dFC, m -> Fc[i, m], j - 1, N, N + 1)) / h
    end
    @inbounds for j in 2:N, i in 2:N+1
        Cv[i, j] = (apply_at(o.dFC, m -> Fc[m, j], i - 1, N, N + 1) +
                    apply_at(o.dCF, m -> Fyy[i-1, m], j - 1, N - 1, N + 2)) / h
    end
    return nothing
end

# --- Linear solves ----------------------------------------------------------------------------
# Fast diagonalization (Lynch, Rice & Thomas 1964). The pressure operator is L₁ ⊗ I + I ⊗ L₁ with
# L₁ = D₁G₁/h² the 1D divergence of the 1D gradient (G φ vanishes on the wall faces, where the
# normal velocity is fixed), and the viscous operator on U is I - c(L_F ⊗ I + I ⊗ L_C) with the 1D
# Laplacians across and along the faces (on V the roles swap). With each 1D matrix diagonalized
# once, A = S Λ S⁻¹, a solve is four matrix products, X = S ((S⁻¹ B S⁻ᵀ) ./ (λᵢ + λⱼ)) Sᵀ: exact,
# and at N = 128-256 about as fast as MAC2's cosine transform on four BLAS threads (O(N³) against
# O(N² log N), so it falls behind on much finer grids). The 1D matrices are not symmetric but
# nearly normal: real eigenvalues, eigenvector matrices with condition numbers below 2 (tests).

# Φ = L⁻¹ b / dt, b = D u*. The null (constant) mode is dropped, and with it the rounding error of b
# along w; the mean of Φ is then removed, as in MAC2.
function solve_pressure!(Φ, b, dt, ws::MAC4Workspace)
    S, Si = ws.pd.S, ws.pd.Si
    mul!(ws.T1, Si, b)
    mul!(ws.T2, ws.T1, transpose(Si))
    @. ws.T2 *= ws.pinv / dt
    mul!(ws.T1, S, ws.T2)
    mul!(Φ, ws.T1, transpose(S))
    Φ .-= sum(Φ) / length(Φ)
    return Φ
end

# X += (I - c(A ⊗ I + I ⊗ B))⁻¹ R, with Λ = λ(A) .+ λ(B)' and buffers T1, T2 shaped like X.
function add_viscous_solve!(X, R, A::Diag1D, B::Diag1D, Λ, c, T1, T2)
    mul!(T1, A.Si, R)
    mul!(T2, T1, transpose(B.Si))
    @. T2 /= 1 - c * Λ
    mul!(T1, A.S, T2)
    mul!(X, T1, transpose(B.S), 1.0, 1.0)
    return X
end

# --- The Discretization interface ---------------------------------------------------------------

convection!(C::Tuple, d::MAC4, ws, st::Fields, pb::Problem, t) = convection4!(C[1], C[2], st.U, st.V, d, ws)

function laplacian!(L::Tuple, d::MAC4, ws, st::Fields, pb::Problem, t)
    lap4_u!(L[1], st.U, d)
    lap4_v!(L[2], st.V, d)
    return nothing
end

add_pressure_gradient!(d::MAC4, st::Fields, c) = add_gradient4!(st.U, st.V, st.P, d, c)

function project!(d::MAC4, ws::MAC4Workspace, st::Fields, dt, pb::Problem, t)
    divergence4!(ws.div, st.U, st.V, d)
    solve_pressure!(ws.Φ, ws.div, dt, ws)
    add_gradient4!(st.U, st.V, ws.Φ, d, -dt)
    apply_bc!(d, st, pb, t)
    return nothing
end

# p += φ - (nu_cn / 2) div(u*). Unlike MAC2's, this divergence need not have zero mean (only its
# w-weighted mean vanishes), so its mean is taken out to keep p at zero mean.
function update_pressure!(d::MAC4, ws::MAC4Workspace, st::Fields, nu_cn)
    if iszero(nu_cn)
        st.P .+= ws.Φ
    else
        m = sum(ws.div) / length(ws.div)
        @. st.P += ws.Φ - 0.5 * nu_cn * (ws.div - m)
    end
    return nothing
end

# (I - c L) u = r with the wall values at t: u = r + δ with (I - c L₀) δ = c L(r), where L₀ is L
# with zero wall values.
function implicit_viscous!(d::MAC4, ws::MAC4Workspace, st::Fields, c, pb::Problem, t)
    N = d.grid.Nx
    apply_bc!(d, st, pb, t)
    lap4_u!(ws.Lu, st.U, d)
    lap4_v!(ws.Lv, st.V, d)
    Ru, Rv = view(ws.Lu, 2:N, 2:N+1), view(ws.Lv, 2:N+1, 2:N)
    Ru .*= c
    Rv .*= c
    add_viscous_solve!(view(st.U, 2:N, 2:N+1), Ru, ws.fd, ws.cd, ws.Λu, c, ws.Tu1, ws.Tu2)
    add_viscous_solve!(view(st.V, 2:N+1, 2:N), Rv, ws.cd, ws.fd, ws.Λv, c, ws.Tv1, ws.Tv2)
    return nothing
end

function max_divergence(d::MAC4, ws, st::Fields)
    D = zeros(d.grid.Nx, d.grid.Nx)
    divergence4!(D, st.U, st.V, d)
    return maximum(abs, D)
end

# The spectral radii of the projected fourth-order operators are 1.4 times MAC2's for convection
# and 1.33 times for the Laplacian (computed for N = 8-32). The default steps are MAC2's
# (stepsize.jl) times 0.6, a little below 1/1.4: on the impulsively started cavity (Re = 100 and
# 1000, N = 32-128) every time scheme stays stable at 1.4 times its default step, and RK3 / RK3CN
# up to 1.7-3 times (studies/rk3_stability.jl, N = 64).
function stable_dt(d::MAC4, pb::Problem, ts::TimeScheme)
    U, nu = velocity_scale(pb), viscosity(pb)
    return MAC4_DT_FACTOR * stable_dt(grid(d, pb), Params(U / nu, U, nu), ts, Central())
end
const MAC4_DT_FACTOR = 0.6
