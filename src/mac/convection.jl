abstract type ConvectionScheme end

struct Central <: ConvectionScheme end

# γ = 0: central, γ = 1: first-order upwind (donor cell). Intermediate: Hirt-Cook blend.
struct Blend <: ConvectionScheme
    γ::Float64
    function Blend(γ)
        0.0 <= γ <= 1.0 || throw(ArgumentError("γ must be in [0, 1]"))
        return new(γ)
    end
end

# Value of the transported quantity at a face between cells with values a (low side)
# and b (high side); vel is the transporting velocity at that face.
@inline face(::Central, a, b, vel) = 0.5 * (a + b)
@inline face(s::Blend, a, b, vel) = 0.5 * (a + b) - 0.5 * s.γ * sign(vel) * (b - a)

# Conservative convective terms  d(uu)/dx + d(vu)/dy  and  d(uv)/dx + d(vv)/dy, each as
# (fe - fw + r fn - r fs) / Δx with Δx and Δy the control volume's widths, r = Δx / Δy (grid.jl), on
# the unknown faces. Only the normal neighbours of a face on an open or wrapped side lie beyond the
# arrays (convected_u and convected_v, boundary.jl). The control volume of U[i, j] spans halves of
# the cells either side of face i, so the velocity carrying its flux through the north and south
# sides is their v weighted by the cells' widths (flux_mean, the plain mean on a uniform grid): the
# control volume then balances mass whenever both cells do, and central convection conserves
# kinetic energy on a stretched grid too, its convected values being plain means (Verstappen &
# Veldman 2003). Likewise for V's control volumes.
function convection!(Cu::AbstractMatrix, Cv::AbstractMatrix, U, V, g::Grid, s::ConvectionScheme)
    Nx, Ny, ax, ay = g.Nx, g.Ny, g.xaxis, g.yaxis
    (; west, east, south, north) = g.ends
    threaded_for(2:Ny+1, Nx * Ny) do j
        @inbounds for i in unknown_faces(west, east, Nx)
            Ue, Uw = convected_u(U, g, i + 1, j), convected_u(U, g, i - 1, j)
            ue = 0.5 * (U[i, j] + Ue);   uw = 0.5 * (Uw + U[i, j])
            vn = flux_mean(ax, i, V[i, j], V[i+1, j]);   vs = flux_mean(ax, i, V[i, j-1], V[i+1, j-1])
            fe = ue * face(s, U[i, j],  Ue, ue)
            fw = uw * face(s, Uw, U[i, j],  uw)
            fn = vn * face(s, U[i, j],   U[i, j+1], vn)
            fs = vs * face(s, U[i, j-1], U[i, j],   vs)
            dx = gap(ax, i)
            r = dx / width(ay, j)
            Cu[i, j] = (fe - fw + r * fn - r * fs) / dx
        end
    end
    threaded_for(unknown_faces(south, north, Ny), Nx * Ny) do j
        @inbounds for i in 2:Nx+1
            Vn, Vs = convected_v(V, g, i, j + 1), convected_v(V, g, i, j - 1)
            ue = flux_mean(ay, j, U[i, j], U[i, j+1]);   uw = flux_mean(ay, j, U[i-1, j], U[i-1, j+1])
            vn = 0.5 * (V[i, j] + Vn);   vs = 0.5 * (Vs + V[i, j])
            fe = ue * face(s, V[i, j],   V[i+1, j], ue)
            fw = uw * face(s, V[i-1, j], V[i, j],   uw)
            fn = vn * face(s, V[i, j],  Vn, vn)
            fs = vs * face(s, Vs, V[i, j],  vs)
            dx = width(ax, i)
            r = dx / gap(ay, j)
            Cv[i, j] = (fe - fw + r * fn - r * fs) / dx
        end
    end
    return nothing
end

# --- Flux-limited (TVD) high-resolution convection ----------------------------
# Generalises the fixed-γ `Blend` to a solution-adaptive slope limiter: second
# order where the solution is smooth, bounded (total-variation-diminishing) at
# sharp layers. Unlike central differencing it stays non-oscillatory at high
# cell-Reynolds-number |u|h/ν, so the cavity can be driven to Re ≫ 100.

abstract type Limiter <: ConvectionScheme end
struct VanLeer  <: Limiter end
struct Koren    <: Limiter end
struct Minmod   <: Limiter end
struct Superbee <: Limiter end
struct MC       <: Limiter end   # monotonized central

# ψ(r): slope limiter of the upwind-to-local gradient ratio r. Each gives ψ(r)=0
# for r ≤ 0 (no new extrema) and ψ(1)=1 (recovers 2nd-order central in smooth flow).
@inline limiter(::VanLeer,  r) = (r + abs(r)) / (1 + abs(r))
@inline limiter(::Minmod,   r) = max(0.0, min(1.0, r))
@inline limiter(::Koren,    r) = max(0.0, min(2r, (1 + 2r) / 3, 2.0))
@inline limiter(::Superbee, r) = max(0.0, max(min(2r, 1.0), min(r, 2.0)))
@inline limiter(::MC,       r) = max(0.0, min(2r, (1 + r) / 2, 2.0))

# Array read that returns NaN out of bounds, so a far-upwind node lying across a
# wall or an inflow is absent rather than an indexing error (the limiter then falls back to upwind).
@inline nanread(A, i, j) = checkbounds(Bool, A, i, j) ? (@inbounds A[i, j]) : NaN

# Limited value at the face between nodes L (index k) and R (index k+1), given the
# two further neighbours LL (k-1) and RR (k+2) and the transporting velocity.
@inline function facelim(s::Limiter, LL, L, R, RR, vel)
    if vel >= 0
        uU, uD, uUU = L, R, LL           # flow L → R: upwind is L, far-upwind LL
    else
        uU, uD, uUU = R, L, RR           # flow R → L: upwind is R, far-upwind RR
    end
    d = uD - uU
    (iszero(d) || isnan(uUU)) && return uU            # flat, or no far-upwind (wall): upwind
    r = (uU - uUU) / d
    return uU + 0.5 * limiter(s, r) * d
end

# The far neighbours beyond the arrays are U's and V's along their faces (cell_index) as well as
# across them (convected_u, convected_v). On a stretched grid the limiters take their ratios of
# differences along the indices, as on a uniform one, which is second order where the solution and
# the spacing are smooth. Where the widths jump, as across a periodic side with the cells clustered
# toward one end, the ratios jump too and the limiters clip there (studies/stretched_mms.jl).
function convection!(Cu::AbstractMatrix, Cv::AbstractMatrix, U, V, g::Grid, s::Limiter)
    Nx, Ny, ax, ay = g.Nx, g.Ny, g.xaxis, g.yaxis
    (; west, east, south, north) = g.ends
    cx(i) = cell_index(west, east, Nx, i)       # V along x, U along y: cells
    cy(j) = cell_index(south, north, Ny, j)
    threaded_for(2:Ny+1, Nx * Ny) do j
        @inbounds for i in unknown_faces(west, east, Nx)
            Ue, Uw = convected_u(U, g, i + 1, j), convected_u(U, g, i - 1, j)
            ue = 0.5 * (U[i, j] + Ue);   uw = 0.5 * (Uw + U[i, j])
            vn = flux_mean(ax, i, V[i, j], V[i+1, j]);   vs = flux_mean(ax, i, V[i, j-1], V[i+1, j-1])
            fe = ue * facelim(s, Uw, U[i, j], Ue, convected_u(U, g, i + 2, j), ue)
            fw = uw * facelim(s, convected_u(U, g, i - 2, j), Uw, U[i, j], Ue, uw)
            fn = vn * facelim(s, U[i, j-1], U[i, j], U[i, j+1], nanread(U, i, cy(j + 2)), vn)
            fs = vs * facelim(s, nanread(U, i, cy(j - 2)), U[i, j-1], U[i, j], U[i, j+1], vs)
            dx = gap(ax, i)
            r = dx / width(ay, j)
            Cu[i, j] = (fe - fw + r * fn - r * fs) / dx
        end
    end
    threaded_for(unknown_faces(south, north, Ny), Nx * Ny) do j
        @inbounds for i in 2:Nx+1
            Vn, Vs = convected_v(V, g, i, j + 1), convected_v(V, g, i, j - 1)
            ue = flux_mean(ay, j, U[i, j], U[i, j+1]);   uw = flux_mean(ay, j, U[i-1, j], U[i-1, j+1])
            vn = 0.5 * (V[i, j] + Vn);   vs = 0.5 * (Vs + V[i, j])
            fe = ue * facelim(s, V[i-1, j], V[i, j], V[i+1, j], nanread(V, cx(i + 2), j), ue)
            fw = uw * facelim(s, nanread(V, cx(i - 2), j), V[i-1, j], V[i, j], V[i+1, j], uw)
            fn = vn * facelim(s, Vs, V[i, j], Vn, convected_v(V, g, i, j + 2), vn)
            fs = vs * facelim(s, convected_v(V, g, i, j - 2), Vs, V[i, j], Vn, vs)
            dx = width(ax, i)
            r = dx / gap(ay, j)
            Cv[i, j] = (fe - fw + r * fn - r * fs) / dx
        end
    end
    return nothing
end