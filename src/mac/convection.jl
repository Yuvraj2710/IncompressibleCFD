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
# (fe - fw + r fn - r fs) / Δx with r = Δx / Δy (grid.jl).
function convection!(Cu::AbstractMatrix, Cv::AbstractMatrix, U, V, g::Grid, s::ConvectionScheme)
    Nx, Ny, dx = g.Nx, g.Ny, g.dx
    r = g.dx / g.dy
    @inbounds for j in 2:Ny+1, i in 2:Nx
        ue = 0.5 * (U[i, j] + U[i+1, j]);   uw = 0.5 * (U[i-1, j] + U[i, j])
        vn = 0.5 * (V[i, j] + V[i+1, j]);   vs = 0.5 * (V[i, j-1] + V[i+1, j-1])
        fe = ue * face(s, U[i, j],   U[i+1, j], ue)
        fw = uw * face(s, U[i-1, j], U[i, j],   uw)
        fn = vn * face(s, U[i, j],   U[i, j+1], vn)
        fs = vs * face(s, U[i, j-1], U[i, j],   vs)
        Cu[i, j] = (fe - fw + r * fn - r * fs) / dx
    end
    @inbounds for j in 2:Ny, i in 2:Nx+1
        ue = 0.5 * (U[i, j] + U[i, j+1]);   uw = 0.5 * (U[i-1, j] + U[i-1, j+1])
        vn = 0.5 * (V[i, j] + V[i, j+1]);   vs = 0.5 * (V[i, j-1] + V[i, j])
        fe = ue * face(s, V[i, j],   V[i+1, j], ue)
        fw = uw * face(s, V[i-1, j], V[i, j],   uw)
        fn = vn * face(s, V[i, j],   V[i, j+1], vn)
        fs = vs * face(s, V[i, j-1], V[i, j],   vs)
        Cv[i, j] = (fe - fw + r * fn - r * fs) / dx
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
# wall is absent rather than an indexing error (the limiter then falls back to upwind).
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

function convection!(Cu::AbstractMatrix, Cv::AbstractMatrix, U, V, g::Grid, s::Limiter)
    Nx, Ny, dx = g.Nx, g.Ny, g.dx
    r = g.dx / g.dy
    @inbounds for j in 2:Ny+1, i in 2:Nx
        ue = 0.5 * (U[i, j] + U[i+1, j]);   uw = 0.5 * (U[i-1, j] + U[i, j])
        vn = 0.5 * (V[i, j] + V[i+1, j]);   vs = 0.5 * (V[i, j-1] + V[i+1, j-1])
        fe = ue * facelim(s, U[i-1, j], U[i, j], U[i+1, j], nanread(U, i+2, j), ue)
        fw = uw * facelim(s, nanread(U, i-2, j), U[i-1, j], U[i, j], U[i+1, j], uw)
        fn = vn * facelim(s, U[i, j-1], U[i, j], U[i, j+1], nanread(U, i, j+2), vn)
        fs = vs * facelim(s, nanread(U, i, j-2), U[i, j-1], U[i, j], U[i, j+1], vs)
        Cu[i, j] = (fe - fw + r * fn - r * fs) / dx
    end
    @inbounds for j in 2:Ny, i in 2:Nx+1
        ue = 0.5 * (U[i, j] + U[i, j+1]);   uw = 0.5 * (U[i-1, j] + U[i-1, j+1])
        vn = 0.5 * (V[i, j] + V[i, j+1]);   vs = 0.5 * (V[i, j-1] + V[i, j])
        fe = ue * facelim(s, V[i-1, j], V[i, j], V[i+1, j], nanread(V, i+2, j), ue)
        fw = uw * facelim(s, nanread(V, i-2, j), V[i-1, j], V[i, j], V[i+1, j], uw)
        fn = vn * facelim(s, V[i, j-1], V[i, j], V[i, j+1], nanread(V, i, j+2), vn)
        fs = vs * facelim(s, nanread(V, i, j-2), V[i, j-1], V[i, j], V[i, j+1], vs)
        Cv[i, j] = (fe - fw + r * fn - r * fs) / dx
    end
    return nothing
end