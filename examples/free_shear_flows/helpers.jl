# Self-similar plane free shear flows as the appendix of NASA TM 110446 (Bardina, Huang & Coakley
# 1997) poses them, shared by the study (spreading.jl) and the CI check (test.jl): the mixing layer
# between a stream at U1 and fluid at rest, and the plane jet into fluid at rest, far enough
# downstream to have forgotten how they started.
#
# In η = y/x, x measured from the flow's virtual origin, the velocity is u = a U(η) and the models'
# fields are k = a² K, ε = a³ E/x, ω = a W/x and ν̃ = a x N (and ν_t = a x N_t), with a = U1 for the
# mixing layer and a = (J/x)^(1/2) for the jet, J being its momentum flux. The thin-shear-layer
# equations become ordinary differential equations in η:
#   V U' - (N_t U')' = s_u U²,    V = v/a - ηU = -c ∫₀^η U,
#   V K' - (D_k K')' = P_k - β* W K + s_k U K,    P = N_t U'²,
# and likewise for E, W and N, each field's s_* U φ coming from how it grows or decays along x. For
# the mixing layer s_u = 0, c = 1, s_k = 0, s_ε = 1, s_ω = 1 and s_ν̃ = -1; for the jet s_u = 1/2,
# c = 1/2, s_k = 1, s_ε = 5/2, s_ω = 3/2 and s_ν̃ = -1/2, since ν̃ grows as x^(1/2) along it. (The
# TM's table gives s_ν̃ = 1 for the jet; -1/2 reproduces its spreading rate, and with 1 there is no
# steady solution.) The models are the package's, with their own constants (KEpsilon(), KOmega(),
# KOmegaSST(), SpalartAllmaras()), away from walls: SST's F1 and F2 vanish there, which leaves the
# k-ε model written for ω with SST's second set of constants and ν_t = k/ω, and Spalart–Allmaras has
# no destruction, S̃ = Ω, and at these Reynolds numbers f_v1 = 1 and f_t2 = 0. Molecular viscosity
# is negligible.
#
# Each field takes a fixed value in the free streams, K∞ for k and N∞ for the eddy viscosity (TM's
# K1 = 10⁻⁶ and N1 = 10⁻⁸ by default), and on the jet's centreline no flux; the mixing layer's
# velocity is 0 and 1 at its edges, the jet's 1 on its centreline (which sets a) and 0 at its edge.
# V vanishes at η = 0, which fixes where the mixing layer lies. The equations relax in pseudo-time
# to their steady state, each a tridiagonal system per step: diffusion by central differences,
# convection by V fitted exponentially (Il'in's scheme: central differences where the cell Péclet
# number is small, upwind ones where it is large, and monotone for every Péclet number, so that the
# fields stay positive at the turbulent fronts where the diffusivities vanish), production
# explicit and destruction implicit, and the cross diffusions as convection (below).
using IncompressibleCFD
include(joinpath(@__DIR__, "..", "common.jl"))

const DATA = joinpath(@__DIR__, "data")

# The flows' terms (above) and their domains in η.
const MIXING_LAYER = (name = "mixing layer", su = 0.0, c = 1.0, sk = 0.0, sε = 1.0, sω = 1.0, sν = -1.0, η = (-0.5, 0.3))
const PLANE_JET = (name = "plane jet", su = 0.5, c = 0.5, sk = 1.0, sε = 2.5, sω = 1.5, sν = -0.5, η = (0.0, 0.8))

# The measured spreading rates the TM recommends, the mixing layer's ±10%, and the spreading rates
# of its own similarity solutions with Launder and Sharma's k-ε model (the standard one away from
# walls), Menter's SST and Spalart–Allmaras.
const MEASURED = (mixing_layer = 0.115, plane_jet = (0.100, 0.110))
const TM_RATES = (mixing_layer = (kε = 0.098594, sst = 0.100237, sa = 0.108637), plane_jet = (kε = 0.108, sst = 0.112, sa = 0.143))

# The measured profiles: u/U1 against η = y/x across the mixing layer, u/U_c against η across the
# jet.
function measured_profile(flow)
    file = flow === MIXING_LAYER ? "liepmann_laufer_mixing_layer.csv" : "bradbury_plane_jet.csv"
    η, u = read_columns(joinpath(DATA, file))
    return (; η, u)
end

# Thomas's algorithm for a[i] φ[i-1] + b[i] φ[i] + c[i] φ[i+1] = d[i]; overwrites d and w.
function tridiagonal!(φ, a, b, c, d, w)
    n = length(φ)
    w[1] = c[1] / b[1]
    d[1] /= b[1]
    for i in 2:n
        m = b[i] - a[i] * w[i-1]
        w[i] = c[i] / m
        d[i] = (d[i] - a[i] * d[i-1]) / m
    end
    φ[n] = d[n]
    for i in n-1:-1:1
        φ[i] = d[i] - w[i] * φ[i+1]
    end
    return φ
end

# D (Pe/2) coth(Pe/2), Pe = V h/D: the diffusivity that makes central differences of V φ' Il'in's
# exponentially fitted scheme; D where Pe → 0 and |V| h/2, upwind's, where D → 0.
function fitted(D, V, h)
    q = V * h / 2
    abs(q) <= 1e-8 * D && return D + q^2 / (3D)
    D <= 1e-8 * abs(q) && return abs(q)
    return q * coth(q / D)
end

# One backward-Euler step of length dτ of V φ' - (D φ')' = Sx - Si φ, D at the nodes and its means
# between them; each end either fixes φ (a number) or has no flux through it (nothing), V vanishing
# there.
function relax!(φ, D, V, Sx, Si, h, dτ, left, right, ws)
    a, b, c, d = ws.a, ws.b, ws.c, ws.d
    n = length(φ)
    @inbounds for i in 2:n-1
        Dw, De = (D[i-1] + D[i]) / 2, (D[i] + D[i+1]) / 2
        aw = fitted(Dw, V[i], h) / h^2 + V[i] / (2h)
        ae = fitted(De, V[i], h) / h^2 - V[i] / (2h)
        a[i], b[i], c[i] = -aw, 1 / dτ + aw + ae + Si[i], -ae
        d[i] = φ[i] / dτ + Sx[i]
    end
    for (i, j, bc) in ((1, 2, left), (n, n - 1, right))
        if bc === nothing                                    # the ghost mirrors φ[j]
            Df = (D[i] + D[j]) / 2
            b[i] = 1 / dτ + 2Df / h^2 + Si[i]
            d[i] = φ[i] / dτ + Sx[i]
            i == 1 ? (c[1] = -2Df / h^2) : (a[n] = -2Df / h^2)
        else
            b[i], d[i] = 1.0, bc
            i == 1 ? (c[1] = 0.0) : (a[n] = 0.0)
        end
    end
    tridiagonal!(φ, a, b, c, d, ws.w)
    @inbounds for i in eachindex(φ)                          # rounding at a front
        φ[i] = max(φ[i], floatmin())
    end
    return φ
end

# φ' by central differences, one-sided at the ends.
function derivative!(φp, φ, h)
    n = length(φ)
    φp[1], φp[n] = (φ[2] - φ[1]) / h, (φ[n] - φ[n-1]) / h
    @inbounds for i in 2:n-1
        φp[i] = (φ[i+1] - φ[i-1]) / (2h)
    end
    return φp
end

# V = -c ∫₀^η U by the trapezoid rule from the node at η = 0.
function transverse_velocity!(V, U, h, i0, c)
    V[i0] = 0.0
    for i in i0+1:length(U)
        V[i] = V[i-1] - c * h * (U[i] + U[i-1]) / 2
    end
    for i in i0-1:-1:1
        V[i] = V[i+1] + c * h * (U[i] + U[i+1]) / 2
    end
    return V
end

# Each model's fields, their free-stream values, its eddy viscosity and one relaxation step of its
# equations (the velocity's derivative in Up, its square in G).
fields(::KEpsilon, n) = (k = zeros(n), ε = zeros(n))
fields(::Union{KOmega, KOmegaSST}, n) = (k = zeros(n), ω = zeros(n))
fields(::SpalartAllmaras, n) = (ν̃ = zeros(n),)
freestream(m::KEpsilon, K∞, N∞) = (k = K∞, ε = m.Cμ * K∞^2 / N∞)
freestream(::Union{KOmega, KOmegaSST}, K∞, N∞) = (k = K∞, ω = K∞ / N∞)
freestream(::SpalartAllmaras, K∞, N∞) = (ν̃ = N∞,)

eddy_viscosity!(Nt, m::KEpsilon, F, G) = (@. Nt = m.Cμ * F.k^2 / F.ε)
eddy_viscosity!(Nt, m::KOmega, F, G) = (@. Nt = F.k / max(F.ω, m.Clim * sqrt(G / m.βstar)))
eddy_viscosity!(Nt, ::KOmegaSST, F, G) = (@. Nt = F.k / F.ω)
eddy_viscosity!(Nt, ::SpalartAllmaras, F, G) = (Nt .= F.ν̃)

function relax_fields!(F, m::KEpsilon, flow, U, Up, G, Nt, V, h, dτ, ends, fs, ws)
    k, ε, Sx, Si, D = F.k, F.ε, ws.Sx, ws.Si, ws.D
    @. Sx = Nt * G + flow.sk * U * k
    @. Si = ε / k
    @. D = Nt / m.σk
    relax!(k, D, V, Sx, Si, h, dτ, ends(fs.k), fs.k, ws)
    @. Sx = m.C1 * ε / k * Nt * G + flow.sε * U * ε
    @. Si = m.C2 * ε / k
    @. D = Nt / m.σε
    relax!(ε, D, V, Sx, Si, h, dτ, ends(fs.ε), fs.ε, ws)
end

# The k-ω models' cross diffusion, a K'W'/W, is linear in W': it is taken as the convection of W
# by -a K'/W, implicit and fitted like V. Explicit, it fails on fine grids, since at a front a few
# cells thick K'W'/W grows as 1/h².

# Wilcox (2006): the diffusivities σ k/ω with ω itself, not the limited one of ν_t, and the cross
# diffusion σd0 K'W'/W where K'W' > 0; with production_limiter, k's production at most 20β* ω k.
function relax_fields!(F, m::KOmega, flow, U, Up, G, Nt, V, h, dτ, ends, fs, ws)
    k, ω, Sx, Si, D, kp, W = F.k, F.ω, ws.Sx, ws.Si, ws.D, ws.p1, ws.p2
    @. Sx = (m.production_limiter ? min(Nt * G, 20 * m.βstar * ω * k) : Nt * G) + flow.sk * U * k
    @. Si = m.βstar * ω
    @. D = m.σk * k / ω
    relax!(k, D, V, Sx, Si, h, dτ, ends(fs.k), fs.k, ws)
    derivative!(kp, k, h)
    derivative!(W, ω, h)
    @. W = ifelse(kp * W > 0, V - m.σd0 * kp / ω, V)
    @. Sx = m.γ * ω / k * Nt * G + flow.sω * U * ω
    @. Si = m.β0 * ω
    @. D = m.σω * k / ω
    relax!(ω, D, W, Sx, Si, h, dτ, ends(fs.ω), fs.ω, ws)
end

# SST away from walls: σk2, σω2, β2 and γ2, ω's production γ2 U'² (γ/ν_t times the unlimited P), the
# cross diffusion 2σω2 K'W'/W of either sign, and with production_limiter (the default) k's
# production at most 20β* ω k.
function relax_fields!(F, m::KOmegaSST, flow, U, Up, G, Nt, V, h, dτ, ends, fs, ws)
    k, ω, Sx, Si, D, kp, W = F.k, F.ω, ws.Sx, ws.Si, ws.D, ws.p1, ws.p2
    @. Sx = (m.production_limiter ? min(Nt * G, 20 * m.βstar * ω * k) : Nt * G) + flow.sk * U * k
    @. Si = m.βstar * ω
    @. D = m.σk2 * Nt
    relax!(k, D, V, Sx, Si, h, dτ, ends(fs.k), fs.k, ws)
    derivative!(kp, k, h)
    @. W = V - 2 * m.σω2 * kp / ω
    @. Sx = m.γ2 * G + flow.sω * U * ω
    @. Si = m.β2 * ω
    @. D = m.σω2 * Nt
    relax!(ω, D, W, Sx, Si, h, dτ, ends(fs.ω), fs.ω, ws)
end

# Spalart–Allmaras: (1/σ)[(N N')' + cb2 N'²] = cb1 N |U'| - (V N' - s_ν̃ U N), its cb2 N'²/σ taken
# as the convection of N by -cb2 N'/σ, implicit and upwind where steep: explicit, it blows up at
# the fronts, where N is small and N' is not.
function relax_fields!(F, m::SpalartAllmaras, flow, U, Up, G, Nt, V, h, dτ, ends, fs, ws)
    ν̃, Sx, Si, D, νp, W = F.ν̃, ws.Sx, ws.Si, ws.D, ws.p1, ws.p2
    derivative!(νp, ν̃, h)
    @. W = V - m.cb2 / m.σ * νp
    @. Sx = m.cb1 * ν̃ * abs(Up) + max(flow.sν * U, 0.0) * ν̃
    @. Si = max(-flow.sν * U, 0.0)
    @. D = ν̃ / m.σ
    relax!(ν̃, D, W, Sx, Si, h, dτ, ends(fs.ν̃), fs.ν̃, ws)
end

# The self-similar flow with a model on n nodes across the flow's domain η, from the TM's initial
# velocity (U = (1 + tanh 10η)/2 across the mixing layer, exp(-81η²) across the jet) and a bump of
# the model's fields, relaxed in pseudo-time until the largest change of the velocity and of each
# field (relative to its largest value) over 200 steps, per unit pseudo-time, falls below tol. It
# takes the steps dτ in turn, starting afresh with the next where one has not converged by the
# pseudo-time τmax or has blown up: 0.05 converges fastest, but some free streams need less (a large
# ν_t in SST's, a large ε/k in the k-ε model's). Returns the nodes η, the velocity U, the model's
# fields F, the eddy viscosity N_t, and the step dτ, the steps taken with it and the residual.
function similarity(model, flow; n = 1601, η = flow.η, K∞ = 1e-6, N∞ = 1e-8, dτ = (0.05, 0.01, 0.002), tol = 1e-10, τmax = 1000)
    ηs = collect(range(η[1], η[2], n))
    h = ηs[2] - ηs[1]
    abs(ηs[argmin(abs.(ηs))]) <= 1e-9 * h || throw(ArgumentError("η = 0 must be a node: η = $η on $n nodes"))
    local s
    for Δτ in dτ
        s = relaxed(model, flow, ηs, K∞, N∞, Δτ, tol, round(Int, τmax / Δτ))
        s.residual < tol && break
    end
    return (η = ηs, s...)
end

function relaxed(model, flow, ηs, K∞, N∞, dτ, tol, maxit)
    n, h, i0 = length(ηs), ηs[2] - ηs[1], argmin(abs.(ηs))
    jet = flow === PLANE_JET
    U = jet ? exp.(-81 .* ηs .^ 2) : (1 .+ tanh.(10 .* ηs)) ./ 2
    bump = jet ? exp.(-((ηs .- 0.05) ./ 0.08) .^ 2) : exp.(-(ηs ./ 0.06) .^ 2)
    F, fs = fields(model, n), freestream(model, K∞, N∞)
    for (name, f) in pairs(F)                                 # a turbulent bump with ν_t ≈ 0.003
        k, νt = K∞ .+ 0.01 .* bump, N∞ .+ 0.003 .* bump
        f .= name === :k ? k : name === :ε ? model.Cμ .* k .^ 2 ./ νt : name === :ω ? k ./ νt : νt
    end
    ws = (a = zeros(n), b = zeros(n), c = zeros(n), d = zeros(n), w = zeros(n), Sx = zeros(n), Si = zeros(n),
          D = zeros(n), p1 = zeros(n), p2 = zeros(n))
    V, Up, G, Nt = zeros(n), zeros(n), zeros(n), zeros(n)
    ends(v) = jet ? nothing : v                               # the jet's centreline, else the free stream
    old = map(copy, (U = U, F...))
    res, it = Inf, 0
    while it < maxit
        it += 1
        transverse_velocity!(V, U, h, i0, flow.c)
        derivative!(Up, U, h)
        @. G = Up^2
        eddy_viscosity!(Nt, model, F, G)
        @. ws.Sx = flow.su * U^2
        ws.Si .= 0.0
        relax!(U, Nt, V, ws.Sx, ws.Si, h, dτ, jet ? 1.0 : 0.0, jet ? 0.0 : 1.0, ws)
        derivative!(Up, U, h)
        @. G = Up^2
        relax_fields!(F, model, flow, U, Up, G, Nt, V, h, dτ, ends, fs, ws)
        if it % 200 == 0
            res = maximum(abs(U[i] - old.U[i]) for i in eachindex(U)) / (200dτ)
            for (name, f) in pairs(F)
                res = max(res, maximum(abs(f[i] - old[name][i]) for i in eachindex(f)) / (200dτ * maximum(f)))
            end
            foreach((o, f) -> o .= f, old, (U = U, F...))
            (res < tol || isnan(res)) && break
        end
    end
    eddy_viscosity!(Nt, model, F, G)
    return (U = U, F = F, Nt = Nt, dτ = dτ, iters = it, residual = isnan(res) ? Inf : res)
end

# The spreading rates as the TM defines them: across the mixing layer the distance between the
# heights where (U/U1)² = 0.9 and 0.1, across the jet the height where U/U_c = 1/2 (linear between
# the nodes).
function spreading_rate(s, flow)
    η, U = s.η, s.U
    function at(u)
        k = findfirst(i -> (U[i] - u) * (U[i+1] - u) <= 0, 1:length(U)-1)
        return η[k] + (u - U[k]) * (η[k+1] - η[k]) / (U[k+1] - U[k])
    end
    return flow === MIXING_LAYER ? at(sqrt(0.9)) - at(sqrt(0.1)) : at(0.5)
end
