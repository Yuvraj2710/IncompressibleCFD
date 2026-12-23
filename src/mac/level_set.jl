# Conservative level sets (level_set.jl) on the MAC2 grid, whose cells must be uniform and square,
# of side Δ, as a volume fraction's. ψ lives at the cell centres with a volume fraction's ghosts
# (vof_ghosts!, mac/volume_of_fluid.jl).
#
# Advection. Each half-step h moves ψ with the face velocities, held fixed, by Shu & Osher's
# strong-stability-preserving three-stage Runge–Kutta scheme, in as many equal parts as keep
# (max|u| + max|v|) h/Δ within LS_CFL in each, through the faces the scalars' van Leer fluxes
# (flux_x and flux_y, mac/scalar_transport.jl): ψ stays within [0, 1], and as each face's flux
# leaves one cell for the other, each fluid's volume is conserved to rounding error whatever the
# velocity's divergence.
#
# Reinitialization. Then the pseudo-time τ of Olsson & Kreiss's (2005) equation
#   ψ_τ + ∇·(ψ(1 - ψ) n) = ε∇²ψ,
# whose steady state across a flat interface is the profile above, n being the unit normal toward
# fluid 1, sharpens the profile that the advection smears, by forward Euler in steps of at most
# Δ/(8 max(1, w)). At each face, ψ(1 - ψ) is the mean of the two cells' and n comes from ψ smoothed
# LS_SMOOTHING times by the density's 4-2-1 filter (smoothed_fraction!), held fixed over τ. With n
# from ψ itself the compression gathers what the advection leaves behind the interface into
# droplets (flotsam, as Desjardins, Moureau & Pitsch 2008 found too): Rider & Kothe's single vortex
# (examples/interface_advection) then comes back within only 0.35, 0.36 and 0.22 of the circle on
# 64², 128² and 256² cells, against 0.15, 0.046 and 0.017. τ = max(|u|, |v|) h/2, half the largest
# distance that a fluid moves in the half-step, so that fluids at rest are not reinitialized: the
# reinitialization's discrete steady state is not the profile above, and reinitialized as if the
# fluids moved at unit speed at least, the drop at rest of examples/static_drop keeps currents of
# 4.6e-4 on 128² cells, and its pressure jump stops converging, 0.091% off σ/R against 0.0032%.
#
# Curvature. κ = -∇·(∇d/|∇d|) by central differences, d = ε ln(ψ/(1 - ψ)) being the profile
# inverted, the signed distance where ψ has the profile above and smooth where it does not,
# brought to the interface along the normal as κ/(1 + dκ), at the cells where
# LS_BAND < ψ < 1 - LS_BAND; NaN at the others, and where the result curves by more than 1/Δ. On
# the profile of circles 10, 20 and 40 cells in radius, |κR - 1| within two cells of the circle
# reaches 3.1e-3, 6.9e-4 and 1.6e-4 (test/test_level_set.jl); from ψ itself, which changes by most
# of its range across a cell or two, it reaches 0.40, 0.73 and 1.37. The surface tension σκ ∂ψ/∂x
# and σκ ∂ψ/∂y at the faces is then a volume fraction's (surface_tension_force!), κ at a face the
# mean of the two cells' if both have one.

const LS_CFL = 0.5          # (max|u| + max|v|) h/Δ in each part of a half-step's advection
const LS_SMOOTHING = 2      # how many times ψ is smoothed for the reinitialization's normals
const LS_BAND = 1e-6        # the curvature is taken where LS_BAND < ψ < 1 - LS_BAND

struct LevelSetArrays
    R::Matrix{Float64}          # the advection's or the reinitialization's right-hand side at the cells
    P0::Matrix{Float64}         # ψ at the start of an advection's part
    A::Matrix{Float64}          # ψ smoothed for the normals, or d for the curvature, ghosts like ψ's
    B::Matrix{Float64}          # the smoothing's work array
    nu::Matrix{Float64}         # the normal's x component at the U faces
    nv::Matrix{Float64}         # its y component at the V faces
    κ::Matrix{Float64}          # the curvature at the cells, NaN outside the band, ghosts like ψ's
    fu::Matrix{Float64}         # σκ ∂ψ/∂x at the unknown U faces
    fv::Matrix{Float64}         # σκ ∂ψ/∂y at the unknown V faces
    S::Matrix{Float64}          # ψ smoothed for the fluids' density, if VolumeTracking's smoothing is on
end
function LevelSetArrays(g::Grid)
    Nx, Ny = g.Nx, g.Ny
    cells() = zeros(Nx + 2, Ny + 2)
    return LevelSetArrays(cells(), cells(), cells(), cells(), zeros(Nx + 1, Ny + 2), zeros(Nx + 2, Ny + 1),
                          fill(NaN, Nx + 2, Ny + 2), zeros(Nx + 1, Ny + 2), zeros(Nx + 2, Ny + 1), cells())
end

# ψ at the cells inside from the signed distance f: the profile of width ε.
function level_set_profile!(C, g::Grid, f, ε)
    @inbounds for j in 2:g.Ny+1, i in 2:g.Nx+1
        C[i, j] = (1 + tanh(f(centre(g, i, j)...) / (2ε))) / 2
    end
    return nothing
end

# R = -∇·(u ψ) at the cells inside, ψ's ghosts up to date.
function level_set_rhs!(R, C, U, V, g::Grid, bcs)
    s, ih = VanLeer(), 1 / g.dx
    @inbounds for j in 2:g.Ny+1, i in 2:g.Nx+1
        R[i, j] = -(flux_x(C, U, g, bcs, s, i, j, 0.0) - flux_x(C, U, g, bcs, s, i - 1, j, 0.0) +
                    flux_y(C, V, g, bcs, s, i, j, 0.0) - flux_y(C, V, g, bcs, s, i, j - 1, 0.0)) * ih
    end
    return nothing
end

# One part of an advection, over the time τ (Shu & Osher's scheme); leaves the ghosts up to date.
# Each stage's weights sum to 1 exactly: in Float64, 1/3 + 2/3 falls short of 1 by 2⁻⁵⁴, which
# would shrink each fluid's volume by as much at every part.
function advect_level_set_part!(C, A::LevelSetArrays, U, V, g::Grid, bcs, τ)
    copyto!(A.P0, C)
    for (a, b) in ((0.0, 1.0), (0.75, 0.25), (1 - 2 / 3, 2 / 3))
        level_set_rhs!(A.R, C, U, V, g, bcs)
        @inbounds for j in 2:g.Ny+1, i in 2:g.Nx+1
            C[i, j] = a * A.P0[i, j] + b * (C[i, j] + τ * A.R[i, j])
        end
        vof_ghosts!(C, g, bcs)
    end
    return nothing
end

# The reinitialization's normals at the faces, from ψ smoothed LS_SMOOTHING times: at a U face, the
# difference across it and the mean of the two cells' central differences along it.
function level_set_normals!(A::LevelSetArrays, C, g::Grid, bcs)
    S = A.A
    copyto!(S, C)
    for _ in 1:LS_SMOOTHING
        smoothed_fraction!(A.B, S, g, bcs)
        copyto!(S, A.B)
    end
    @inbounds for j in 2:g.Ny+1, f in 1:g.Nx+1
        gx = S[f+1, j] - S[f, j]
        gy = (S[f, j+1] - S[f, j-1] + S[f+1, j+1] - S[f+1, j-1]) / 4
        n = hypot(gx, gy)
        A.nu[f, j] = n > 0 ? gx / n : 0.0
    end
    @inbounds for f in 1:g.Ny+1, i in 2:g.Nx+1
        gy = S[i, f+1] - S[i, f]
        gx = (S[i+1, f] - S[i-1, f] + S[i+1, f+1] - S[i-1, f+1]) / 4
        n = hypot(gx, gy)
        A.nv[i, f] = n > 0 ? gy / n : 0.0
    end
    return nothing
end

# Reinitialize ψ over the pseudo-time τ with the width ε; nothing crosses a wall, and across a
# periodic side the last face is the first. Leaves the ghosts up to date and returns the number of
# pseudo-steps.
function reinitialize_level_set!(C, A::LevelSetArrays, g::Grid, bcs, ε, τ)
    τ > 0 || return 0
    Nx, Ny, ih = g.Nx, g.Ny, 1 / g.dx
    px, py = bcs.west isa Periodic, bcs.south isa Periodic
    n = ceil(Int, τ / (g.dx / (8 * max(1.0, ε * ih))))
    dτ = τ / n
    level_set_normals!(A, C, g, bcs)
    R = A.R
    for _ in 1:n
        fill!(R, 0.0)
        @inbounds for j in 2:Ny+1, f in 2:(px ? Nx + 1 : Nx)
            a, b = C[f, j], C[f+1, j]
            F = (A.nu[f, j] * (a * (1 - a) + b * (1 - b)) / 2 - ε * (b - a) * ih) * ih
            R[f, j] -= F
            R[f == Nx + 1 ? 2 : f + 1, j] += F
        end
        @inbounds for f in 2:(py ? Ny + 1 : Ny), i in 2:Nx+1
            a, b = C[i, f], C[i, f+1]
            F = (A.nv[i, f] * (a * (1 - a) + b * (1 - b)) / 2 - ε * (b - a) * ih) * ih
            R[i, f] -= F
            R[i, f == Ny + 1 ? 2 : f + 1] += F
        end
        @inbounds for j in 2:Ny+1, i in 2:Nx+1
            C[i, j] += dτ * R[i, j]
        end
        vof_ghosts!(C, g, bcs)
    end
    return n
end

# Advect ψ over the time h with the face velocities U and V, then reinitialize it; leaves the
# ghosts up to date and returns the number of the advection's parts: none if the velocity is not
# finite, the run's own check then stopping it.
function advect_level_set_half!(C, A::LevelSetArrays, U, V, g::Grid, bcs, h, m::LevelSet)
    Nx, Ny = g.Nx, g.Ny
    umax = vmax = 0.0
    @inbounds for j in 2:Ny+1, f in 1:Nx+1
        umax = max(umax, abs(U[f, j]))
    end
    @inbounds for f in 1:Ny+1, i in 2:Nx+1
        vmax = max(vmax, abs(V[i, f]))
    end
    isfinite(umax + vmax) || return 0
    parts = (umax + vmax) * h / (LS_CFL * g.dx)
    parts <= MAX_PARTS ||
        error("simulation diverged: at the velocity $(max(umax, vmax)) the level set's half-step would take $parts parts; use a smaller dt")
    n = max(1, ceil(Int, parts))
    vof_ghosts!(C, g, bcs)
    for _ in 1:n
        advect_level_set_part!(C, A, U, V, g, bcs, h / n)
    end
    reinitialize_level_set!(C, A, g, bcs, m.width * g.dx, max(umax, vmax) * h / 2)
    return n
end

# The curvature of the 0.5-contour at the cell (i, j) from d, the profile inverted, with its ghosts;
# NaN where it cannot be taken.
@inline function level_set_curvature(D, i, j, Δ)
    @inbounds begin
        dx, dy = (D[i+1, j] - D[i-1, j]) / 2Δ, (D[i, j+1] - D[i, j-1]) / 2Δ
        dxx, dyy = (D[i+1, j] - 2D[i, j] + D[i-1, j]) / Δ^2, (D[i, j+1] - 2D[i, j] + D[i, j-1]) / Δ^2
        dxy = (D[i+1, j+1] - D[i-1, j+1] - D[i+1, j-1] + D[i-1, j-1]) / (4Δ^2)
        g2 = dx^2 + dy^2
        g2 > 0 || return NaN
        κ = -(dxx * dy^2 - 2dx * dy * dxy + dyy * dx^2) / g2^1.5
        c = 1 + D[i, j] * κ
        return c > 0 && abs(κ / c) * Δ <= 1 ? κ / c : NaN
    end
end

# κ at every cell inside the band, NaN at the others, with ghosts like ψ's; ψ's ghosts must be up to
# date.
function level_set_curvature!(A::LevelSetArrays, C, g::Grid, bcs, ε)
    D = A.A
    @inbounds for j in 1:g.Ny+2, i in 1:g.Nx+2
        ψ = clamp(C[i, j], 1e-12, 1 - 1e-12)
        D[i, j] = ε * log(ψ / (1 - ψ))
    end
    @inbounds for j in 2:g.Ny+1, i in 2:g.Nx+1
        A.κ[i, j] = LS_BAND < C[i, j] < 1 - LS_BAND ? level_set_curvature(D, i, j, g.dx) : NaN
    end
    vof_ghosts!(A.κ, g, bcs)
    return nothing
end

# A half-step of the coupled run (advect_interface!), the surface tension computed after the first.
function advect_volume_fraction!(C, A::LevelSetArrays, st::Fields, s::Scalar, m::LevelSet, dt, half)
    g = st.grid
    advect_level_set_half!(C, A, st.U, st.V, g, s.bcs, dt / 2, m)
    σ = s.volume_tracking.tension
    if half == 1 && σ > 0
        level_set_curvature!(A, C, g, s.bcs, m.width * g.dx)
        surface_tension_force!(A, C, g, σ)
    end
    return nothing
end
advect_interface_half!(C, A::LevelSetArrays, U, V, g::Grid, bcs, h, half, m::LevelSet) =
    advect_level_set_half!(C, A, U, V, g, bcs, h, m)
interface_arrays(g::Grid, ::LevelSet) = LevelSetArrays(g)
initial_fraction!(C, g::Grid, f, m::LevelSet) = level_set_profile!(C, g, f, m.width * g.dx)

# The 0.5-contour of ψ (cell array with ghosts) by marching squares over the cell centres, the
# crossings interpolated linearly in d: its segments ((x₁, y₁), (x₂, y₂)) in the domain's
# coordinates, across periodic sides too.
function interface_segments(C::AbstractMatrix, g::Grid, bcs, m::LevelSet)
    check_vof_grid(g)
    C = copy(C)
    vof_ghosts!(C, g, bcs)
    px, py = bcs.west isa Periodic, bcs.south isa Periodic
    d(i, j) = (ψ = clamp(C[i, j], 1e-12, 1 - 1e-12); log(ψ / (1 - ψ)))
    segs = NTuple{2, NTuple{2, Float64}}[]
    pts = NTuple{2, Float64}[]
    for j in 2:(py ? g.Ny + 1 : g.Ny), i in 2:(px ? g.Nx + 1 : g.Nx)
        x0, y0 = cell_at(g.xaxis, i), cell_at(g.yaxis, j)
        v = (d(i, j), d(i + 1, j), d(i + 1, j + 1), d(i, j + 1))
        corners = ((x0, y0), (x0 + g.dx, y0), (x0 + g.dx, y0 + g.dy), (x0, y0 + g.dy))
        empty!(pts)
        for k in 1:4
            a, b = v[k], v[mod1(k + 1, 4)]
            (a > 0) == (b > 0) && continue
            s = a / (a - b)
            p, q = corners[k], corners[mod1(k + 1, 4)]
            push!(pts, (p[1] + s * (q[1] - p[1]), p[2] + s * (q[2] - p[2])))
        end
        if length(pts) == 2
            push!(segs, (pts[1], pts[2]))
        elseif length(pts) == 4                     # a saddle: the pairs that keep the centre's side apart
            if (sum(v) > 0) == (v[1] > 0)
                push!(segs, (pts[1], pts[4]), (pts[2], pts[3]))
            else
                push!(segs, (pts[1], pts[2]), (pts[3], pts[4]))
            end
        end
    end
    return segs
end

# The curvature at the cells inside, NaN outside the band, as above.
function interface_curvature(C::AbstractMatrix, g::Grid, bcs, m::LevelSet)
    check_vof_grid(g)
    C = copy(C)
    vof_ghosts!(C, g, bcs)
    A = LevelSetArrays(g)
    level_set_curvature!(A, C, g, bcs, m.width * g.dx)
    return A.κ[2:g.Nx+1, 2:g.Ny+1]
end
