# Volumes of fluid (volume_of_fluid.jl) on the MAC2 grid, whose cells must be uniform and square,
# of side Δ. The volume fraction c lives at the cell centres, with ghosts that mirror it beyond a
# wall (Neumann(): the interface meets the wall at right angles) and repeat it across a periodic
# side, corners included (vof_ghosts!); the height functions read further, through vof_at, which
# mirrors and wraps any index alike. Each cell that the interface crosses holds its PLIC segment
# (mac/plic.jl), the normal from the 3 × 3 block around it (myc_normal) and the intercept from c.
#
# Advection. Each half-step moves c with the face velocities, one direction after the other (x then
# y at the step's start, y then x at its end), each sweep a finite-volume update
#   c_i ← c_i - (F_{i+1/2} - F_{i-1/2}) + c̃_i (s_{i+1/2} - s_{i-1/2}),
# with s = u h/Δ the Courant number of a face over the half-step h and F the volume of fluid 1, in
# cells, that crosses it: the part of the upwind cell's fluid, as its segment cuts it, in the strip
# of width |s| next to the face. The last term is Weymouth & Yue's (2010): with c̃ = 1 in the cells
# more than half full at the half-step's start and 0 elsewhere, the same in both sweeps, it keeps c
# within [0, 1] while |s| ≤ 1/2, and the two sweeps' terms add up to c̃ (∇·u) h, which vanishes
# once the velocity is projected, so each fluid's volume is conserved to rounding error. Fractions
# within VOF_ROUND of 0 or 1 are rounded to them after each sweep. A half-step whose largest |s|
# exceeds 1/2 is split into as many equal parts as keep it within.
#
# Curvature. Popinet's (2009) generalized height functions: in a cell that the interface crosses,
# the columns through it and its two neighbours across the direction nearest the normal give the
# interface's heights h₋, h₀ and h₊, and κ = -h''/((1 + h'²)^{3/2} Δ) with h' = (h₊ - h₋)/2 and
# h'' = h₊ - 2h₀ + h₋. If a column cannot be formed consistently the other direction is tried,
# then a parabola fitted to the interface positions that the consistent columns of both directions
# gave, then one fitted to the midpoints of the segments around the cell, and with fewer than three
# positions a cell apart, κ = 0. Popinet takes the positions from the three columns; when these
# give too few, the columns widen to five here. On circles of radius 2 to 6 cells the three left
# neither enough heights nor enough midpoints, so κ = 0, in a third of the crossed cells at a radius
# of 2 cells and in 4% at 5; with five every cell had enough heights, and the fits' largest error
# was 0.15, 0.078, 0.042 and 0.021 times κ at radii of 3 to 6 cells (studies/vof_curvature.jl). At
# a face the curvature is the mean of the two cells' if both have one, else that of the one which
# does.
#
# Surface tension. At the velocity's unknown faces, σκ (c_R - c_L)/Δ, the difference across the face
# as the pressure gradient takes it (balanced force: at rest with a uniform κ, the pressure
# σκc + constant cancels it exactly), divided by the face's density. The curvature and the force are
# computed once per step, after the first half-step, and kept for the step's substeps.
#
# Two fluids. Their viscosity is harmonic in c (fraction_viscosity, two_fluids.jl), at the cells
# and, from the four cells' mean c, at the nodes; their density follows c smoothed over the 3 × 3
# cells around each cell (smoothed_fraction!), unless the volume fraction's smoothing is off; and
# every projection is settled (pressure_corrector!, timestepping.jl). Hysing et al.'s (2009) second
# rising bubble, densities 1000 and 1 and viscosities 10 and 0.1, needs all three. With them its
# centre of mass at t = 3 is 1.1414 on 64 × 128 cells and 1.1426 on 128 × 256 at the default step
# (TP2D's 1.1380), its first peak velocity 0.2500 and 0.2508 (0.2524). With μ arithmetic in c the
# centre ends at 1.1096 and 1.1215, and with neither of the others too the bubble's sides broke up
# at the grid's scale on 128 × 256 cells at every step tried, down to 2.5e-4. With the density
# following c itself it ends at 1.1769 on 64 × 128 cells and diverges at t = 2.04 on 128 × 256.
# With the pressure extrapolated rather than settled the velocity peaks at 0.343 and 0.264 near
# t = 1.45, and settled from the extrapolated pressure, with the increment kept for the next step,
# the centre ends at 1.1043 and 1.0931.

const VOF_ROUND = 1e-12     # fractions this near 0 or 1 are rounded to them after each sweep
const HF_REACH = 6          # how many cells a height function's column reaches on either side

struct VOFArrays
    F::Matrix{Float64}          # one sweep's fluxes, at the faces of its direction
    cc::Matrix{Float64}         # c̃ at the half-step's start
    m1::Matrix{Float64}         # the normal and intercept of the segment of each cell the interface crosses
    m2::Matrix{Float64}
    α::Matrix{Float64}
    κ::Matrix{Float64}          # the curvature of those cells, NaN at the others, ghosts like c's
    fu::Matrix{Float64}         # σκ ∂c/∂x at the unknown U faces
    fv::Matrix{Float64}         # σκ ∂c/∂y at the unknown V faces
    px::Vector{Float64}         # interface positions for a parabola's fit
    py::Vector{Float64}
    S::Matrix{Float64}          # c smoothed for the fluids' density, ghosts like c's
end
function VOFArrays(g::Grid)
    Nx, Ny = g.Nx, g.Ny
    return VOFArrays(zeros(Nx + 2, Ny + 2), zeros(Nx + 2, Ny + 2), zeros(Nx + 2, Ny + 2), zeros(Nx + 2, Ny + 2),
                     zeros(Nx + 2, Ny + 2), fill(NaN, Nx + 2, Ny + 2), zeros(Nx + 1, Ny + 2), zeros(Nx + 2, Ny + 1),
                     zeros(16), zeros(16), zeros(Nx + 2, Ny + 2))
end

# MAC2 tracks a volume fraction on uniform square cells only, and with fluids of their own densities
# settles every projection by conjugate gradients preconditioned by the fast pressure solve: the
# repetitions alone, which psolver = :cg leaves, shrink the error by only 1 - ρmin/ρmax each.
function check_vof_grid(g::Grid)
    g isa UniformGrid && isapprox(g.dx, g.dy; rtol = 1e-12) ||
        error("MAC2 tracks a volume fraction on uniform square cells only")
    return nothing
end
function check_volume_of_fluid(d::MAC2, pb, g::Grid)
    check_vof_grid(g)
    d.psolver === :fft || !has_variable_density(pb) ||
        error("MAC2 settles the projections of a volume fraction with two densities by conjugate gradients that its ",
              "fast pressure solve preconditions: use psolver = :fft")
    return nothing
end

# c's ghosts, corners included: across a wall the cell next to it, across a periodic side the cell a
# period away. Any array shaped like c takes them so.
function vof_ghosts!(C, g::Grid, bcs)
    Nx, Ny = g.Nx, g.Ny
    px, py = bcs.west isa Periodic, bcs.south isa Periodic
    @inbounds for j in 2:Ny+1
        C[1, j], C[Nx+2, j] = px ? (C[Nx+1, j], C[2, j]) : (C[2, j], C[Nx+1, j])
    end
    @inbounds for i in 1:Nx+2
        C[i, 1], C[i, Ny+2] = py ? (C[i, Ny+1], C[i, 2]) : (C[i, 2], C[i, Ny+1])
    end
    return nothing
end

# Cell i of a line of n cells (2 … n+1 inside) brought inside it: a period away across periodic
# ends, at its mirror image across walls.
@inline function inside_cell(i, n, periodic)
    while i < 2 || i > n + 1
        i = periodic ? (i < 2 ? i + n : i - n) : (i < 2 ? 3 - i : 2n + 3 - i)
    end
    return i
end
@inline vof_at(C, g::Grid, px, py, i, j) = @inbounds C[inside_cell(i, g.Nx, px), inside_cell(j, g.Ny, py)]

@inline rounded(c) = c < VOF_ROUND ? 0.0 : c > 1 - VOF_ROUND ? 1.0 : c

# The segment of every cell inside that the interface crosses, from c with its ghosts up to date.
function reconstruct!(A::VOFArrays, C, g::Grid)
    @inbounds for j in 2:g.Ny+1, i in 2:g.Nx+1
        c = C[i, j]
        0 < c < 1 || continue
        m1, m2 = myc_normal((a, b) -> @inbounds(C[i+a, j+b]))
        A.m1[i, j], A.m2[i, j], A.α[i, j] = m1, m2, plic_alpha(m1, m2, c)
    end
    return nothing
end

# The volume of fluid 1, in cells, in the box [x0, x1] × [y0, y1] of cell (i, j) in its own
# coordinates, the cell being [0, 1]².
@inline function box_volume(A::VOFArrays, C, i, j, x0, x1, y0, y1)
    @inbounds c = C[i, j]
    c <= 0 && return 0.0
    c >= 1 && return (x1 - x0) * (y1 - y0)
    return @inbounds plic_box_area(A.m1[i, j], A.m2[i, j], A.α[i, j], x0, x1, y0, y1)
end

# One sweep along x with λ = h/Δ. Face f of a row lies between cells f and f+1; across periodic
# sides face 1 is face Nx+1, of which only the latter is taken, and through walls nothing flows.
function sweep_x!(C, A::VOFArrays, U, g::Grid, periodic, λ)
    Nx, Ny, F = g.Nx, g.Ny, A.F
    reconstruct!(A, C, g)
    @inbounds for j in 2:Ny+1
        for f in 2:(periodic ? Nx + 1 : Nx)
            s = U[f, j] * λ
            F[f, j] = s > 0 ? box_volume(A, C, f, j, 1 - s, 1.0, 0.0, 1.0) :
                      s < 0 ? -box_volume(A, C, f == Nx + 1 ? 2 : f + 1, j, 0.0, -s, 0.0, 1.0) : 0.0
        end
        F[1, j] = periodic ? F[Nx+1, j] : 0.0
        periodic || (F[Nx+1, j] = 0.0)
        for i in 2:Nx+1
            ue = i == Nx + 1 && !periodic ? 0.0 : U[i, j]
            uw = i == 2 ? (periodic ? U[Nx+1, j] : 0.0) : U[i-1, j]
            C[i, j] = rounded(C[i, j] - (F[i, j] - F[i-1, j]) + A.cc[i, j] * (ue - uw) * λ)
        end
    end
    return nothing
end

# The same along y.
function sweep_y!(C, A::VOFArrays, V, g::Grid, periodic, λ)
    Nx, Ny, F = g.Nx, g.Ny, A.F
    reconstruct!(A, C, g)
    @inbounds for f in 2:(periodic ? Ny + 1 : Ny), i in 2:Nx+1
        s = V[i, f] * λ
        F[i, f] = s > 0 ? box_volume(A, C, i, f, 0.0, 1.0, 1 - s, 1.0) :
                  s < 0 ? -box_volume(A, C, i, f == Ny + 1 ? 2 : f + 1, 0.0, 1.0, 0.0, -s) : 0.0
    end
    @inbounds for i in 2:Nx+1
        F[i, 1] = periodic ? F[i, Ny+1] : 0.0
        periodic || (F[i, Ny+1] = 0.0)
    end
    @inbounds for j in 2:Ny+1, i in 2:Nx+1
        vn = j == Ny + 1 && !periodic ? 0.0 : V[i, j]
        vs = j == 2 ? (periodic ? V[i, Ny+1] : 0.0) : V[i, j-1]
        C[i, j] = rounded(C[i, j] - (F[i, j] - F[i, j-1]) + A.cc[i, j] * (vn - vs) * λ)
    end
    return nothing
end

# Advect c over the time h with the face velocities U and V, x first if xfirst, in as many equal
# parts as keep every face's |u| h/Δ within 1/2; leaves the ghosts up to date and returns the number
# of parts: none if the velocity is not finite, the run's own check then stopping it, and an error
# beyond MAX_PARTS, which only a diverging run's velocity needs.
const MAX_PARTS = 10^6
function advect_half!(C, A::VOFArrays, U, V, g::Grid, bcs, h, xfirst)
    Nx, Ny = g.Nx, g.Ny
    px, py = bcs.west isa Periodic, bcs.south isa Periodic
    umax = 0.0
    @inbounds for j in 2:Ny+1, f in 1:Nx+1
        umax = max(umax, abs(U[f, j]))
    end
    @inbounds for f in 1:Ny+1, i in 2:Nx+1
        umax = max(umax, abs(V[i, f]))
    end
    isfinite(umax) || return 0
    parts = 2 * umax * h / g.dx
    parts <= MAX_PARTS ||
        error("simulation diverged: at the velocity $umax the volume fraction's half-step would take $parts parts; use a smaller dt")
    n = max(1, ceil(Int, parts))
    λ = h / n / g.dx
    vof_ghosts!(C, g, bcs)
    for _ in 1:n
        @inbounds for j in 2:Ny+1, i in 2:Nx+1
            A.cc[i, j] = C[i, j] > 0.5 ? 1.0 : 0.0
        end
        if xfirst
            sweep_x!(C, A, U, g, px, λ)
            vof_ghosts!(C, g, bcs)
            sweep_y!(C, A, V, g, py, λ)
        else
            sweep_y!(C, A, V, g, py, λ)
            vof_ghosts!(C, g, bcs)
            sweep_x!(C, A, U, g, px, λ)
        end
        vof_ghosts!(C, g, bcs)
    end
    return n
end

# The interface's position in the column through cell (i, j) along direction d (1 along x, 2 along
# y), toward σ = ±1, the side of fluid 2: relative to the cell's centre, in cells counted toward σ
# (Popinet's Algorithm 4). From the cell the column runs toward σ until a cell empty of fluid 1 and
# the other way until a full one, summing c; it is inconsistent, and the result NaN, if beyond the
# interface it meets a full cell on the way to fluid 2 or an empty one on the way to fluid 1, or
# runs further than HF_REACH cells either way.
function column_height(C, g::Grid, px, py, i, j, d, σ)
    at(k) = d == 1 ? vof_at(C, g, px, py, i + σ * k, j) : vof_at(C, g, px, py, i, j + σ * k)
    c0 = at(0)
    H = c0
    if c0 > 0
        crossed, k = c0 < 1, 0
        while true
            k += 1
            k > HF_REACH && return NaN
            c = at(k)
            H += c
            c <= 0 && break
            if c >= 1
                crossed && return NaN
            else
                crossed = true
            end
        end
    end
    kb = 0
    if c0 < 1
        crossed = c0 > 0
        while true
            kb -= 1
            -kb > HF_REACH && return NaN
            c = at(kb)
            H += c
            c >= 1 && break
            if c <= 0
                crossed && return NaN
            else
                crossed = true
            end
        end
    end
    return kb - 0.5 + H             # the full cell at kb begins half a cell below its centre
end

# The height of the column along d through cell (i, j) shifted by q across d, toward σ.
@inline shifted_height(C, g, px, py, i, j, d, σ, q) =
    d == 1 ? column_height(C, g, px, py, i, j + q, d, σ) : column_height(C, g, px, py, i + q, j, d, σ)

# The curvature, in cells, from the heights of the columns along d through (i, j) and its two
# neighbours across d, toward σ; NaN if a column is inconsistent. A line y = σh(x) with fluid 1 on
# the side -σ curves by -h''/(1 + h'²)^{3/2} whichever σ is, positive where fluid 1 bulges out.
function height_curvature(C, g::Grid, px, py, i, j, d, σ)
    hm = shifted_height(C, g, px, py, i, j, d, σ, -1)
    h0 = shifted_height(C, g, px, py, i, j, d, σ, 0)
    hp = shifted_height(C, g, px, py, i, j, d, σ, 1)
    (isnan(hm) || isnan(h0) || isnan(hp)) && return NaN
    h1, h2 = (hp - hm) / 2, hp - 2h0 + hm
    return -h2 / (1 + h1^2)^1.5
end

# The interface positions, relative to the centre of cell (i, j) and in cells, that the consistent
# columns along d shifted by -r … r across d give, toward σ, in A after the n there; returns the
# new n.
function column_positions!(A::VOFArrays, C, g::Grid, px, py, i, j, d, σ, n, r)
    for q in -r:r
        h = shifted_height(C, g, px, py, i, j, d, σ, q)
        isnan(h) && continue
        n += 1
        A.px[n], A.py[n] = d == 1 ? (σ * h, Float64(q)) : (Float64(q), σ * h)
    end
    return n
end

# How many of the n positions in A are independent (Popinet), a cell or more apart: taken in turn,
# each that lies a cell or more from all those taken before it.
function independent_positions(A::VOFArrays, n)
    taken, k = 0, 0
    for b in 1:n
        far = true
        for a in 1:b-1
            (taken >> (a - 1)) & 1 == 1 || continue
            (A.px[a] - A.px[b])^2 + (A.py[a] - A.py[b])^2 < 1 && (far = false; break)
        end
        far && (taken |= 1 << (b - 1); k += 1)
    end
    return k
end

# The midpoints of the segments of cell (i, j) and of the cells around it, relative to its centre
# and in cells, in A; returns how many.
function segment_midpoints!(A::VOFArrays, C, g::Grid, px, py, i, j)
    n = 0
    for b in -1:1, a in -1:1
        c = vof_at(C, g, px, py, i + a, j + b)
        0 < c < 1 || continue
        m1, m2 = myc_normal((p, q) -> vof_at(C, g, px, py, i + a + p, j + b + q))
        (x1, y1), (x2, y2) = plic_segment(m1, m2, plic_alpha(m1, m2, c))
        n += 1
        A.px[n], A.py[n] = a + (x1 + x2) / 2 - 0.5, b + (y1 + y2) / 2 - 0.5
    end
    return n
end

# The curvature, in cells, of the parabola fitted by least squares to the n positions in A
# (Popinet's Algorithm 6), in the frame of the cell's segment: from its midpoint o, abscissae along
# it and ordinates z along the normal (m1, m2), which points out of fluid 1, so that
# z = a₀x² + a₁x + a₂ curves by -2a₀/(1 + a₁²)^{3/2}. NaN if the fit is singular.
function parabola_curvature(A::VOFArrays, n, m1, m2, o)
    l = hypot(m1, m2)
    nx, ny = m1 / l, m2 / l
    S0 = S1 = S2 = S3 = S4 = T0 = T1 = T2 = 0.0
    for k in 1:n
        dx, dy = A.px[k] - o[1], A.py[k] - o[2]
        x, z = -ny * dx + nx * dy, nx * dx + ny * dy
        S0 += 1
        S1 += x
        S2 += x^2
        S3 += x^3
        S4 += x^4
        T0 += z
        T1 += x * z
        T2 += x^2 * z
    end
    det3(a, b, c, d, e, f, g, h, i) = a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
    D = det3(S4, S3, S2, S3, S2, S1, S2, S1, S0)
    abs(D) > 1e-8 || return NaN
    a0 = det3(T2, S3, S2, T1, S2, S1, T0, S1, S0) / D
    a1 = det3(S4, T2, S2, S3, T1, S1, S2, T0, S0) / D
    return -2a0 / (1 + a1^2)^1.5
end

# The curvature, in cells, of the interface in cell (i, j) (Popinet's Algorithm 7), its segment
# reconstructed.
function cell_curvature!(A::VOFArrays, C, g::Grid, px, py, i, j)
    m1, m2 = A.m1[i, j], A.m2[i, j]
    ds = abs(m1) > abs(m2) ? (1, 2) : (2, 1)
    σs = map(d -> (d == 1 ? m1 : m2) >= 0 ? 1 : -1, ds)
    for (d, σ) in zip(ds, σs)
        κ = height_curvature(C, g, px, py, i, j, d, σ)
        isnan(κ) || return κ
    end
    n = 0
    for r in 1:2
        n = 0
        for (d, σ) in zip(ds, σs)
            n = column_positions!(A, C, g, px, py, i, j, d, σ, n, r)
        end
        independent_positions(A, n) >= 3 && break
    end
    if independent_positions(A, n) < 3
        n = segment_midpoints!(A, C, g, px, py, i, j)
        independent_positions(A, n) < 3 && return 0.0
    end
    (x1, y1), (x2, y2) = plic_segment(m1, m2, A.α[i, j])
    κ = parabola_curvature(A, n, m1, m2, ((x1 + x2) / 2 - 0.5, (y1 + y2) / 2 - 0.5))
    return isnan(κ) ? 0.0 : κ
end

# κ at every cell inside that the interface crosses, NaN at the others, with ghosts like c's; c's
# ghosts must be up to date.
function curvature!(A::VOFArrays, C, g::Grid, bcs)
    px, py = bcs.west isa Periodic, bcs.south isa Periodic
    reconstruct!(A, C, g)
    @inbounds for j in 2:g.Ny+1, i in 2:g.Nx+1
        c = C[i, j]
        A.κ[i, j] = 0 < c < 1 ? cell_curvature!(A, C, g, px, py, i, j) / g.dx : NaN
    end
    vof_ghosts!(A.κ, g, bcs)
    return nothing
end

@inline face_curvature(k1, k2) = isnan(k1) ? (isnan(k2) ? 0.0 : k2) : isnan(k2) ? k1 : (k1 + k2) / 2

# σκ ∂c/∂x and σκ ∂c/∂y at the unknown faces, from c and κ with their ghosts.
function surface_tension_force!(A, C, g::Grid, σ)
    @inbounds for j in 2:g.Ny+1, i in u_unknowns(g)
        A.fu[i, j] = σ * face_curvature(A.κ[i, j], A.κ[i+1, j]) * (C[i+1, j] - C[i, j]) / g.dx
    end
    @inbounds for j in v_unknowns(g), i in 2:g.Nx+1
        A.fv[i, j] = σ * face_curvature(A.κ[i, j], A.κ[i, j+1]) * (C[i, j+1] - C[i, j]) / g.dy
    end
    return nothing
end

function add_surface_tension!(Fu, Fv, A, g::Grid, dens)
    @inbounds for j in 2:g.Ny+1, i in u_unknowns(g)
        Fu[i, j] += A.fu[i, j] / face_density(dens, :u, i, j)
    end
    @inbounds for j in v_unknowns(g), i in 2:g.Nx+1
        Fv[i, j] += A.fv[i, j] / face_density(dens, :v, i, j)
    end
    return nothing
end

# The fraction of the box [x0, x1] × [y0, y1] where f > 0: once halved at least SHAPE_LEVELS[1]
# times (so as to see features smaller than the box), 1 or 0 if f has the same sign at its four
# corners, else the mean of its four halves', and once halved SHAPE_LEVELS[2] times the area where
# the linear interpolation of the corners' values is positive.
const SHAPE_LEVELS = (2, 8)
function shape_fraction(f::F, x0, x1, y0, y1, level = 0) where {F}
    fa, fb, fc, fd = f(x0, y0), f(x1, y0), f(x1, y1), f(x0, y1)
    level >= SHAPE_LEVELS[1] && (fa > 0) == (fb > 0) == (fc > 0) == (fd > 0) && return fa > 0 ? 1.0 : 0.0
    level == SHAPE_LEVELS[2] && return interpolated_fraction(fa, fb, fc, fd)
    xm, ym, l = (x0 + x1) / 2, (y0 + y1) / 2, level + 1
    return (shape_fraction(f, x0, xm, y0, ym, l) + shape_fraction(f, xm, x1, y0, ym, l) +
            shape_fraction(f, x0, xm, ym, y1, l) + shape_fraction(f, xm, x1, ym, y1, l)) / 4
end

# The area of the polygon in the unit square whose vertices are the corners (0, 0), (1, 0), (1, 1)
# and (0, 1) where the values fa … fd are positive and the zeros of their linear interpolation
# along the sides (marching squares), by the shoelace formula.
function interpolated_fraction(fa, fb, fc, fd)
    v = (fa, fb, fc, fd)
    corners = ((0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0))
    s, n = 0.0, 0
    first = prev = (0.0, 0.0)
    for k in 1:4
        p, q, fp, fq = corners[k], corners[mod1(k + 1, 4)], v[k], v[mod1(k + 1, 4)]
        for (on, r) in ((fp > 0, p), ((fp > 0) != (fq > 0), p .+ fp / (fp - fq) .* (q .- p)))
            on || continue
            n == 0 ? (first = r) : (s += prev[1] * r[2] - r[1] * prev[2])
            prev, n = r, n + 1
        end
    end
    n < 3 && return 0.0
    return abs(s + prev[1] * first[2] - first[1] * prev[2]) / 2
end

# The fraction of each cell inside where f > 0, rounded within VOF_ROUND of 0 or 1.
function initial_fractions!(C, g::Grid, f)
    @inbounds for j in 2:g.Ny+1, i in 2:g.Nx+1
        C[i, j] = rounded(shape_fraction(f, face_at(g.xaxis, i - 1), face_at(g.xaxis, i), face_at(g.yaxis, j - 1),
                                         face_at(g.yaxis, j)))
    end
    return nothing
end

# The interface (interface.jl). One volume fraction at most, whose arrays the workspace holds: a
# PLIC one's VOFArrays or a level set's LevelSetArrays (mac/level_set.jl).
supports_volume_of_fluid(::MAC2, pb) = true
interface_arrays(g::Grid, sc::NamedTuple) = interface_arrays(g, map(s -> s.volume_tracking, values(sc))...)
interface_arrays(g::Grid, vt::VolumeTracking, rest...) = interface_arrays(g, vt.method)
interface_arrays(g::Grid, ::Nothing, rest...) = interface_arrays(g, rest...)
interface_arrays(g::Grid) = nothing
interface_arrays(g::Grid, ::PLIC) = VOFArrays(g)
initial_fraction!(C, g::Grid, f, ::PLIC) = initial_fractions!(C, g, f)
advect_interface_half!(C, A::VOFArrays, U, V, g::Grid, bcs, h, half, ::PLIC) = advect_half!(C, A, U, V, g, bcs, h, half == 1)
advect_interface!(d::MAC2, ws::MACWorkspace, st::Fields, pb::Problem, dt, half) =
    (map((C, s) -> advect_scalar_interface!(C, ws.vof, st, s, dt, half), st.C, ws.scalars); nothing)
advect_scalar_interface!(C, A, st::Fields, s::Scalar, dt, half) =
    s.volume_tracking === nothing ? nothing : advect_volume_fraction!(C, A, st, s, s.volume_tracking.method, dt, half)
function advect_volume_fraction!(C, A::VOFArrays, st::Fields, s::Scalar, ::PLIC, dt, half)
    g = st.grid
    advect_half!(C, A, st.U, st.V, g, s.bcs, dt / 2, half == 1)
    σ = s.volume_tracking.tension
    if half == 1 && σ > 0
        curvature!(A, C, g, s.bcs)
        surface_tension_force!(A, C, g, σ)
    end
    return nothing
end
# c smoothed for the fluids' density (VolumeTracking's smoothing): at each cell inside, the mean of
# c over the 3 × 3 cells around it weighted 4 at the centre, 2 at the sides and 1 at the corners,
# from c's ghosts, which it brings up to date; the result's ghosts as vof_ghosts! sets them.
function smoothed_fraction!(S, C, g::Grid, bcs)
    vof_ghosts!(C, g, bcs)
    @inbounds for j in 2:g.Ny+1, i in 2:g.Nx+1
        S[i, j] = (4C[i, j] + 2 * (C[i-1, j] + C[i+1, j] + C[i, j-1] + C[i, j+1]) +
                   C[i-1, j-1] + C[i+1, j-1] + C[i-1, j+1] + C[i+1, j+1]) / 16
    end
    vof_ghosts!(S, g, bcs)
    return S
end

# The scalars' cell arrays from which MAC2 takes the density: a volume fraction's smoothed, unless
# its smoothing is off, the others as they are.
density_scalars(ws::MACWorkspace, st::Fields) =
    ws.vof === nothing ? st.C : map((C, s) -> density_fraction(C, ws.vof, st.grid, s), st.C, ws.scalars)
density_fraction(C, A, g::Grid, s::Scalar) =
    s.volume_tracking === nothing || !s.volume_tracking.smoothing ? C : smoothed_fraction!(A.S, C, g, s.bcs)

# The volume fraction's surface tension, kept from the step's first half-step.
add_surface_tension!(F::Tuple, ws::MACWorkspace, st::Fields, pb::Problem) =
    (map(s -> surface_tension!(F, ws, st, pb, s.volume_tracking), ws.scalars); nothing)
surface_tension!(F, ws, st, pb, ::Nothing) = nothing
surface_tension!(F, ws, st, pb, vt::VolumeTracking) =
    vt.tension > 0 ? add_surface_tension!(F[1], F[2], ws.vof, st.grid, has_variable_density(pb) ? ws.dens : nothing) : nothing

# The segments of the interface of the volume fraction C (cell array with ghosts) on the grid g with
# the scalar sides bcs, one for each cell that it crosses, as ((x₁, y₁), (x₂, y₂)) in the domain's
# coordinates; a level set's 0.5-contour with method = LevelSet (mac/level_set.jl); or of the
# state's volume fraction `name`, by default the problem's.
function interface_segments(C::AbstractMatrix, g::Grid, bcs, ::PLIC = PLIC())
    check_vof_grid(g)
    C = copy(C)
    vof_ghosts!(C, g, bcs)
    A = VOFArrays(g)
    reconstruct!(A, C, g)
    segs = NTuple{2, NTuple{2, Float64}}[]
    for j in 2:g.Ny+1, i in 2:g.Nx+1
        0 < C[i, j] < 1 || continue
        p, q = plic_segment(A.m1[i, j], A.m2[i, j], A.α[i, j])
        x0, y0 = face_at(g.xaxis, i - 1), face_at(g.yaxis, j - 1)
        push!(segs, ((x0 + p[1] * g.dx, y0 + p[2] * g.dy), (x0 + q[1] * g.dx, y0 + q[2] * g.dy)))
    end
    return segs
end
interface_segments(st::Fields, pb::Problem, name::Symbol = volume_fraction_name(pb)) =
    interface_segments(st.C[name], st.grid, scalars(pb)[name].bcs, scalars(pb)[name].volume_tracking.method)
volume_fraction_name(pb) = first(n for (n, s) in pairs(scalars(pb)) if s.volume_tracking !== nothing)

# The interface's curvature at the cells inside, NaN where it does not cross them, as above (a level
# set's in its band).
function interface_curvature(C::AbstractMatrix, g::Grid, bcs, ::PLIC = PLIC())
    check_vof_grid(g)
    C = copy(C)
    vof_ghosts!(C, g, bcs)
    A = VOFArrays(g)
    curvature!(A, C, g, bcs)
    return A.κ[2:g.Nx+1, 2:g.Ny+1]
end
interface_curvature(st::Fields, pb::Problem, name::Symbol = volume_fraction_name(pb)) =
    interface_curvature(st.C[name], st.grid, scalars(pb)[name].bcs, scalars(pb)[name].volume_tracking.method)

# Volume-fraction advection alone, for the tests of the scheme: fluid 1 fills {shape > 0} at first
# in the box [0, Lx] × [0, Ly] of Nx × Ny square cells, between walls through which nothing flows
# or, with periodic = true (and a velocity periodic too), across periodic sides, and moves with the
# velocity of the stream function ψ(x, y, t), u = ∂ψ/∂y and v = -∂ψ/∂x, at the faces from ψ's
# differences between the nodes, which makes it solenoidal to rounding error. Each of the `steps`
# steps of tend/steps advects c over half the step with the velocity at its start, x then y, and
# over the other half with the velocity at its end, y then x, as a coupled run does; with
# method = LevelSet, a conservative level set (mac/level_set.jl), shape being the signed distance.
# Returns the grid, the scalar sides, the method and the volume fractions at t = 0 and at tend, cell
# arrays with ghosts.
function advect_fraction(shape, ψ; domain = (1.0, 1.0), N::Integer = 64, Nx::Integer = N, Ny::Integer = N,
                         tend::Real, steps::Integer, periodic::Bool = false, method::Union{PLIC, LevelSet} = PLIC())
    isfinite(tend) && tend > 0 && steps >= 1 ||
        throw(ArgumentError("tend must be positive and finite and steps at least 1; got $tend and $steps"))
    side = periodic ? Periodic() : NoSlip()
    flow = (south = side, east = side, north = side, west = side)
    bcs = map(b -> b isa Periodic ? Periodic() : Neumann(), flow)
    g = Grid(Nx, Ny, domain..., grid_ends(flow))
    check_vof_grid(g)
    C = zeros(Nx + 2, Ny + 2)
    initial_fraction!(C, g, shape, method)
    vof_ghosts!(C, g, bcs)
    C0 = copy(C)
    A = interface_arrays(g, method)
    U, V = zeros(Nx + 1, Ny + 2), zeros(Nx + 2, Ny + 1)
    dt = tend / steps
    for n in 1:steps
        stream_velocity!(U, V, g, ψ, (n - 1) * dt, periodic)
        advect_interface_half!(C, A, U, V, g, bcs, dt / 2, 1, method)
        stream_velocity!(U, V, g, ψ, n * dt, periodic)
        advect_interface_half!(C, A, U, V, g, bcs, dt / 2, 2, method)
    end
    return (; grid = g, bcs, method, initial = C0, final = C)
end

# U and V at the unknown faces from ψ at the nodes, the walls' faces left at zero.
function stream_velocity!(U, V, g::Grid, ψ, t, periodic)
    Nx, Ny, dx, dy = g.Nx, g.Ny, g.dx, g.dy
    for j in 2:Ny+1, f in (periodic ? 1 : 2):(periodic ? Nx + 1 : Nx)
        x = (f - 1) * dx
        U[f, j] = (ψ(x, (j - 1) * dy, t) - ψ(x, (j - 2) * dy, t)) / dy
    end
    for f in (periodic ? 1 : 2):(periodic ? Ny + 1 : Ny), i in 2:Nx+1
        y = (f - 1) * dy
        V[i, f] = -(ψ((i - 1) * dx, y, t) - ψ((i - 2) * dx, y, t)) / dx
    end
    return nothing
end
