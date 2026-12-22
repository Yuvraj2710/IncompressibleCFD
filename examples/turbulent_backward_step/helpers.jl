# Helpers for the turbulent backward-facing step, shared by the study (driver_seegmiller.jl) and the
# CI check (test.jl): Driver & Seegmiller's measurements, the stretched grids, and a run's boundary
# layer ahead of the step, reattachment, skin friction and velocity profiles.
using IncompressibleCFD
include(joinpath(@__DIR__, "..", "common.jl"))

const ICFD = IncompressibleCFD
const DATA = joinpath(@__DIR__, "data")

# The stations of the measured profiles, in x/H from the step, and the reattachment Driver &
# Seegmiller found by oil-flow interferometry, where the skin friction vanishes.
const STATIONS = (-4.0, 1.0, 4.0, 6.0, 10.0)
const REATTACHMENT = (x = 6.26, error = 0.10)

# The measured mean velocity u/U_ref at heights y/H at each station, and the skin friction along the
# lower wall with its uncertainty.
function measured_profiles()
    x, y, u, _ = read_columns(joinpath(DATA, "driver_seegmiller_profiles.csv"))
    return Dict(s => (y = y[x .== s], u = u[x .== s]) for s in STATIONS)
end
function measured_cf()
    x, cf, err = read_columns(joinpath(DATA, "driver_seegmiller_cf.csv"))
    return (; x, cf, err)
end

# The widths of the cells along a length L, from w0 at one end growing by the ratio r up to wmax, and
# extra cells more, all scaled to fill L exactly.
function widths(L, w0, r, wmax; extra = 0)
    w = Float64[]
    while sum(w; init = 0.0) < L
        push!(w, min(w0 * r^length(w), wmax))
    end
    for _ in 1:extra
        push!(w, min(w0 * r^length(w), wmax))
    end
    return w .* (L / sum(w))
end

# The faces of n cells on [0, L] clustered alike toward both ends by a hyperbolic tangent, the cells
# at the ends w0 wide.
function clustered(L, n, w0)
    face(β, k) = L * (1 + tanh(β * (2k / n - 1)) / tanh(β)) / 2
    lo, hi = 1e-6, 20.0                                 # the end cells narrow as β grows
    for _ in 1:100
        β = (lo + hi) / 2
        face(β, 1) > w0 ? (lo = β) : (hi = β)
    end
    return [face((lo + hi) / 2, k) for k in 0:n]
end

# The spacing whose faces are f, ascending from 0: MAC2 puts face i at L s((i - 1)/N), and s
# interpolates f linearly between those points.
function faces_spacing(f)
    L, N = f[end], length(f) - 1
    return MappedSpacing(ξ -> begin
        k = clamp(floor(Int, ξ * N), 0, N - 1)
        t = ξ * N - k
        (f[k+1] + t * (f[k+2] - f[k+1])) / L
    end)
end

# The faces across the channel, n cells below the step's top and 2n above it, clustered toward the
# walls and both sides of y = 1: the cells at y = 0 and 9 a high and those either side of y = 1 b
# high (the halves of clustered's faces toward each end).
function y_faces(n, a, b)
    half(L, m, w0, w1) = [clustered(L, m, w0)[1:m÷2+1]; clustered(L, m, w1)[m÷2+2:end]]
    return [half(1.0, n, a, b); 1 .+ half(8.0, 2n, b, a)[2:end]]
end

# The faces of the grid for pb, refined level times by halving (level 0 is the coarsest): along x,
# cells w0 = 0.1/2^level wide either side of the step growing by 6% a cell toward the inflow (up to
# 4/2^level wide) and the outflow (up to 2/2^level), one more upstream if the count would be odd (MAC2
# takes even counts); along y, n = 10·2^level cells below the step's top and 2n above it, clustered
# toward the walls and both sides of y = 1, the cells there w0 wide too. ylevel gives y another
# level's faces, or y_faces's if a tuple (n, a, b).
function step_faces(pb; level = 0, ylevel = level)
    h = 0.5^level
    w0, r = 0.1h, 1.06^h
    down = widths(pb.downstream, w0, r, 2h)
    up = widths(pb.upstream, w0, r, 4h)
    isodd(length(up) + length(down)) && (up = widths(pb.upstream, w0, r, 4h; extra = 1))
    x = [0.0; cumsum(reverse(up)); pb.upstream .+ cumsum(down)]
    x[length(up)+1] = pb.upstream                      # the step's face on a grid line
    y = ylevel isa Tuple ? y_faces(ylevel...) : y_faces(10 * 2^ylevel, 0.1 * 0.5^ylevel, 0.1 * 0.5^ylevel)
    return (; x, y)
end

# MAC2 on that grid, with van Leer's limiter convecting the velocity: central differences leave
# wiggles in the channel's core that never settle.
function step_discretization(pb; level = 0, ylevel = level)
    f = step_faces(pb; level, ylevel)
    return MAC2(length(f.x) - 1, length(f.y) - 1; x = faces_spacing(f.x), y = faces_spacing(f.y), scheme = VanLeer())
end

# The time step of a level: the explicit schemes' viscous limit on its finest cells.
step_dt(level) = 0.02 * 0.5^level

# The velocity u at the cell centres of the vertical line x/H = s from the step (linear between the
# faces either side), over the fluid, with the centres' rows and heights.
function u_line(st, pb, s)
    g = st.grid
    xf = cell_faces(g).x
    x = pb.upstream + s
    i = clamp(searchsortedlast(xf, x), 1, g.Nx)
    t = (x - xf[i]) / (xf[i+1] - xf[i])
    js = [j for j in 2:g.Ny+1 if s > 0 || ICFD.cell_at(g.yaxis, j) > 1]
    return (j = js, y = [ICFD.cell_at(g.yaxis, j) for j in js], u = [(1 - t) * st.U[i, j] + t * st.U[i+1, j] for j in js])
end

# U_ref, the velocity at the channel's centreline y = 5 at x/H = −4, as the experiment's.
reference_velocity(st, pb) = (l = u_line(st, pb, -4.0); interp1(l.y, l.u, 5.0))

# The boundary layer on the channel's floor at x/H = −4: its momentum thickness θ, with the
# centreline velocity as the outer one, from the cells between the floor and the centreline, and
# Re_θ = U_ref θ/ν.
function momentum_thickness(st, pb)
    g, U = st.grid, reference_velocity(st, pb)
    l = u_line(st, pb, -4.0)
    θ = sum(ICFD.width(g.yaxis, j) * (u / U) * (1 - u / U) for (j, y, u) in zip(l.j, l.y, l.u) if y < 5)
    return (; θ, Reθ = U * θ / ICFD.viscosity(pb))
end

# The skin friction C_f = τ_w/(U_ref²/2) along the lower walls at x/H from the step: the channel's
# floor ahead of it (the block's top side) and the wall behind it, at the walls' nodes between cells.
# The step's face is found by its index, as its coordinate may come out a rounding error either side
# of the step's.
function skin_friction(st, pb)
    g, U = st.grid, reference_velocity(st, pb)
    xf = cell_faces(g).x
    i = argmin(abs.(xf .- pb.upstream))                # the step's face
    τ = [wall_shear_stress(st, pb, 1, :north); wall_shear_stress(st, pb, :south)[i:end]]
    return (x = [xf[2:i-1]; xf[i+1:end-1]] .- pb.upstream, cf = 2τ / U^2)
end

# The reattachment, x/H where the skin friction behind the step turns positive for good within 30H
# of it (linear between the nodes), past the recirculation (and any corner eddy at the step).
function reattachment(st, pb)
    c = skin_friction(st, pb)
    xr = NaN
    for k in eachindex(c.x)[1:end-1]
        0 < c.x[k] < 30 && c.cf[k] < 0 <= c.cf[k+1] && (xr = c.x[k] - c.cf[k] * (c.x[k+1] - c.x[k]) / (c.cf[k+1] - c.cf[k]))
    end
    return xr
end

# The model's Reynolds shear stress -u'v'/U_ref² = ν_t ∂u/∂y/U_ref² along the vertical line x/H = s
# from the step, at the cell centres of u_line: ν_t interpolated as u is, ∂u/∂y by differences
# between the centres either side (∂v/∂x, small beside it in the shear layer, left out).
function shear_stress_line(st, pb, s)
    g, U = st.grid, reference_velocity(st, pb)
    l = u_line(st, pb, s)
    νt = ICFD.eddy_viscosity(st, pb)                    # at the cell centres, Nx × Ny
    xc = cell_centres(g).x
    i = clamp(searchsortedlast(xc, pb.upstream + s), 1, g.Nx - 1)
    t = (pb.upstream + s - xc[i]) / (xc[i+1] - xc[i])
    n = length(l.y)
    τ = map(1:n) do m
        a, b = max(m - 1, 1), min(m + 1, n)
        ((1 - t) * νt[i, l.j[m]-1] + t * νt[i+1, l.j[m]-1]) * (l.u[b] - l.u[a]) / (l.y[b] - l.y[a]) / U^2
    end
    return (y = l.y, τ)
end

# The peak of -u'v'/U_ref² across the shear layer at each station behind the step, the model's and
# the measured, with their heights; the measured u'v' is in the profiles' file.
function stress_peaks(st, pb)
    x, y, _, uv = read_columns(joinpath(DATA, "driver_seegmiller_profiles.csv"))
    return Dict(s => begin
                    l = shear_stress_line(st, pb, s)
                    k, m = argmax(l.τ), argmax(-uv[x .== s])
                    (τ = l.τ[k], y = l.y[k], measured = -uv[x .== s][m], ymeasured = y[x .== s][m])
                end for s in STATIONS[2:end])
end

# A run's u/U_ref at the measured heights of each station, and the largest deviation from the
# measurements there.
function profile_deviations(st, pb, data = measured_profiles())
    U = reference_velocity(st, pb)
    return Dict(s => begin
                    l = u_line(st, pb, s)
                    u = [interp1(l.y, l.u, y) / U for y in data[s].y]
                    (; u, dev = maximum(abs, u - data[s].u))
                end for s in STATIONS)
end
