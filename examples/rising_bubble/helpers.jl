# Helpers of the rising bubble example, shared by rising_bubble.jl and the CI check test.jl.
using IncompressibleCFD

# The benchmark's time series from the FEATFLOW site, which rising_bubble.jl downloads into data/
# on its first run (the site states no licence, so the repository does not store them): for each
# case, the finest mesh of each group, TP2D (Dortmund), FreeLIFE (Lausanne) and MooNMD (Magdeburg).
const DATA = joinpath(@__DIR__, "data")
const FEATFLOW = "https://wwwold.mathematik.tu-dortmund.de/~featflow/media/bubble/quantities/"
const GROUPS = (1 => ("TP2D", (7, 8)), 2 => ("FreeLIFE", (3, 3)), 3 => ("MooNMD", (4, 4)))
data_files() = [(case = c, group = name, file = "c$(c)g$(g)l$(levels[c]).txt", url = FEATFLOW * "c$(c)g$(g)l$(levels[c]).txt")
                for c in (1, 2) for (g, (name, levels)) in GROUPS]
has_data(dir = DATA) = all(f -> isfile(joinpath(dir, f.file)), data_files())

# A data file's rows, each the time, the bubble's area, its circularity, the height of its centre of
# mass and its rise velocity; numbers only, any other line skipped.
function read_series(path)
    rows = NTuple{5, Float64}[]
    for line in eachline(path)
        v = tryparse.(Float64, split(line))
        length(v) == 5 && all(x -> x !== nothing && isfinite(x), v) && push!(rows, Tuple(v))
    end
    return (t = first.(rows), circ = getindex.(rows, 3), yc = getindex.(rows, 4), vc = getindex.(rows, 5))
end

# The benchmark's quantities from a time series, over t ≤ 3 (MooNMD's series of case 2 runs on to
# t = 4): the least circularity and its time, the rise velocity's peaks (the largest before t = 1.5,
# and for the second case the largest after it) and their times, and the centre of mass's height
# at t = 3, or the last time before it.
function benchmark(s; second_peak = false)
    upto3 = findall(t -> t <= 3.0 + 1e-9, s.t)
    kc = upto3[argmin(s.circ[upto3])]
    early = findall(<(1.5), s.t)
    k1 = early[argmax(s.vc[early])]
    late = findall(t -> 1.5 <= t <= 3.0 + 1e-9, s.t)
    k2 = second_peak && !isempty(late) ? late[argmax(s.vc[late])] : 0
    kend = last(upto3)
    return (c_min = s.circ[kc], t_c = s.t[kc], v1 = s.vc[k1], t_v1 = s.t[k1],
            v2 = k2 == 0 ? NaN : s.vc[k2], t_v2 = k2 == 0 ? NaN : s.t[k2], yc = s.yc[kend])
end

# Case 2's quantities over t ≤ 2, as Aland & Voigt (2012) compare them (the groups' series part
# later): the circularity at t = 2 (its least over t ≤ 2), the peak rise velocity and its time, and
# the centre of mass's height at t = 2.
function early_benchmark(s)
    k = findall(t -> t <= 2.0 + 1e-9, s.t)
    kv = k[argmax(s.vc[k])]
    return (c2 = s.circ[last(k)], v = s.vc[kv], t_v = s.t[kv], yc2 = s.yc[last(k)])
end

# Aland & Voigt's (2012) Model 3 (Abels, Garcke & Grün's, whose momentum carries the mass flux
# J·∇u as here), finite elements with ε = 0.005 at the interface: case 1 from their Table V (the
# least circularity and its time, the peak rise velocity and its time, y_c(3)); case 2 from their
# Table XII over t ≤ 2 (the circularity at t = 2, the peak rise velocity and its time, and the
# centre of mass's height in its last column, which is at t = 2: the reference there, 0.9154, is
# MooNMD's at t = 2). Their mobility is γ(c² - 1)² with γ = 5e-6.
const ALAND_VOIGT = (case1 = (c_min = 0.9045, t_c = 1.9460, v1 = 0.2401, t_v1 = 0.9460, yc = 1.0785),
                     case2 = (c2 = 0.6722, v = 0.2490, t_v = 0.7540, yc2 = 0.9098))

# The φ = 0 contour by marching squares over the cell centres of N × 2N cells, each segment oriented
# with the bubble (φ < 0) on its left: its length and the area it encloses. Beyond the box φ is
# taken as 1, the fluid around, so that the contour closes even where the bubble's fluid reaches
# the walls.
function contour(φ, N)
    h = 1 / N
    P = A = 0.0
    xc(i) = (i - 1.5) * h
    ϕ(i, j) = 2 <= i <= N + 1 && 2 <= j <= 2N + 1 ? φ[i, j] : 1.0
    for j in 1:2N+1, i in 1:N+1
        f = (ϕ(i, j), ϕ(i + 1, j), ϕ(i + 1, j + 1), ϕ(i, j + 1))
        x = (xc(i), xc(i + 1), xc(i + 1), xc(i))
        y = (xc(j), xc(j), xc(j + 1), xc(j + 1))
        pts = NTuple{2, Float64}[]
        for k in 1:4
            k2 = k % 4 + 1
            if (f[k] < 0) != (f[k2] < 0)
                s = f[k] / (f[k] - f[k2])
                push!(pts, (x[k] + s * (x[k2] - x[k]), y[k] + s * (y[k2] - y[k])))
            end
        end
        gx, gy = (f[2] + f[3] - f[1] - f[4]) / 2h, (f[3] + f[4] - f[1] - f[2]) / 2h
        segs = length(pts) == 2 ? ((pts[1], pts[2]),) :
               length(pts) == 4 ? (sum(f) < 0 ? ((pts[1], pts[2]), (pts[3], pts[4])) : ((pts[1], pts[4]), (pts[2], pts[3]))) : ()
        for (p, q) in segs
            dx, dy = q[1] - p[1], q[2] - p[2]
            -dy * gx + dx * gy > 0 && ((p, q) = (q, p))      # ∇φ points to the segment's right
            P += hypot(dx, dy)
            A += (p[1] * q[2] - q[1] * p[2]) / 2
        end
    end
    return P, A
end

# The bubble's centre of mass and rise velocity, weighted by its fraction (1 - φ)/2, and its
# circularity π d_a / P_b, the perimeter of the circle of its area over its own, both of the φ = 0
# contour.
function bubble_quantities(st::Fields, N)
    φ, V, h = st.C.φ, st.V, 1 / N
    w = yc = vc = 0.0
    for j in 2:2N+1, i in 2:N+1
        b = (1 - clamp(φ[i, j], -1, 1)) / 2
        w += b
        yc += b * (j - 1.5) * h
        vc += b * (V[i, j-1] + V[i, j]) / 2
    end
    P, A = contour(φ, N)
    return (yc = yc / w, vc = vc / w, circ = 2sqrt(π * A) / P)
end

# The same with a volume fraction c, the fluid around c = 1 and the bubble c = 0: weighted by 1 - c,
# the circularity of the bubble's volume and the length of the interface's segments. The segments
# give a circle's perimeter within 0.3% on 32 × 64 cells, unless the circle runs nearly along cells'
# sides, as the bubble does at first: centred at a node with a radius of whole cells, its perimeter
# falls short by 1.5 cells, its circularity 1.028 on 32 × 64 cells and 1.014 on 64 × 128. With
# name = :ψ, the same of a level set ψ, clamped to [0, 1], and its 0.5-contour.
function vof_quantities(st::Fields, pb, N, name = :c)
    C, V, h = st.C[name], st.V, 1 / N
    w = yc = vc = 0.0
    for j in 2:2N+1, i in 2:N+1
        b = 1 - clamp(C[i, j], 0, 1)
        w += b
        yc += b * (j - 1.5) * h
        vc += b * (V[i, j-1] + V[i, j]) / 2
    end
    P = sum(((p, q),) -> hypot(q[1] - p[1], q[2] - p[2]), interface_segments(st, pb, name))
    return (yc = yc / w, vc = vc / w, circ = 2sqrt(π * w * h^2) / P)
end

# The bubble of `case` on N × 2N cells by RK3-CN at its default step from rest to tend, its
# quantities recorded every 0.01: with a phase field, the interface 2ε wide for ε = 2h and the
# mobility M, with vof = true a volume fraction, or with level_set = true a conservative level set.
function run_bubble(case, N; mobility = 1e-5, tend = 3.0, vof = false, level_set = false)
    pb = vof || level_set ? RisingBubble(; case, vof, level_set) : RisingBubble(; case, width = 2 / N, mobility)
    t, circ, yc, vc = Float64[], Float64[], Float64[], Float64[]
    next = Ref(0.0)
    function record(st, τ, it)
        τ >= next[] - 1e-9 || return nothing
        q = vof ? vof_quantities(st, pb, N) : level_set ? vof_quantities(st, pb, N, :ψ) : bubble_quantities(st, N)
        push!(t, τ); push!(circ, q.circ); push!(yc, q.yc); push!(vc, q.vc)
        next[] += 0.01
        return nothing
    end
    s = simulate(pb, MAC2(N, 2N), RK3CN(); tend, callback = record)
    return (; s, series = (; t, circ, yc, vc))
end
