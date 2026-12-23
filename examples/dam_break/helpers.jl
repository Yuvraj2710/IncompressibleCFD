# Helpers of the dam break example, shared by dam_break.jl and the CI check test.jl: Martin & Moyce's
# (1952) measurements, the surge front and the residual column of a state, and the run.
using IncompressibleCFD

# Martin & Moyce's plane collapse with n² = 2, the column of base a = 2¼ in, the means of their
# records: from Table 2 (p. 317), the surge front Z = z/a against T = n t √(g/a), the times of every
# record normalized to T = 1.19 at Z = 1.44, up to Z = 4.11 (the tank here ends at Z = 5); from
# Table 6 (p. 320), the residual column's height H = η/(n²a) against τ = t √(g/a), τ = 0 when the
# heater current that released the column was applied (the motion began at or before τ = 0.16).
const FRONT = (Z = [1.11, 1.22, 1.44, 1.67, 1.89, 2.11, 2.33, 2.56, 2.78, 3.00, 3.22, 3.44, 3.67, 3.89, 4.11],
               T = [0.41, 0.84, 1.19, 1.43, 1.63, 1.83, 1.98, 2.20, 2.32, 2.51, 2.65, 2.83, 2.97, 3.11, 3.33])
const COLUMN = (H = [0.94, 0.89, 0.83, 0.78, 0.72, 0.67, 0.61, 0.56, 0.50, 0.44, 0.39],
                τ = [0.56, 0.77, 0.93, 1.08, 1.28, 1.46, 1.66, 1.84, 2.00, 2.21, 2.45])

# The surge front, the length of water along the bottom row of cells (in units of a, Z), and the
# residual column's height, that of the water in the column of cells along the west wall over the
# column's initial height 2a (H): of the volume fraction c, or of the level set ψ.
front(st, name = :c) = (C = st.C[name]; st.grid.dx * sum(@view C[2:end-1, 2]))
column_height(st, name = :c) = (C = st.C[name]; st.grid.dy * sum(@view C[2, 2:end-1]) / 2)

# Linear interpolation of the samples ys at ascending xs.
function interpolate(xs, ys, x)
    k = clamp(searchsortedlast(xs, x), 1, length(xs) - 1)
    s = (x - xs[k]) / (xs[k+1] - xs[k])
    return (1 - s) * ys[k] + s * ys[k+1]
end

# The column's collapse on 2N × N cells by RK3CN at its default step from rest to tend, convected
# with van Leer's limiter, the water a volume fraction or, with level_set = true, a conservative
# level set: the front and the residual column recorded every 0.01.
function run_dam(N; tend = 2.5, level_set = false)
    pb = DamBreak(; level_set)
    name = level_set ? :ψ : :c
    t, Z, H = Float64[], Float64[], Float64[]
    next = Ref(0.0)
    function record(st, τ, it)
        τ >= next[] - 1e-9 || return nothing
        push!(t, τ); push!(Z, front(st, name)); push!(H, column_height(st, name))
        next[] += 0.01
        return nothing
    end
    s = simulate(pb, MAC2(2N, N; scheme = VanLeer()), RK3CN(); tend, callback = record)
    return (; s, t, Z, H)
end

# When the samples ys at the times ts first reach y, interpolated linearly; NaN if they do not.
function reaching(ts, ys, y)
    k = findfirst(>=(y), ys)
    k === nothing && return NaN
    k == 1 && return ts[1]
    return ts[k-1] + (y - ys[k-1]) / (ys[k] - ys[k-1]) * (ts[k] - ts[k-1])
end

# The run's front at Martin & Moyce's T, its residual column at their τ, and the times T at which
# its front reached their Z.
compare(r) = (Z = [interpolate(sqrt(2) .* r.t, r.Z, T) for T in FRONT.T], H = [interpolate(r.t, r.H, τ) for τ in COLUMN.τ],
              T = [sqrt(2) * reaching(r.t, r.Z, Z) for Z in FRONT.Z])
