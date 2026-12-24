# Helpers of the cavity's first Hopf bifurcation, shared by cavity_hopf.jl and the CI check test.jl:
# a run continued from another's state, the probes, and the rate and frequency of a damped or growing
# oscillation in a probe's signal. They use examples/common.jl's bilinear and origin.
using IncompressibleCFD
const ICFD = IncompressibleCFD

# The cavity at Re started from another run's velocity, on this grid or another: each face's velocity
# bilinear in the other run's faces, ghosts included, so that a coarse grid's flow starts a finer
# one and a run can go on at another Re.
struct ContinuedCavity <: Problem
    cavity::LidDrivenCavity
    U::Matrix{Float64}
    V::Matrix{Float64}
end
ContinuedCavity(Re, st) = ContinuedCavity(LidDrivenCavity(Re = Re), copy(st.U), copy(st.V))
for f in (:domain, :viscosity, :velocity_scale, :ramp_time)
    @eval ICFD.$f(p::ContinuedCavity) = ICFD.$f(p.cavity)
end
ICFD.lid_speed(p::ContinuedCavity, t) = ICFD.lid_speed(p.cavity, t)
ICFD.has_initial_velocity(::ContinuedCavity) = true
function ICFD.initial_velocity(p::ContinuedCavity, x, y)
    h = 1 / (size(p.U, 1) - 1)                       # the other run's cells, on the unit square
    return (bilinear(p.U, h, h, x, y; origin(:U, h, h)...), bilinear(p.V, h, h, x, y; origin(:V, h, h)...))
end

# Where the probes sample u: near the cavity's lower corners and its upper left one.
const PROBES = ((0.0625, 0.0625), (0.9375, 0.0625), (0.0625, 0.9375))

# The cavity at Re on N × N cells by RK3-CN at its default step, from rest or from the state `from`
# of another run, to tend: the times and u at the probes every `every` steps, and the final state.
function run_cavity(Re, N; tend, from = nothing, every = 5)
    pb = from === nothing ? LidDrivenCavity(Re = Re) : ContinuedCavity(Re, from)
    h = 1 / N
    t, u = Float64[], [Float64[] for _ in PROBES]
    cb = (st, s, it) -> begin
        it % every == 0 || return
        push!(t, s)
        for (k, (x, y)) in enumerate(PROBES)
            push!(u[k], bilinear(st.U, h, h, x, y; origin(:U, h, h)...))
        end
    end
    r = simulate(pb, MAC2(N), RK3CN(); tend, callback = cb)
    return (; t, u, state = r.state, steps = r.iters)
end

# The growth rate σ and angular frequency ω of the oscillation u ~ e^{σt} cos(ωt + φ) in the samples
# u at the uniform times t between ta and tb: the second difference takes out the slowly drifting
# mean (a real mode decaying at a rate α keeps a share α²/ω² of its amplitude); its maxima, each at
# the vertex of the parabola through it and its neighbours, give ω from their spacing and σ from the
# least-squares slope of their logarithms. It returns these and the maxima, their times and values.
function oscillation(t, u; ta = t[1], tb = t[end])
    h = t[2] - t[1]
    d = [(u[k+1] - 2u[k] + u[k-1]) / h^2 for k in 2:length(u)-1]
    td = t[2:end-1]
    tk, yk = Float64[], Float64[]
    for k in 2:length(d)-1
        (ta <= td[k] <= tb && d[k] > 0 && d[k] > d[k-1] && d[k] >= d[k+1]) || continue
        a, b, c = d[k-1], d[k], d[k+1]
        s = (a - c) / (2 * (a - 2b + c))
        push!(tk, td[k] + s * h); push!(yk, b - (a - c) * s / 4)
    end
    length(tk) >= 3 || return (σ = NaN, ω = NaN, t = tk, d = yk)
    m = length(tk)
    T = (tk[end] - tk[1]) / (m - 1)
    tm, lm = sum(tk) / m, sum(log, yk) / m
    σ = sum((tk .- tm) .* (log.(yk) .- lm)) / sum((tk .- tm) .^ 2)
    return (σ = σ, ω = 2π / T, t = tk, d = yk)
end
