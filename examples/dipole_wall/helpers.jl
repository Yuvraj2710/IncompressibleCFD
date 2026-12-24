# Helpers of the dipole–wall collision, shared by dipole_wall.jl and the CI check test.jl: Clercx
# & Bruneau's values, the kinetic energy and the enstrophy of a MAC2 state, a time series' value at a
# time and its maxima, and a run that records them.
using IncompressibleCFD

# Clercx & Bruneau's (2006) maxima of the enstrophy, their times and values, for the normal
# collision, from their spectral runs, as Lam (2018, Table 1) quotes them (see the README).
const REFERENCE = Dict(625 => (t1 = 0.3711, Ω1 = 933.6, t2 = 0.6479, Ω2 = 305.2),
                       1250 => (t1 = 0.3414, Ω1 = 1899.0, t2 = 0.6162, Ω2 = 725.3),
                       2500 => (t1 = 0.3279, Ω1 = 3313.0, t2 = 0.6089, Ω2 = 1418.0),
                       5000 => (t1 = 0.3234, Ω1 = 5536.0, t2 = 0.6035, Ω2 = 3733.0))
# and their kinetic energy and enstrophy at Re = 2500 at three times (their Table 5, as Lam's Table 2
# quotes it), the enstrophy halved from their ∫ω² to ½∫ω²
const TABLE5 = (t = (0.25, 0.5, 0.75), E = (1.8509, 1.5416, 1.3262), Ω = (1456.4, 1841.0, 1616.2) ./ 2)

# The kinetic energy ½∫|u|² of a MAC2 state: each face's velocity squared times its cell, the
# faces on the walls carrying none.
function kinetic_energy(st)
    g, U, V = st.grid, st.U, st.V
    s = 0.0
    for j in 2:g.Ny+1, i in 2:g.Nx
        s += U[i, j]^2
    end
    for j in 2:g.Ny, i in 2:g.Nx+1
        s += V[i, j]^2
    end
    return 0.5 * s * g.dx * g.dy
end

# The enstrophy ½∫ω² by the trapezoidal rule over the vertices, the vorticity there from the faces
# on either side, with the ghosts on the walls (first order there, a half weight's share of the sum).
function enstrophy(st)
    g, U, V = st.grid, st.U, st.V
    dx, dy = g.dx, g.dy
    s = 0.0
    for j in 1:g.Ny+1, i in 1:g.Nx+1
        w = (V[i+1, j] - V[i, j]) / dx - (U[i, j+1] - U[i, j]) / dy
        s += (i == 1 || i == g.Nx + 1 ? 0.5 : 1.0) * (j == 1 || j == g.Ny + 1 ? 0.5 : 1.0) * w^2
    end
    return 0.5 * s * dx * dy
end

# The samples f at the times t, increasing, interpolated linearly to the time s within them.
function at_time(t, f, s)
    k = clamp(searchsortedlast(t, s), 1, length(t) - 1)
    a = (s - t[k]) / (t[k+1] - t[k])
    return (1 - a) * f[k] + a * f[k+1]
end

# The largest local maximum of the samples f at the times t within [a, b], (t = …, f = …) at the
# vertex of the parabola through it and its neighbours; NaNs if there is none.
function peak(t, f, a, b)
    ks = [k for k in 2:length(t)-1 if a <= t[k] <= b && f[k] > f[k-1] && f[k] >= f[k+1]]
    isempty(ks) && return (t = NaN, f = NaN)
    k = ks[argmax(f[ks])]
    y0, y1, y2 = f[k-1], f[k], f[k+1]
    d = y0 - 2y1 + y2
    s = iszero(d) ? 0.0 : (y0 - y2) / (2d)
    return (t = t[k] + s * (t[k+1] - t[k]), f = y1 - (y0 - y2) * s / 4)
end

# The collision at Re on N × N cells by RK3-CN at its default step, to tend: the times, kinetic
# energies and enstrophies after every step, and the first and second maxima of the enstrophy, the
# first in [0.2, 0.5] and the second in [0.5, 0.8].
function run_dipole(Re, N; tend = 1.0)
    pb = DipoleWallCollision(Re = Re)
    t, E, Ω = [0.0], Float64[], Float64[]
    st0 = IncompressibleCFD.initial_state(MAC2(N), pb)
    push!(E, kinetic_energy(st0)); push!(Ω, enstrophy(st0))
    r = simulate(pb, MAC2(N), RK3CN(); tend, callback = (st, s, it) -> (push!(t, s); push!(E, kinetic_energy(st)); push!(Ω, enstrophy(st))))
    return (; t, E, Ω, first = peak(t, Ω, 0.2, 0.5), second = peak(t, Ω, 0.5, 0.8), steps = r.iters, state = r.state)
end
