# Helpers of the static drop example: the runs, with a phase field, a volume fraction and a level
# set, the drop's radius, its Laplace pressure, and the largest velocity.
using IncompressibleCFD

interior(A) = view(A, 2:size(A, 1)-1, 2:size(A, 2)-1)

# φ at the drop's centre and in the box's corner cell, inside and outside the drop.
phases(st) = (φ = interior(st.C.φ); (φ[(size(φ, 1) + 1) ÷ 2, (size(φ, 2) + 1) ÷ 2], φ[1, 1]))

# The radius of the circle with the drop's area, ∫ (φ - φ_out)/(φ_in - φ_out), φ_in and φ_out the
# values φ takes inside and outside the drop: near a curved interface φ shifts off ±1 by O(ε/R), so
# (1 + φ)/2 would count a sliver of the outside fluid as the drop's.
function drop_radius(st)
    g, (φin, φout) = st.grid, phases(st)
    φ = interior(st.C.φ)
    area = sum((φ[i, j] - φout) / (φin - φout) * IncompressibleCFD.width(g.xaxis, i + 1) *
               IncompressibleCFD.width(g.yaxis, j + 1) for i in axes(φ, 1), j in axes(φ, 2))
    return sqrt(area / π)
end

# The pressure at the drop's centre less that in the corner cell.
function laplace_pressure(st)
    P = size(st.P) == size(first(st.C)) ? interior(st.P) : st.P
    return P[(size(P, 1) + 1) ÷ 2, (size(P, 2) + 1) ÷ 2] - P[1, 1]
end

max_velocity(st) = max(maximum(abs, st.U), maximum(abs, st.V))

# The drop on N × N cells, the interface 2ε wide for ε = c h, with RK3CN from the flat-interface
# profile to a residual of tol. Returns the problem, the solution and the largest velocity over the
# run.
function run_drop(N; c = 2.0, mobility = 1e-2, tol = 1e-10)
    pb = StaticDrop(width = c / N, mobility = mobility)
    peak = Ref(0.0)
    s = simulate(pb, MAC2(N), RK3CN(); tol, maxit = 10^7, callback = (st, t, it) -> (peak[] = max(peak[], max_velocity(st))))
    return pb, s, peak[]
end

# The drop as a volume fraction on N × N cells, or with level_set = true a conservative level set,
# its fluids of density 1 or, with `fluids`, of their own, with RK3CN at its default step from the
# fractions of the circle, or its profile, to tend. Returns the problem, the solution and the
# largest velocity over the run.
function run_vof_drop(N; fluids = nothing, tend = 2.0, level_set = false)
    pb = StaticDrop(; vof = !level_set, level_set, fluids)
    peak = Ref(0.0)
    s = simulate(pb, MAC2(N), RK3CN(); tend, callback = (st, t, it) -> (peak[] = max(peak[], max_velocity(st))))
    return pb, s, peak[]
end
