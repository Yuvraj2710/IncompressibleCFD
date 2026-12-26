using IncompressibleCFD
import Printf: @printf, @sprintf
const ICFD = IncompressibleCFD

# Verification of the DGSEM (src/dgsem/) against the manufactured solution, all errors maxima over
# the nodes (L∞):
#   1. its operators applied to the manufactured velocity: the truncation errors of the convection
#      ∇·(u ⊗ u) (order p expected, that of the interpolant's derivative) and of the SIPG Laplacian
#      (order p - 1), and the error of the implicit viscous solve (I - cL)u = f (order p + 1);
#   2. the steady manufactured flow, by h (K elements per side) and by p;
#   3. each time scheme's temporal order;
#   4. the steady manufactured flow on 2:1 rectangles in both orientations, by h.

# The exact terms of the manufactured velocity (A = 1) at the velocity nodes of the mesh m.
function exact_terms(m, pb)
    terms = map(CartesianIndices((m.x.N, m.y.N))) do I
        x, y = ICFD.nodexy(m, Tuple(I)...)
        Sx, Sx1, Sx2, Sx3 = ICFD.mms_S(pb, x, pb.Lx)
        Sy, Sy1, Sy2, Sy3 = ICFD.mms_S(pb, y, pb.Ly)
        u, v = Sx * Sy1, -Sx1 * Sy
        (; u, v, cu = u * Sx1 * Sy1 + v * Sx * Sy2, cv = -u * Sx2 * Sy - v * Sx1 * Sy1,
           lu = Sx2 * Sy1 + Sx * Sy3, lv = -(Sx3 * Sy + Sx1 * Sy2))
    end
    return map(k -> getfield.(terms, k), (u = :u, v = :v, cu = :cu, cv = :cv, lu = :lu, lv = :lv))
end

maxerr(A, B, a, b) = max(maximum(abs, A .- a), maximum(abs, B .- b))

function operator_errors(K, p, pb; c = 0.01)
    d = DGSEM(K, p)
    st, ws = ICFD.initial_state(d, pb), ICFD.workspace(d, pb, RK3CN())
    ex = exact_terms(st.mesh, pb)
    C, L = (similar(st.U), similar(st.V)), (similar(st.U), similar(st.V))
    ICFD.convection!(C, d, ws, st, pb, 0.0)
    ICFD.laplacian!(L, d, ws, st, pb, 0.0)
    st.U .= ex.u .- c .* ex.lu
    st.V .= ex.v .- c .* ex.lv
    ICFD.implicit_viscous!(d, ws, st, c, pb, 0.0)
    return (convection = maxerr(C..., ex.cu, ex.cv), laplacian = maxerr(L..., ex.lu, ex.lv),
            viscous_solve = maxerr(st.U, st.V, ex.u, ex.v))
end

orders(e, ns) = [log(e[k-1] / e[k]) / log(ns[k] / ns[k-1]) for k in 2:length(e)]
row(name, e, o) = @printf("    %-14s L∞ %s   order %s\n", name, join((@sprintf("%.2e", x) for x in e), " "),
                          join((@sprintf("%5.2f", x) for x in o), " "))

function operators(; Ks = (2, 4, 8, 16), ps = (2, 3, 4, 5))
    pb = ManufacturedSolution(generic = true)
    println("1. Operators on the generic manufactured velocity, K = $Ks")
    for p in ps
        es = [operator_errors(K, p, pb) for K in Ks]
        println("  p = $p")
        for k in (:convection, :laplacian, :viscous_solve)
            e = getfield.(es, k)
            row(string(k), e, orders(e, Ks))
        end
    end
end

# The generic flow, at Re = 10, settles in fewer steps, so it is refined further.
function steady(; ps = (2, 3, 4), pmax = 8)
    for (pb, tag, Ks) in ((ManufacturedSolution(), "default, Re = 100", (2, 4, 8, 16)),
                          (ManufacturedSolution(Re = 10.0, generic = true), "generic, Re = 10", (4, 8, 16, 32)))
        println("\n2. Steady manufactured flow ($tag), RK3CN, by h: K = $Ks")
        for p in ps
            r = mms_convergence(K -> DGSEM(K, p), Ks; pb)
            println("  p = $p")
            row("velocity", r.eu, r.order_u)
            row("pressure", r.ep, r.order_p)
        end
        println("  by p, K = 4: p = 1:$pmax")
        e = [let d = DGSEM(4, p), s = simulate(pb, d, RK3CN(); tol = 1e-10)
                 (ICFD.velocity_error(d, s.state, pb, s.t), ICFD.pressure_error(d, s.state, pb, s.t))
             end for p in 1:pmax]
        @printf("    %-14s L∞ %s\n", "velocity", join((@sprintf("%.2e", x[1]) for x in e), " "))
        @printf("    %-14s L∞ %s\n", "pressure", join((@sprintf("%.2e", x[2]) for x in e), " "))
    end
end

function temporal()
    println("\n3. Temporal orders (transient manufactured flow, T = 0.5, steps T/n from the default down)")
    for (d, schemes) in ((DGSEM(4, 3), (Euler(), AB2(), RK3(), RK3CN())), (DGSEM(8, 3), (RK3CN(),)))
        for ts in schemes
            r = mms_temporal_order(d, ts)
            @printf("  K = %d, p = 3, %-6s n = %s  L∞ %s   order %s\n", d.Kx, nameof(typeof(ts)), r.ns,
                    join((@sprintf("%.2e", x) for x in r.e), " "), join((@sprintf("%5.2f", x) for x in r.order), " "))
            @printf("  %-30s pressure  L∞ %s   order %s\n", "", join((@sprintf("%.2e", x) for x in r.ep), " "),
                    join((@sprintf("%5.2f", x) for x in r.order_p), " "))
        end
    end
end

# The generic flow at Re = 10 on Lx x Ly = 2 x 1 and 1 x 2 (above Re ≈ 17 it is no longer stable on
# a 2:1 rectangle, studies/mms_stability.jl), with K square elements across the short side, or K x K
# elements of aspect ratio 2.
function rectangles(; ps = (2, 3, 4), Ks = (4, 8, 16))
    println("\n4. Steady generic manufactured flow (Re = 10) on rectangles, RK3CN, by h: K = $Ks")
    for p in ps, (Lx, Ly) in ((2.0, 1.0), (1.0, 2.0))
        pb = ManufacturedSolution(Re = 10.0, Lx = Lx, Ly = Ly, generic = true)
        for (kind, make) in (("square", K -> DGSEM(round(Int, Lx * K), round(Int, Ly * K), p)),
                             ("2:1", K -> DGSEM(K, K, p)))
            r = mms_convergence(make, Ks; pb)
            @printf("  p = %d, %g x %g, %s elements\n", p, Lx, Ly, kind)
            row("velocity", r.eu, r.order_u)
            row("pressure", r.ep, r.order_p)
        end
    end
end

# All four parts, or those named on the command line: operators, steady, temporal, rectangles.
parts = isempty(ARGS) ? ["operators", "steady", "temporal", "rectangles"] : ARGS
"operators" in parts && operators()
"steady" in parts && steady()
"temporal" in parts && temporal()
"rectangles" in parts && rectangles()
