using IncompressibleCFD
import Printf: @printf

# Stability margins of the DGSEM's default steps (dg_safety, src/dgsem/dgsem.jl) on the cavity: the
# largest multiple of the default dt that still runs stably from an impulsive start, i.e. stays
# finite and still decays (residual < 0.05 at t = T), so a bounded limit cycle counts as unstable.
# These are the worst cases of the sweep behind dg_safety (K = 4-16, p = 3-7, Re = 100 and 1000):
# the explicit schemes where viscosity limits their steps (Re = 100, p = 3), and RK3CN, whose step
# convection limits, at Re = 1000.
const CASES = [(Euler(), 100.0, 8, 3), (AB2(), 100.0, 8, 3), (RK3(), 100.0, 8, 3), (RK3(), 100.0, 16, 3),
               (RK3CN(), 1000.0, 8, 3), (RK3CN(), 1000.0, 16, 3)]

function margin(d, ts, Re; ladder = (1.0, 1.2, 1.4, 1.7, 2.0, 2.5, 3.0))
    pb = LidDrivenCavity(Re = Re)
    dt0 = IncompressibleCFD.stable_dt(d, pb, ts)
    T = Re >= 1000 ? 30.0 : 20.0
    best = 0.0
    for m in ladder
        ok = try
            simulate(pb, d, ts; dt = m * dt0, tend = T).residual < 0.05
        catch err
            err isa ErrorException || rethrow()
            false                                # diverged
        end
        ok || break
        best = m
    end
    return best
end

println("scheme  Re      K   p   stable up to (x default dt)")
for (ts, Re, K, p) in CASES
    @printf("%-7s %-7g %-3d %-3d %.1f\n", nameof(typeof(ts)), Re, K, p, margin(DGSEM(K, p), ts, Re))
    flush(stdout)
end
