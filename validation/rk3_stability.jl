using NSCavity
import Printf: @printf

# Stability margin of the RK3 / RK3CN default steps (rk_safety) on the cavity: the largest
# multiple of the default dt that still runs stably from an impulsive start, i.e. stays finite
# and still decays (residual < 0.05 at t = T), so a bounded limit cycle counts as unstable.
# These are the worst cases of the sweeps behind rk_safety (N = 32-256, Re = 100-1000); the
# N = 256 cases (RK3CN + van Leer at Re = 1000 and + Blend(1.0) at Re = 100: 1.75x) are left
# out to keep the run to a few minutes.
const CASES = [(RK3(),   Central(),   100.0,  64),
               (RK3(),   VanLeer(),   353.0, 128),
               (RK3(),   Blend(1.0),  353.0, 128),
               (RK3(),   Minmod(),    353.0, 128),
               (RK3CN(), Central(),   177.0,  64),
               (RK3CN(), VanLeer(),  1000.0, 128),
               (RK3CN(), Blend(1.0),  100.0, 128),
               (RK3CN(), Minmod(),    353.0, 128)]

function margin(ts, scheme, Re, N; ladder = (1.0, 1.2, 1.3, 1.4, 1.7, 2.0, 2.5, 3.0))
    dt0 = NSCavity.stable_dt(Grid(N), NSCavity.Params(Re = Re), ts, scheme)
    T = Re >= 1000 ? 30.0 : 20.0
    best = 0.0
    for m in ladder
        ok = try
            solve_cavity(N = N, Re = Re, scheme = scheme, tscheme = ts, dt = m * dt0, tend = T).residual < 0.05
        catch err
            err isa ErrorException || rethrow()
            false                                # diverged
        end
        ok || break
        best = m
    end
    return best
end

println("scheme  convection   Re      N     stable up to (x default dt)")
for (ts, scheme, Re, N) in CASES
    @printf("%-7s %-12s %-7g %-5d %.1f\n", nameof(typeof(ts)), string(scheme), Re, N, margin(ts, scheme, Re, N))
    flush(stdout)
end
