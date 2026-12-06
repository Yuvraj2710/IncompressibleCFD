using IncompressibleCFD

# Wall time to a steady state with each time scheme, at its default stable dt. All three
# reach the same discrete steady solution (checked against AB2), so only the cost differs.
function time_schemes(; cases = [(Re = 100.0,  scheme = Central(), tol = 1e-6),
                                 (Re = 1000.0, scheme = VanLeer(), tol = 1e-5)],
                        Ns = [64, 128])
    for ts in (AB2(), RK3(), RK3CN())               # compile before timing
        solve_cavity(N = 16, Re = 100.0, scheme = VanLeer(), tscheme = ts, tol = 1e-2)
        solve_cavity(N = 16, Re = 100.0, scheme = Central(), tscheme = ts, tol = 1e-2)
    end
    println("Re      convection  N     scheme  dt         steps     time (s)  speed-up  max|du| vs AB2")
    for c in cases, N in Ns
        base = nothing
        for ts in (AB2(), RK3(), RK3CN())
            t = @elapsed s = solve_cavity(N = N, Re = c.Re, scheme = c.scheme, tscheme = ts, tol = c.tol)
            base === nothing && (base = (t = t, u = s.u_cl))
            println(rpad(Int(c.Re), 8), rpad(nameof(typeof(c.scheme)), 12), rpad(N, 6),
                    rpad(nameof(typeof(ts)), 8), rpad(round(s.dt, sigdigits = 3), 11), rpad(s.iters, 10),
                    rpad(round(t, digits = 1), 10), rpad(string(round(base.t / t, digits = 1), "x"), 10),
                    round(maximum(abs, s.u_cl .- base.u), sigdigits = 2))
        end
    end
end

time_schemes()
