# Accuracy and order gate against the Botella & Peyret (1998) spectral benchmark at
# Re = 1000, read from the reference files validation/botella_peyret.jl also uses (that
# script runs the full N = 64..256 study). Observed: Linf ~0.021 (u) and ~0.029 (v) at
# N = 64, convergence order ~1.9 (u) and ~1.7 (v) from N = 32.
@testset "van Leer converges to Botella & Peyret (1998) at Re = 1000" begin
    function reference(name)                         # two-column CSV with a header row
        path = joinpath(@__DIR__, "..", "validation", "data", name)
        rows = [parse.(Float64, split(l, ',')) for l in readlines(path)[2:end]]
        return first.(rows), last.(rows)
    end
    function interp1(xs, ys, x)                      # linear interpolation, xs ascending
        k = clamp(searchsortedlast(xs, x), 1, length(xs) - 1)
        t = (x - xs[k]) / (xs[k+1] - xs[k])
        return (1 - t) * ys[k] + t * ys[k+1]
    end
    yb, ub = reference("botella_re1000_u.csv")
    xb, vb = reference("botella_re1000_v.csv")
    function errors(s)                               # wall values close the profiles
        ys = [0.0; s.yu; 1.0]; us = [0.0; s.u_cl; 1.0]
        xs = [0.0; s.xv; 1.0]; vs = [0.0; s.v_cl; 0.0]
        return (u = maximum(abs(interp1(ys, us, y) - u) for (y, u) in zip(yb, ub)),
                v = maximum(abs(interp1(xs, vs, x) - v) for (x, v) in zip(xb, vb)))
    end

    # The steady state does not depend on the time scheme; RK3CN just reaches it sooner.
    c = solve_cavity(N = 32, Re = 1000.0, scheme = VanLeer(), tscheme = RK3CN(), tol = 1e-4)
    f = solve_cavity(N = 64, Re = 1000.0, scheme = VanLeer(), tscheme = RK3CN(), tol = 1e-4)
    ec, ef = errors(c), errors(f)
    @test c.residual <= 1e-4                         # both reached steady state
    @test f.residual <= 1e-4
    @test f.divmax < 1e-8
    @test ef.u < 0.035
    @test ef.v < 0.045
    @test log2(ec.u / ef.u) > 1.5                    # well above first order
    @test log2(ec.v / ef.v) > 1.4
    @test abs(minimum(f.u_cl) + 0.3885698) < 0.03    # reference extrema, see validation/botella_peyret.jl
    @test abs(maximum(f.v_cl) - 0.3769447) < 0.03
    @test abs(minimum(f.v_cl) + 0.5270773) < 0.04
    @test abs(sum(f.u_cl)) * f.grid.h < 1e-10        # no net flux through x = 0.5 or y = 0.5
    @test abs(sum(f.v_cl)) * f.grid.h < 1e-10
end
