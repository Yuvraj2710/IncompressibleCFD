using IncompressibleCFD, CSV, DataFrames, Plots

const DATA = joinpath(@__DIR__, "data")
const OUT  = joinpath(@__DIR__, "..", "results")

# Botella & Peyret (1998), Comput. Fluids 27, 421-433: Chebyshev collocation with the
# corner singularity subtracted, accurate to ~7 digits at Re = 1000. Ghia's Re = 1000 table
# is off by up to 6e-3, so it cannot measure a convergence order; this reference can.
# data/botella_re1000_{u,v}.csv hold B&P's centreline profiles (Tables 9-10, Ghia points).
# The extrema below come from Papadopoulos's independent Re = 1000 benchmark
# (acenumerics.com), which agrees with B&P to ~1e-7 where both tabulate values.
const REF_UMIN = (-0.3885698, 0.1716968)    # (min u, y) on x = 0.5
const REF_VMAX = ( 0.3769447, 0.1578365)    # (max v, x) on y = 0.5
const REF_VMIN = (-0.5270773, 0.9092470)    # (min v, x) on y = 0.5

function interp1(xs, ys, x)                      # linear interpolation, xs ascending
    k = clamp(searchsortedlast(xs, x), 1, length(xs) - 1)
    t = (x - xs[k]) / (xs[k+1] - xs[k])
    return (1 - t) * ys[k] + t * ys[k+1]
end

# Cubic interpolation through the four nearest samples, for MAC4: linear interpolation has an
# O(h²) error of its own, which would hide a fourth-order solution's.
function interp3(xs, ys, x)
    k = clamp(searchsortedlast(xs, x) - 1, 1, length(xs) - 3)
    s = 0.0
    for i in k:k+3
        l = 1.0
        for j in k:k+3
            j == i || (l *= (x - xs[j]) / (xs[i] - xs[j]))
        end
        s += l * ys[i]
    end
    return s
end

# Add wall values so reference points at y, x = 0 and 1 are inside the interpolation range.
profiles(s) = (ys = [0.0; s.yu; 1.0], us = [0.0; s.u_cl; 1.0], xs = [0.0; s.xv; 1.0], vs = [0.0; s.v_cl; 0.0])

# Extremum of a uniformly sampled profile, at the vertex of the parabola through the
# extreme sample and its two neighbours, so the location is not snapped to the grid.
function extremum(xs, fs, pick)
    k = clamp(pick(fs), 2, length(fs) - 1)
    a, b, c = fs[k-1], fs[k], fs[k+1]            # not f0/f1/f2: Julia reads `2f1` as 20f0
    d = a - 2b + c
    s = iszero(d) ? 0.0 : (a - c) / (2d)         # vertex offset in grid spacings
    return (b - (a - c) * s / 4, xs[k] + s * (xs[k+1] - xs[k]))
end

# tol = 1e-6 keeps the iteration error well below the N = 256 discretisation error. The
# steady state does not depend on the time scheme; RK3CN's default step is CFL-limited and
# reaches it sooner than AB2's conservative default of 5e-4.
# `make(N)` builds the discretization; MAC4 is scored with cubic interpolation of its profiles
# (interp = interp3) and its files get the suffix tag = "_mac4".
function botella(Ns = [64, 128, 256]; make = N -> MAC2(N; scheme = VanLeer()), tscheme = RK3CN(),
                 tol = 1e-6, interp = interp1, tag = "", order_line = 2)
    bu = CSV.read(joinpath(DATA, "botella_re1000_u.csv"), DataFrame)   # columns: y,u
    bv = CSV.read(joinpath(DATA, "botella_re1000_v.csv"), DataFrame)   # columns: x,v
    sols = map(Ns) do N
        @info "Solving Re = 1000" N tag
        simulate(LidDrivenCavity(Re = 1000.0), make(N), tscheme; tol = tol)
    end
    eu = map(sols) do s
        p = profiles(s)
        maximum(abs(interp(p.ys, p.us, y) - u) for (y, u) in zip(bu.y, bu.u))
    end
    ev = map(sols) do s
        p = profiles(s)
        maximum(abs(interp(p.xs, p.vs, x) - v) for (x, v) in zip(bv.x, bv.v))
    end

    order(e, k) = k == 1 ? "-" : string(round(log(e[k-1] / e[k]) / log(Ns[k] / Ns[k-1]), digits = 2))
    println("\nCentreline Linf error vs Botella & Peyret (1998), Re = 1000", isempty(tag) ? "" : " ($(tag[2:end]))")
    println("N     Linf(u)    order   Linf(v)    order")
    for k in eachindex(Ns)
        println(rpad(Ns[k], 6), rpad(round(eu[k], sigdigits = 3), 11), rpad(order(eu, k), 8),
                rpad(round(ev[k], sigdigits = 3), 11), order(ev, k))
    end

    fmt(t) = rpad(string(round(t[1], digits = 5), " @ ", round(t[2], digits = 4)), 20)
    println("\nCentreline extrema, value @ location")
    println("N     umin @ y            vmax @ x            vmin @ x")
    for (N, s) in zip(Ns, sols)
        println(rpad(N, 6), fmt(extremum(s.yu, s.u_cl, argmin)), fmt(extremum(s.xv, s.v_cl, argmax)),
                fmt(extremum(s.xv, s.v_cl, argmin)))
    end
    println(rpad("ref", 6), fmt(REF_UMIN), fmt(REF_VMAX), fmt(REF_VMIN))

    Nf = last(Ns); p = profiles(last(sols))
    pl1 = plot(p.us, p.ys, label = "N=$Nf", xlabel = "u", ylabel = "y", title = "u at x=0.5, Re=1000")
    scatter!(pl1, bu.u, bu.y, label = "Botella & Peyret (1998)")
    pl2 = plot(p.xs, p.vs, label = "N=$Nf", xlabel = "x", ylabel = "v", title = "v at y=0.5, Re=1000")
    scatter!(pl2, bv.x, bv.v, label = "Botella & Peyret (1998)")
    savefig(plot(pl1, pl2, layout = (1, 2), size = (900, 400)), joinpath(OUT, "botella_re1000$tag.png"))

    hs = 1.0 ./ Ns
    pl = plot(hs, eu, xscale = :log10, yscale = :log10, marker = :o, label = "u at x=0.5",
              xlabel = "h", ylabel = "Linf error vs Botella & Peyret")
    plot!(pl, hs, ev, marker = :square, label = "v at y=0.5")
    plot!(pl, hs, eu[1] .* (hs ./ hs[1]) .^ order_line, ls = :dash, label = "order $order_line")
    savefig(pl, joinpath(OUT, "botella_convergence_re1000$tag.png"))
    return sols
end

botella()                                                        # MAC2, van Leer
botella([32, 64, 128]; make = N -> MAC4(N), interp = interp3, tag = "_mac4", order_line = 4)
