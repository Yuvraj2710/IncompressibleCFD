# Verification against the manufactured solution (problems.jl), or any problem with an exact
# solution, for any discretization: the helpers build discretizations with `make(n)` (n = cells per
# side, or elements per side for a DGSEM) and use only the interface, so the same calls check every
# discretization (see the README).

order_of(e, ns) = [log(e[k-1] / e[k]) / log(ns[k] / ns[k-1]) for k in 2:length(ns)]

# A NamedTuple named like scalars(pb), holding f(name) for each scalar (empty without scalars).
per_scalar(f, pb) = (names = keys(scalars(pb)); NamedTuple{names}(map(f, names)))

# Max velocity and pressure errors for each n and the observed orders, at the steady state or, with
# tend, at that time (with steps dt if given; keep them small enough for the spatial error to dominate).
# The same for each transported scalar of the problem, by name: ec.name and order_c.name, and for a
# turbulence model's fields: et.k and order_t.k for k-ε (empty without a turbulence model).
function mms_convergence(make, ns; pb = ManufacturedSolution(), ts = RK3CN(), tol = 1e-10, maxit = 400_000,
                         tend = nothing, dt = nothing)
    errs = map(ns) do n
        d = make(n)
        s = simulate(pb, d, ts; tol, maxit, tend, dt)
        tend === nothing && s.residual > tol &&
            @warn "n = $n stopped at residual $(s.residual) > tol = $tol; its errors include iteration error"
        (velocity_error(d, s.state, pb, s.t), pressure_error(d, s.state, pb, s.t),
         has_scalars(pb) ? scalar_error(d, s.state, pb, s.t) : (;),
         has_turbulence(pb) ? turbulence_error(d, s.state, pb, s.t) : (;))
    end
    eu, ep = getindex.(errs, 1), getindex.(errs, 2)
    ec = per_scalar(name -> map(e -> e[3][name], errs), pb)
    names = keys(first(errs)[4])
    et = NamedTuple{names}(map(name -> map(e -> e[4][name], errs), names))
    return (; ns, eu, ep, order_u = order_of(eu, ns), order_p = order_of(ep, ns),
              ec, order_c = map(e -> order_of(e, ns), ec), et, order_t = map(e -> order_of(e, ns), et))
end

# Temporal order of a time scheme with the transient manufactured solution, whose forcing varies in
# time: steps dt = T/n against a reference with T/nref on the same discretization, so the spatial
# error cancels. By default the largest step is the scheme's stable_dt on that discretization. The
# errors are those of the first velocity component, of the pressure in ep (simulate's, at T; the
# runs' pressures have the same mean, whatever the step) and of each transported scalar in ec.
function mms_temporal_order(d::Discretization, ts::TimeScheme; pb = ManufacturedSolution(transient = true),
                            T = 0.5, ns = nothing, nref = nothing)
    if ns === nothing
        n0 = ceil(Int, T / stable_dt(d, pb, ts))
        ns = (n0, 2n0, 4n0)
    end
    nref = something(nref, 16 * last(ns))
    function run(n)
        st = simulate(pb, d, ts; dt = T / n, tend = T).state
        return first(velocity(st)), pressure(st), scalar_fields(st)
    end
    uref, pref, cref = run(nref)
    sols = map(run, ns)
    e = [maximum(abs, u .- uref) for (u, _, _) in sols]
    ep = [maximum(abs, p .- pref) for (_, p, _) in sols]
    ec = per_scalar(name -> [maximum(abs, c[name] .- cref[name]) for (_, _, c) in sols], pb)
    return (; ns, e, order = order_of(e, ns), ep, order_p = order_of(ep, ns), ec, order_c = map(x -> order_of(x, ns), ec))
end
