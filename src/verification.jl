# Verification against the manufactured solution (problems.jl), or any problem with an exact
# solution, for any discretization: the helpers build discretizations with `make(n)` (n = cells per
# side, or elements per side for a DGSEM) and use only the interface, so the same calls check every
# discretization (see the README).

order_of(e, ns) = [log(e[k-1] / e[k]) / log(ns[k] / ns[k-1]) for k in 2:length(ns)]

# Max velocity and pressure errors for each n and the observed orders, at the steady state or, with
# tend, at that time (with steps dt if given; keep them small enough for the spatial error to dominate).
function mms_convergence(make, ns; pb = ManufacturedSolution(), ts = RK3CN(), tol = 1e-10, maxit = 400_000,
                         tend = nothing, dt = nothing)
    errs = map(ns) do n
        d = make(n)
        s = simulate(pb, d, ts; tol, maxit, tend, dt)
        tend === nothing && s.residual > tol &&
            @warn "n = $n stopped at residual $(s.residual) > tol = $tol; its errors include iteration error"
        (velocity_error(d, s.state, pb, s.t), pressure_error(d, s.state, pb, s.t))
    end
    eu, ep = first.(errs), last.(errs)
    return (; ns, eu, ep, order_u = order_of(eu, ns), order_p = order_of(ep, ns))
end

# Temporal order of a time scheme with the transient manufactured solution, whose forcing varies in
# time: steps dt = T/n against a reference with T/nref on the same discretization, so the spatial
# error cancels. By default the largest step is the scheme's stable_dt on that discretization.
function mms_temporal_order(d::Discretization, ts::TimeScheme; pb = ManufacturedSolution(transient = true),
                            T = 0.5, ns = nothing, nref = nothing)
    if ns === nothing
        n0 = ceil(Int, T / stable_dt(d, pb, ts))
        ns = (n0, 2n0, 4n0)
    end
    nref = something(nref, 16 * last(ns))
    run(n) = first(velocity(simulate(pb, d, ts; dt = T / n, tend = T).state))
    ref = run(nref)
    e = [maximum(abs, run(n) .- ref) for n in ns]
    return (; ns, e, order = order_of(e, ns))
end
