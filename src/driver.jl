# Run a problem with a discretization and a time scheme, either to a steady state (velocity residual
# max|Δu| / dt <= tol, not before the problem's ramp_time) or, with `tend`, as a transient ending
# exactly at tend: if tend is not a whole number of steps, dt is reduced until it is.
function simulate(pb::Problem, d::Discretization, ts::TimeScheme = AB2();
                  tol = 1e-7, maxit = 400_000, dt = nothing, tend = nothing, verbose = false)
    check_domain(d, pb)
    st = initial_state(d, pb)
    all(map(===, velocity(st), velocity(st))) ||
        error("velocity(state) must return the state's own arrays (or views of them), not copies: ",
              "the time schemes update them in place")
    ws = workspace(d, pb, ts)
    tw = TimeWorkspace(velocity(st))
    dt_ = dt === nothing ? stable_dt(d, pb, ts) : float(dt)
    if tend !== nothing                  # end exactly at tend: shrink dt to a whole number of steps
        tend > 0 || throw(ArgumentError("tend must be positive"))
        n = tend / dt_
        if n < 0.5 || abs(n - round(n)) > 1e-9 * n
            dt_ = tend / ceil(Int, n)
        end
    end
    it, t, res = run!(st, tw, ws, d, pb, ts, dt_, tol, maxit, tend, verbose)
    return (; centerlines(d, st)..., iters = it, residual = res, dt = dt_, t = t,
              divmax = max_divergence(d, ws, st), discretization = d, state = st)
end

# The time loop, behind a function barrier so it compiles for the concrete workspace type.
function run!(st, tw, ws, d, pb, ts, dt, tol, maxit, tend, verbose)
    transient = tend !== nothing
    nsteps = transient ? round(Int, tend / dt) : maxit
    u1 = first(velocity(st))
    t = 0.0
    apply_bc!(d, st, pb, t)
    # A prescribed initial velocity is not discretely divergence-free; projecting it once keeps the
    # first pressure increment from absorbing div(u0)/dt.
    has_initial_velocity(pb) && project!(d, ws, st, dt, pb, t)
    res = Inf
    it = 0
    while it < nsteps && (transient || res > tol || t < ramp_time(pb))
        it += 1
        tw.old .= u1
        t = advance!(st, tw, ws, d, pb, ts, it, t, dt)
        res = maxabsdiff(u1, tw.old) / dt
        isfinite(res) || error("simulation diverged at step $it (t = $t, dt = $dt); use a smaller dt")
        verbose && it % 1000 == 0 && println("it=$it  t=$t  residual=$res")
    end
    return it, t, res
end

maxabsdiff(a, b) = maximum(abs(x - y) for (x, y) in zip(a, b))    # without a temporary array

# The lid-driven cavity on the MAC grid: the original entry point, now a thin wrapper. The cavity
# is Lx x Ly (the unit square by default) with Nx x Ny cells (N x N by default).
function solve_cavity(; N = 64, Nx = N, Ny = N, Lx = 1.0, Ly = 1.0, Re = 100.0, ulid = 1.0, tol = 1e-7, maxit = 400_000, scheme::ConvectionScheme = Central(), tscheme::TimeScheme = AB2(), dt = nothing, tend = nothing, tramp = 0.0, psolver::Symbol = :fft, verbose = false)
    d = MAC2(Nx, Ny; scheme = scheme, psolver = psolver)
    s = simulate(LidDrivenCavity(Re, ulid, tramp, Lx, Ly), d, tscheme; tol, maxit, dt, tend, verbose)
    return (; s..., grid = s.state.grid, fields = s.state)
end
