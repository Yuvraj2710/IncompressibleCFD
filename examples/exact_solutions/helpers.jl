# Shared by this example's study (convergence.jl) and its CI check (test.jl).
using IncompressibleCFD
const ICFD = IncompressibleCFD

# The flows, each with its cells at resolution n, all square (label), and its run: the transient flows to
# the time tend in steps dt, small enough for the spatial error to dominate; the steady ones from
# the exact solution to the discretization's steady state (tend = dt = nothing).
const FLOWS = (
    (name = "Taylor–Green, free-slip walls", pb = TaylorGreenVortex(), cells = n -> (n, n), label = "n × n",
     tend = 1.0, dt = 6.25e-4),
    (name = "Taylor–Green, periodic", pb = TaylorGreenVortex(periodic = true), cells = n -> (n, n), label = "n × n",
     tend = 1.0, dt = 6.25e-4),
    (name = "Couette", pb = CouetteFlow(), cells = n -> (n, n), label = "n × n", tend = 0.5, dt = 1e-3),
    (name = "Poiseuille, periodic", pb = PoiseuilleFlow(), cells = n -> (2n, n), label = "2n × n",
     tend = nothing, dt = nothing),
    (name = "Poiseuille, inflow and outflow", pb = PoiseuilleFlow(periodic = false), cells = n -> (2n, n),
     label = "2n × n", tend = nothing, dt = nothing),
    (name = "Kovasznay, Re = 40", pb = KovasznayFlow(), cells = n -> (3n ÷ 2, 2n), label = "3n/2 × 2n",
     tend = nothing, dt = nothing),
    (name = "Stokes' second problem", pb = StokesSecondProblem(), cells = n -> (n, n), label = "n × n",
     tend = 1.0, dt = 1e-3),
)
flow(name) = only(f for f in FLOWS if f.name == name)

# Whether an inflow meets another side at a corner: there the pressure converges at first order
# only (README), and its error is also measured at least a quarter of the shorter side away.
has_inflow(pb) = any(bc -> bc isa Inflow, ICFD.boundary_conditions(pb))

# The largest pressure error over the cells at least r from every corner, the means removed as in
# pressure_error.
function pressure_error_away(s, pb; r = minimum(ICFD.domain(pb)) / 4)
    P, g, t = ICFD.pressure(s.state), s.state.grid, s.t
    Lx, Ly = ICFD.domain(pb)
    xs, ys = [(i - 0.5) * g.dx for i in 1:g.Nx], [(j - 0.5) * g.dy for j in 1:g.Ny]
    pex = [ICFD.exact_solution(pb, x, y, t)[3] for x in xs, y in ys]
    E = (P .- sum(P) / length(P)) .- (pex .- sum(pex) / length(pex))
    far(x, y) = min(hypot(x, y), hypot(Lx - x, y), hypot(x, Ly - y), hypot(Lx - x, Ly - y)) >= r
    return maximum(abs(E[i, j]) for i in eachindex(xs), j in eachindex(ys) if far(xs[i], ys[j]))
end

# The errors of the flow f at the resolutions ns, and their orders: the largest velocity error on
# the unknown faces, the largest pressure error (means removed), and with an inflow the pressure
# error away from the corners.
function convergence(f, ns; ts = RK3CN(), scheme = Central(), tol = 1e-10)
    runs = map(collect(ns)) do n
        d = MAC2(f.cells(n)...; scheme)
        s = simulate(f.pb, d, ts; tend = f.tend, dt = f.dt, tol)
        f.tend === nothing && s.residual > tol && @warn "$(f.name), n = $n: stopped at residual $(s.residual) > $tol"
        (u = ICFD.velocity_error(d, s.state, f.pb, s.t), p = ICFD.pressure_error(d, s.state, f.pb, s.t),
         p_away = has_inflow(f.pb) ? pressure_error_away(s, f.pb) : NaN)
    end
    order(e) = [log(e[k-1] / e[k]) / log(ns[k] / ns[k-1]) for k in 2:length(e)]
    eu, ep, ea = getindex.(runs, :u), getindex.(runs, :p), getindex.(runs, :p_away)
    return (; ns, eu, ep, ea, order_u = order(eu), order_p = order(ep), order_a = order(ea))
end
