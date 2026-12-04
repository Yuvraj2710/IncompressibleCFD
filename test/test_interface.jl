struct Unfinished <: Discretization end           # implements none of the interface

# A second discretization written the way the README describes (only `d` typed), delegating to MAC2:
# it must work through simulate and the verification helpers without method ambiguities.
struct Wrapped <: Discretization
    m::MAC2
end
NSCavity.workspace(d::Wrapped, pb, ts) = NSCavity.workspace(d.m, pb, ts)
NSCavity.initial_state(d::Wrapped, pb) = NSCavity.initial_state(d.m, pb)
NSCavity.apply_bc!(d::Wrapped, st, pb, t) = NSCavity.apply_bc!(d.m, st, pb, t)
NSCavity.convection!(C, d::Wrapped, ws, st, pb, t) = NSCavity.convection!(C, d.m, ws, st, pb, t)
NSCavity.laplacian!(L, d::Wrapped, ws, st, pb, t) = NSCavity.laplacian!(L, d.m, ws, st, pb, t)
NSCavity.add_forcing!(F, d::Wrapped, ws, pb, t) = NSCavity.add_forcing!(F, d.m, ws, pb, t)
NSCavity.add_pressure_gradient!(d::Wrapped, st, c) = NSCavity.add_pressure_gradient!(d.m, st, c)
NSCavity.project!(d::Wrapped, ws, st, dt, pb, t) = NSCavity.project!(d.m, ws, st, dt, pb, t)
NSCavity.update_pressure!(d::Wrapped, ws, st, nu_cn) = NSCavity.update_pressure!(d.m, ws, st, nu_cn)
NSCavity.implicit_viscous!(d::Wrapped, ws, st, c, pb, t) = NSCavity.implicit_viscous!(d.m, ws, st, c, pb, t)
NSCavity.stable_dt(d::Wrapped, pb, ts) = NSCavity.stable_dt(d.m, pb, ts)
NSCavity.centerlines(d::Wrapped, st) = NSCavity.centerlines(d.m, st)
NSCavity.max_divergence(d::Wrapped, ws, st) = NSCavity.max_divergence(d.m, ws, st)
NSCavity.velocity_error(d::Wrapped, st, pb, t) = NSCavity.velocity_error(d.m, st, pb, t)
NSCavity.pressure_error(d::Wrapped, st, pb, t) = NSCavity.pressure_error(d.m, st, pb, t)

# A state whose velocity accessor returns copies, which the time schemes could not update.
struct CopyingState
    U::Matrix{Float64}; V::Matrix{Float64}; P::Matrix{Float64}
end
NSCavity.velocity(s::CopyingState) = (copy(s.U), copy(s.V))
struct Copying <: Discretization end
NSCavity.initial_state(::Copying, pb) = CopyingState(zeros(2, 2), zeros(2, 2), zeros(2, 2))

# A time scheme asking for implicit viscosity without providing its own step.
struct HalfImplicit <: TimeScheme end
NSCavity.uses_implicit_viscous(::HalfImplicit) = true
NSCavity.ab_coeffs(::HalfImplicit, it) = (1.0, 0.0)

errmsg(f) = try
    f()
    ""
catch e
    e isa ErrorException ? e.msg : sprint(showerror, e)
end

@testset "simulate drives MAC2 exactly like solve_cavity" begin
    a = solve_cavity(N = 16, Re = 100.0, tol = 1e-6, tscheme = RK3CN())
    b = simulate(LidDrivenCavity(Re = 100.0), MAC2(16), RK3CN(); tol = 1e-6)
    @test a.fields.U == b.state.U && a.fields.V == b.state.V && a.fields.P == b.state.P
    @test a.iters == b.iters
end

@testset "a transient run ends exactly at tend" begin
    dt0 = NSCavity.stable_dt(Grid(16), NSCavity.Params(Re = 100.0), AB2())     # 0.005
    s = solve_cavity(N = 16, Re = 100.0, tend = 0.3712)                     # 74.24 default steps
    @test s.t ≈ 0.3712 && s.dt <= dt0
    s = solve_cavity(N = 16, Re = 100.0, tend = dt0 / 10)                   # shorter than one step
    @test s.iters == 1 && s.t ≈ dt0 / 10
    @test solve_cavity(N = 16, Re = 100.0, tend = 0.4, dt = 0.004).dt == 0.004   # whole number: dt kept
    @test_throws ArgumentError solve_cavity(N = 16, Re = 100.0, tend = 0.0)
end

@testset "a second discretization written as the README describes" begin
    @test isempty(Test.detect_ambiguities(NSCavity, Main))
    a = simulate(LidDrivenCavity(Re = 100.0), MAC2(16), RK3CN(); tol = 1e-6)
    b = simulate(LidDrivenCavity(Re = 100.0), Wrapped(MAC2(16)), RK3CN(); tol = 1e-6)
    @test a.state.U == b.state.U && a.iters == b.iters
    @test mms_convergence(n -> Wrapped(MAC2(n)), (16, 32)).order_u[1] > 1.9
end

@testset "interface misuse fails with a clear message" begin
    @test occursin("does not implement `initial_state`", errmsg(() -> simulate(LidDrivenCavity(), Unfinished())))
    @test occursin("not copies", errmsg(() -> simulate(LidDrivenCavity(), Copying())))
    @test occursin("define advance!", errmsg(() -> simulate(LidDrivenCavity(), MAC2(8), HalfImplicit(); dt = 1e-3, maxit = 1)))
    d = MAC2(8); st = NSCavity.initial_state(d, LidDrivenCavity())
    @test occursin("has no exact solution", errmsg(() -> NSCavity.velocity_error(d, st, LidDrivenCavity(), 0.0)))
end

@testset "the manufactured forcing balances Navier–Stokes for the exact solution" begin
    for generic in (false, true)
        pb = ManufacturedSolution(Re = 37.0, A = 1.3, P0 = 0.7, transient = true, generic = generic)
        ν, e = NSCavity.viscosity(pb), 1e-3
        for (x, y, t) in ((0.31, 0.77, 0.4), (0.9, 0.12, 1.7), (0.05, 0.5, 2.9))
            q(a, b, c) = NSCavity.exact_solution(pb, x + a, y + b, t + c)            # (u, v, p)
            D(a, b, c) = (.-q(2a, 2b, 2c) .+ 8 .* q(a, b, c) .- 8 .* q(-a, -b, -c) .+ q(-2a, -2b, -2c)) ./ 12e
            D2(a, b) = (.-q(2a, 2b, 0) .+ 16 .* q(a, b, 0) .- 30 .* q(0, 0, 0) .+ 16 .* q(-a, -b, 0) .- q(-2a, -2b, 0)) ./ 12e^2
            (u, v, _), qt, qx, qy, lap = q(0, 0, 0), D(0, 0, e), D(e, 0, 0), D(0, e, 0), D2(e, 0) .+ D2(0, e)
            f = NSCavity.forcing(pb, x, y, t)
            @test abs(qt[1] + u * qx[1] + v * qy[1] + qx[3] - ν * lap[1] - f[1]) < 1e-6
            @test abs(qt[2] + u * qx[2] + v * qy[2] + qy[3] - ν * lap[2] - f[2]) < 1e-6
            @test abs(qx[1] + qy[2]) < 1e-8
        end
        @test all(maximum(abs, NSCavity.exact_solution(pb, x, y, 0.3)[1:2]) < 1e-14
                  for (x, y) in ((0.0, 0.4), (1.0, 0.7), (0.2, 0.0), (0.6, 1.0)))
    end
    @test ManufacturedSolution(100.0, 1.0, 1.0, false) == ManufacturedSolution()     # the old positional form
end

@testset "MAC2 is second order against the manufactured solution" begin
    r = mms_convergence(n -> MAC2(n), (16, 32))
    @test r.order_u[1] > 1.9                          # 1.98 observed
    @test r.order_p[1] > 1.9                          # 2.11 observed
    @test r.eu[end] < 0.01                            # 0.0089 at N = 32
    g = mms_convergence(n -> MAC2(n), (16, 32); pb = ManufacturedSolution(generic = true))
    @test g.order_u[1] > 1.9 && g.order_p[1] > 1.9    # 2.14 and 2.0 observed
end

@testset "time schemes keep their order with time-dependent forcing" begin
    for (ts, p) in ((Euler(), 1), (AB2(), 2), (RK3(), 3), (RK3CN(), 2))
        r = mms_temporal_order(MAC2(16), ts)
        @test abs(r.order[end] - p) < 0.15
    end
end
