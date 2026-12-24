# Multithreading (src/threads.jl): with several Julia threads the loops of a MAC2 step and its fast
# transforms spread over them, each entry computed as on one thread, so a run on the threads gives
# the bits of a run with threading(false). CI runs the suite on two threads on Linux and on one on
# macOS, where both runs here take the same path. Each grid has at least THREADED_ENTRIES cells, so
# that its loops spread, and the cases take each threaded loop: both convection schemes, uniform
# cells and cells stretched along x, y or both (the fast transforms in blocks along both directions,
# one or neither), the fast and the conjugate-gradient pressure solvers, RK3, RK3CN and AB2, walls,
# an inflow and an outflow, periodic ends, and two fluids, whose density varies. In 3D the kernels
# keep to one thread, but the time schemes' updates spread, with a constant and an eddy viscosity.
const THREAD_CASES = [
    "cavity, RK3CN" => (LidDrivenCavity(Re = 1000.0), MAC2(128), RK3CN()),
    "cavity, van Leer, RK3" => (LidDrivenCavity(Re = 5000.0), MAC2(128; scheme = VanLeer()), RK3()),
    "cavity, AB2" => (LidDrivenCavity(Re = 400.0), MAC2(160, 128), AB2()),
    "cavity, cells stretched along x, RK3CN" => (LidDrivenCavity(Re = 1000.0), MAC2(128; x = ClusteredSpacing(1.5)), RK3CN()),
    "cavity, cells stretched along y, RK3CN" => (LidDrivenCavity(Re = 1000.0), MAC2(128; y = ClusteredSpacing(1.5)), RK3CN()),
    "cavity, stretched cells, RK3CN" =>
        (LidDrivenCavity(Re = 1000.0), MAC2(128; x = ClusteredSpacing(1.5), y = ClusteredSpacing(1.5)), RK3CN()),
    "cavity, conjugate gradients, RK3CN" => (LidDrivenCavity(Re = 1000.0), MAC2(128; psolver = :cg), RK3CN()),
    "backward-facing step, RK3CN" => (BackwardFacingStep(), MAC2(256, 64), RK3CN()),
    "periodic Taylor–Green vortex, RK3" => (TaylorGreenVortex(periodic = true), MAC2(128), RK3()),
    "dam break, RK3CN" => (DamBreak(), MAC2(192, 96; scheme = VanLeer()), RK3CN()),
    "cubic cavity, RK3CN" => (LidDrivenCavity3D(Re = 1000.0), MAC2(32), RK3CN()),
    "cubic cavity with WALE's model, RK3CN" => (WithViscosity(LidDrivenCavity3D(Re = 5000.0), WALE()), MAC2(32), RK3CN()),
]

# The velocity, the pressure and the scalars after 20 steps, on the threads in use (on = true) or
# on one thread.
function threads_run(on, pb, d, ts)
    IncompressibleCFD.threading(on)
    try
        st = simulate(pb, d, ts; tol = 0.0, maxit = 20).state
        return (IncompressibleCFD.velocity(st), st.P, IncompressibleCFD.scalar_fields(st))
    finally
        IncompressibleCFD.threading(true)
    end
end

@testset "a run on several threads gives the bits of one on one thread" begin
    @test IncompressibleCFD.threaded(128^2) == (Threads.nthreads() > 1)
    @test !IncompressibleCFD.threaded(128^2 - 1)
    @testset "$name" for (name, (pb, d, ts)) in THREAD_CASES
        @test isequal(threads_run(true, pb, d, ts), threads_run(false, pb, d, ts))
    end
end
