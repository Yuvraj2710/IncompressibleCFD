# CI check of the cavity's first Hopf bifurcation: the oscillation's rate and frequency on known
# signals, and a run continued from another's state.
using Test
include(joinpath(@__DIR__, "..", "common.jl"))
include(joinpath(@__DIR__, "helpers.jl"))

@testset "the oscillation's rate and frequency" begin
    t = collect(0:0.025:600)
    # a damped oscillation on a mean that drifts as a slower real mode decays, as below the bifurcation
    u = @. 0.01 + 0.003exp(-0.007t) + 1e-4 * exp(-0.0069t) * cos(2.757t + 0.3)
    o = oscillation(t, u; ta = 100)
    @test abs(o.σ + 0.0069) < 2e-5
    @test abs(o.ω - 2.757) < 1e-3
    # a growing one, as above it
    u = @. 0.01 - 0.003exp(-0.007t) + 1e-6 * exp(0.002t) * cos(2.83t)
    o = oscillation(t, u; ta = 100, tb = 500)
    @test abs(o.σ - 0.002) < 2e-5
    @test abs(o.ω - 2.83) < 1e-3
    @test isnan(oscillation(t, @. 0.01 + exp(-0.007t)).σ)          # no oscillation
end

@testset "a run continued from another" begin
    a = run_cavity(1000, 32; tend = 1.0)
    @test length(a.t) == a.steps ÷ 5 && all(length.(a.u) .== length(a.t))
    # on the same grid the continued run starts from the other's faces exactly
    st = IncompressibleCFD.initial_state(MAC2(32), ContinuedCavity(1000, a.state))
    g = st.grid
    @test maximum(abs(st.U[i, j] - a.state.U[i, j]) for i in 2:g.Nx, j in 2:g.Ny+1) < 1e-14
    @test maximum(abs(st.V[i, j] - a.state.V[i, j]) for i in 2:g.Nx+1, j in 2:g.Ny) < 1e-14
    # and goes on as the run would have, but for the pressure it starts again without
    b = run_cavity(1000, 32; tend = 1.0, from = a.state)
    c = run_cavity(1000, 32; tend = 2.0)
    @test maximum(abs(b.state.U[i, j] - c.state.U[i, j]) for i in 2:g.Nx, j in 2:g.Ny+1) < 1e-5
end
