# CI check of the free shear flows, run by test/runtests.jl. To run it alone, set the test
# environment up as in the README's Tests section, then
# julia --project=test examples/free_shear_flows/test.jl. The full study is spreading.jl.
using Test
include(joinpath(@__DIR__, "helpers.jl"))

# The heights where u first crosses v, linear between the points.
crossings(η, u, v) = [η[k] + (v - u[k]) * (η[k+1] - η[k]) / (u[k+1] - u[k]) for k in 1:length(u)-1
                      if (u[k] - v) * (u[k+1] - v) <= 0 && u[k] != u[k+1]]

@testset "the measured profiles" begin
    ml, pj = measured_profile(MIXING_LAYER), measured_profile(PLANE_JET)
    @test length(ml.η) == length(ml.u) == 88 && issorted(ml.η)
    @test ml.η[1] == -0.180 && ml.η[end] == 0.126 && extrema(ml.u) == (0.015, 1.0)
    @test length(pj.η) == length(pj.u) == 35 && issorted(pj.η)
    @test pj.η[1] == 0 && pj.u[1] == 1 && pj.η[end] == 0.220 && pj.u[end] == 0.020
    # the mixing layer's u/U1 = 1/2 at y/x = -0.007, the TM's displacement, and its spreading rate
    # within the TM's 10% of 0.115 wherever its scattered points cross (U/U1)² = 0.9 (observed 0.113
    # to 0.118); the jet's half width in the TM's range, at its top
    @test only(crossings(ml.η, ml.u, 0.5)) ≈ -0.007 atol = 1e-12
    for η9 in crossings(ml.η, ml.u, sqrt(0.9))
        @test abs(η9 - only(crossings(ml.η, ml.u, sqrt(0.1))) - MEASURED.mixing_layer) <= 0.1 * MEASURED.mixing_layer
    end
    @test all(η -> MEASURED.plane_jet[1] <= η <= MEASURED.plane_jet[2], crossings(pj.η, pj.u, 0.5))
end

@testset "the solver's parts" begin
    # Thomas's algorithm against a known solution
    n = 6
    a, b, c = [0.0; fill(-1.0, n - 1)], fill(4.0, n), [fill(-2.0, n - 1); 0.0]
    x = collect(1.0:n)
    d = [b[i] * x[i] + (i > 1 ? a[i] * x[i-1] : 0.0) + (i < n ? c[i] * x[i+1] : 0.0) for i in 1:n]
    @test tridiagonal!(zeros(n), a, b, c, d, zeros(n)) ≈ x rtol = 1e-14
    # Il'in's diffusivity: D where convection vanishes, upwind's |V|h/2 where diffusion does
    @test fitted(2.0, 0.0, 0.1) == 2.0
    @test fitted(0.0, -3.0, 0.1) ≈ 0.15 rtol = 1e-15
    @test fitted(1e-3, 1.0, 0.1) ≈ 0.05 rtol = 1e-14
    @test fitted(1.0, 1.0, 1e-2) ≈ 1 + 0.005^2 / 3 rtol = 1e-10
    ws = (a = zeros(11), b = zeros(11), c = zeros(11), d = zeros(11), w = zeros(11))
    η = collect(range(0, 1, 11))
    # a steady step of V φ' - D φ'' = 0 between φ = 0 and 1 is exact at the nodes at the cell Péclet
    # number 2, where central differences are not: (exp(Vη/D) - 1)/(exp(V/D) - 1)
    φ = relax!(zeros(11), fill(0.05, 11), fill(1.0, 11), zeros(11), zeros(11), 0.1, 1e12, 0.0, 1.0, ws)
    @test φ ≈ expm1.(20 .* η) ./ expm1(20) atol = 1e-12
    # and -φ'' = 2 with no flux through η = 0 and φ(1) = 0 is 1 - η², the jet's centreline
    φ = relax!(zeros(11), ones(11), zeros(11), fill(2.0, 11), zeros(11), 0.1, 1e12, nothing, 0.0, ws)
    @test φ ≈ 1 .- η .^ 2 atol = 1e-11
    # V = -c ∫₀^η U, exact for a linear U
    η = collect(range(-0.5, 0.5, 11))
    @test transverse_velocity!(zeros(11), 0.3 .+ 2 .* η, 0.1, 6, 0.5) ≈ -0.5 .* (0.3 .* η .+ η .^ 2) atol = 1e-14
end

@testset "the self-similar flows on 801 nodes against NASA TM 110446" begin
    models = (kε = KEpsilon(), kω = KOmega(), sst = KOmegaSST(), sa = SpalartAllmaras())
    rates = Dict{Tuple{Symbol, Symbol}, Float64}()
    for (flow, key) in ((MIXING_LAYER, :mixing_layer), (PLANE_JET, :plane_jet)), (name, model) in pairs(models)
        s = similarity(model, flow; n = 801)
        @test s.residual < 1e-10 && s.dτ == 0.05 && s.iters <= 4000      # observed 1,200 to 2,600 steps
        U, Nt = s.U, s.Nt
        # the velocity monotone between its ends to rounding (relax! keeps every field at least
        # floatmin(), the zero ends too); the eddy viscosity positive, at its free-stream value
        # N∞ = 10⁻⁸ at the edges (the mixing layer's both, the jet's outer one), and peaking at 10⁻³
        # to 10⁻² (observed 0.0015 to 0.0067)
        if key === :mixing_layer
            @test U[1] <= floatmin() && U[end] == 1 && all(>=(-1e-15), diff(U))
            @test Nt[1] ≈ 1e-8 rtol = 1e-6
        else
            @test U[1] == 1 && U[end] <= floatmin() && all(<=(1e-15), diff(U))
        end
        @test Nt[end] ≈ 1e-8 rtol = 1e-6
        @test all(>(0), Nt) && 1e-3 < maximum(Nt) < 1e-2
        rates[(key, name)] = spreading_rate(s, flow)
    end
    # The TM's own solutions: the k-ε model (Launder and Sharma's, the standard one away from walls)
    # and Spalart–Allmaras within 0.5%, SST within 2% (observed -0.29%, -0.00%; -0.05%, +0.40%;
    # -0.93%, -1.45%). Wilcox's k-ω of 2006 is not among them: observed 0.066827 and 0.098053.
    for key in (:mixing_layer, :plane_jet)
        @test rates[(key, :kε)] ≈ TM_RATES[key].kε rtol = 0.005
        @test rates[(key, :sa)] ≈ TM_RATES[key].sa rtol = 0.005
        @test rates[(key, :sst)] ≈ TM_RATES[key].sst rtol = 0.02
    end
    @test rates[(:mixing_layer, :kω)] ≈ 0.066827 rtol = 1e-3
    @test rates[(:plane_jet, :kω)] ≈ 0.098053 rtol = 1e-3
    # Against the measured rates: every model spreads the mixing layer too slowly (k-ω the most)
    # and Spalart–Allmaras the jet too fast; the k-ε model and SST spread the jet within 1% of the
    # range.
    @test all(m -> rates[(:mixing_layer, m)] < 0.95 * MEASURED.mixing_layer, keys(models))
    @test rates[(:mixing_layer, :kω)] < 0.6 * MEASURED.mixing_layer
    @test rates[(:plane_jet, :sa)] > 1.25 * MEASURED.plane_jet[2]
    for m in (:kε, :sst)
        @test 0.99 * MEASURED.plane_jet[1] <= rates[(:plane_jet, m)] <= 1.01 * MEASURED.plane_jet[2]
    end
end
