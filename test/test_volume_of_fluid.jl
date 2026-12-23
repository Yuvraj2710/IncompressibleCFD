# Volumes of fluid (volume_of_fluid.jl, mac/volume_of_fluid.jl, mac/plic.jl): the arguments and what
# they refuse; a cell's PLIC segment, exact; the normals, exact for lines through the centre of the
# 3 × 3 block within 26° of an axis; the height-function curvature of circles, second order;
# advection that keeps each fluid's volume to rounding error and c within [0, 1], between walls and
# across periodic sides; a drop at rest whose currents vanish to rounding error, its pressure jump
# σ/R at second order; the smoothed density and the harmonic viscosity of two fluids, and their
# projections settled; steps that allocate nothing; and the default step.
using Random

@testset "a volume fraction's arguments and what it refuses" begin
    c = VolumeOfFluid(shape = ICFD.Disk(0.5, 0.5, 0.25), tension = 2.0)
    vt = c.volume_tracking
    @test c.diffusivity == 0 && vt.tension == 2.0 && vt.fluids === nothing && vt.smoothing && all(b -> b isa Neumann, c.bcs)
    @test c.initial(0.5, 0.5) == 1 && c.initial(0.8, 0.5) == 0
    @test ICFD.Disk(0.5, 0.5, 0.25, false)(0.5, 0.5) == -0.25
    for bad in (-1.0, Inf, NaN)
        @test_throws ArgumentError VolumeOfFluid(shape = ICFD.Disk(0.5, 0.5, 0.25), tension = bad)
    end
    @test_throws "neither diffuses nor has a source" Scalar(diffusivity = 0.1, bcs = c.bcs, volume_tracking = VolumeTracking())
    @test_throws "not both" Scalar(diffusivity = 0.0, bcs = c.bcs, volume_tracking = VolumeTracking(),
                                   cahn_hilliard = CahnHilliard(mobility = 1e-3, width = 0.1, tension = 1.0))
    @test_throws ArgumentError DamBreak(length = 1.0)
    @test_throws ArgumentError DamBreak(a = 0.0)
    run(pb, d = MAC2(8)) = simulate(pb, d, RK3CN(); dt = 1e-3, tend = 1e-3)
    drop = StaticDrop(vof = true)
    @test_throws "does not track volumes of fluid" run(drop, DGSEM(2, 3))
    @test_throws "does not transport scalars" run(drop, MAC4(8))
    @test_throws "uniform square cells" run(drop, MAC2(8, 6))
    @test_throws "uniform square cells" run(drop, MAC2(8; x = ClusteredSpacing(1.5)))
    fluids = TwoFluids(densities = (10.0, 1.0), viscosities = (0.5, 0.05))
    @test_throws "psolver = :fft" run(StaticDrop(; vof = true, fluids), MAC2(8; psolver = :cg))
    @test run(StaticDrop(vof = true), MAC2(8; psolver = :cg)).iters == 1        # one density: no settling
    with_c(pb, s) = WithScalars(pb, (; c = s))
    disk = ICFD.Disk(0.5, 0.5, 0.25)
    @test_throws "between walls and across periodic sides only" run(with_c(PoiseuilleFlow(periodic = false),
                                                                           VolumeOfFluid(shape = disk)), MAC2(16, 8))
    @test_throws "turbulent" run(WithViscosity(drop, KEpsilon()))
    @test_throws "solid blocks" run(WithSolids(drop, SolidBlock((0.0, 0.25), (0.0, 0.25))))
    φ = PhaseField(mobility = 1e-3, width = 0.1, tension = 1.0)
    @test_throws "not both" run(WithScalars(LidDrivenCavity(), (; c = VolumeOfFluid(shape = disk), φ)))
    @test_throws "only one volume fraction" run(WithScalars(LidDrivenCavity(), (; c = VolumeOfFluid(shape = disk),
                                                                                c2 = VolumeOfFluid(shape = disk))))
    south(s) = (south = s, east = Neumann(), north = Neumann(), west = Neumann())
    @test_throws "a volume fraction's sides are Neumann()" run(with_c(LidDrivenCavity(), VolumeOfFluid(shape = disk,
                                                                                                       bcs = south(Dirichlet(1.0)))))
    @test_throws "a volume fraction's sides are Neumann()" run(with_c(LidDrivenCavity(), VolumeOfFluid(shape = disk,
                                                                                                       bcs = south(Neumann(0.5)))))
    @test_throws "same density" run(WithDensity(drop, PrescribedDensity((x, y, t) -> 1.0)))
    @test_throws "own density" run(WithDensity(StaticDrop(; vof = true, fluids), PrescribedDensity((x, y, t) -> 1.0)))
end

@testset "a cell's PLIC segment" begin
    # The area of fluid 1 that the line m·x = α leaves in the cell and in a box of it, and α back
    # from the area, for normals of any signs and lengths.
    @test ICFD.plic_area(1.0, 1.0, 0.5) == 0.125 && ICFD.plic_area(1.0, 0.0, 0.3) ≈ 0.3
    @test ICFD.plic_area(-1.0, 1.0, 0.0) == 0.5 && ICFD.plic_area(0.0, -2.0, -1.0) == 0.5
    @test ICFD.plic_area(1.0, 1.0, -0.1) == 0 && ICFD.plic_area(1.0, 1.0, 2.1) == 1
    @test ICFD.plic_box_area(1.0, 1.0, 0.5, 0.0, 0.5, 0.0, 0.5) == 0.125
    @test ICFD.plic_box_area(1.0, 0.0, 0.25, 0.0, 0.5, 0.0, 1.0) == 0.25
    # a line that misses the cell, or touches it at a corner only, has its segment at the centre
    @test ICFD.plic_segment(1.0, 1.0, 0.0) == ((0.5, 0.5), (0.5, 0.5)) == ICFD.plic_segment(1.0, 1.0, 2.0)
    rng = MersenneTwister(3)
    e_area = e_line = e_side = 0.0
    for _ in 1:20_000
        θ, c = 2π * rand(rng), rand(rng)
        m1, m2 = 3 * cos(θ), 3 * sin(θ)
        α = ICFD.plic_alpha(m1, m2, c)
        e_area = max(e_area, abs(ICFD.plic_area(m1, m2, α) - c))
        for (x, y) in ICFD.plic_segment(m1, m2, α)
            e_line = max(e_line, abs(m1 * x + m2 * y - α) / 3)
            e_side = max(e_side, min(abs(x), abs(1 - x), abs(y), abs(1 - y)))   # on a side of the cell
        end
    end
    @test e_area < 1e-15 && e_line < 1e-15 && e_side < 1e-15
end

@testset "the normals" begin
    # The fractions of the 3 × 3 cells around a line m·x = β through the middle cell: lines through
    # its centre within 26° of an axis cross no column's top or bottom, and MYC gives them exactly;
    # of 10 800 lines at 3600 angles, 10 190 exactly, the others within 0.0047.
    block(n1, n2, β) = (a, b) -> ICFD.plic_area(n1, n2, β - n1 * a - n2 * b)
    err(n1, n2, m) = hypot(m[1] - n1 / (abs(n1) + abs(n2)), m[2] - n2 / (abs(n1) + abs(n2)))
    e_axis = 0.0
    for θ in -26.0:0.25:26.0, base in (0, 90, 180, 270)
        n1, n2 = cosd(θ + base), sind(θ + base)
        e_axis = max(e_axis, err(n1, n2, ICFD.myc_normal(block(n1, n2, (n1 + n2) / 2))))
    end
    @test e_axis < 1e-14
    exact, e_any = 0, 0.0
    for k in 0:3599, (x0, y0) in ((0.5, 0.5), (0.3, 0.6), (0.7, 0.35))
        n1, n2 = cospi((k + 0.5) / 1800), sinpi((k + 0.5) / 1800)
        e = err(n1, n2, ICFD.myc_normal(block(n1, n2, n1 * x0 + n2 * y0)))
        exact += e < 1e-12
        e_any = max(e_any, e)
    end
    @test exact >= 10_150 && e_any < 0.005
end

# The largest |κR - 1| over the cells that a circle of radius 10, 20 and 40 cells crosses, at 10
# random centres within a cell each: 0.0099, 0.0021 and 0.00048, second order.
@testset "the curvature of circles" begin
    rng = MersenneTwister(1)
    bcs = (south = Neumann(), east = Neumann(), north = Neumann(), west = Neumann())
    errs = map((10, 20, 40)) do Rc
        N = 2Rc + 12
        g = ICFD.Grid(N, N)
        maximum(1:10) do _
            disk = ICFD.Disk((N / 2 + rand(rng)) / N, (N / 2 + rand(rng)) / N, Rc / N)
            C = zeros(N + 2, N + 2)
            ICFD.initial_fractions!(C, g, disk)
            κ = interface_curvature(C, g, bcs)
            @test count(!isnan, κ) > 4Rc
            maximum(k -> isnan(k) ? 0.0 : abs(k * Rc / N - 1), κ)
        end
    end
    @test errs[1] < 0.012
    @test log2(errs[1] / errs[2]) > 1.9 && log2(errs[2] / errs[3]) > 1.9
end

# The largest distance of the interface's segments, ends and midpoints, from the exact interface.
interface_error(r, dist) = maximum(max(abs(dist(p...)), abs(dist(q...)), abs(dist(((p .+ q) ./ 2)...)))
                                   for (p, q) in interface_segments(r.final, r.grid, r.bcs))
inner(C) = @view C[2:end-1, 2:end-1]

@testset "advection keeps the volumes" begin
    # Rider & Kothe's single vortex, which stretches a disk into a spiral and, reversing at T/2 = 4,
    # brings it back: the volume kept to rounding error, c within [0, 1], and the interface back
    # within 0.087 and 0.019 of the circle on 64² and 128² cells (one step per 1/N).
    vortex(x, y, t) = sinpi(x)^2 * sinpi(y)^2 * cospi(t / 8) / π
    errs = map((64, 128)) do N
        r = advect_fraction(ICFD.Disk(0.5, 0.75, 0.15), vortex; N, tend = 8.0, steps = 8N)
        @test abs(sum(inner(r.final)) - sum(inner(r.initial))) < 1e-14 * sum(inner(r.initial)) * N
        @test 0 <= minimum(r.final) && maximum(r.final) <= 1
        @test all(c -> c == 0 || c == 1 || 1e-12 <= c <= 1 - 1e-12, r.final)
        interface_error(r, (x, y) -> hypot(x - 0.5, y - 0.75) - 0.15)
    end
    @test errs[1] < 0.09 && errs[2] < 0.02
    # a disk carried diagonally across the periodic unit square, back after one period: within
    # 0.0067 and 0.0023 of the circle on 32² and 64² cells
    errs = map((32, 64)) do N
        r = advect_fraction(ICFD.Disk(0.5, 0.5, 0.2), (x, y, t) -> y - x; N, tend = 1.0, steps = 4N, periodic = true)
        @test abs(sum(inner(r.final)) - sum(inner(r.initial))) < 1e-14 * sum(inner(r.initial)) * N
        @test 0 <= minimum(r.final) && maximum(r.final) <= 1
        interface_error(r, (x, y) -> hypot(x - 0.5, y - 0.5) - 0.2)
    end
    @test errs[1] < 0.007 && errs[2] < 0.0025
    @test_throws ArgumentError advect_fraction(ICFD.Disk(0.5, 0.5, 0.2), vortex; tend = 1.0, steps = 0)
end

# At rest with a uniform curvature the surface tension σκ∇c is the gradient of σκc, which the
# pressure balances exactly: from the initial fractions of a circle, the drop's currents vanish to
# rounding error by t = 2, between walls and across periodic sides, with fluids of the same or their
# own densities and viscosities; the pressure jump approaches σ/R = 4 at second order (by 0.0312 on
# 32² cells and 0.0076 on 64²).
@testset "a drop at rest comes to rest" begin
    jump(st, R) = begin
        g, P = st.grid, st.P
        r(i, j) = hypot(ICFD.centre(g, i + 1, j + 1)[1] - 0.5, ICFD.centre(g, i + 1, j + 1)[2] - 0.5)
        inside = [P[i, j] for i in 1:g.Nx, j in 1:g.Ny if r(i, j) < R / 2]
        outside = [P[i, j] for i in 1:g.Nx, j in 1:g.Ny if r(i, j) > 1.5R]
        sum(inside) / length(inside) - sum(outside) / length(outside)
    end
    fluids = TwoFluids(densities = (1.0, 0.1), viscosities = (0.1, 0.01))
    drop(periodic, fl) = StaticDrop(; R = 0.25, viscosity = 0.1, tension = 1.0, vof = true, periodic, fluids = fl)
    for (periodic, fl) in ((false, nothing), (false, fluids), (true, fluids))
        s = simulate(drop(periodic, fl), MAC2(32), RK3CN(); tend = 2.0)
        @test max(maximum(abs, s.state.U), maximum(abs, s.state.V)) < 1e-13
        @test abs(jump(s.state, 0.25) - 4) < 0.035
    end
    errs = map(N -> abs(jump(simulate(drop(false, fluids), MAC2(N), RK3CN(); tend = 0.5).state, 0.25) - 4), (32, 64))
    @test log2(errs[1] / errs[2]) > 1.9
end

@testset "two fluids of a volume fraction" begin
    # the density follows c smoothed with the weights 4, 2 and 1 over 16, the viscosity harmonic
    g = ICFD.Grid(8, 8)
    C, S = zeros(10, 10), zeros(10, 10)
    C[5, 5] = 1.0
    ICFD.smoothed_fraction!(S, C, g, map(_ -> Neumann(), ICFD.SIDE_NAMES))
    @test (S[5, 5], S[4, 5], S[5, 6], S[4, 4], S[6, 6]) == (0.25, 0.125, 0.125, 0.0625, 0.0625) && sum(S) == 1
    m = ICFD.FractionViscosity{:c}((10.0, 0.1))
    @test ICFD.fraction_viscosity(m, 0.5) ≈ 2 / (1 / 10 + 1 / 0.1) && ICFD.fraction_viscosity(m, 1.2) == 10
    pb = RisingBubble(case = 2, vof = true)
    @test ICFD.density_model(pb) isa ICFD.FractionDensity{:c} && ICFD.viscosity_model(pb) isa ICFD.FractionViscosity{:c}
    @test ICFD.density_bounds(pb) == (1.0, 1000.0) && ICFD.settles_every_projection(pb)
    @test !ICFD.settles_every_projection(StaticDrop(vof = true)) && !ICFD.settles_every_projection(RisingBubble(case = 2))
    # each projection is the one with the coefficient 1/ρ: the velocity is solenoidal and repeating
    # the projection barely moves it, by 9.96e-7 of its largest value on Julia 1.12 and 1.43e-6 on
    # 1.10, within the conjugate gradients' tolerance (SETTLE_RTOL, with densities 1000 apart); the
    # phase field's bubble, whose projections are extrapolated, moves by 9.7e-3
    d = MAC2(32, 64)
    st, ws = ICFD.initial_state(d, pb), ICFD.workspace(d, pb, RK3CN())
    tw = ICFD.TimeWorkspace(ICFD.velocity(st), ICFD.scalar_fields(st), ICFD.pressure(st))
    ICFD.initial_pressure!(st, tw, ws, d, pb, 0.0, 0.01)
    t = 0.0
    for it in 1:5
        t = ICFD.advance!(st, tw, ws, d, pb, RK3CN(), it, t, 0.01)
    end
    @test ICFD.max_divergence(d, ws, st) < 1e-12
    V = copy(st.V)
    @test ICFD.settle_pressure!(d, ws, st, 2 * ICFD.RK3_α[3] * 0.01, pb, t; rtol = 1e-8) <= 1
    @test maximum(abs, st.V .- V) < 1e-4 * maximum(abs, V)
    # the density from c itself with smoothing = false
    sharp = WithScalars(LidDrivenCavity(), (; c = VolumeOfFluid(shape = ICFD.Disk(0.5, 0.5, 0.25), smoothing = false,
                                                                fluids = TwoFluids(densities = (2.0, 1.0), viscosities = (1.0, 1.0)))))
    d = MAC2(16)
    st, ws = ICFD.initial_state(d, sharp), ICFD.workspace(d, sharp, RK3CN())
    @test ICFD.density_scalars(ws, st) === st.C
end

@testset "a MAC2 step with a volume fraction allocates nothing" begin
    function step_allocs(pb, d, ts)
        st, ws = ICFD.initial_state(d, pb), ICFD.workspace(d, pb, ts)
        tw = ICFD.TimeWorkspace(ICFD.velocity(st), ICFD.scalar_fields(st), ICFD.pressure(st))
        ICFD.advance!(st, tw, ws, d, pb, ts, 1, 0.0, 1e-4)
        ICFD.advance!(st, tw, ws, d, pb, ts, 2, 1e-4, 1e-4)
        return @allocated ICFD.advance!(st, tw, ws, d, pb, ts, 3, 2e-4, 1e-4)
    end
    fluids = TwoFluids(densities = (10.0, 1.0), viscosities = (0.5, 0.05))
    for periodic in (false, true), ts in (RK3CN(), AB2(), RK3(), Euler()), fl in (nothing, fluids)
        @test step_allocs(StaticDrop(; vof = true, periodic, fluids = fl), MAC2(16), ts) == 0
    end
end

@testset "a volume fraction's default step" begin
    # the capillary limit √3/ω, ω = √(σk³/(ρ₁ + ρ₂)) at k = π/h, binds RK3CN for a drop at rest
    k = π * 64
    @test ICFD.stable_dt(MAC2(64), StaticDrop(vof = true, viscosity = 0.1), RK3CN()) ≈ sqrt(3) / sqrt(k^3 / 2)
    fluids = TwoFluids(densities = (1.0, 0.1), viscosities = (0.1, 0.01))
    @test ICFD.stable_dt(MAC2(64), StaticDrop(; vof = true, viscosity = 0.1, fluids), RK3CN()) ≈ sqrt(3) / sqrt(k^3 / 1.1)
end
