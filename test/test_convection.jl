@testset "face reconstruction" begin
    @test IncompressibleCFD.face(Central(), 1.0, 3.0,  5.0) == 2.0
    @test IncompressibleCFD.face(Blend(1.0), 1.0, 3.0,  1.0) == 1.0   # upwind side is low side
    @test IncompressibleCFD.face(Blend(1.0), 1.0, 3.0, -1.0) == 3.0   # upwind side is high side
    @test IncompressibleCFD.face(Blend(0.0), 1.0, 3.0,  1.0) == 2.0   # γ = 0 is central
end

@testset "uniform flow has zero convection" begin
    g = Grid(8)
    U = ones(9, 10); V = zeros(10, 9)
    Cu = zero(U); Cv = zero(V)
    IncompressibleCFD.convection!(Cu, Cv, U, V, g, Central())
    @test maximum(abs, Cu) == 0.0
    @test maximum(abs, Cv) == 0.0
end

@testset "slope limiters satisfy the TVD constraints" begin
    for L in (VanLeer(), Koren(), Minmod(), Superbee(), MC())
        @test IncompressibleCFD.limiter(L, 1.0) ≈ 1.0            # 2nd order in smooth flow
        @test IncompressibleCFD.limiter(L, -1.0) == 0.0          # no new extrema
        @test IncompressibleCFD.limiter(L, 0.0) == 0.0
        for r in (0.1, 0.5, 1.0, 2.0, 5.0)
            ψ = IncompressibleCFD.limiter(L, r)
            @test 0.0 <= ψ <= min(2r, 2.0) + 1e-12      # inside the TVD region
        end
    end
end

@testset "facelim: central when smooth, upwind at walls and extrema" begin
    s = VanLeer()
    @test IncompressibleCFD.facelim(s, 0.0, 1.0, 2.0, 3.0,  1.0) ≈ 1.5    # constant gradient -> central
    @test IncompressibleCFD.facelim(s, 3.0, 2.0, 1.0, 0.0, -1.0) ≈ 1.5    # same, flow reversed
    @test IncompressibleCFD.facelim(s, NaN, 1.0, 3.0, NaN,  1.0) == 1.0   # far-upwind across wall -> upwind
    @test IncompressibleCFD.facelim(s, 0.0, 2.0, 1.0, 5.0,  1.0) == 2.0   # local maximum -> upwind (ψ=0)
    @test IncompressibleCFD.facelim(s, 5.0, 5.0, 5.0, 5.0,  1.0) == 5.0   # flat -> upwind value
end

@testset "limiters leave uniform flow untouched" begin
    g = Grid(8)
    U = ones(9, 10); V = zeros(10, 9)
    for s in (VanLeer(), Koren(), Superbee())
        Cu = zero(U); Cv = zero(V)
        IncompressibleCFD.convection!(Cu, Cv, U, V, g, s)
        @test maximum(abs, Cu) == 0.0
        @test maximum(abs, Cv) == 0.0
    end
end

@testset "van Leer reproduces the smooth Re=100 cavity" begin
    c = solve_cavity(N = 64, Re = 100.0, tol = 1e-7, scheme = Central())
    v = solve_cavity(N = 64, Re = 100.0, tol = 1e-7, scheme = VanLeer())
    @test v.divmax < 1e-6
    @test 0.7 < v.u_cl[end] < 1.0
    @test maximum(abs, v.u_cl .- c.u_cl) < 1.5e-2     # smooth flow: limiter ≈ central
end

@testset "van Leer stays bounded at Re=1000 where central would wiggle" begin
    s = solve_cavity(N = 48, Re = 1000.0, scheme = VanLeer(), maxit = 2500, tol = 1e-9)
    @test all(isfinite, s.fields.U) && all(isfinite, s.fields.V)
    @test maximum(abs, s.fields.U) < 3.0              # TVD: bounded, no oscillatory blow-up
    @test s.divmax < 1e-6
end