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

# The constraints above admit every limiter, so pin each one's own curve (Sweby's diagram) at two
# slope ratios: a limiter swapped for another, or mistyped, then fails.
@testset "each limiter's formula" begin
    for (L, ψhalf, ψ3) in ((VanLeer(), 2 / 3, 1.5),       # 2r / (1 + r)
                           (Minmod(), 0.5, 1.0),          # min(r, 1)
                           (Koren(), 2 / 3, 2.0),         # min(2r, (1 + 2r) / 3, 2)
                           (Superbee(), 1.0, 2.0),        # max(min(2r, 1), min(r, 2))
                           (MC(), 0.75, 2.0))             # min(2r, (1 + r) / 2, 2)
        @test IncompressibleCFD.limiter(L, 0.5) ≈ ψhalf
        @test IncompressibleCFD.limiter(L, 3.0) ≈ ψ3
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

# With every wall at rest the square's reflections map solutions to solutions, so the discrete
# convection term must reflect with the field. Each face's upwind side is picked from its own
# velocity, and a wrong pick on any one family of faces (south faces of the v-flux, say) breaks the
# symmetry, while the cavity benchmarks barely notice it.
@testset "convection commutes with the reflections of the square" begin
    N = 12
    g = Grid(N)
    U = [sin(1.3i + 0.7j) + 0.3cos(2.1i * j / N) for i in 1:N+1, j in 1:N+2]      # no symmetry
    V = [cos(0.9i - 1.1j) + 0.2sin(1.7i + 0.4j^2 / N) for i in 1:N+2, j in 1:N+1]
    IncompressibleCFD.apply_bc!(U, V, g, walls(), 0.0)
    for s in (Central(), Blend(0.5), VanLeer(), Koren(), Minmod(), Superbee(), MC())
        Cu, Cv = zero(U), zero(V)
        IncompressibleCFD.convection!(Cu, Cv, U, V, g, s)
        # y -> 1 - y: u even, v odd (u row j <-> N + 3 - j, v row j <-> N + 2 - j)
        Cuy, Cvy = zero(U), zero(V)
        IncompressibleCFD.convection!(Cuy, Cvy, U[:, end:-1:1], -V[:, end:-1:1], g, s)
        @test Cuy[2:N, 2:N+1] ≈ Cu[2:N, N+1:-1:2] atol = 1e-12
        @test Cvy[2:N+1, 2:N] ≈ -Cv[2:N+1, N:-1:2] atol = 1e-12
        # x -> 1 - x: u odd, v even
        Cux, Cvx = zero(U), zero(V)
        IncompressibleCFD.convection!(Cux, Cvx, -U[end:-1:1, :], V[end:-1:1, :], g, s)
        @test Cux[2:N, 2:N+1] ≈ -Cu[N:-1:2, 2:N+1] atol = 1e-12
        @test Cvx[2:N+1, 2:N] ≈ Cv[N+1:-1:2, 2:N] atol = 1e-12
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