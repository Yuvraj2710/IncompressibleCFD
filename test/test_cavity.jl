# The cavity against published data is checked in examples/lid_driven_cavity/test.jl.
@testset "a lid moving the other way gives the mirror-image flow" begin
    # The unit square, a deep cavity and a shallow one, the last two with cells of Δx ≠ Δy.
    for (Nx, Ny, Lx, Ly) in ((16, 16, 1.0, 1.0), (12, 20, 1.0, 2.0), (24, 12, 2.0, 0.8))
        p = solve_cavity(Nx = Nx, Ny = Ny, Lx = Lx, Ly = Ly, Re = 100.0, ulid = 1.0, tol = 1e-8)
        m = solve_cavity(Nx = Nx, Ny = Ny, Lx = Lx, Ly = Ly, Re = 100.0, ulid = -1.0, tol = 1e-8)
        @test m.dt == p.dt > 0
        @test (p.grid.Nx, p.grid.Ny, p.grid.Lx, p.grid.Ly) == (Nx, Ny, Lx, Ly)
        @test p.divmax < 1e-12 && m.divmax < 1e-12
        # x -> Lx - x maps u-face i to Nx + 2 - i and v-cell i to Nx + 3 - i; u changes sign, v does not.
        @test maximum(abs, m.fields.U[2:Nx, 2:Ny+1] .+ reverse(p.fields.U[2:Nx, 2:Ny+1], dims = 1)) < 1e-10
        @test maximum(abs, m.fields.V[2:Nx+1, 2:Ny] .- reverse(p.fields.V[2:Nx+1, 2:Ny], dims = 1)) < 1e-10
    end
end

@testset "FFT and CG pressure solvers agree on the cavity" begin
    a = solve_cavity(N = 32, Re = 100.0, tol = 1e-7, psolver = :fft)
    b = solve_cavity(N = 32, Re = 100.0, tol = 1e-7, psolver = :cg)
    @test maximum(abs, a.u_cl .- b.u_cl) < 1e-5   # same steady state, independent solvers
    @test maximum(abs, a.v_cl .- b.v_cl) < 1e-5
    @test a.divmax < 1e-8                         # direct projection drives divergence to round-off
end