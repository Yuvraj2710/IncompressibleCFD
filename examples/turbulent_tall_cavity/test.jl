# CI check of Betts & Bokhari's tall cavity, run by test/runtests.jl. To run it alone, set the test
# environment up as in the README's Tests section, then
# julia --project=test examples/turbulent_tall_cavity/test.jl. The full study is betts_bokhari.jl,
# which downloads the measurements; this check needs none.
using Test
include(joinpath(@__DIR__, "helpers.jl"))

@testset "the helpers" begin
    @test interpolate([0.0, 1.0, 3.0], [0.0, 2.0, 4.0], 2.0) ≈ 3.0
    @test interpolate([3.0, 1.0, 0.0], [4.0, 2.0, 0.0], 0.5) ≈ 1.0       # descending, as x from the hot plate is
    @test isnan(interpolate([0.0, 1.0], [0.0, 1.0], 1.5))
    files = data_files()
    @test length(files) == 36 && allunique(f.file for f in files) && allunique(f.url for f in files)
    @test data_file("mv", 0.05, :lo) == "mv_z0_05_lo.dat" && data_file("mt", 0.9, :hi) == "mt_z0_90_hi.dat"
    @test any(f -> endswith(f.url, "case079:high-ra:mt_z0_95_hi.dat"), files)
    @test !has_data(mktempdir())

    # Profiles anti-symmetric about the centre, T(W − x, H − y) − T_m = T_m − T(x, y), written in the
    # database's format: measurements recovers T_m and converts to free-fall units.
    dir = mktempdir()
    Tm, ΔT = 25.15, CASES.lo.ΔT
    T(x, h) = Tm + ΔT * (0.4 * sin(π * (x / W_MM - 0.5)) + 0.3 * (h - 0.5))
    vel(x, h) = 0.1 * sin(2π * x / W_MM) * (1 + h)
    xs = collect(range(0.33, 75.87, length = 41))
    for h in HEIGHTS, (kind, f, unit) in (("mt", T, "T (deg C)"), ("mv", vel, "V (m/s)"))
        open(joinpath(dir, data_file(kind, h, :lo)), "w") do io
            println(io, "# Natural Convection in Tall Cavity\n#      x (mm)     $unit")
            foreach(x -> println(io, "  ", x, "   ", f(x, h)), xs)
            println(io, " ")
        end
    end
    m = measurements(:lo, dir)
    @test m.Tm ≈ Tm rtol = 1e-12
    @test m.U0 ≈ sqrt(9.81 * ΔT * 0.0762 / (Tm + 273.15)) rtol = 1e-12
    p = m.profiles[0.3]
    @test p.xθ ≈ 1 .- xs ./ W_MM && p.θ ≈ (T.(xs, 0.3) .- Tm) ./ ΔT && p.v ≈ vel.(xs, 0.3) ./ m.U0

    # computed_profile on known fields: θ = 1/2 − x and v = x(1 − x)y read back exactly at the cells'
    # centres (v is linear in y), and nusselt's −∂θ/∂x = 1.
    pb, d = tall_cavity(:lo), cells(4)
    st = ICFD.initial_state(d, pb)
    g = st.grid
    for j in 1:g.Ny+2, i in 1:g.Nx+2
        x, y = ICFD.cell_at(g.xaxis, i), ICFD.cell_at(g.yaxis, j)
        st.C.T[i, j] = 0.5 - x
        j <= g.Ny + 1 && (st.V[i, j] = x * (1 - x) * ICFD.face_at(g.yaxis, j))
    end
    y = 0.3 * ASPECT
    c = computed_profile(st, y)
    @test c.x[1] == 0 && c.x[end] == 1 && issorted(c.x) && length(c.x) == g.Nx + 2
    @test c.θ ≈ 0.5 .- c.x
    @test c.v[2:end-1] ≈ c.x[2:end-1] .* (1 .- c.x[2:end-1]) .* y
    @test nusselt(st).mean ≈ 1 && all(≈(1), nusselt(st).local_)
    x1 = c.x[2]                                     # v₁ = x₁(1 − x₁)y at most: y = H at the top cell
    @test first_yplus(st, pb) ≈ sqrt(x1 * x1 * (1 - x1) * ICFD.cell_at(g.yaxis, g.Ny + 1) / ICFD.viscosity(pb))
    # scores against a "measurement" equal to the computed profile, sampled between the cells
    xm = range(0.99, 0.01, length = 30)
    r = scores(c, (xv = xm, v = [interpolate(c.x, c.v, x) for x in xm], xθ = xm, θ = 0.5 .- xm))
    @test r.dv < 1e-14 && r.dθ < 1e-14 && abs(r.θmid) < 1e-14 && abs(r.θmid_m) < 1e-14
    @test r.up == maximum(c.v) && 0 < r.up_m <= r.up && r.down == 0
end

# How far a field at MAC2's cells (C), x-faces (U) or y-faces (V) is from the cavity's symmetry about
# its centre, (x, y) → (1 − x, H − y), under which θ, u and v change sign (sign = −1) and k does not.
function asymmetry(f, kind, g; sign = -1)
    Nx, Ny = g.Nx, g.Ny
    I, J, mi, mj = kind === :U ? (1:Nx+1, 2:Ny+1, Nx + 2, Ny + 3) : kind === :V ? (2:Nx+1, 1:Ny+1, Nx + 3, Ny + 2) :
                   (2:Nx+1, 2:Ny+1, Nx + 3, Ny + 3)
    return maximum(abs(f[i, j] - sign * f[mi-i, mj-j]) for i in I, j in J)
end

# The first 100 time units on 16 × 128 cells with Launder & Sharma's model and SST (several seconds
# each), from rest: the flow keeps the cavity's symmetry about its centre to rounding, k stays
# positive, the core turns turbulent, and the layers rise along the hot plate and fall along the
# cold one. Observed: Nu 7.27 and 4.58, v peaking at ±0.417 and ±0.793 across mid-height, where
# ν_t/ν reaches 32.0 and 16.5, and the first cells' centres at y⁺ = 1.04 and 1.11 at most. These coarse cells never settle (on 32 × 256 the flow is steady), so
# the check stops at t = 100; the comparison with the measurements is betts_bokhari.jl's.
@testset "16 × 128 cells to t = 100" begin
    for (model, nu, vpeak, ratio) in ((LaunderSharmaKEpsilon(), 7.27, 0.417, 32.0), (KOmegaSST(), 4.58, 0.793, 16.5))
        pb = tall_cavity(:lo; model)
        s = simulate(pb, cells(16), RK3CN(); dt = 0.04, tend = 100.0)
        st, g = s.state, s.state.grid
        k = st.T.k
        @test s.divmax < 1e-12 && all(isfinite, st.U) && all(isfinite, st.V)
        @test asymmetry(st.C.T, :C, g) < 1e-10 && asymmetry(st.U, :U, g) < 1e-10 && asymmetry(st.V, :V, g) < 1e-10
        @test asymmetry(k, :C, g; sign = 1) < 1e-10 && minimum(k[2:end-1, 2:end-1]) > 0
        @test nusselt(st).mean ≈ nu rtol = 0.02
        c = computed_profile(st, 0.5 * ASPECT)
        @test maximum(c.v) ≈ vpeak rtol = 0.02
        @test minimum(c.v) ≈ -vpeak rtol = 0.02
        @test argmax(c.v) < length(c.x) / 2 < argmin(c.v)                  # up the hot plate, down the cold
        νt = ICFD.eddy_viscosity(st, pb) ./ ICFD.viscosity(pb)
        @test maximum(νt) ≈ ratio rtol = 0.02
        @test minimum(νt) >= 0
        @test first_yplus(st, pb) < 1.5                  # the first cells near the sublayer: 1.04 and 1.11
    end
end
