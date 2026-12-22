# Shared by this example's script and its CI check. Betts & Bokhari's tall cavity, ERCOFTAC case
# 79: air (Pr = 0.71) between vertical plates W = 76.2 mm apart and 2.18 m high, held 19.6 or 39.9 K
# apart, Ra = 0.86 × 10⁶ and 1.43 × 10⁶ on the width. The roof and the floor conduct partially, so
# that their temperatures fall nearly linearly from the hot plate to the cold one, which
# DifferentiallyHeatedCavity's `ends = :conducting` idealizes as θ = 1/2 − x. In its free-fall
# units: lengths of W, velocities of √(gβΔT W), θ = (T − T_m)/ΔT, the hot plate at x = 0.
using IncompressibleCFD
include(joinpath(@__DIR__, "..", "common.jl"))

const ICFD = IncompressibleCFD

const W_MM, H_MM, PR = 76.2, 2180.0, 0.71
const ASPECT = H_MM / W_MM
const CASES = (lo = (Ra = 0.86e6, ΔT = 19.6, folder = "low-ra"), hi = (Ra = 1.43e6, ΔT = 39.9, folder = "high-ra"))
const HEIGHTS = (0.05, 0.10, 0.30, 0.40, 0.50, 0.60, 0.70, 0.90, 0.95)       # y/H of the measured profiles

tall_cavity(case::Symbol = :lo; model = LaunderSharmaKEpsilon()) =
    WithViscosity(DifferentiallyHeatedCavity(Ra = CASES[case].Ra, Pr = PR, H = ASPECT, ends = :conducting), model)

# Nx × 8Nx cells, clustered toward all four sides.
cells(Nx) = MAC2(Nx, 8Nx; x = ClusteredSpacing(2.0), y = ClusteredSpacing(2.0))

# The measured profiles across the cavity's mid-depth: the mean vertical velocity (mv) and
# temperature (mt) at each height, as the ERCOFTAC database serves them, one file each. The
# database is licensed CC BY-NC-SA 4.0, so the repository does not store them: the study script
# downloads them from their URLs into data/, which git ignores.
const DATA = joinpath(@__DIR__, "data")
const SOURCE = "http://cfd.mace.manchester.ac.uk/ercoftac/lib/exe/fetch.php?media=cdata:case079:"
data_file(kind, h, case) = "$(kind)_z0_$(lpad(round(Int, 100h), 2, '0'))_$case.dat"
data_files() = [(file = data_file(kind, h, case), url = SOURCE * CASES[case].folder * ":" * data_file(kind, h, case))
                for case in keys(CASES) for kind in ("mv", "mt") for h in HEIGHTS]
has_data(dir = DATA) = all(f -> isfile(joinpath(dir, f.file)), data_files())

# f at x by linear interpolation in the table (xs, fs), xs ascending or descending; NaN outside it.
function interpolate(xs, fs, x)
    for k in 1:length(xs)-1
        a, b = xs[k], xs[k+1]
        min(a, b) <= x <= max(a, b) || continue
        return a == b ? fs[k] : fs[k] + (x - a) / (b - a) * (fs[k+1] - fs[k])
    end
    return NaN
end

# T_m, which the database does not give: the flow is anti-symmetric about the cavity's centre, so
# T(x, y) + T(W − x, H − y) = 2T_m, and T_m is the mean of the left side over the points of each
# profile at y/H ≤ 1/2, the profile at 1 − y/H interpolated to W − x where it reaches. T maps each
# height to its (x in mm from the cold plate, T).
function mean_temperature(T)
    s, n = 0.0, 0
    for h in HEIGHTS
        h <= 0.5 || continue
        (xa, ta), (xb, tb) = T[h], T[round(1 - h, digits = 2)]
        for (x, t) in zip(xa, ta)
            t2 = interpolate(xb, tb, W_MM - x)
            isnan(t2) && continue
            s, n = s + (t + t2) / 2, n + 1
        end
    end
    return s / n
end

# The measurements of a case in free-fall units: for each height, x from the hot plate with v and
# θ, and the T_m and free-fall velocity √(gβΔT W) (β = 1/T_m) that convert them.
function measurements(case::Symbol, dir = DATA)
    raw(kind, h) = read_columns(joinpath(dir, data_file(kind, h, case)))
    Tm = mean_temperature(Dict(h => raw("mt", h) for h in HEIGHTS))
    ΔT = CASES[case].ΔT
    U0 = sqrt(9.81 * ΔT * W_MM / 1000 / (Tm + 273.15))
    profiles = Dict(map(HEIGHTS) do h
        (xv, v), (xt, T) = raw("mv", h), raw("mt", h)
        h => (xv = 1 .- xv ./ W_MM, v = v ./ U0, xθ = 1 .- xt ./ W_MM, θ = (T .- Tm) ./ ΔT)
    end)
    return (; Tm, U0, profiles)
end

# The computed v and θ across the cavity at the height y (the cell centres' values, interpolated
# linearly between the rows of centres either side of it) with the walls' values, v = 0 and θ = ±1/2.
function computed_profile(st::Fields, y)
    g = st.grid
    ys = [ICFD.cell_at(g.yaxis, j) for j in 2:g.Ny+1]
    j = clamp(searchsortedlast(ys, y), 1, g.Ny - 1)
    w = (y - ys[j]) / (ys[j+1] - ys[j])
    at(f, i) = (1 - w) * f(i, j + 1) + w * f(i, j + 2)                 # j + 1, j + 2: rows with ghosts
    vc(i, jj) = (st.V[i, jj-1] + st.V[i, jj]) / 2
    θc(i, jj) = st.C.T[i, jj]
    x = [0.0; [ICFD.cell_at(g.xaxis, i) for i in 2:g.Nx+1]; 1.0]
    return (x = x, v = [0.0; [at(vc, i) for i in 2:g.Nx+1]; 0.0], θ = [0.5; [at(θc, i) for i in 2:g.Nx+1]; -0.5])
end

# The hot plate's local Nusselt number −∂θ/∂x on each row of cells, and its mean over the height.
function nusselt(st::Fields)
    g = st.grid
    nu = wall_gradient(st, :T, :west)
    return (local_ = nu, mean = sum(nu[j] * ICFD.width(g.yaxis, j + 1) for j in 1:g.Ny) / ASPECT)
end

# The largest y⁺ of the first cells' centres along the hot plate, x₁u_τ/ν with u_τ = √(ν|∂v/∂x|)
# from the first cells' v, zero on the plate: √(x₁|v₁|/ν).
function first_yplus(st::Fields, pb)
    g, ν = st.grid, ICFD.viscosity(pb)
    x1 = ICFD.cell_at(g.xaxis, 2)
    return maximum(sqrt(x1 * abs(st.V[2, j-1] + st.V[2, j]) / 2 / ν) for j in 2:g.Ny+1)
end

# A computed profile against a measured one at the height h: the peaks of v on the hot (upward)
# and cold sides, θ at mid-width, and the largest deviations from the measured points.
function scores(c, m)
    vc = [interpolate(c.x, c.v, x) for x in m.xv]
    θc = [interpolate(c.x, c.θ, x) for x in m.xθ]
    return (up = maximum(c.v), down = minimum(c.v), θmid = interpolate(c.x, c.θ, 0.5),
            up_m = maximum(m.v), down_m = minimum(m.v), θmid_m = interpolate(m.xθ, m.θ, 0.5),
            dv = maximum(abs, vc .- m.v), dθ = maximum(abs, θc .- m.θ))
end

# The flow from rest to a steady state (residual 1e-5, within t = 1000) with the model on Nx × 8Nx
# cells, and the time it took.
function steady(case, model, Nx; dt = 0.02, tol = 1e-5, maxit = round(Int, 1000 / dt))
    t0 = time()
    s = simulate(tall_cavity(case; model), cells(Nx), RK3CN(); dt, tol, maxit)
    return s, time() - t0
end
