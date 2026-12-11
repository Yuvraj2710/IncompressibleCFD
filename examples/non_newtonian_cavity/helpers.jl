# Shared by this example's scripts and its CI check.
include(joinpath(@__DIR__, "..", "common.jl"))

const DATA = joinpath(@__DIR__, "data")

# The columns of a reference table in data/.
reference(name) = read_columns(joinpath(DATA, name))

# Syrakos, Georgiou & Alexandrou's cavity filled with a Bingham plastic, regularized as
# Papanastasiou's. With the lid's speed and the side both 1, as theirs: Re = 1/ν, ν being the
# plastic viscosity over the density; the Bingham number Bn = τy L/(μ U) makes the yield stress
# over the density Bn/Re; and their regularization parameter M = mU/L is m. The solver always
# convects, so creeping flow (Re = 0) takes Re = 1e-6, which changes the velocity by about 1e-6.
const CREEPING_RE = 1e-6
function bingham_cavity(Re, Bn; M = 400)
    r = Re == 0 ? CREEPING_RE : float(Re)
    return WithViscosity(LidDrivenCavity(Re = r), Bingham(viscosity = 1 / r, yield_stress = Bn / r, regularization = M))
end

# A power-law fluid in the cavity, ν = K γ̇^(n−1). With Re = U^(2−n) L^n / K (Neofytou 2005; Li et
# al. 2014) and U = L = 1, K = 1/Re. A shear-thinning fluid's viscosity is unbounded where it does
# not shear, so for n < 1 it is capped at CAP·K, which changes nothing the references tabulate:
# caps of 10K and 1000K give the same vortex to five digits at Re = 100 and 500.
const CAP = 100
power_law_cavity(Re, n) = WithViscosity(LidDrivenCavity(Re = float(Re)),
                                        PowerLaw(consistency = 1 / Re, index = n, bounds = (0, n < 1 ? CAP / Re : Inf)))

# The steady flow of a problem on N × N cells: MAC2 with central convection and RK3CN, from rest,
# with its wall time.
function solve(pb, N; tol = 1e-7)
    t0 = time()
    s = simulate(pb, MAC2(N), RK3CN(); tol)
    return (; s..., seconds = time() - t0)
end

# u on the vertical centreline at heights ys, interpolated between the faces and the walls (u = 1
# on the lid): linearly, as Syrakos et al. interpolate their tables, or with interp3, cubics
# through the four nearest points, whose error stays below the discretization's.
centreline_u(s, ys; interp = interp1) = (yc = [0.0; s.yu; 1.0]; uc = [0.0; s.u_cl; 1.0]; [interp(yc, uc, y) for y in ys])

# Syrakos et al.'s (2014) L¹ norms of u and v, the averages of |u| and |v| over the cells, here
# with each cell's velocity the mean of its two faces'.
function l1_norms(s)
    U, V = s.state.U, s.state.V
    Nx, Ny = size(U, 1) - 1, size(V, 2) - 1
    u = sum(abs(U[i, j+1] + U[i+1, j+1]) / 2 for i in 1:Nx, j in 1:Ny) / (Nx * Ny)
    v = sum(abs(V[i+1, j] + V[i+1, j+1]) / 2 for i in 1:Nx, j in 1:Ny) / (Nx * Ny)
    return (; u, v)
end

# The strain rate γ̇ = √(2 S:S) at the cell centres, as MAC2 takes it: the normal rates at the
# centre, the shear rate's square averaged from the four corners.
function strain_rate(s)
    U, V, g = s.state.U, s.state.V, s.state.grid
    shear(a, b) = (U[a, b+1] - U[a, b]) / g.dy + (V[a+1, b] - V[a, b]) / g.dx     # at the node ((a−1)dx, (b−1)dy)
    return [begin
                ux, vy = (U[i+1, j+1] - U[i, j+1]) / g.dx, (V[i+1, j+1] - V[i+1, j]) / g.dy
                sqrt(2ux^2 + 2vy^2 + (shear(i, j)^2 + shear(i + 1, j)^2 + shear(i, j + 1)^2 + shear(i + 1, j + 1)^2) / 4)
            end for i in 1:g.Nx, j in 1:g.Ny]
end

# The magnitude of the stress, ν(γ̇) γ̇, at the cell centres over the yield stress: at most 1 where
# the plastic is unyielded, as Syrakos et al. draw it (τ ≤ Bn in their units).
function stress_over_yield(s, Re, Bn; M = 400)
    b = IncompressibleCFD.viscosity_model(bingham_cavity(Re, Bn; M))
    return [b(0.0, 0.0, 0.0, γ̇) * γ̇ / b.yield_stress for γ̇ in strain_rate(s)]
end

# The primary vortex: the stream function's minimum ψ and where it is.
function primary_vortex(s)
    g = s.state.grid
    e = extremum2(streamfunction(s.state.U, g.dy), g.dx, g.dy, argmin)
    return (ψ = e.value, x = e.x, y = e.y)
end

# The primary vortex of power-law fluids, keyed by (Re, n), NaN where a source gives no value.
# Neofytou's (2005) finite volumes, as Li et al. (2014, Table 1) quote them, give its centre; Li et
# al.'s lattice Boltzmann solution on 256 × 256 nodes gives the centre (Table 1) and ψ (Tables 2–4).
# Bell & Surana's (1994) finite elements give ψ = −0.103 (n = 1) and −0.117 (n = 1.5) at Re = 100.
const NEOFYTOU = Dict((100, 0.5) => (ψ = NaN, x = 0.7166, y = 0.7804), (100, 0.75) => (ψ = NaN, x = 0.6577, y = 0.7478),
                      (100, 1.0) => (ψ = NaN, x = 0.6123, y = 0.7359), (100, 1.5) => (ψ = NaN, x = 0.5647, y = 0.7240),
                      (500, 0.5) => (ψ = NaN, x = 0.5731, y = 0.5490), (500, 1.0) => (ψ = NaN, x = 0.5494, y = 0.5935),
                      (500, 1.5) => (ψ = NaN, x = 0.5495, y = 0.6380))
const LI = Dict((100, 0.5) => (ψ = -0.0648, x = 0.7168, y = 0.7826), (100, 0.75) => (ψ = NaN, x = 0.6576, y = 0.7498),
                (100, 1.0) => (ψ = -0.1023, x = 0.6166, y = 0.7379), (100, 1.5) => (ψ = -0.11522, x = 0.5628, y = 0.7282),
                (500, 0.5) => (ψ = -0.0611, x = 0.5793, y = 0.5497), (500, 1.0) => (ψ = NaN, x = 0.5467, y = 0.5947),
                (500, 1.5) => (ψ = -0.1284, x = 0.5495, y = 0.6378))
