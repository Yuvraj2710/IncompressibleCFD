# Helpers for the turbulent channel, shared by the study (channel.jl) and the CI check (test.jl):
# the DNS profiles, Dean's correlation, the log law, and a run's profile and bulk velocity.
using IncompressibleCFD
include(joinpath(@__DIR__, "..", "common.jl"))

const ICFD = IncompressibleCFD
const DATA = joinpath(@__DIR__, "data")

# Lee & Moser's (2015) runs: their Re_τ, their bulk velocity U_b⁺ = U_b/u_τ (1/u_τ, as U_b = 1 in
# their units) and the file of their mean profile.
const DNS = ((Re_τ = 1000.512, Ub = 1 / 5.00256e-2, file = "lee_moser_retau1000.csv"),
             (Re_τ = 1994.756, Ub = 1 / 4.58794e-2, file = "lee_moser_retau2000.csv"),
             (Re_τ = 5185.897, Ub = 1 / 4.14872e-2, file = "lee_moser_retau5200.csv"))

# A DNS profile: y/δ, y⁺ and U⁺ at its points, from the wall to the centreline.
function reference(file)
    yd, yp, U = read_columns(joinpath(DATA, file))
    return (; yd, yp, U)
end

# U⁺ of the DNS at y⁺, linear in ln y⁺ between its points (exact along a log law).
dns_velocity(ref, yp) = interp1(log.(ref.yp), ref.U, log(yp))

# The bulk velocity U_b⁺ from Dean's (1978) correlation of the skin friction, C_f = 0.073 Re_m^(-1/4),
# with Re_m = 2U_b δ/ν = 2U_b⁺ Re_τ and C_f = 2τ_w/U_b² = 2/U_b⁺²: U_b⁺^(7/4) = (2/0.073) (2Re_τ)^(1/4).
dean_bulk(Re_τ) = (2 / 0.073 * (2Re_τ)^0.25)^(4 / 7)

# The log law the wall functions take, u⁺ = ln(E y⁺)/κ.
log_law(yp; κ = 0.41, E = 9.8) = log(E * yp) / κ

# u at the cell centres, averaged along the channel (it is uniform along it), with their heights.
function profile(st)
    g = st.grid
    y = [ICFD.cell_at(g.yaxis, j) for j in 2:g.Ny+1]
    u = [sum(@view st.U[2:end, j]) / g.Nx for j in 2:g.Ny+1]
    return (; y, u)
end

# The bulk velocity, the mean of u over the channel's height 2.
function bulk(st)
    g = st.grid
    return sum(sum(@view st.U[2:end, j]) / g.Nx * ICFD.width(g.yaxis, j) for j in 2:g.Ny+1) / 2
end

# A run on 4 × Ny cells to a steady state: the cells are 2/Ny high, so the centres of those next to
# the walls lie at y⁺ = Re_τ/Ny.
channel_run(Re_τ, Ny; tol = 1e-8) = simulate(TurbulentChannel(Re_τ = Re_τ), MAC2(4, Ny), RK3CN(); tol, maxit = 4_000_000)
