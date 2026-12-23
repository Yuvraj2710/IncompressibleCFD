# Helpers of the capillary wave example: Prosperetti's amplitude, the amplitude of the wave a phase
# field carries, and the run.
using IncompressibleCFD, SpecialFunctions
using IncompressibleCFD.LinearAlgebra: eigvals

# The amplitude at time t of a small capillary wave of wavenumber k, starting from rest with the
# amplitude a0, on the interface between two unbounded fluids of density 1 and kinematic viscosity
# ν, without gravity: Prosperetti's (1981) solution, as Denner (2016) gives it (his eqs. 12 and 13,
# the last term of the quartic ω0² where he prints ω0). With q = νk² and ω0² = σk³/2,
#   a(t) = Σᵢ (zᵢ/Zᵢ) ω0² a0/(zᵢ² - q) exp((zᵢ² - q) t) erfc(zᵢ √t),
# summed over the roots zᵢ of z⁴ - √q z³ - q z² + q^{3/2} z + ω0² = 0, Zᵢ = Πⱼ≠ᵢ (zⱼ - zᵢ). The
# fluids' equal densities make Denner's β = 1/4, which removes his term in erfc(√(qt)).
# exp(z² t) erfc(z √t) is erfcx(z √t), which neither overflows nor underflows.
function prosperetti(t; a0, k, ν, σ)
    q, ω0² = ν * k^2, σ * k^3 / 2
    z = eigvals(ComplexF64[0 0 0 -ω0²; 1 0 0 -q^1.5; 0 1 0 q; 0 0 1 sqrt(q)])   # companion matrix
    a = sum(z[i] / prod(z[j] - z[i] for j in 1:4 if j != i) * ω0² * a0 / (z[i]^2 - q) * erfcx(z[i] * sqrt(t))
            for i in 1:4)
    return real(a) * exp(-q * t)
end
prosperetti(t, pb::CapillaryWave) =
    prosperetti(t; a0 = pb.a0, k = 2π / pb.λ, ν = pb.ν, σ = pb.scalars.φ.cahn_hilliard.tension)

# The wave's amplitude, (1/λ) ∫∫ φ cos(kx) dx dy: the interface y = H + a cos(kx), with φ a profile
# of the distance below it rising from -1 to 1, makes it a to first order in a, whatever the profile.
# amplitude_weights(st, pb) gives the cells' cos(kx) ΔxΔy / λ, amplitude(st, w) the sum.
function amplitude_weights(st, pb::CapillaryWave)
    g = st.grid
    return [cos(2π * IncompressibleCFD.centre(g, i, j)[1] / pb.λ) * IncompressibleCFD.width(g.xaxis, i) *
            IncompressibleCFD.width(g.yaxis, j) / pb.λ for i in 2:g.Nx+1, j in 2:g.Ny+1]
end
amplitude(st, w) = sum(w .* view(st.C.φ, 2:size(st.C.φ, 1)-1, 2:size(st.C.φ, 2)-1))

# The wave on N × 3N cells, the interface 2ε wide for ε = 2h, with the mobility M = 1e-4 on every grid
# (README).
wave(N) = CapillaryWave(width = 2 / N, mobility = 1e-4)

# The wave from rest to τ = ω0 t = τend with RK3CN. Returns the problem, the solution, τ and the
# amplitude at each step, and the largest error of the amplitude against Prosperetti's, relative to
# a0.
function run_wave(N; τend = 25.0)
    pb = wave(N)
    d = MAC2(N, 3N)
    w = amplitude_weights(IncompressibleCFD.initial_state(d, pb), pb)
    ω0 = IncompressibleCFD.capillary_frequency(pb)
    τs, as, err = Float64[], Float64[], Ref(0.0)
    function record(st, t, it)
        a = amplitude(st, w)
        push!(τs, ω0 * t); push!(as, a)
        err[] = max(err[], abs(a - prosperetti(t, pb)) / pb.a0)
    end
    s = simulate(pb, d, RK3CN(); tend = τend / ω0, callback = record)
    return pb, s, τs, as, err[]
end
