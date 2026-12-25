# Helpers for the large-eddy simulations of the cubic cavity at Re = 12 000, shared by the study
# (cubic_cavity.jl) and the CI check (test.jl): the reference values, the cavity, and its energies,
# gathered as the run goes.
using IncompressibleCFD
include(joinpath(@__DIR__, "..", "common.jl"))

const ICFD = IncompressibleCFD

# Bouffanais, Deville & Leriche (2007), Table II: the time averages of K, the volume integral of the
# kinetic energy, and of κ, that of the fluctuations' kinetic energy, in the units of the half side
# h and the lid's largest speed U₀, from the direct simulation of Leriche & Gavrilakis (2000) and
# their own large-eddy simulations with the dynamic Smagorinsky model (DSM) and a dynamic mixed one
# (DMM).
const REFERENCE = (DNS = (K = 0.055527, κ = 0.004529), DSM = (K = 0.056296, κ = 0.004960), DMM = (K = 0.056194, κ = 0.004864))

# The cavity: the unit cube, its side 2h, Re = 12 000 on 2h and U₀, and the regularized lid, with a
# model of the small eddies (none if `nothing`); on N³ cells clustered toward all the walls by
# ClusteredSpacing(β).
cavity(model) = (pb = LidDrivenCavity3D(Re = 12_000.0, regularized = true); model === nothing ? pb : WithViscosity(pb, model))
cells(N, β) = (c = ClusteredSpacing(β); MAC2(N, N, N; x = c, y = c, z = c))

# Lengths in h are twice those on the unit cube, times in h/U₀ twice too, and volumes eight times.
const H = 0.5

# The kinetic energy (1/2)∫|u|² dV of the velocity (U, V, W) on the grid g, in h³U₀², from the
# faces inside the cavity, each with the volume between the centres of the cells either side of it.
function kinetic_energy(U, V, W, g)
    ax, ay, az = g.xaxis, g.yaxis, g.zaxis
    Nx, Ny, Nz = g.Nx, g.Ny, g.Nz
    e = 0.0
    for k in 2:Nz+1, j in 2:Ny+1, i in 2:Nx
        e += U[i, j, k]^2 * ICFD.gap(ax, i) * ICFD.width(ay, j) * ICFD.width(az, k)
    end
    for k in 2:Nz+1, j in 2:Ny, i in 2:Nx+1
        e += V[i, j, k]^2 * ICFD.width(ax, i) * ICFD.gap(ay, j) * ICFD.width(az, k)
    end
    for k in 2:Nz, j in 2:Ny+1, i in 2:Nx+1
        e += W[i, j, k]^2 * ICFD.width(ax, i) * ICFD.width(ay, j) * ICFD.gap(az, k)
    end
    return e / 2 / H^3
end

# A run's energies: the time series of (t, K) in h/U₀ and h³U₀², and in blocks of the given length
# (in h/U₀) the sums of K and of the velocity over the samples taken in each, from which the time
# averages over any whole number of blocks come.
struct Energies
    block::Float64
    n::Vector{Int}
    K::Vector{Float64}
    U::Vector{Array{Float64, 3}}
    V::Vector{Array{Float64, 3}}
    W::Vector{Array{Float64, 3}}
    series::Vector{NTuple{2, Float64}}
end
Energies(block) = Energies(block, Int[], Float64[], Array{Float64, 3}[], Array{Float64, 3}[], Array{Float64, 3}[], NTuple{2, Float64}[])

# A callback for simulate that every `every` steps records K and adds it and the velocity to the
# sums of the block the time falls in.
function gatherer(e::Energies, every)
    return function (st, t, it)
        if it % every == 0
            K = kinetic_energy(st.U, st.V, st.W, st.grid)
            push!(e.series, (t / H, K))
            b = floor(Int, t / H / e.block) + 1
            while length(e.n) < b
                push!(e.n, 0); push!(e.K, 0.0); push!(e.U, zero(st.U)); push!(e.V, zero(st.V)); push!(e.W, zero(st.W))
            end
            e.n[b] += 1
            e.K[b] += K
            e.U[b] .+= st.U
            e.V[b] .+= st.V
            e.W[b] .+= st.W
        end
        return nothing
    end
end

# The time averages over the blocks from the time t0 (in h/U₀, a whole number of blocks) to the end:
# ⟨K⟩, the mean flow's energy, and ⟨κ⟩ = ⟨K⟩ less that, the fluctuations' share.
function averages(e::Energies, g, t0)
    b0 = round(Int, t0 / e.block) + 1
    b0 * e.block ≈ t0 + e.block || throw(ArgumentError("t0 = $t0 is not a whole number of blocks of $(e.block)"))
    bs = b0:length(e.n)
    n = sum(e.n[bs])
    K = sum(e.K[bs]) / n
    Km = kinetic_energy(sum(e.U[bs]) ./ n, sum(e.V[bs]) ./ n, sum(e.W[bs]) ./ n, g)
    return (; K, Kmean = Km, κ = K - Km, samples = n)
end
