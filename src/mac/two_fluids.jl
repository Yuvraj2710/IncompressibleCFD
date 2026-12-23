# Two fluids (two_fluids.jl) on the MAC2 grid. The viscosity μ(φ) is the stress's (mac/stress.jl):
# at the cell centres from φ there, its ghosts repeating the cells next to them as viscosity!'s do,
# and at the nodes from the mean of φ over the four cells around them, φ's ghosts mirroring it
# beyond a wall. Returns the largest. A volume fraction's μ(c) likewise, from c itself rather than
# the smoothed c of the density: harmonic in c, μ(c) at a node is the harmonic mean of the four
# cells' μ.
fluid_viscosity(m::PhaseViscosity, φ) = phase_mix(m.viscosities, φ)
fluid_viscosity(m::FractionViscosity, c) = fraction_viscosity(m, c)
function phase_viscosity!(vf::ViscosityFields, U, V, C, g::Grid, m::Union{PhaseViscosity, FractionViscosity})
    Nx, Ny, ax, ay = g.Nx, g.Ny, g.xaxis, g.yaxis
    (; νc, νn, s) = vf
    @inbounds for j in 1:Ny+1, i in 1:Nx+1
        s[i, j] = (U[i, j+1] - U[i, j]) / gap(ay, j) + (V[i+1, j] - V[i, j]) / gap(ax, i)
    end
    @inbounds for j in 2:Ny+1, i in 2:Nx+1
        νc[i, j] = fluid_viscosity(m, C[i, j])
    end
    repeat_ghosts!(νc, g)
    @inbounds for j in 1:Ny+1, i in 1:Nx+1
        νn[i, j] = fluid_viscosity(m, (C[i, j] + C[i+1, j] + C[i, j+1] + C[i+1, j+1]) / 4)
    end
    return max(maximum(νc), maximum(νn))
end

model_viscosity!(ws::MACWorkspace, st::Fields, pb, m::Union{PhaseViscosity{N}, FractionViscosity{N}}, t) where {N} =
    phase_viscosity!(ws.visc, st.U, st.V, st.C[N], st.grid, m)

# The largest kinematic viscosity μ/ρ of the stress: at the unknown faces, the largest μ of the two
# cells and two nodes the face's stress takes, over the face's density, from the last updates of
# both. RK3CN takes IMPLICIT_FRACTION times it implicitly rather than the largest μ over the least
# ρ, which with two fluids is far larger: 100 times the largest μ/ρ in Hysing's second bubble.
function largest_kinematic_viscosity(d::MAC2, ws::MACWorkspace, st::Fields)
    g = st.grid
    (; νc, νn) = ws.visc
    (; ρu, ρv) = ws.dens
    m = 0.0
    @inbounds for j in 2:g.Ny+1, i in u_unknowns(g)
        m = max(m, max(νc[i, j], νc[i+1, j], νn[i, j], νn[i, j-1]) / ρu[i, j])
    end
    @inbounds for j in v_unknowns(g), i in 2:g.Nx+1
        m = max(m, max(νc[i, j], νc[i, j+1], νn[i, j], νn[i-1, j]) / ρv[i, j])
    end
    return m
end

# Dong & Shen's (2012) term. Where the mobility carries φ across the interface, mass moves with the
# flux J = -((ρ₁ - ρ₂)/2) M ∇μ besides the flow, μ the chemical potential, and the momentum equation
#   ρ (∂u/∂t + u·∇u) + J·∇u = -∇p + ∇·[2μ S(u)] + μ_c ∇φ + ρ f
# keeps the balance of kinetic energy with it. F takes -(1/ρ) J·∇u at the unknown faces: J's
# component normal to the face from the difference of μ across it, the other the mean of the four
# around, and ∇u from central differences, with the velocity's ghosts as apply_bc! sets them and μ's
# as chemical_potential! does (mirrored at a wall, so no mass crosses it).
function add_mass_flux_term!(Fu, Fv, Mu, U, V, g::Grid, ch::CahnHilliard{TwoFluids}, dens::DensityFields)
    Nx, Ny, ax, ay = g.Nx, g.Ny, g.xaxis, g.yaxis
    (; west, east, south, north) = g.ends
    (; ρu, ρv) = dens
    ρ1, ρ2 = ch.fluids.densities
    k = (ρ1 - ρ2) / 2 * ch.mobility
    @inbounds for j in 2:Ny+1, i in u_unknowns(g)
        Jx = -k * (Mu[i+1, j] - Mu[i, j]) / gap(ax, i)
        Jy = -k * ((Mu[i, j+1] - Mu[i, j] + Mu[i+1, j+1] - Mu[i+1, j]) / gap(ay, j) +
                   (Mu[i, j] - Mu[i, j-1] + Mu[i+1, j] - Mu[i+1, j-1]) / gap(ay, j - 1)) / 4
        ie, iw = face_index(west, east, Nx, i + 1), face_index(west, east, Nx, i - 1)
        ux = (U[ie, j] - U[iw, j]) / (width(ax, i) + width(ax, i + 1))
        uy = (U[i, j+1] - U[i, j-1]) / (gap(ay, j - 1) + gap(ay, j))
        Fu[i, j] -= (Jx * ux + Jy * uy) / ρu[i, j]
    end
    @inbounds for j in v_unknowns(g), i in 2:Nx+1
        Jy = -k * (Mu[i, j+1] - Mu[i, j]) / gap(ay, j)
        Jx = -k * ((Mu[i+1, j] - Mu[i, j] + Mu[i+1, j+1] - Mu[i, j+1]) / gap(ax, i) +
                   (Mu[i, j] - Mu[i-1, j] + Mu[i, j+1] - Mu[i-1, j+1]) / gap(ax, i - 1)) / 4
        jn, js = face_index(south, north, Ny, j + 1), face_index(south, north, Ny, j - 1)
        vx = (V[i+1, j] - V[i-1, j]) / (gap(ax, i - 1) + gap(ax, i))
        vy = (V[i, jn] - V[i, js]) / (width(ay, j) + width(ay, j + 1))
        Fv[i, j] -= (Jx * vx + Jy * vy) / ρv[i, j]
    end
    return nothing
end
