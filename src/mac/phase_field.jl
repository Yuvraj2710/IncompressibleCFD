# Phase fields (phase_field.jl) on the MAC2 grid: φ at the cell centres with its ghosts, which mirror
# it beyond a Neumann() side, so that nothing flows through, and repeat it across a periodic one
# (scalar_bc!). The Cahn–Hilliard terms take the five-point Laplacian L twice: Lφ at the cells gets
# ghosts like φ's, so that the chemical potential μ = (λ/ε²)(φ³ - φ) - λLφ has no flux through a
# wall either, and L(Lφ) is then the square of the operator whose lines the solver layer
# diagonalizes for the scalar (scalar_fastdiag), so the explicit terms and the implicit solve
# (solve_biharmonic!) take the same one. The equation is
#   ∂φ/∂t = -∇·(u φ) + N + (κ - Mλ/ε²) Lφ - Mλ L²φ,   N = M (λ/ε²) Lφ³,
# N a diffusion with the coefficient 3Mλφ²/ε², and the -Mλ/ε² term the anti-diffusion of φ = 0's
# instability, which L² stops at short waves.

# N = M (λ/ε²) Lφ³ and B = L²φ at the cells, P and Q (shaped like C) holding Lφ and φ³ with ghosts;
# returns N's largest coefficient, 3Mλφ²/ε² for the largest φ² of the cells.
function phase_field_terms!(N, B, C, P, Q, g::Grid, bcs, ch::CahnHilliard, t)
    @. Q = C^3                                  # φ³'s ghosts are φ's cubed: mirrored or repeated
    scalar_laplacian!(N, Q, g)
    k = ch.mobility * mixing_energy(ch) / ch.width^2
    @inbounds for j in 2:g.Ny+1, i in 2:g.Nx+1
        N[i, j] *= k
    end
    scalar_laplacian!(P, C, g)
    scalar_bc!(P, g, bcs, t)
    scalar_laplacian!(B, P, g)
    q = 0.0
    @inbounds for j in 2:g.Ny+1, i in 2:g.Nx+1
        q = max(q, C[i, j]^2)
    end
    return 3k * q
end
phase_field_terms!(N, B, C, P, Q, g::Grid, bcs, ::Nothing, t) = 0.0

# μ = (λ/ε²)(φ³ - φ) - λLφ at the cells, with ghosts like φ's, P holding Lφ.
function chemical_potential!(Mu, C, P, g::Grid, bcs, ch::CahnHilliard, t)
    λ = mixing_energy(ch)
    k = λ / ch.width^2
    scalar_laplacian!(P, C, g)
    @inbounds for j in 2:g.Ny+1, i in 2:g.Nx+1
        c = C[i, j]
        Mu[i, j] = k * (c^3 - c) - λ * P[i, j]
    end
    scalar_bc!(Mu, g, bcs, t)
    return nothing
end

# The capillary force μ∇φ at the velocity's unknown faces: μ the mean of the two cells either side,
# ∇φ their difference over the distance between their centres. With central convection of φ, whose
# face values are the means of the cells either side, the force's work on the flow and the free
# energy that convection moves balance face by face; at rest μ is uniform, and the force is then
# the gradient of μφ, which the pressure takes up exactly: a drop at rest stays at rest.
# With two fluids (two_fluids.jl) the force is divided by the density at the face, dens's from its
# last update; without, dens is nothing.
function add_surface_force!(Fu, Fv, C, Mu, g::Grid, dens = nothing)
    ax, ay = g.xaxis, g.yaxis
    @inbounds for j in 2:g.Ny+1, i in u_unknowns(g)
        Fu[i, j] += 0.5 * (Mu[i, j] + Mu[i+1, j]) * (C[i+1, j] - C[i, j]) / gap(ax, i) / face_density(dens, :u, i, j)
    end
    @inbounds for j in v_unknowns(g), i in 2:g.Nx+1
        Fv[i, j] += 0.5 * (Mu[i, j] + Mu[i, j+1]) * (C[i, j+1] - C[i, j]) / gap(ay, j) / face_density(dens, :v, i, j)
    end
    return nothing
end
@inline face_density(::Nothing, f, i, j) = 1.0
@inline face_density(dens::DensityFields, f, i, j) = @inbounds f === :u ? dens.ρu[i, j] : dens.ρv[i, j]

# Replace the cells of C by the solution of (I - h (a - Mλ/ε²) L + h Mλ L²) C = C; the ghosts are not
# updated (call scalar_bc!). R is the solver's right-hand side.
function phase_field_implicit!(C, fd, R, g::Grid, ch::CahnHilliard, a, h)
    Nx, Ny = g.Nx, g.Ny
    @inbounds for j in 1:Ny, i in 1:Nx
        R[i, j] = C[i+1, j+1]
    end
    Mλ = ch.mobility * mixing_energy(ch)
    solve_biharmonic!(R, R, fd, h * (a - Mλ / ch.width^2), h * Mλ)
    @inbounds for j in 1:Ny, i in 1:Nx
        C[i+1, j+1] = R[i, j]
    end
    return nothing
end
phase_field_implicit!(C, fd, R, g::Grid, ::Nothing, a, h) = nothing

# Work arrays of the phase fields, shaped like the state's scalars: Lφ, φ³ and μ with their ghosts.
phase_field_arrays(g::Grid) = (; P = zeros(g.Nx + 2, g.Ny + 2), Q = zeros(g.Nx + 2, g.Ny + 2), μ = zeros(g.Nx + 2, g.Ny + 2))

# The interface (interface.jl), one scalar after another, the other scalars skipped.
supports_phase_field(::MAC2, pb) = true
phase_field_terms!(N, B, d::MAC2, ws::MACWorkspace, st::Fields, pb::Problem, t) =
    map((Nc, Bc, C, s) -> phase_field_terms!(Nc, Bc, C, ws.phase.P, ws.phase.Q, st.grid, s.bcs, s.cahn_hilliard, t),
        N, B, st.C, ws.scalars)
implicit_phase_field!(d::MAC2, ws::MACWorkspace, st::Fields, h, a, pb::Problem, t) =
    (map((C, fd, s, ak) -> phase_field_implicit!(C, fd, ws.sr, st.grid, s.cahn_hilliard, ak, h), st.C, ws.shz, ws.scalars, a);
     nothing)
add_capillary_force!(F::Tuple, d::MAC2, ws::MACWorkspace, st::Fields, pb::Problem, t) =
    (map((C, s) -> capillary_force!(F[1], F[2], C, ws.phase, st.grid, s.bcs, s.cahn_hilliard, t,
                                    has_variable_density(pb) ? ws.dens : nothing, st.U, st.V), st.C, ws.scalars);
     has_volume_of_fluid(pb) && add_surface_tension!(F, ws, st, pb); nothing)
function capillary_force!(Fu, Fv, C, ph, g::Grid, bcs, ch::CahnHilliard, t, dens, U, V)
    chemical_potential!(ph.μ, C, ph.P, g, bcs, ch, t)
    add_surface_force!(Fu, Fv, C, ph.μ, g, dens)
    ch.fluids === nothing || add_mass_flux_term!(Fu, Fv, ph.μ, U, V, g, ch, dens)
    return nothing
end
capillary_force!(Fu, Fv, C, ph, g::Grid, bcs, ::Nothing, t, dens, U, V) = nothing

# The chemical potential of the phase field `name` at the cells (without ghosts), from the state's φ,
# whose ghosts must be up to date, as simulate leaves them.
function chemical_potential(st::Fields, pb::Problem, name::Symbol)
    s = scalars(pb)[name]
    s.cahn_hilliard === nothing && throw(ArgumentError("scalar $name is not a phase field"))
    g = st.grid
    Mu, P = zeros(g.Nx + 2, g.Ny + 2), zeros(g.Nx + 2, g.Ny + 2)
    chemical_potential!(Mu, st.C[name], P, g, s.bcs, s.cahn_hilliard, 0.0)
    return Mu[2:g.Nx+1, 2:g.Ny+1]
end
