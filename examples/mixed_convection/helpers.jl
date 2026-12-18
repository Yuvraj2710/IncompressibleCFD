# Shared by this example's script and its CI check. The lid-driven cavity of Iwatsu, Hyun &
# Kuwahara (1993) with a stable temperature difference: the lid (y = 1), sliding at u = 1, is hot
# (θ = +1/2) and the floor cold (θ = −1/2); the sides are insulated, and Pr = 0.71. In the lid's
# units (the side L, the lid speed U) the buoyancy is Ri θ ĵ with Ri = Gr/Re², and κ = 1/(Re Pr).
include(joinpath(@__DIR__, "..", "common.jl"))
include(joinpath(@__DIR__, "..", "dgsem.jl"))

const PR = 0.71

function mixed_cavity(Re, Gr)
    T = Scalar(diffusivity = 1 / (Re * PR),
               bcs = (south = Dirichlet(-0.5), east = Neumann(), north = Dirichlet(0.5), west = Neumann()),
               buoyancy = Buoyancy(expansion = Gr / Re^2))
    return WithScalars(LidDrivenCavity(Re = Re), (; T))
end

# The steady flow on N × N cells: MAC2 with central convection and RK3CN, from rest at θ = 0. Or
# with the discretization d, such as a DGSEM.
solve(Re, Gr, N::Integer; tol = 1e-7) = solve(Re, Gr, MAC2(N); tol)
solve(Re, Gr, d; tol = 1e-7) = simulate(mixed_cavity(Re, Gr), d, RK3CN(); tol)

# The average Nusselt numbers of the lid, ∫ ∂θ/∂y dx along it (the heat it gives the fluid, in units
# of conduction across the cavity), and of the floor (the heat it takes). Steady, they are equal.
# The DGSEM's integrate its fluxes at the nodes along the wall by its quadrature (../dgsem.jl).
nusselt(s) = nusselt(s.state)
function nusselt(st::Fields)
    g = st.grid
    return (lid = sum(wall_gradient(st, :T, :north)) * g.dx, floor = -sum(wall_gradient(st, :T, :south)) * g.dx)
end
nusselt(st::ICFD.DGState) = (lid = side_integral(st.mesh.x, wall_gradient(st, :T, :north)),
                             floor = -side_integral(st.mesh.x, wall_gradient(st, :T, :south)))

const RES = (100.0, 400.0, 1000.0)
const GRS = (1e2, 1e4, 1e6)

# The lid's average Nusselt number, by (Re, Gr); NaN where a source gives none.
#   Iwatsu, Hyun & Kuwahara (1993), Int. J. Heat Mass Transfer 36, 1601–1608. Their paywalled
#   values are quoted in Ambethkar & Kushawaha (2017), Int. J. Heat Technol.
#   35, 235–242 (arXiv:1705.00707), Table 1 (Gr = 10⁴); Mekroussi et al. (2017), Int. J. Heat
#   Technol. 35, 1023–1033, Table 1 (Re = 400 and 1000); and Korukçu (2024), Processes 12, 1079,
#   Table 3 (Gr = 10²).
#   Sharif (2007), Appl. Therm. Eng. 27, 1036–1042, as quoted by Mekroussi et al.
#   Abu-Nada & Chamkha (2010), Eur. J. Mech. B Fluids 29, 472–482, as quoted by Korukçu.
const IWATSU = Dict((100.0, 1e2) => 1.94, (400.0, 1e2) => 3.84, (1000.0, 1e2) => 6.33,
                    (100.0, 1e4) => 1.34, (400.0, 1e4) => 3.62, (1000.0, 1e4) => 6.29,
                    (100.0, 1e6) => NaN, (400.0, 1e6) => 1.22, (1000.0, 1e6) => 1.77)
const SHARIF = Dict((400.0, 1e2) => 4.05, (1000.0, 1e2) => 6.55, (400.0, 1e4) => 3.82, (1000.0, 1e4) => 6.50,
                    (400.0, 1e6) => 1.17, (1000.0, 1e6) => 1.81)
const ABU_NADA_CHAMKHA = Dict((100.0, 1e2) => 2.09, (400.0, 1e2) => 4.16, (1000.0, 1e2) => 6.55)
const REFERENCES = (("Iwatsu et al. (1993)", IWATSU), ("Sharif (2007)", SHARIF), ("Abu-Nada & Chamkha (2010)", ABU_NADA_CHAMKHA))
