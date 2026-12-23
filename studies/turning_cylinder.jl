using IncompressibleCFD, Printf
const ICFD = IncompressibleCFD

# MAC2's immersed bodies (mac/bodies.jl) on an exact flow: a cylinder of radius R at (1/2, 1/2) in
# the unit box, at rest or turning at ω, the fluid far away turning rigidly at A, so that
# u_θ = A r + B/r with u_θ(R) = ωR, B = (ω - A)R², and p = A²r²/2 + 2AB ln r - B²/(2r²): a steady
# solution of the Navier–Stokes equations at any viscosity (neither part of u_θ has a viscous
# term), whose torque on the cylinder is -4πνB (density 1). The box's sides take the exact velocity.
# RK3-CN to the steady state on N² cells: the largest errors of the velocity outside the cylinder and
# of the pressure in the fluid's cells (those outside the fence that the forcing points close around
# this cylinder, centred on a grid node, their mean taken out), and the torque from the forcing
# points' forces. julia --project=studies studies/turning_cylinder.jl
struct TurningCylinder <: Problem
    A::Float64
    R::Float64
    ν::Float64
    ω::Float64
end
ICFD.domain(::TurningCylinder) = (1.0, 1.0)
ICFD.viscosity(pb::TurningCylinder) = pb.ν
ICFD.velocity_scale(pb::TurningCylinder) = 0.75 * abs(pb.A) + abs(pb.ω) * pb.R
ICFD.boundary_conditions(pb::TurningCylinder) =
    (south = ICFD.exact_inflow(pb, :south), east = ICFD.exact_inflow(pb, :east), north = ICFD.exact_inflow(pb, :north),
     west = ICFD.exact_inflow(pb, :west))
ICFD.has_exact_solution(::TurningCylinder) = true
ICFD.has_initial_velocity(::TurningCylinder) = true
ICFD.initial_velocity(pb::TurningCylinder, x, y) = ICFD.exact_solution(pb, x, y, 0.0)[1:2]
ICFD.bodies(pb::TurningCylinder) = (Cylinder((0.5, 0.5), pb.R; rotation = pb.ω),)
turning_B(pb) = (pb.ω - pb.A) * pb.R^2
function ICFD.exact_solution(pb::TurningCylinder, x, y, t)
    dx, dy = x - 0.5, y - 0.5
    r2 = dx^2 + dy^2
    r2 < pb.R^2 && return (0.0, 0.0, 0.0)
    B = turning_B(pb)
    w = pb.A + B / r2
    return (-w * dy, w * dx, pb.A^2 * r2 / 2 + pb.A * B * log(r2) - B^2 / (2 * r2))
end

# The cells the flood fill from the corner cell reaches without crossing a forcing point.
function fluid_cells(st)
    g, B = st.grid, st.B
    fu, fv = Set(B.pts[1:B.nu]), Set(B.pts[B.nu+1:end])
    ext = falses(g.Nx, g.Ny)
    stack = [CartesianIndex(1, 1)]
    ext[1, 1] = true
    while !isempty(stack)
        c = pop!(stack)
        i, j = c[1], c[2]
        for (p, q, face, set) in ((i + 1, j, CartesianIndex(i + 1, j + 1), fu), (i - 1, j, CartesianIndex(i, j + 1), fu),
                                  (i, j + 1, CartesianIndex(i + 1, j + 1), fv), (i, j - 1, CartesianIndex(i + 1, j), fv))
            (1 <= p <= g.Nx && 1 <= q <= g.Ny) || continue
            (ext[p, q] || face in set) && continue
            ext[p, q] = true
            push!(stack, CartesianIndex(p, q))
        end
    end
    return ext
end

function errors(st, pb)
    g, bs = st.grid, bodies(pb)
    eu = 0.0
    for j in 2:g.Ny+1, i in ICFD.u_unknowns(g)
        x, y = ICFD.uface(g, i, j)
        ICFD.inside_body(bs, x, y) || (eu = max(eu, abs(st.U[i, j] - ICFD.exact_solution(pb, x, y, 0.0)[1])))
    end
    for j in ICFD.v_unknowns(g), i in 2:g.Nx+1
        x, y = ICFD.vface(g, i, j)
        ICFD.inside_body(bs, x, y) || (eu = max(eu, abs(st.V[i, j] - ICFD.exact_solution(pb, x, y, 0.0)[2])))
    end
    fluid = fluid_cells(st)
    any(fluid[i, j] && ICFD.inside_body(bs, (i - 0.5) * g.dx, (j - 0.5) * g.dy) for i in 1:g.Nx, j in 1:g.Ny) &&
        error("the forcing points leave a gap in their fence: the cells it reaches are not all the fluid's")
    cells = [(i, j) for j in 1:g.Ny, i in 1:g.Nx if fluid[i, j]]
    pe = [ICFD.exact_solution(pb, ((i - 0.5) * g.dx), ((j - 0.5) * g.dy), 0.0)[3] for (i, j) in cells]
    pn = [st.P[i, j] for (i, j) in cells]
    ep = maximum(abs, (pn .- sum(pn) / length(pn)) .- (pe .- sum(pe) / length(pe)))
    B = st.B
    T = sum(k -> -B.F[k] * B.area[k] * (k <= B.nu ? -(B.y[k] - 0.5) : B.x[k] - 0.5), eachindex(B.F))
    return eu, ep, T
end

function study(; Ns = (32, 64, 128, 256, 512), A = 1.0, R = 0.2, ν = 0.05)
    for ω in (0.0, 2.0)
        pb = TurningCylinder(A, R, ν, ω)
        Te = -4π * ν * turning_B(pb)
        println("\nthe cylinder ", iszero(ω) ? "at rest" : "turning at ω = $ω", " (R = $R, A = $A, ν = $ν): torque ", @sprintf("%.6f", Te))
        @printf("%5s %6s %10s %6s %10s %6s %10s\n", "N", "steps", "velocity", "order", "pressure", "order", "torque")
        prev = nothing
        for N in Ns
            r = simulate(pb, MAC2(N), RK3CN(); tol = 1e-10, maxit = 100_000)
            eu, ep, T = errors(r.state, pb)
            ou, op = prev === nothing ? (NaN, NaN) : (log2(prev[1] / eu), log2(prev[2] / ep))
            @printf("%5d %6d %10.3e %6.2f %10.3e %6.2f %+9.3f%%\n", N, r.iters, eu, ou, ep, op, 100 * (T / Te - 1))
            prev = (eu, ep)
        end
    end
end

study()
