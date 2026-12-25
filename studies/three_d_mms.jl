using IncompressibleCFD, Printf

# MAC2 in 3D (mac/mac2_3d.jl): the orders of accuracy, in the max norm, on the Arnold–Beltrami–
# Childress flow in a periodic box, an exact solution; on the transient manufactured solution in a
# box of no-slip walls, on uniform cells, cells clustered toward every wall and a 2:1:1.5 box; and
# on that solution with a prescribed eddy viscosity ν_t from 0.1 to 0.3 against ν = 0.1, through the
# stress of large-eddy simulation (mac/stress3.jl). Each run goes to t = 0.5 on n³ cells (2n x n x
# 3n/2 in the box) by RK3-CN at its default step, the Beltrami flow by RK3 too.
const ICFD = IncompressibleCFD

# A prescribed eddy viscosity ν_t = f(x, y, z), a model of large eddies that reads only the position.
struct FixedEddy{F} <: LESModel
    f::F
end
ICFD.eddy_viscosity(m::FixedEddy, G, h, x) = m.f(x...)[1]

# ν_t = ν0 (1 + a sin(2πx + 0.3) cos(2πy + 0.7) cos(2πz + 0.2)) on the unit cube, and its gradient.
struct EddyField
    ν0::Float64
    a::Float64
end
function (e::EddyField)(x, y, z)
    sx, cx = sincospi(2x + 0.3 / π); sy, cy = sincospi(2y + 0.7 / π); sz, cz = sincospi(2z + 0.2 / π)
    return e.ν0 * (1 + e.a * sx * cy * cz), 2π * e.ν0 * e.a .* (cx * cy * cz, -sx * sy * cz, -sx * cy * sz)
end

# The manufactured solution with the eddy viscosity e: its force less ∇·[2ν_t S(u)] =
# 2 (∇ν_t)·S + ν_t ∇²u along the exact, solenoidal u, so that its exact solution holds.
struct EddyManufactured <: ICFD.Problem3D
    pb::ManufacturedSolution3D
    e::EddyField
end
ICFD.viscosity_model(m::EddyManufactured) = FixedEddy(m.e)
for f in (:domain, :viscosity, :velocity_scale, :boundary_conditions, :has_initial_velocity, :has_exact_solution)
    @eval ICFD.$f(m::EddyManufactured) = ICFD.$f(m.pb)
end
ICFD.has_forcing(::EddyManufactured) = true
ICFD.initial_velocity(m::EddyManufactured, x, y, z) = ICFD.initial_velocity(m.pb, x, y, z)
ICFD.exact_solution(m::EddyManufactured, x, y, z, t) = ICFD.exact_solution(m.pb, x, y, z, t)
function ICFD.forcing(m::EddyManufactured, x, y, z, t)
    pb = m.pb
    _, G, lap = ICFD.mms3_fields(pb, x, y, z, pb.A * ICFD.mms_g(pb, t))
    νt, dν = m.e(x, y, z)
    f = ICFD.forcing(pb, x, y, z, t)
    return ntuple(a -> f[a] - (dν[1] * (G[a][1] + G[1][a]) + dν[2] * (G[a][2] + G[2][a]) + dν[3] * (G[a][3] + G[3][a]) + νt * lap[a]), 3)
end

show_orders(name, r) = @printf("%-40s u %s  orders %s   p %s  orders %s\n", name, join((@sprintf("%.3e", e) for e in r.eu), " "),
                               join((@sprintf("%.2f", o) for o in r.order_u), " "), join((@sprintf("%.3e", e) for e in r.ep), " "),
                               join((@sprintf("%.2f", o) for o in r.order_p), " "))

function three_d_mms(; ns = (8, 16, 32), tend = 0.5)
    c = ClusteredSpacing(1.2)
    clustered(n) = MAC2(n; x = c, y = c, z = c)
    mms = ManufacturedSolution3D(Re = 10.0, transient = true)
    eddy = EddyManufactured(mms, EddyField(0.2, 0.5))
    println("Max-norm errors of the velocity and the pressure at t = $tend on n = $(join(ns, ", ")), and their orders")
    show_orders("Beltrami flow, RK3-CN", mms_convergence(n -> MAC2(n), ns; pb = BeltramiFlow(Re = 100.0), tend))
    show_orders("Beltrami flow, RK3", mms_convergence(n -> MAC2(n), ns; pb = BeltramiFlow(Re = 100.0), ts = RK3(), tend))
    show_orders("manufactured, uniform cells", mms_convergence(n -> MAC2(n), ns; pb = mms, tend))
    show_orders("manufactured, clustered cells", mms_convergence(clustered, ns; pb = mms, tend))
    box = ManufacturedSolution3D(Re = 10.0, transient = true, Lx = 2.0, Lz = 1.5)
    show_orders("manufactured, 2:1:1.5 box", mms_convergence(n -> MAC2(2n, n, 3n ÷ 2), ns; pb = box, tend))
    show_orders("eddy viscosity, uniform cells", mms_convergence(n -> MAC2(n), ns; pb = eddy, tend))
    show_orders("eddy viscosity, clustered cells", mms_convergence(clustered, ns; pb = eddy, tend))
end

isinteractive() || three_d_mms()
