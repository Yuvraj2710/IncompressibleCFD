using IncompressibleCFD, Printf

# MAC2 in 3D (mac/mac2_3d.jl): the orders of accuracy, in the max norm, on the Arnold–Beltrami–
# Childress flow in a periodic box, an exact solution; and on the transient manufactured solution in
# a box of no-slip walls, on uniform cells, cells clustered toward every wall and a 2:1:1.5 box. Each
# run goes to t = 0.5 on n³ cells (2n x n x 3n/2 in the box) by RK3-CN at its default step, the
# Beltrami flow by RK3 too.

show_orders(name, r) = @printf("%-40s u %s  orders %s   p %s  orders %s\n", name, join((@sprintf("%.3e", e) for e in r.eu), " "),
                               join((@sprintf("%.2f", o) for o in r.order_u), " "), join((@sprintf("%.3e", e) for e in r.ep), " "),
                               join((@sprintf("%.2f", o) for o in r.order_p), " "))

function three_d_mms(; ns = (8, 16, 32), tend = 0.5)
    c = ClusteredSpacing(1.2)
    clustered(n) = MAC2(n; x = c, y = c, z = c)
    mms = ManufacturedSolution3D(Re = 10.0, transient = true)
    println("Max-norm errors of the velocity and the pressure at t = $tend on n = $(join(ns, ", ")), and their orders")
    show_orders("Beltrami flow, RK3-CN", mms_convergence(n -> MAC2(n), ns; pb = BeltramiFlow(Re = 100.0), tend))
    show_orders("Beltrami flow, RK3", mms_convergence(n -> MAC2(n), ns; pb = BeltramiFlow(Re = 100.0), ts = RK3(), tend))
    show_orders("manufactured, uniform cells", mms_convergence(n -> MAC2(n), ns; pb = mms, tend))
    show_orders("manufactured, clustered cells", mms_convergence(clustered, ns; pb = mms, tend))
    box = ManufacturedSolution3D(Re = 10.0, transient = true, Lx = 2.0, Lz = 1.5)
    show_orders("manufactured, 2:1:1.5 box", mms_convergence(n -> MAC2(2n, n, 3n ÷ 2), ns; pb = box, tend))
end

isinteractive() || three_d_mms()
