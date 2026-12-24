struct PressureWS
    D::Matrix{Float64}
    b::Matrix{Float64}
    r::Matrix{Float64}
    Ap::Matrix{Float64}
    d::Matrix{Float64}
end

PressureWS(g::Grid) = PressureWS(ntuple(_ -> zeros(g.Nx, g.Ny), 5)...)

# Cell divergence, as (u_e - u_w + r v_n - r v_s) / Δx with Δx and Δy the cell's widths, r = Δx / Δy.
function divergence!(D, U, V, g::Grid)
    Nx, Ny, ax, ay = g.Nx, g.Ny, g.xaxis, g.yaxis
    threaded_for(1:Ny, Nx * Ny) do cj
        @inbounds for ci in 1:Nx
            dx = width(ax, ci + 1)
            r = dx / width(ay, cj + 1)
            D[ci, cj] = (U[ci+1, cj+1] - U[ci, cj+1] + r * V[ci+1, cj+1] - r * V[ci+1, cj]) / dx
        end
    end
    return nothing
end

# -Laplacian with homogeneous Neumann BCs (singular: constants are in the null space), as
# (c P - s) / Δx², where each neighbour adds its weight to c and its weighted value to s: 1 along
# x and r² = (Δx / Δy)² along y. Uniform grids only, as MAC2 takes psolver = :cg on those alone.
function neglap!(out, P, g::UniformGrid)
    Nx, Ny, dx = g.Nx, g.Ny, g.dx
    r2 = (g.dx / g.dy)^2
    @inbounds for j in 1:Ny, i in 1:Nx
        c = 0.0; s = 0.0
        if i > 1;  c += 1;  s += P[i-1, j]; end
        if i < Nx; c += 1;  s += P[i+1, j]; end
        if j > 1;  c += r2; s += r2 * P[i, j-1]; end
        if j < Ny; c += r2; s += r2 * P[i, j+1]; end
        out[i, j] = (c * P[i, j] - s) / dx^2
    end
    return nothing
end

# Solves neglap(P) = ws.b by conjugate gradients; returns the iteration count.
function cg!(P, ws::PressureWS, g::UniformGrid; tol = 1e-10, maxit = 5000)
    b, r, Ap, d = ws.b, ws.r, ws.Ap, ws.d
    b .-= sum(b) / length(b)
    neglap!(Ap, P, g)
    r .= b .- Ap
    d .= r
    rs = dot(r, r)
    nb = sqrt(dot(b, b)) + eps()
    k = 0
    while k < maxit && sqrt(rs) > tol * nb
        k += 1
        neglap!(Ap, d, g)
        α = rs / dot(d, Ap)
        P .+= α .* d
        r .-= α .* Ap
        rs_new = dot(r, r)
        d .= r .+ (rs_new / rs) .* d
        rs = rs_new
    end
    P .-= sum(P) / length(P)
    return k
end

# U += c * dp/dx, V += c * dp/dy on the unknown faces: the interior ones, and those on an open side,
# where p = 0 (beyond it p is -p of the cell inside, the ghost cell being its mirror image), or a
# wrapped one. Each difference spans the gap between the centres either side of its face.
function add_pressure_gradient!(U, V, P, g::Grid, c)
    Nx, Ny, ax, ay = g.Nx, g.Ny, g.xaxis, g.yaxis
    threaded_for(2:Ny+1, Nx * Ny) do j
        @inbounds for i in 2:Nx
            U[i, j] += c * (P[i, j-1] - P[i-1, j-1]) / gap(ax, i)
        end
    end
    threaded_for(2:Ny, Nx * Ny) do j
        @inbounds for i in 2:Nx+1
            V[i, j] += c * (P[i-1, j] - P[i-1, j-1]) / gap(ay, j)
        end
    end
    (; west, east, south, north) = g.ends
    @inbounds for j in 2:Ny+1
        west isa Open && (U[1, j] += c * 2 * P[1, j-1] / gap(ax, 1))
        east isa Open && (U[Nx+1, j] -= c * 2 * P[Nx, j-1] / gap(ax, Nx + 1))
        east isa Wrapped && (U[Nx+1, j] += c * (P[1, j-1] - P[Nx, j-1]) / gap(ax, Nx + 1))
    end
    @inbounds for i in 2:Nx+1
        south isa Open && (V[i, 1] += c * 2 * P[i-1, 1] / gap(ay, 1))
        north isa Open && (V[i, Ny+1] -= c * 2 * P[i-1, Ny] / gap(ay, Ny + 1))
        north isa Wrapped && (V[i, Ny+1] += c * (P[i-1, 1] - P[i-1, Ny]) / gap(ay, Ny + 1))
    end
    return nothing
end

# Solve lap(Φ) = div(u*)/dt, then u = u* - dt*grad(Φ).
function project!(U, V, Φ, ws::PressureWS, g::UniformGrid, dt, bcs, t)
    divergence!(ws.D, U, V, g)
    ws.b .= .-ws.D ./ dt
    iters = cg!(Φ, ws, g)
    add_pressure_gradient!(U, V, Φ, g, -dt)
    apply_bc!(U, V, g, bcs, t)
    return iters
end
