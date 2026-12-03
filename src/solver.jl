function centerlines(U, V, g::Grid)
    N, h = g.N, g.h
    m = N ÷ 2
    return (; yu   = [(j - 0.5) * h for j in 1:N],
              u_cl = U[m+1, 2:N+1],              # u along x = 0.5
              xv   = [(i - 0.5) * h for i in 1:N],
              v_cl = V[2:N+1, m+1])              # v along y = 0.5
end

# Buffers reused by every step; the Helmholtz solver exists only for RK3CN.
struct Workspace{S, H}
    solver::S                   # pressure solver: FFTSolver or PressureWS
    hz::H                       # Helmholtz for RK3CN, otherwise nothing
    Φ::Matrix{Float64}
    Cu::Matrix{Float64}; Cv::Matrix{Float64}
    Lu::Matrix{Float64}; Lv::Matrix{Float64}
    Fu::Matrix{Float64}; Fv::Matrix{Float64}
    Fu_prev::Matrix{Float64}; Fv_prev::Matrix{Float64}
    Uold::Matrix{Float64}
end

function Workspace(g::Grid, f::Fields, psolver::Symbol, tscheme::TimeScheme)
    U, V, P = f.U, f.V, f.P
    solver = psolver === :fft ? FFTSolver(g) : PressureWS(g)
    hz = tscheme isa RK3CN ? Helmholtz(g) : nothing
    return Workspace(solver, hz, zero(P), zero(U), zero(V), zero(U), zero(V),
                     zero(U), zero(V), zero(U), zero(V), similar(U))
end

# One explicit Adams–Bashforth step (Euler, AB2, or any scheme defining ab_coeffs) with a single
# incremental projection; returns the new time.
function advance!(f::Fields, w::Workspace, g::Grid, nu, scheme, ts::TimeScheme, it, t, dt, lid)
    U, V, P = f.U, f.V, f.P
    Cu, Cv, Lu, Lv, Fu, Fv, Fu_prev, Fv_prev = w.Cu, w.Cv, w.Lu, w.Lv, w.Fu, w.Fv, w.Fu_prev, w.Fv_prev
    convection!(Cu, Cv, U, V, g, scheme)
    laplacian!(Lu, Lv, U, V, g)
    a, b = ab_coeffs(ts, it)
    @. Fu = -Cu + nu * Lu
    @. Fv = -Cv + nu * Lv
    U .+= dt .* (a .* Fu .+ b .* Fu_prev)
    V .+= dt .* (a .* Fv .+ b .* Fv_prev)
    Fu_prev .= Fu; Fv_prev .= Fv
    add_pressure_gradient!(U, V, P, g, -dt)       # incremental: old pressure gradient
    t += dt
    apply_bc!(U, V, g, lid(t))
    project!(U, V, w.Φ, w.solver, g, dt, lid(t))
    P .+= w.Φ
    return t
end

# One RK3 / RK3CN step: three substeps, each ending in an incremental projection over
# 2α_k dt. Convection (and for RK3 diffusion) uses the substep's starting state, whose
# ghost cells hold the lid speed at that time; RK3CN takes half the viscous term there and
# half implicitly at the substep's end time, and corrects the pressure update for it
# (Brown, Cortez & Minion 2001): p += φ - α_k dt ν lap(φ) = φ - (ν/2) div(u*).
function advance!(f::Fields, w::Workspace, g::Grid, nu, scheme, ts::Union{RK3, RK3CN}, _, t, dt, lid)
    U, V, P = f.U, f.V, f.P
    Cu, Cv, Lu, Lv, Fu, Fv, Fu_prev, Fv_prev = w.Cu, w.Cv, w.Lu, w.Lv, w.Fu, w.Fv, w.Fu_prev, w.Fv_prev
    for k in 1:3
        γ, ρ, α = RK3_γ[k], RK3_ρ[k], RK3_α[k]
        convection!(Cu, Cv, U, V, g, scheme)
        laplacian!(Lu, Lv, U, V, g)
        if ts isa RK3CN                           # F holds the explicit convection only
            @. Fu = -Cu
            @. Fv = -Cv
            @. U += dt * (γ * Fu + ρ * Fu_prev + α * nu * Lu)
            @. V += dt * (γ * Fv + ρ * Fv_prev + α * nu * Lv)
        else
            @. Fu = -Cu + nu * Lu
            @. Fv = -Cv + nu * Lv
            @. U += dt * (γ * Fu + ρ * Fu_prev)
            @. V += dt * (γ * Fv + ρ * Fv_prev)
        end
        Fu_prev .= Fu; Fv_prev .= Fv
        add_pressure_gradient!(U, V, P, g, -2α * dt)
        t += 2α * dt
        ts isa RK3CN && helmholtz!(U, V, w.hz, g, α * dt * nu, lid(t))
        apply_bc!(U, V, g, lid(t))
        project!(U, V, w.Φ, w.solver, g, 2α * dt, lid(t))
        if ts isa RK3CN
            @. P += w.Φ - 0.5 * nu * w.solver.D
        else
            P .+= w.Φ
        end
    end
    return t
end

function solve_cavity(; N = 64, Re = 100.0, ulid = 1.0, tol = 1e-7, maxit = 400_000, scheme::ConvectionScheme = Central(), tscheme::TimeScheme = AB2(), dt = nothing, tend = nothing, tramp = 0.0, psolver::Symbol = :fft, verbose = false)
    psolver in (:fft, :cg) || throw(ArgumentError("psolver must be :fft (DCT direct) or :cg (conjugate gradient)"))
    g = Grid(N)
    p = Params(Re = Re, ulid = ulid)
    f = Fields(g)
    U, V = f.U, f.V
    w = Workspace(g, f, psolver, tscheme)

    dt_ = dt === nothing ? stable_dt(g, p, tscheme, scheme) : float(dt)
    transient = tend !== nothing
    nsteps = transient ? round(Int, tend / dt_) : maxit
    lid(t) = tramp > 0 ? ulid * sin(0.5π * min(t / tramp, 1.0))^2 : ulid

    t = 0.0
    apply_bc!(U, V, g, lid(t))
    res = Inf
    it = 0
    while it < nsteps && (transient || res > tol)
        it += 1
        w.Uold .= U
        t = advance!(f, w, g, p.nu, scheme, tscheme, it, t, dt_, lid)
        res = maximum(abs, U .- w.Uold) / dt_
        isfinite(res) || error("solve_cavity diverged at step $it (t = $t, dt = $dt_); use a smaller dt")
        verbose && it % 1000 == 0 && println("it=$it  t=$t  residual=$res")
    end

    Dout = zeros(g.N, g.N)
    divergence!(Dout, U, V, g)
    return (; centerlines(U, V, g)..., iters = it, residual = res, dt = dt_, t = t, divmax = maximum(abs, Dout), grid = g, fields = f)
end
