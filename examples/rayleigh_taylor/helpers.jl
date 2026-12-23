# Helpers of the Rayleigh–Taylor example, shared by rayleigh_taylor.jl and the CI check test.jl.
using IncompressibleCFD, LinearAlgebra

# The growth rate n of the fastest-growing mode e^{ikx + nt} of an inviscid fluid at rest of the
# density ρ(y) between walls at y = 0 and H, gravity g: the vertical velocity w(y) solves
# Rayleigh's equation
#   (ρw')' - k²ρw = -(gk²/n²) ρ'w,   w(0) = w(H) = 0,
# so that μ = n²/(gk²) is the largest eigenvalue of B w = μ K w, K = -(ρ d/dy)' + k²ρ, B = ρ'. It
# takes second-order differences on m intervals, K symmetric positive definite and tridiagonal, and
# iterates w ← K⁻¹Bw, μ the Rayleigh quotient wᵀBw/wᵀKw, until μ changes by less than 1e-13.
function rayleigh_growth(ρ, dρ; k = 2π, g = 1.0, H = 4.0, m = 4000)
    h = H / m
    y = (1:m-1) .* h
    ρp, ρm = ρ.(y .+ h / 2), ρ.(y .- h / 2)
    K = SymTridiagonal((ρp .+ ρm) ./ h^2 .+ k^2 .* ρ.(y), -ρp[1:end-1] ./ h^2)
    B = dρ.(y)
    F = ldlt(K)
    w, μ = copy(B), 0.0
    for _ in 1:10_000
        w = F \ (B .* w)
        w ./= maximum(abs, w)
        μnew = dot(w, B .* w) / dot(w, K * w)
        abs(μnew - μ) < 1e-13 * μnew && return sqrt(g * k^2 * μnew)
        μ = μnew
    end
    error("Rayleigh's equation: the power iteration did not converge")
end

# The growth rate of RayleighTaylor's initial profile, ρ = 1 + A tanh((y - 2)/(√2 ε)), and of a sharp
# interface's, √(Agk), both without surface tension.
profile_growth(ε; A = 0.5, k = 2π, m = 4000) =
    rayleigh_growth(y -> 1 + A * tanh((y - 2) / (sqrt(2) * ε)), y -> A / (sqrt(2) * ε) * sech((y - 2) / (sqrt(2) * ε))^2; k, m)
sharp_growth(; A = 0.5, k = 2π) = sqrt(A * k)

# φ = 0's height in the column i of a phase field on N × 4N cells (cells 2:N+1 by 2:4N+1, h = 1/N):
# the first crossing from φ < 0 below to φ ≥ 0, by linear interpolation.
function height(φ, i, N)
    for j in 2:4N
        a, b = φ[i, j], φ[i, j+1]
        a < 0 <= b && return (j - 1.5 + a / (a - b)) / N
    end
    return NaN
end

# The bubble's front, at x = 0 (the mean of the columns at x = h/2 and 1 - h/2), and the spike's tip,
# at x = 1/2 (the columns at 1/2 ∓ h/2), as heights above y = 2.
fronts(φ, N) = (bubble = (height(φ, 2, N) + height(φ, N + 1, N)) / 2 - 2,
                spike = (height(φ, N ÷ 2 + 1, N) + height(φ, N ÷ 2 + 2, N)) / 2 - 2)

# A small wave on N × 4N cells by RK3-CN at its default step from rest to t = 2, its amplitude
# a = (bubble - spike)/2 / cos(πh) (the columns' centres are h/2 from the crests) every 0.02: the
# interface ε wide, a₀ = 1e-3, σ = 1e-5, Re = 1e6 and M = 1e-4, so that the surface tension changes
# n by 2e-5 and the viscosity's νk² is 4e-5 of it.
function run_linear(N; width = 2 / N, tend = 2.0)
    pb = RayleighTaylor(; amplitude = 1e-3, tension = 1e-5, reynolds = 1e6, mobility = 1e-4, width)
    t, a = Float64[], Float64[]
    next = Ref(0.0)
    function record(st, τ, it)
        τ >= next[] - 1e-9 || return nothing
        f = fronts(st.C.φ, N)
        push!(t, τ); push!(a, (f.bubble - f.spike) / 2 / cos(π / N))
        next[] += 0.02
        return nothing
    end
    s = simulate(pb, MAC2(N, 4N), RK3CN(); tend, callback = record)
    return (; s, t, a)
end

# The growth rate of a(t): the least squares of ln a = c + ln cosh(nt) over 0.5 ≤ t ≤ 2, c the mean
# of ln a - ln cosh(nt) for each n, n by golden-section search in [0.5, 3].
function fit_growth(t, a; window = (0.5, 2.0))
    w = findall(τ -> window[1] - 1e-9 <= τ <= window[2] + 1e-9, t)
    function cost(n)
        r = log.(a[w]) .- log.(cosh.(n .* t[w]))
        return sum(abs2, r .- sum(r) / length(r))
    end
    lo, hi = 0.5, 3.0
    g = (sqrt(5) - 1) / 2
    for _ in 1:200
        m1, m2 = hi - g * (hi - lo), lo + g * (hi - lo)
        cost(m1) < cost(m2) ? (hi = m2) : (lo = m1)
    end
    return (lo + hi) / 2
end

# The instability of A = 0.5, Re = 3000 and a₀ = 0.1 on N × 4N cells by RK3-CN at its default
# step, φ convected with the van Leer limiter, the interface ε = 2h wide, σ = 1e-3 and M = 1e-4, from
# rest to t* = t√(Ag) = 3: the fronts at t* = 0.5, 1, …, 3.
function run_nonlinear(N; tend_star = 3.0)
    pb = RayleighTaylor(; width = 2 / N)
    T = sqrt(1 / 0.5)
    ts, bubble, spike = Float64[], Float64[], Float64[]
    next = Ref(0.5)
    function record(st, τ, it)
        τ >= next[] * T - 1e-9 || return nothing
        f = fronts(st.C.φ, N)
        push!(ts, next[]); push!(bubble, f.bubble); push!(spike, f.spike)
        next[] += 0.5
        return nothing
    end
    s = simulate(pb, MAC2(N, 4N; scalar_scheme = VanLeer()), RK3CN(); tend = tend_star * T + 1e-9, callback = record)
    return (; s, t = ts, bubble, spike)
end
