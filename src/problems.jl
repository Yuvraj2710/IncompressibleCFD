# Problems: what is solved, independently of the discretization. The domain is the rectangle
# [0, Lx] x [0, Ly] with (Lx, Ly) = domain(pb), the unit square unless the problem says otherwise.
# By default its sides are the cavity's walls, at rest except the lid at y = Ly, which slides
# tangentially at lid_speed(pb, t); a problem may set other conditions with boundary_conditions(pb)
# (boundary_conditions.jl). A problem must define viscosity(pb), velocity_scale(pb) (for the
# default time step) and, with the cavity's walls, lid_speed(pb, t); it may add a domain, boundary
# conditions, a body force, an initial velocity and an exact solution.
domain(::Problem) = (1.0, 1.0)
has_forcing(::Problem) = false
forcing(::Problem, x, y, t) = (0.0, 0.0)
has_initial_velocity(::Problem) = false
initial_velocity(::Problem, x, y) = (0.0, 0.0)
has_exact_solution(::Problem) = false
exact_solution(::Problem, x, y, t) = nothing
check_exact(pb) = has_exact_solution(pb) || error("$(nameof(typeof(pb))) has no exact solution")
ramp_time(::Problem) = 0.0                      # a steady run does not stop before this time

# Lid-driven cavity [0, Lx] x [0, Ly], the unit square by default: the lid moves at ulid, ramped up
# smoothly over tramp if tramp > 0. Lengths are in units of the L in Re = |ulid| L / ν, so with
# Lx = 1 Re is based on the lid length (Ly is then the depth-to-width ratio).
struct LidDrivenCavity <: Problem
    Re::Float64
    ulid::Float64
    tramp::Float64
    Lx::Float64
    Ly::Float64
end
LidDrivenCavity(; Re = 100.0, ulid = 1.0, tramp = 0.0, Lx = 1.0, Ly = 1.0) = LidDrivenCavity(Re, ulid, tramp, Lx, Ly)
LidDrivenCavity(Re, ulid, tramp) = LidDrivenCavity(Re, ulid, tramp, 1.0, 1.0)
domain(pb::LidDrivenCavity) = (pb.Lx, pb.Ly)
viscosity(pb::LidDrivenCavity) = abs(pb.ulid) / pb.Re            # Re = |ulid| L / ν, L = 1
velocity_scale(pb::LidDrivenCavity) = abs(pb.ulid)
lid_speed(pb::LidDrivenCavity, t) = pb.tramp > 0 ? pb.ulid * sin(0.5π * min(t / pb.tramp, 1.0))^2 : pb.ulid
ramp_time(pb::LidDrivenCavity) = pb.tramp

# Gartling's (1990) backward-facing step: the channel [0, L] x [-1/2, 1/2] behind a step of height
# 1/2 at x = 0, shifted up to [0, L] x [0, 1] (y here is Gartling's y + 1/2). The flow enters through
# the upper half of the side x = 0 with the parabola u = 24 (y - 1/2)(1 - y), of mean 1 and maximum
# 3/2; the lower half is the step's face, a wall. It leaves through an outflow at x = L, and the
# channel's walls are at rest. Re = ū H / ν, with ū = 1 the mean inflow velocity and H = 1 the
# channel's height. The benchmark is Re = 800 and L = 30. It starts at rest. With inlet > 0 the
# parabola enters an inlet channel of that length ahead of the step instead, Erturk's (2008)
# configuration: the domain is [0, inlet + L] x [0, 1] with the step at x = inlet, the solid block
# [0, inlet] x [0, 1/2] below the inlet channel. The blocks are a field, () or that one block, so
# that the problem's type says which: solids(pb) is then type-stable, and so are the state and the
# workspace built from it.
struct BackwardFacingStep{B <: Tuple} <: Problem
    Re::Float64
    L::Float64
    inlet::Float64
    blocks::B
end
function BackwardFacingStep(; Re = 800.0, L = 30.0, inlet = 0.0)
    inlet >= 0 && isfinite(inlet) || throw(ArgumentError("the inlet channel's length must be zero or positive; got $inlet"))
    blocks = inlet > 0 ? (SolidBlock((0.0, Float64(inlet)), (0.0, 0.5)),) : ()
    return BackwardFacingStep(Float64(Re), Float64(L), Float64(inlet), blocks)
end
BackwardFacingStep(Re, L) = BackwardFacingStep(; Re, L)
domain(pb::BackwardFacingStep) = (pb.inlet + pb.L, 1.0)
viscosity(pb::BackwardFacingStep) = 1 / pb.Re
velocity_scale(::BackwardFacingStep) = 1.5                          # the inflow's maximum
step_inflow(y, t) = (y > 0.5 ? 24 * (y - 0.5) * (1 - y) : 0.0, 0.0)
boundary_conditions(::BackwardFacingStep) = (south = NoSlip(), east = Outflow(), north = NoSlip(), west = Inflow(step_inflow))
solids(pb::BackwardFacingStep) = pb.blocks

# Clercx & Bruneau's (2006) normal collision of a dipole with a no-slip wall, in their square
# [-1, 1]² shifted to [0, 2]²: two shielded monopoles of opposite signs,
#   ω = ±ω_e (1 - r²/r₀²) exp(-r²/r₀²),  u_θ = ±(ω_e r/2) exp(-r²/r₀²),
# r₀ = 0.1 and r the distance to a monopole's centre, the positive one at (1, 1.1) and the negative
# one at (1, 0.9), drive each other toward the wall x = 2. ω_e = √(32/(π r₀⁴ (1 + e⁻²))), about
# 299.528, makes their kinetic energy ½∫|u|² over the plane 2, a root-mean-square velocity of 1 over
# the square; their velocity at the walls is below rounding. The walls are at rest: the cavity's,
# with a lid that does not move. Re = U W / ν, U = 1 the root-mean-square velocity and W = 1 the
# square's half-width, so ν = 1/Re; the benchmark's Re are 625 to 5000. The default step takes the
# velocity scale 17.5: |u| is at most 11.0 at the start and 13.9 later, but in the collision |u| + |v|
# reaches 18.4 (Re = 5000, 1024² cells), and central convection by RK3 is stable while
# (|u| + |v|)Δt/h <= √3, which the step keeps below 1.37. Runs at 1.4 times it, the velocity scale
# 12.5, stay stable on up to 2048² cells; one at 1.96 times it blows up (Re = 5000, 1024² cells).
struct DipoleWallCollision <: Problem
    Re::Float64
end
DipoleWallCollision(; Re = 625.0) = DipoleWallCollision(Float64(Re))
const DIPOLE_RADIUS = 0.1
const DIPOLE_VORTICITY = sqrt(32 / (π * DIPOLE_RADIUS^4 * (1 + exp(-2))))
domain(::DipoleWallCollision) = (2.0, 2.0)
viscosity(pb::DipoleWallCollision) = 1 / pb.Re
velocity_scale(::DipoleWallCollision) = 17.5
lid_speed(::DipoleWallCollision, t) = 0.0
has_initial_velocity(::DipoleWallCollision) = true
function initial_velocity(::DipoleWallCollision, x, y)
    r₀, ωe = DIPOLE_RADIUS, DIPOLE_VORTICITY
    a = 0.5ωe * exp(-((x - 1)^2 + (y - 1.1)^2) / r₀^2)        # u_θ/r of the positive monopole
    b = 0.5ωe * exp(-((x - 1)^2 + (y - 0.9)^2) / r₀^2)        # and of the negative one
    return (-a * (y - 1.1) + b * (y - 0.9), (a - b) * (x - 1))
end

# Taylor–Green vortex on [0, L]² (L = π by default) with free-slip walls: the decaying cellular flow
#   u = a sin(kx) cos(ky),  v = -a cos(kx) sin(ky),  p = (a²/4)(cos 2kx + cos 2ky),
# with k = π/L and a = U0 exp(-2νk²t). Its convective term is a gradient, balanced by the pressure,
# so it solves Navier–Stokes without forcing. On every wall the normal velocity and the shear of the
# tangential one vanish, so it is exact under free-slip walls as in a periodic box: with
# periodic = true it fills the periodic box [0, 2L]², four cells of it. Re = U0 / (k ν).
# Whether it is periodic is the type parameter P, so the type of its boundary conditions follows
# from the problem's type and the time loop does not allocate; so for PoiseuilleFlow.
struct TaylorGreenVortex{P} <: Problem
    Re::Float64
    U0::Float64
    L::Float64
end
TaylorGreenVortex(; Re = 100.0, U0 = 1.0, L = π, periodic::Bool = false) = TaylorGreenVortex{periodic}(Re, U0, L)
is_periodic(::TaylorGreenVortex{P}) where {P} = P
domain(pb::TaylorGreenVortex) = is_periodic(pb) ? (2pb.L, 2pb.L) : (pb.L, pb.L)
viscosity(pb::TaylorGreenVortex) = abs(pb.U0) * pb.L / (π * pb.Re)
velocity_scale(pb::TaylorGreenVortex) = abs(pb.U0)
boundary_conditions(pb::TaylorGreenVortex) = is_periodic(pb) ? all_sides(Periodic()) : all_sides(FreeSlip())
has_initial_velocity(::TaylorGreenVortex) = true
has_exact_solution(::TaylorGreenVortex) = true
initial_velocity(pb::TaylorGreenVortex, x, y) = exact_solution(pb, x, y, 0.0)[1:2]

function exact_solution(pb::TaylorGreenVortex, x, y, t)
    ξ, η = x / pb.L, y / pb.L
    a = pb.U0 * exp(-2 * viscosity(pb) * (π / pb.L)^2 * t)
    return (a * sinpi(ξ) * cospi(η), -a * cospi(ξ) * sinpi(η), a^2 / 4 * (cospi(2ξ) + cospi(2η)))
end

# The exact velocity of pb on one side, as an Inflow's velocity(s, t): the side then prescribes it.
struct SideVelocity{P}
    pb::P
    side::Symbol
    function SideVelocity(pb::P, side::Symbol) where {P}
        side in SIDES || throw(ArgumentError("the sides are $(join(SIDES, ", ")); got $side"))
        return new{P}(pb, side)
    end
end
function (f::SideVelocity)(s, t)
    Lx, Ly = domain(f.pb)
    x, y = f.side === :south ? (s, 0.0) : f.side === :north ? (s, Ly) : f.side === :west ? (0.0, s) : (Lx, s)
    u, v = exact_solution(f.pb, x, y, t)
    return (u, v)
end
exact_inflow(pb, side) = Inflow(SideVelocity(pb, side))

# Plane Couette flow in the channel [0, L] x [0, H], periodic along x, between a wall at rest at
# y = 0 and one sliding at U at y = H, with a decaying sine mode on the linear profile:
#   u = U y/H + A sin(πy/H) exp(-π²νt/H²),  v = 0,  p = 0.
# Convection vanishes (u depends on y only, and v = 0), so this solves Navier–Stokes. With A = 0 it
# is the steady flow, which second-order schemes reproduce exactly. Re = |U| H / ν.
struct CouetteFlow <: Problem
    Re::Float64
    U::Float64
    A::Float64
    H::Float64
    L::Float64
end
CouetteFlow(; Re = 10.0, U = 1.0, A = 0.5, H = 1.0, L = 1.0) = CouetteFlow(Re, U, A, H, L)
domain(pb::CouetteFlow) = (pb.L, pb.H)
viscosity(pb::CouetteFlow) = abs(pb.U) * pb.H / pb.Re
velocity_scale(pb::CouetteFlow) = abs(pb.U) + abs(pb.A)
boundary_conditions(pb::CouetteFlow) = (south = NoSlip(), east = Periodic(), north = NoSlip(pb.U), west = Periodic())
has_initial_velocity(::CouetteFlow) = true
has_exact_solution(::CouetteFlow) = true
initial_velocity(pb::CouetteFlow, x, y) = exact_solution(pb, x, y, 0.0)[1:2]
exact_solution(pb::CouetteFlow, x, y, t) =
    (pb.U * y / pb.H + pb.A * sinpi(y / pb.H) * exp(-π^2 * viscosity(pb) * t / pb.H^2), 0.0, 0.0)

# Plane Poiseuille flow in the channel [0, L] x [0, H] between walls at rest at y = 0 and y = H:
#   u = 4U (y/H)(1 - y/H),  v = 0,  p = G (L - x),  G = 8νU/H²,
# U being the centreline velocity. With periodic = true the channel is periodic along x and a body
# force G along x stands in for the pressure gradient (p = 0); otherwise the parabola flows in
# through the west side and out through the east one, an outflow (where p = 0). Steady, and started
# from itself. Re = |U| H / ν.
struct PoiseuilleFlow{P} <: Problem                # P: periodic, as in TaylorGreenVortex
    Re::Float64
    U::Float64
    H::Float64
    L::Float64
end
PoiseuilleFlow(; Re = 10.0, U = 1.0, H = 1.0, L = 2.0, periodic::Bool = true) = PoiseuilleFlow{periodic}(Re, U, H, L)
is_periodic(::PoiseuilleFlow{P}) where {P} = P
domain(pb::PoiseuilleFlow) = (pb.L, pb.H)
viscosity(pb::PoiseuilleFlow) = abs(pb.U) * pb.H / pb.Re
velocity_scale(pb::PoiseuilleFlow) = abs(pb.U)
pressure_gradient(pb::PoiseuilleFlow) = 8 * viscosity(pb) * pb.U / pb.H^2          # G = -dp/dx
boundary_conditions(::PoiseuilleFlow{true}) =(south = NoSlip(), east = Periodic(), north = NoSlip(), west = Periodic())
boundary_conditions(pb::PoiseuilleFlow{false}) = (south = NoSlip(), east = Outflow(), north = NoSlip(), west = exact_inflow(pb, :west))
has_forcing(pb::PoiseuilleFlow) = is_periodic(pb)
forcing(pb::PoiseuilleFlow, x, y, t) = (pressure_gradient(pb), 0.0)
has_initial_velocity(::PoiseuilleFlow) = true
has_exact_solution(::PoiseuilleFlow) = true
initial_velocity(pb::PoiseuilleFlow, x, y) = exact_solution(pb, x, y, 0.0)[1:2]
function exact_solution(pb::PoiseuilleFlow, x, y, t)
    η = y / pb.H
    return (4pb.U * η * (1 - η), 0.0, is_periodic(pb) ? 0.0 : pressure_gradient(pb) * (pb.L - x))
end

# Kovasznay flow (1948), the steady flow behind a row of cylinders, on [-1/2, 1] x [-1/2, 3/2]
# shifted to [0, 3/2] x [0, 2]: with x' = x - 1/2 and y' = y - 1/2,
#   u = 1 - e^{λx'} cos 2πy',  v = (λ/2π) e^{λx'} sin 2πy',  p = (1 - e^{2λx'})/2,
# λ = Re/2 - √(Re²/4 + 4π²). As usual its velocity is prescribed on every side. Re = 1/ν, 40 by
# default.
struct KovasznayFlow <: Problem
    Re::Float64
end
KovasznayFlow(; Re = 40.0) = KovasznayFlow(Re)
domain(::KovasznayFlow) = (1.5, 2.0)
viscosity(pb::KovasznayFlow) = 1 / pb.Re
kovasznay_λ(pb::KovasznayFlow) = pb.Re / 2 - sqrt(pb.Re^2 / 4 + 4π^2)
velocity_scale(pb::KovasznayFlow) = 1 + exp(-kovasznay_λ(pb) / 2)                   # max |u|, at x' = -1/2
boundary_conditions(pb::KovasznayFlow) = (south = exact_inflow(pb, :south), east = exact_inflow(pb, :east),
                                          north = exact_inflow(pb, :north), west = exact_inflow(pb, :west))
has_initial_velocity(::KovasznayFlow) = true
has_exact_solution(::KovasznayFlow) = true
initial_velocity(pb::KovasznayFlow, x, y) = exact_solution(pb, x, y, 0.0)[1:2]
function exact_solution(pb::KovasznayFlow, x, y, t)
    λ, x′, y′ = kovasznay_λ(pb), x - 0.5, y - 0.5
    e = exp(λ * x′)
    return (1 - e * cospi(2y′), λ / 2π * e * sinpi(2y′), (1 - e^2) / 2)
end

# Stokes' second problem: the wall y = 0 oscillates along itself, u = U cos ωt, under the layer
# [0, L] x [0, H], periodic along x, whose side y = H is free-slip. Its time-periodic state, from
# which it starts, is exact: with δ = √(2ν/ω) the depth of the Stokes layer and k = (1 + i)/δ,
#   u = U Re[e^{iωt} cosh(k(H - y)) / cosh(kH)],  v = 0,  p = 0.
# Re = |U| H / ν.
struct StokesSecondProblem <: Problem
    Re::Float64
    U::Float64
    ω::Float64
    H::Float64
    L::Float64
end
StokesSecondProblem(; Re = 10.0, U = 1.0, ω = 2π, H = 1.0, L = 1.0) = StokesSecondProblem(Re, U, ω, H, L)
domain(pb::StokesSecondProblem) = (pb.L, pb.H)
viscosity(pb::StokesSecondProblem) = abs(pb.U) * pb.H / pb.Re
velocity_scale(pb::StokesSecondProblem) = abs(pb.U)
stokes_depth(pb::StokesSecondProblem) = sqrt(2viscosity(pb) / pb.ω)
boundary_conditions(pb::StokesSecondProblem) =
    (south = NoSlip((s, t) -> pb.U * cos(pb.ω * t)), east = Periodic(), north = FreeSlip(), west = Periodic())
has_initial_velocity(::StokesSecondProblem) = true
has_exact_solution(::StokesSecondProblem) = true
initial_velocity(pb::StokesSecondProblem, x, y) = exact_solution(pb, x, y, 0.0)[1:2]
function exact_solution(pb::StokesSecondProblem, x, y, t)
    k, H = (1 + im) / stokes_depth(pb), pb.H
    f = (exp(-k * y) + exp(-k * (2H - y))) / (1 + exp(-2k * H))      # cosh(k(H - y)) / cosh(kH)
    return (pb.U * real(cis(pb.ω * t) * f), 0.0, 0.0)
end

# Manufactured solution on [0, Lx] x [0, Ly] (the unit square by default) with no-slip on all four
# walls (lid at rest). In the scaled coordinates ξ = x / Lx and η = y / Ly, the stream function
# ψ = A g(t) S(ξ) S(η) with S(s) = sin²(πs) gives u = ψ_y and v = -ψ_x, which vanish on every wall,
# and p = P0 g(t) cos(πξ) cos(πη) has zero mean and zero normal derivative on the walls; g = 1, or
# g = cos(t) when transient. The body force makes this an exact Navier–Stokes solution, so the
# error against it measures a discretization's order of accuracy.
# This default solution is even or odd about every wall, which can hide wall errors (a reflection
# ghost, say, is exact for it). With generic = true, S(s) = (1 + s) sin²(πs) and
# p = P0 g(t) cos(π(ξ - η)) have no symmetry about any wall and p has nonzero normal derivatives.
# Exchanging x and y maps the solution with (Lx, Ly, A) to the one with (Ly, Lx, -A).
struct ManufacturedSolution <: Problem
    Re::Float64
    A::Float64
    P0::Float64
    transient::Bool
    generic::Bool
    Lx::Float64
    Ly::Float64
end
ManufacturedSolution(; Re = 100.0, A = 1.0, P0 = 1.0, transient = false, generic = false, Lx = 1.0, Ly = 1.0) =
    ManufacturedSolution(Re, A, P0, transient, generic, Lx, Ly)
ManufacturedSolution(Re, A, P0, transient, generic = false) = ManufacturedSolution(Re, A, P0, transient, generic, 1.0, 1.0)
domain(pb::ManufacturedSolution) = (pb.Lx, pb.Ly)
viscosity(pb::ManufacturedSolution) = 1 / pb.Re
# max |u|, |v| = |A| max |S| max |S'| / min(Lx, Ly)
velocity_scale(pb::ManufacturedSolution) = abs(pb.A) * (pb.generic ? MMS_GENERIC_UMAX : π) / min(pb.Lx, pb.Ly)
lid_speed(::ManufacturedSolution, t) = 0.0
has_forcing(::ManufacturedSolution) = true
has_initial_velocity(::ManufacturedSolution) = true
has_exact_solution(::ManufacturedSolution) = true
initial_velocity(pb::ManufacturedSolution, x, y) = exact_solution(pb, x, y, 0.0)[1:2]
mms_g(pb::ManufacturedSolution, t) = pb.transient ? cos(t) : 1.0
mms_dg(pb::ManufacturedSolution, t) = pb.transient ? -sin(t) : 0.0

# S and its first three derivatives.
function mms_S(pb::ManufacturedSolution, s)
    q, q1, q2, q3 = sinpi(s)^2, π * sinpi(2s), 2π^2 * cospi(2s), -4π^3 * sinpi(2s)
    pb.generic || return (q, q1, q2, q3)
    w = 1 + s
    return (w * q, q + w * q1, 2q1 + w * q2, 3q2 + w * q3)
end

# S(x / L) and its first three derivatives with respect to x. On the unit square L = 1.0, and the
# divisions by it leave every bit unchanged.
function mms_S(pb::ManufacturedSolution, x, L)
    q, q1, q2, q3 = mms_S(pb, x / L)
    return (q, q1 / L, q2 / L^2, q3 / L^3)
end

# max |S| max |S'| for the generic S, sampled finely (7.72).
const MMS_GENERIC_UMAX = let s = range(0, 1, length = 100_001)
    maximum(s -> (1 + s) * sinpi(s)^2, s) * maximum(s -> abs(sinpi(s)^2 + (1 + s) * π * sinpi(2s)), s)
end

function mms_p(pb::ManufacturedSolution, x, y)                       # p / (P0 g), p_x, p_y
    ξ, η = x / pb.Lx, y / pb.Ly
    if pb.generic
        s = sinpi(ξ - η)
        return (cospi(ξ - η), -π * s / pb.Lx, π * s / pb.Ly)
    end
    return (cospi(ξ) * cospi(η), -π * sinpi(ξ) * cospi(η) / pb.Lx, -π * cospi(ξ) * sinpi(η) / pb.Ly)
end

function exact_solution(pb::ManufacturedSolution, x, y, t)
    g = mms_g(pb, t)
    Sx, Sx1 = mms_S(pb, x, pb.Lx)
    Sy, Sy1 = mms_S(pb, y, pb.Ly)
    return (pb.A * g * Sx * Sy1, -pb.A * g * Sx1 * Sy, pb.P0 * g * mms_p(pb, x, y)[1])
end

# f = u_t + (u . grad) u + grad p - ν lap u, from the exact derivatives.
function forcing(pb::ManufacturedSolution, x, y, t)
    A, ν = pb.A, viscosity(pb)
    g, dg = mms_g(pb, t), mms_dg(pb, t)
    Sx, Sx1, Sx2, Sx3 = mms_S(pb, x, pb.Lx)
    Sy, Sy1, Sy2, Sy3 = mms_S(pb, y, pb.Ly)
    _, px, py = pb.P0 * g .* mms_p(pb, x, y)
    u, v = A * g * Sx * Sy1, -A * g * Sx1 * Sy
    ux, uy = A * g * Sx1 * Sy1, A * g * Sx * Sy2
    vx, vy = -A * g * Sx2 * Sy, -A * g * Sx1 * Sy1
    lapu = A * g * (Sx2 * Sy1 + Sx * Sy3)
    lapv = -A * g * (Sx3 * Sy + Sx1 * Sy2)
    fu =  A * dg * Sx * Sy1 + u * ux + v * uy + px - ν * lapu
    fv = -A * dg * Sx1 * Sy + u * vx + v * vy + py - ν * lapv
    return (fu, fv)
end
