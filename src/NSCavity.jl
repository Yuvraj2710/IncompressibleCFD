module NSCavity
export ConvectionScheme, Central, Blend
export TimeScheme, Euler, AB2, RK3, RK3CN
using LinearAlgebra
using FFTW

include("grid.jl")
include("boundary.jl")
include("convection.jl")
include("diffusion.jl")
include("pressure.jl")
include("poisson_fft.jl")
include("helmholtz.jl")
include("timestepping.jl")
include("solver.jl")

export Grid, Params, Fields
export ConvectionScheme, Central, Blend
export Limiter, VanLeer, Koren, Minmod, Superbee, MC
export solve_cavity

end