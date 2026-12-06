using Test
using IncompressibleCFD

@testset "IncompressibleCFD" begin
    include("test_pressure.jl")
    include("test_convection.jl")
    include("test_timestepping.jl")
    include("test_cavity.jl")
    include("test_botella.jl")
    include("test_interface.jl")
    include("test_mac4.jl")
    include("test_dgsem.jl")
end