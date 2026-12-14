using Test
using IncompressibleCFD

# Every folder in examples/ is an example with a README.md and a CI check, test.jl. Each check runs
# in a module of its own, so the examples' helper functions cannot collide, and inside a test set
# that counts what it records, so a check that runs no tests fails instead of passing silently.
const EXAMPLES = joinpath(@__DIR__, "..", "examples")
example_cases() = filter(c -> isdir(joinpath(EXAMPLES, c)), sort(readdir(EXAMPLES)))

mutable struct CountingTestSet <: Test.AbstractTestSet
    inner::Test.DefaultTestSet
    count::Int
end
CountingTestSet(desc; kw...) = CountingTestSet(Test.DefaultTestSet(desc; kw...), 0)
Test.record(ts::CountingTestSet, t) = (ts.count += 1; Test.record(ts.inner, t))
Test.finish(ts::CountingTestSet) = Test.finish(ts.inner)

# The cavity's walls with the north one sliding at ulid, for the MAC2 kernels.
walls(ulid = 0.0) = (south = NoSlip(), east = NoSlip(), north = NoSlip(ulid), west = NoSlip())

# Bytes allocated by f(args...) once compiled. The time loop must not allocate (interface.jl).
# F and N make Julia compile this for f's and the arguments' types: Julia 1.10 would otherwise
# call f dynamically, which boxes a result such as a Float64 (16 bytes).
allocs(f::F, args::Vararg{Any,N}) where {F,N} = (f(args...); @allocated f(args...))

@testset "IncompressibleCFD" begin
    include("test_pressure.jl")
    include("test_solvers.jl")
    include("test_convection.jl")
    include("test_timestepping.jl")
    include("test_cavity.jl")
    include("test_interface.jl")
    include("test_rectangles.jl")
    include("test_boundary_conditions.jl")
    include("test_scalars.jl")
    include("test_buoyancy.jl")
    include("test_viscosity.jl")
    include("test_density.jl")
    include("test_stretched.jl")
    include("test_mac4.jl")
    include("test_dgsem.jl")
    @test !isempty(example_cases())
    @testset CountingTestSet "example $case" for case in example_cases()
        @test isfile(joinpath(EXAMPLES, case, "README.md"))
        check = joinpath(EXAMPLES, case, "test.jl")
        @test isfile(check)
        ts = Test.get_testset()
        before = ts.count
        if isfile(check)
            m = Core.eval(Main, :(module $(Symbol("Example_", case)) end))
            Base.include(m, check)
        end
        @test ts.count > before                       # the check ran tests of its own
    end
end
