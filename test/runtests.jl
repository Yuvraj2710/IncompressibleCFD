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

# Bytes allocated by f(args...) once compiled, on one thread. The time loop must not allocate
# (interface.jl), but a loop spread over threads allocates its tasks (threads.jl). F and N make
# Julia compile this for f's and the arguments' types: Julia 1.10 would otherwise call f
# dynamically, which boxes a result such as a Float64 (16 bytes).
function allocs(f::F, args::Vararg{Any,N}) where {F,N}
    IncompressibleCFD.threading(false)
    try
        f(args...)
        return @allocated f(args...)
    finally
        IncompressibleCFD.threading(true)
    end
end

# The test files in the order they run, each free to use what the files before it define, and the
# group each belongs to. CI runs the three groups as parallel jobs on Linux, each naming its group
# in TEST_GROUP; without it every group runs, as in CI's macOS jobs. Most of the suite's time is
# compilation, which a group repeats for itself, so the files that run the same code share one: the
# scalars with buoyancy and the turbulence model, whose fields are convected as the scalars are, the
# boundary conditions with the variable viscosity and density and the two fluids, of a phase field,
# a volume fraction or a level set, and the DGSEM, the solid blocks and the immersed bodies with the
# examples.
const FILES = ["test_pressure.jl" => 3, "test_solvers.jl" => 3, "test_convection.jl" => 3, "test_timestepping.jl" => 3,
               "test_cavity.jl" => 3, "test_interface.jl" => 2, "test_rectangles.jl" => 2,
               "test_boundary_conditions.jl" => 2, "test_scalars.jl" => 1, "test_buoyancy.jl" => 1,
               "test_viscosity.jl" => 2, "test_density.jl" => 2, "test_turbulence.jl" => 1, "test_komega_sa.jl" => 1,
               "test_buoyant_turbulence.jl" => 1, "test_phase_field.jl" => 1, "test_two_fluids.jl" => 2,
               "test_volume_of_fluid.jl" => 2, "test_level_set.jl" => 2, "test_stretched.jl" => 2, "test_mac4.jl" => 2,
               "test_threads.jl" => 2, "test_dgsem.jl" => 3, "test_solids.jl" => 3, "test_bodies.jl" => 3, "test_3d.jl" => 1]
const EXAMPLES_GROUP = 3
const GROUP = get(ENV, "TEST_GROUP", "")
GROUP in ("", "1", "2", "3") || error("TEST_GROUP is \"$GROUP\": the groups are 1, 2 and 3")
runs(group) = GROUP == "" || GROUP == string(group)

# What a test file defines, its test sets left out: a group loads it from the files it does not run
# that come before one it runs.
function definitions(file)
    ex = Meta.parseall(read(file, String); filename = file)
    filter!(a -> !(Meta.isexpr(a, :macrocall) && a.args[1] === Symbol("@testset")), ex.args)
    return Core.eval(Main, ex)
end

# Each file and each example's check in a test set of its own, whose time the summary shows with
# those of its test sets.
@testset verbose = true "IncompressibleCFD" begin
    @test sort(first.(FILES)) == sort(filter(f -> startswith(f, "test_") && endswith(f, ".jl"), readdir(@__DIR__)))
    last_run = findlast(f -> runs(last(f)), FILES)
    for (k, (file, group)) in enumerate(FILES)
        if runs(group)
            @testset verbose = true "$file" begin
                include(file)
            end
        elseif last_run !== nothing && k < last_run
            definitions(joinpath(@__DIR__, file))
        end
    end
    if runs(EXAMPLES_GROUP)
        @test !isempty(example_cases())
        @testset CountingTestSet verbose = true "example $case" for case in example_cases()
            @test isfile(joinpath(EXAMPLES, case, "README.md"))
            check = joinpath(EXAMPLES, case, "test.jl")
            @test isfile(check)
            ts = Test.get_testset()
            before = ts.count
            if isfile(check)
                m = Core.eval(Main, :(module $(Symbol("Example_", case)) end))
                Base.include(m, check)
            end
            @test ts.count > before                   # the check ran tests of its own
        end
    end
end
