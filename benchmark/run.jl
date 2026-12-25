# Runs the benchmark suite (benchmarks.jl), saves each benchmark's median time and allocations, and
# compares the times with a reference's:
#   julia --project=benchmark benchmark/run.jl [out.json [reference.json]]
# out.json defaults to benchmark/results.json and the reference to benchmark/baseline.json, this
# repository's record (see the README's Performance section); a time more than 10% above or below
# the reference's is marked. Times depend on the machine and on what else it runs, allocations on
# neither. Julia's threads (julia -t 4 …) spread the kernels and the fast transforms (src/threads.jl).
# With --check, as CI runs it, each benchmark runs once, to show that the suite still works, and
# nothing is saved.
using BenchmarkTools, Printf
include(joinpath(@__DIR__, "benchmarks.jl"))

check = "--check" in ARGS
files = filter(!=("--check"), ARGS)
out = length(files) >= 1 ? files[1] : joinpath(@__DIR__, "results.json")
ref = length(files) >= 2 ? files[2] : joinpath(@__DIR__, "baseline.json")

about = "Julia $VERSION, $(Threads.nthreads()) thread(s), $(Sys.cpu_info()[1].model)"
println("Running the suite: ", about)
if check
    results = median(run(SUITE; samples = 1, evals = 1))
else
    tune!(SUITE)
    results = median(run(SUITE))
    push!(results.tags, about)
    BenchmarkTools.save(out, results)
    println("Saved the medians in ", out)
end

reference = isfile(ref) ? BenchmarkTools.load(ref)[1] : nothing
reference === nothing || println("Compared with ", ref, ": ", join(reference.tags, ", "))

# The reference's estimate under the keys of a nested group, nothing if it has none.
function lookup(g, key)
    for k in key
        g isa BenchmarkGroup && haskey(g, k) || return nothing
        g = g[k]
    end
    return g
end

@printf("\n%-62s %11s %11s %7s %11s\n", "benchmark", "time", "reference", "ratio", "allocated")
for (key, est) in sort(collect(BenchmarkTools.leaves(results)); by = first)
    r = reference === nothing ? nothing : lookup(reference, key)
    ratio = r === nothing ? NaN : time(est) / time(r)
    @printf("%-62s %11s %11s %7s %11s%s\n", join(key, " / "), BenchmarkTools.prettytime(time(est)),
            r === nothing ? "" : BenchmarkTools.prettytime(time(r)), r === nothing ? "" : @sprintf("%.2f", ratio),
            BenchmarkTools.prettymemory(memory(est)), ratio > 1.1 ? "  slower" : ratio < 1 / 1.1 ? "  faster" : "")
end
