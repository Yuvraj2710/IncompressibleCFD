# Multithreading. With several Julia threads (julia -t 4, or JULIA_NUM_THREADS) MAC2's kernels
# spread their loops over them, a block of columns or of entries to each thread, and so do the fast
# transforms of the solver layer, a block of lines to each (Pass, solvers.jl). Every entry is
# computed as on one thread, and the reductions (largest values, sums) stay on one, so the results
# do not depend on the number of threads. A threaded loop costs some microseconds while the threads
# have cores to themselves, far more when other programs keep the cores busy, and allocates a few
# hundred bytes, so loops over fewer than THREADED_ENTRIES entries keep to one thread, and a step
# with threads allocates where a step on one thread does not. `threading(false)` keeps every loop
# on one thread, as with julia -t 1, and `threading(true)` restores the threads.
const THREADING = Ref(true)
const THREADED_ENTRIES = 1 << 17

threading(on::Bool) = (THREADING[] = on; on)
threads_in_use() = THREADING[] ? Threads.nthreads() : 1
threaded(n::Integer) = threads_in_use() > 1 && n >= THREADED_ENTRIES

# f(j) for each j in r, a loop over n entries in all: on the threads in use, each taking a block of
# consecutive j, if they are several and n is large enough, otherwise in order on this one.
@inline function threaded_for(f::F, r::AbstractUnitRange, n::Integer) where {F}
    if threaded(n)
        Threads.@threads for j in r
            f(j)
        end
    else
        for j in r
            f(j)
        end
    end
    return nothing
end

# f(k) for each linear index k of an array of n entries, likewise in blocks of consecutive k.
@inline function threaded_entries(f::F, n::Integer) where {F}
    if threaded(n)
        m = threads_in_use()
        Threads.@threads for b in 1:m
            for k in div((b - 1) * n, m)+1:div(b * n, m)
                f(k)
            end
        end
    else
        for k in 1:n
            f(k)
        end
    end
    return nothing
end
