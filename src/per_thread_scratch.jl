# Generic thread-safe scratch spaces via vector-of-scratches & lock

# Example usage:
#scratch = PerThreadScratch(() -> zeros(Float64, 10^6))
#Threads.@threads for i in 1:100
#    with_scratch(scratch) do scratch
#        scratch[1:100] .= i
#        println(sum(@view scratch[1:100]))
#    end
#end

struct PerThreadScratch{T}
    data::Vector{T}
    locks::Vector{ReentrantLock}
end

# Constructor with user-supplied scratch constructor function
function PerThreadScratch(scratchConstructor::Function)
    data  = [scratchConstructor() for _ in 1:Threads.maxthreadid()]
    locks = [ReentrantLock() for _ in 1:Threads.maxthreadid()]
    return PerThreadScratch(data, locks)
end

# Wrapper which runs function f on a single thread 
# using the per-thread scratch spaces
function with_scratch(f::Function, s::PerThreadScratch)
    tid = Threads.threadid()
    lock(s.locks[tid])
    try
        return f(s.data[tid])
    finally
        unlock(s.locks[tid])
    end
end

# Apply a function once in each scratch:
function apply_to_all!(f!::Function, s::PerThreadScratch)
    Threads.@threads for i in eachindex(s.data)
        lock(s.locks[i])
        try
            f!(s.data[i])
        finally
            unlock(s.locks[i])
        end
    end
    return nothing
end
