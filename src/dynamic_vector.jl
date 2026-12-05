# Generic vector type which has dynamically capped length,
# but which is non-allocating (unlike base Vector)

# Example usage:
# v1 = DynamicVector([1, 2, 3, 4, 5])  # Auto capacity = 10 (2x length)
# v2 = DynamicVector([1, 2, 3], 100)   # Explicit max capacity of 100
# maximum(v1)  # Works immediately, returns 5

mutable struct DynamicVector{T} <: AbstractVector{T}
    data::Vector{T}
    length::Int
    
    function DynamicVector{T}(max_capacity::Int) where T
        new{T}(Vector{T}(undef, max_capacity), max_capacity)  # Start at full capacity
    end
    
    # Constructor from existing vector
    function DynamicVector{T}(v::Vector{T}, max_capacity::Int) where T
        n = length(v)
        if n > max_capacity
            error("Vector length $(n) exceeds max_capacity $(max_capacity)")
        end
        data = Vector{T}(undef, max_capacity)
        data[1:n] .= v
        new{T}(data, n)
    end
end

# Constructor with type inference
DynamicVector(max_capacity::Int, ::Type{T}) where T = DynamicVector{T}(max_capacity)

# Constructor from existing vector with type inference
function DynamicVector(v::Vector{T}, max_capacity::Int) where T
    DynamicVector{T}(v, max_capacity)
end

# Convenience: if no max_capacity given, use the current length
function DynamicVector(v::Vector{T}) where T
    max_cap = length(v)
    DynamicVector{T}(v, max_cap)
end

# AbstractArray interface
Base.size(v::DynamicVector) = (v.length,)
Base.length(v::DynamicVector) = v.length
Base.getindex(v::DynamicVector, i::Int) = (@boundscheck checkbounds(v, i); v.data[i])
Base.setindex!(v::DynamicVector, val, i::Int) = (@boundscheck checkbounds(v, i); v.data[i] = val)

# IndexStyle for performance
Base.IndexStyle(::Type{<:DynamicVector}) = IndexLinear()

# Iterator traits
Base.IteratorEltype(::Type{<:DynamicVector}) = Base.HasEltype()
Base.eltype(::Type{DynamicVector{T}}) where T = T

# Iteration
Base.iterate(v::DynamicVector, state=1) = state > v.length ? nothing : (v.data[state], state + 1)

# Get maximum capacity
capacity(v::DynamicVector) = length(v.data)

# Resize without allocation (just updates length)
function Base.resize!(v::DynamicVector, n::Int)
    if n < 0
        error("Cannot resize to negative length")
    end
    if n > capacity(v)
        error("Cannot resize beyond capacity $(capacity(v))")
    end
    v.length = n
    return v
end

# Push element
function Base.push!(v::DynamicVector, item)
    if v.length >= capacity(v)
        error("Vector at maximum capacity")
    end
    v.length += 1
    v.data[v.length] = item
    return v
end

# Pop element
function Base.pop!(v::DynamicVector)
    if v.length == 0
        error("Vector is empty")
    end
    val = v.data[v.length]
    v.length -= 1
    return val
end

# Clear (reset to zero length)
clear!(v::DynamicVector) = (v.length = 0; v)

# isempty
Base.isempty(v::DynamicVector) = v.length == 0
