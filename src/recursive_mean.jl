# Generic type to calculate means of streaming data recursively
mutable struct RecursiveMean{T<:Real} 
    v::T   # Recursive mean value...
    n::UInt # ..based on n samples
end
# Initialize by first data point:
RecursiveMean(x::Real) = RecursiveMean{typeof(x)}(x, 1)
# Initialize by type:
RecursiveMean(T::DataType) = RecursiveMean{T}(zero(T), 0)
# ...and by default:
RecursiveMean() = RecursiveMean(Float64)

function reset!(m::RecursiveMean{T}) where {T}
    m.n = 0
    m.v = zero(T)
    m
end

# Update current value of m.v with new data x
function update!(m::RecursiveMean{T}, x) where {T}
    m.n += 1
    λ = one(T)/m.n
    m.v = (one(T)-λ)*m.v + λ*x
    m
end
