# Struct which implements "increasingly rare" adaptation times
# with inter-adapt times of the form ⌈j^β⌉

# next: next adaptation time
# j: counter for adaptation times
# β: exponent of inter-adaptation delay
# enable: whether adaptation is enabled
mutable struct AdaptIncreasinglyRarely
    next::UInt
    j::UInt
    β::Float64
    enable::Bool
end

# Default constructor
AdaptIncreasinglyRarely() = AdaptIncreasinglyRarely(1, 1, 2.5, true)

# When AdaptTime instance is called with iteration index i,
# returns 'true' if it is time to adapt and 'false' otherwise.
function (a::AdaptIncreasinglyRarely)(i::Int)
    # Check if not:
    if !a.enable || i < a.next
        return false
    end
    
    # Otherwise, i >= a.next and it is time to adapt.
    # Determine the next adapt time:
    a.next = i + ceil(Int, a.j^a.β)
    # Increase the inter-adapt time counter:
    a.j += 1
    return true
end

function reset!(a::AdaptIncreasinglyRarely)
    a.next = 1
    a.j = 1
end
enable!(a::AdaptIncreasinglyRarely) = (a.enable = true)
disable!(a::AdaptIncreasinglyRarely) = (a.enable = false)