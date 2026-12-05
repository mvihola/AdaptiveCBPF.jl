module AdaptiveCBPF

using Random, Statistics

# Generic helpers:
include("dynamic_vector.jl")
include("resampling_scheme.jl")
include("recursive_mean.jl")
include("linear_model.jl")
include("per_thread_scratch.jl")
include("multinomial_resampling.jl")

# Specific implementations
include("adapt_time.jl")
include("gen_smc_threads.jl")
include("adaptive_csmc.jl")
include("optimizing_ire.jl")

export AdaptiveCBPFState, adaptive_csmc, timing!, initialise_adaptive_csmc!
export UnbiasedResamplingScheme

end # module AdaptiveCBPF
