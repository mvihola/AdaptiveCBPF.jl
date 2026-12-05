abstract type ResamplingScheme end

# ind: Indices to be filled in (must be same length as w)
# w: Normalised weights
# rng: Random number generator
function resample!(rs::ResamplingScheme, ind, w, rng) 
    error("Function resample! not implemented for type $(typeof(rs))")
end

# cur: Current reference index
# prev: previous reference index
function conditional_resample!(rs::ResamplingScheme, ind, w, cur, prev, rng)
    error("Function conditional_resample! not implemented for type $(typeof(rs))")
end

function sample_index(rs::ResamplingScheme, prev, n, w, rng)
    error("Function sample_index not implemented for type $(typeof(rs))")
end

# lw: current log weights to be computed
# w_prev: previous normalised weights
function new_log_weight(rs::ResamplingScheme, w, cur, prev)
    error("Function new_log_weight not implemented for type $(typeof(rs))")
end

# Interface to ResamplingsVaryingNs.jl:
function UnbiasedResamplingScheme(resampling; threshold=1.0)
    error("UnbiasedResampling available only with Resamplings.jl")
end