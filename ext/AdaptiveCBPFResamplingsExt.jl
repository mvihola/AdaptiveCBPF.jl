module AdaptiveCBPFResamplingsExt

using AdaptiveCBPF
using ResamplingsVaryingNs

import ResamplingsVaryingNs: Resampling, resample!, conditional_resample!

mutable struct UnbiasedResamplingScheme{FT,RT,VT,TT} <: AdaptiveCBPF.ResamplingScheme
    res::RT
    threshold::FT
    aux_w::VT
    trigger::TT
end

function AdaptiveCBPF.UnbiasedResamplingScheme(res::Resampling; threshold=1.0)
    if threshold < 0.51
        @warn "Resampling threshold near or below 0.5 can cause numerical issues with N=2"
    end
    N = length(res.ind)
    aux_w = AdaptiveCBPF.DynamicVector(ones(N)/N)
    UnbiasedResamplingScheme(res, threshold, aux_w, false)
end

# Relative effective sample size
@inline function effective_size(w::AbstractVector{FT}) where {FT <: AbstractFloat} 
    ss = mapreduce(x -> x^2, +, w)
    one(FT)/ss
end

@inline function resampling_trigger(rs, w, N)
    # Always, if rs.threshold == 1.0
    # ...or if any of the weights are exactly zero
    # ...or if effective sample size below threshold
    rs.threshold == one(rs.threshold) || 
        any(x_ -> (x_ == zero(eltype(w))), w) || 
        effective_size(w) < N*rs.threshold
end

function AdaptiveCBPF.resample!(rs::UnbiasedResamplingScheme, ind, w, rng) 
    N = length(w)
    rs.trigger = resampling_trigger(rs, w, N)
    if rs.trigger
        # Normal resampling
        resample!(rs.res, ind, w, rng)
    else
        # Rsampling with uniform weights
        if length(rs.aux_w) != N
            AdaptiveCBPF.resize!(rs.aux_w, N)
            rs.aux_w .= one(eltype(rs.aux_w))/N
        end
        # ...except for exact zeroes, from which we cannot recover...:
        #rs.aux_w .= (w .> zero(eltype(w)))
        #rs.aux_w ./= sum(rs.aux_w)
        resample!(rs.res, ind, rs.aux_w, rng)
    end
    nothing
end

function AdaptiveCBPF.conditional_resample!(rs::UnbiasedResamplingScheme, ind, w, cur, prev, rng)
    N = length(w)
    # Whether triggered:
    rs.trigger = resampling_trigger(rs, w, N)
    if rs.trigger
        conditional_resample!(rs.res, ind, w, cur, prev, rng)
    else
        if length(rs.aux_w) != N
            AdaptiveCBPF.resize!(rs.aux_w, N)
            rs.aux_w .= one(eltype(rs.aux_w))/N
        end
        # ...except for exact zeroes, from which we cannot recover...:
        #rs.aux_w .= (w .> zero(eltype(w)))
        #rs.aux_w ./= sum(rs.aux_w)
        conditional_resample!(rs.res, ind, rs.aux_w, cur, prev, rng)
    end
    nothing
end

function AdaptiveCBPF.sample_index(rs::UnbiasedResamplingScheme, prev, n, w, rng)
    rand(rng, 1:n)
end

function AdaptiveCBPF.new_log_weight(rs::UnbiasedResamplingScheme, w, cur, prev)
    if rs.trigger
        # Resampling triggered, weights zeroed
        return zero(eltype(w))
    else
        # Resampling was not triggered, need to preserve weights
        return log(w[prev]/rs.aux_w[prev])
    end
end

end
