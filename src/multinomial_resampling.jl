# Default multinomial resampling scheme
using Random

mutable struct MultinomialResamplingScheme{UT} <: ResamplingScheme where {
    UT <: DynamicVector{<:AbstractFloat}}
    u::UT
end

function MultinomialResamplingScheme(Nmax::Int, FType::Type=Float64)
    @assert FType <: AbstractFloat "FType must be subtype of AbstractFloat"
    u = DynamicVector(zeros(FType, Nmax))
    MultinomialResamplingScheme(u)
end

function _generate_ordered_uniforms!(u, rng)
    n = length(u)
    randexp!(rng, u)
    cumsum!(u, u)
    scale = u[n] + randexp(eltype(u))
    @inbounds for j in eachindex(u)
        u[j] /= scale
    end
    nothing
end

function _ascending_inv_cdf_lookup!(ind::AbstractVector{<: Integer},
                                    p::AbstractVector{<: AbstractFloat},
                                    u::AbstractVector{<: AbstractFloat})
    n = length(ind)
    m = length(p)
    K = 1
    @inbounds S = p[1]
    @inbounds for j in 1:n
        U = u[j]
        while K < m && U > S
            K += 1
            S += p[K]
        end
        ind[j] = K
    end
    nothing
end


function resample!(rs::MultinomialResamplingScheme, ind, w, rng) 
    n = length(w)
    m = length(ind)
    resize!(rs.u, m)
    _generate_ordered_uniforms!(rs.u, rng)
    _ascending_inv_cdf_lookup!(ind, w, rs.u)
    shuffle!(ind)
    nothing
end

function conditional_resample!(rs::MultinomialResamplingScheme, ind, w, cur, prev, rng)
    resample!(rs, ind, w, rng)
    ind[cur] = prev
    nothing
end

function sample_index(rs::MultinomialResamplingScheme, prev, n, w, rng)
    rand(rng, 1:n)
end

function new_log_weight(rs::MultinomialResamplingScheme, w, cur, prev)
    return zero(eltype(w))
end