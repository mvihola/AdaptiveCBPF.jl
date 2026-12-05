# Conditional backward sampling particle filter with adaptive
# (and time-varying) number of particles
using Random, Statistics

struct AdaptiveCBPFState{
    ParticleT,  
    ParticleS,
    spT <: Function,
    MT <: Function,
    lGT <: Function,
    lMT <: Union{Function,Nothing},
    internalT, 
    IT <: Integer}
    ###
    particle::ParticleT         # Particle prototype
    particleScratch::ParticleS  # Scratch prototype
    T::IT                       # Time horizon
    Nmax::IT                    # Max number of particles
    M!::MT                      # Draw samples from mutation kernel
    lG::lGT                     # Log-potential function
    lM::lMT                     # Log-mutation density
    set_param!::spT             # Set parameters of the model
    internal::internalT         # Internal data
end

"""
    AdaptiveCBPFState(T, Nmax, particle, scratch, M!, logG; kwargs)

Construct the data structure for the conditional backward sampling 
particle filter with adaptive (and time-varying) number of particles.

# Arguments
- `T`: Time horizon (integer ≥1)
- `Nmax`: Maximum number of particles (itneger ≥2)
- `particle`: Particle prototype (which must have method "similar" and "copyto!")
- `scratch`: Scratch prototype (which must have a "copy" method)
- `M!`: Mutation kernel: `M!(x, rng, t, x_prev, scratch)` simulates a sample to
        `x` at time `t` starting from `x_prev` at previous time instant, with
        random number generator `rng`.
- `logG`: Log potential value: `logG(t, x, x_prev, scratch)` calculates the value
          of potential at time `t` with current an previous particles `x` and `x_prev`
- `logM`: Log mutation density value: `logM(t, x, x_prev, scratch)` similar to `logG`

# Keyword arguments
- `set_param!`: Function to set parameters of the model: `set_param!(scratch, θ)` 
                modifies the scratch to match the R^d valued parameters θ.
                Needed with AdaptiveParticleMCMC.jl.
- `resampling`: Resampling scheme with `resample!`, `conditional_resample!`, `sample_index` 
                and `new_log_weight` methods; default: multinomial resampling every step.
- `time_uniform_adapt`: Whether the adaptation is time-uniform; default (and
                        currently only implemented): `false`
- `adapt_time`: Adaptation time; callable so that calls `adapt_time(i)` with increasing `i` 
                return `true` if `i` is adaptation time and `false` otherwise. 
- `timing`: Whether to have timing flag set on; `false` by default.

# Returns
The state, or data structure which can be used with `timing!`, `adaptive_csmc` and
with `AdaptiveParticleMCMC`.
"""
function AdaptiveCBPFState(T::Int, Nmax::Int, particle, scratch,
    M!::Function, logG::Function, logM::Union{Function,Nothing} = nothing;
    set_param!::Function=(scratch, new_par) -> nothing,
    resampling = MultinomialResamplingScheme(Nmax),
    time_uniform_adapt = false, 
    adapt_time = AdaptIncreasinglyRarely(),
    timing = false)
    
    @assert T>=1 "T must be at least 1"
    @assert Nmax>=2 "Nmax must be at least 2"
    
    # Statistics for the adaptive number of particles
    adapt = (
        # Whether to record timing stats
        timing = [timing],
        # Probabilities of picking reference at backward sampling:
        ref_probs = [RecursiveMean() for i=1:T],
        # Elapsed times & temporary forward times:
        fwd_times = zeros(T),
        elapsed_times = [RecursiveMean() for i=1:T],
        # Whether or not the adaptation is time-uniform
        time_uniform = time_uniform_adapt,
        # Times to adapt
        adapt_time = adapt_time,
        # Costs
        costs = [LinearModel() for t=1:T]
    )

    internal = (
    # All particless
    X = [DynamicVector([similar(particle) for i=1:Nmax], Nmax) for j=1:T],
    # All ancestor indices
    A = [DynamicVector(ones(Int, Nmax), Nmax) for i=1:T-1],
    # All unnormalised log weights
    lW = [DynamicVector(zeros(Nmax), Nmax) for i=1:T],
    # All normalised weights
    W = [DynamicVector(ones(Nmax), Nmax) for i=1:T],
    # Temporary weight vectors (for backward sampling)
    w = ones(Nmax), lw = ones(Nmax),
    # Where uniforms are sampled
    #u = zeros(Nmax),
    # Reference indices
    ref = ones(Int, T),
    # Reference state
    ref_state = [similar(particle) for i=1:T],
    # (Partial) log-normalising constants
    logZhats = zeros(T),
    # Instantiation of Scratch
    scratch = PerThreadScratch(() -> copy(scratch)),
    # Resampling strategy
    resampling = resampling,
    # Number of proposals 
    Ns = [2 for i=1:T],
    # Statistics collected for Ns adaptation
    adapt = adapt,
    stats = (accepted = zeros(Int, T),)
    )

    state = AdaptiveCBPFState(particle, scratch, T, Nmax,  M!, logG, logM, set_param!, internal)
    _set_sizes!(state)
    state
end

# Normalised probabilities from log weights ('log-sum-trick')
# If parameter n < length(w) is given, then only consider logw[1:n] and only write w[1:n]
function _normalise_log_weights!(w, logw, n=length(w)) #
    m = @views @inbounds maximum(logw[1:n])
    @views @inbounds map!(lw -> exp(lw-m), w[1:n], logw[1:n])
    @views @inbounds z = m + log(mean(w[1:n]))
    @views @inbounds sw = sum(w[1:n])
    if sw > zero(eltype(w))
        @views @inbounds w[1:n] ./= sw
    else
        @views @inbounds w[1:n] .= zero(eltype(w))
        @inbounds w[1] = one(eltype(w))
    end
    return z
end

"""
i = sample_from_categorical(p)

Direct implementation for drawing a random index i with probability p[i].
"""
function _sample_from_categorical(rng, p, m=length(p))
    U = rand(rng)
    K = 0; S = 0.0
    while K < m && U >= S
        K = K + 1       # Note that K is not reset!
        @inbounds S = S + p[K] # S is the partial sum  to K
    end
    return K
end


function _run_smc!(state::AdaptiveCBPFState, conditional=false)

    scratch = state.internal.scratch
    X = state.internal.X; A = state.internal.A
    W = state.internal.W; lW = state.internal.lW
    ref = state.internal.ref; ref_state = state.internal.ref_state
    logZhats = state.internal.logZhats
    res = state.internal.resampling; Ns = state.internal.Ns
    fwd_times = state.internal.adapt.fwd_times
    timing = state.internal.adapt.timing[]
    rng = TaskLocalRNG()

    @inbounds x = X[1]
    @inbounds n = Ns[1]

    # t = 1:
    if timing
        start_time = Base.time_ns()
    end
    if conditional
        # Uniform initial reference index λ_1:
        @inbounds ref[1] = rand(rng, 1:n)
    end
    Threads.@threads for i = 1:n
        with_scratch(scratch) do scr
            if conditional && i == @inbounds ref[1]
                @inbounds copyto!(x[ref[1]], ref_state[1])
            else
                @inbounds state.M!(x[i], TaskLocalRNG(), 1, nothing, scr)
            end
            @inbounds lW[1][i] = state.lG(1, x[i], x[i], scr)
        end
    end
    @inbounds logZhats[1] = _normalise_log_weights!(W[1], lW[1], n)
    if timing
        @inbounds fwd_times[1] = (Base.time_ns()-start_time)/1000 # In μs
    end

    for k = 2:state.T
        @inbounds a_ = A[k-1]; x = X[k]; x_ = X[k-1]; w_ = W[k-1]; n = Ns[k]
        if timing
            start_time = Base.time_ns()
        end
        if conditional
            if @inbounds w_[ref[k-1]] == zero(eltype(w_))
                @warn "Reference weight numerically zero at time step $(k)!"
                w_[ref[k-1]] = floatmin(eltype(w_))
            end
            @inbounds ref[k] = sample_index(res, ref[k-1], n, w_, rng)
            @inbounds conditional_resample!(res, a_, w_, ref[k], ref[k-1], rng)
        else
            resample!(res, a_, w_, rng)
        end
        Threads.@threads for i = 1:n
            with_scratch(scratch) do scr
                if conditional && @inbounds i == ref[k]
                    @inbounds copyto!(x[ref[k]], ref_state[k])
                 else
                    @inbounds state.M!(x[i], TaskLocalRNG(), k, x_[a_[i]], scr)
                end
                @inbounds lW[k][i] = new_log_weight(res, w_, i, a_[i]) + state.lG(k, x_[a_[i]], x[i], scr)
            end
        end
        @inbounds logZhats[k] = logZhats[k-1] + _normalise_log_weights!(W[k], lW[k], n)
        if timing
            @inbounds fwd_times[k] = (Base.time_ns()-start_time)/1000 # In μs
        end
    end
    nothing
end

function _run_csmc!(state::AdaptiveCBPFState, backward_sampling::Bool)
    @inline _run_smc!(state, true)
    if backward_sampling
        _pick_particle_bs!(state)
    else
        _pick_particle!(state)
    end
    nothing
end

function _set_sizes!(state::AdaptiveCBPFState)
    for k = 1:state.T
        @inbounds n = state.internal.Ns[k]
        if k > 1
            @inbounds resize!(state.internal.A[k-1], n)
        end
        @inbounds resize!(state.internal.X[k], n)
        @inbounds resize!(state.internal.lW[k], n)
        @inbounds resize!(state.internal.W[k], n)
    end
end

@inline function _log_likelihood(state::AdaptiveCBPFState)
    state.internal.logZhats[end]
end

@inline function _pick_particle!(state::AdaptiveCBPFState)
    _pick_particle_indices!(state)
    _save_reference_state!(state)
    nothing
end

@inline function _pick_particle_indices!(state::AdaptiveCBPFState)
    T = state.T; A = state.internal.A; ref = state.internal.ref
    accepted = state.internal.stats.accepted
    @inbounds b = _sample_from_categorical(TaskLocalRNG(),
    state.internal.W[T])
    @inbounds ref[T] = b
    @inbounds accepted[T] += b>1
    @inbounds for k = (T-1):-1:1
        b = A[k][b]
        ref[k] = b
        accepted[k] += b>1
    end
    nothing
end

_save_reference!(::AdaptiveCBPFState) = nothing

@inline function _save_reference_state!(state::AdaptiveCBPFState)
    X = state.internal.X; ref = state.internal.ref
    ref_state = state.internal.ref_state
    for k = eachindex(ref_state)
        @inbounds copyto!(ref_state[k], X[k][ref[k]])
    end
end

@inline function _copy_reference!(out, state::AdaptiveCBPFState)
    @inbounds for i = 1:length(out)
        copyto!(out[i], state.internal.ref_state[i])
    end
    nothing
end

function _pick_particle_indices_bs!(state::AdaptiveCBPFState)
    w = state.internal.w
    lw = state.internal.lw
    scratch = state.internal.scratch
    ref = state.internal.ref
    T = state.T; X = state.internal.X

    elapsed_times = state.internal.adapt.elapsed_times
    fwd_times = state.internal.adapt.fwd_times
    ref_probs = state.internal.adapt.ref_probs
    accepted = state.internal.stats.accepted
    timing = state.internal.adapt.timing[]

    @inbounds update!(ref_probs[T], state.internal.W[T][ref[T]])
    if timing
        start_time = Base.time_ns()
    end
    @inbounds b = _sample_from_categorical(TaskLocalRNG(), state.internal.W[T])
    @inbounds accepted[T] += (b != ref[T])
    @inbounds ref[T] = b
    if timing
        @inbounds update!(elapsed_times[T], fwd_times[T] + (Base.time_ns() - start_time)/1000)
    end
    for k = state.T-1:-1:1
        start_time = Base.time_ns()
        @inbounds lW = state.internal.lW[k]
        @inbounds x = X[k+1][b]
        @inbounds x_ = X[k]; n = state.internal.Ns[k]
        Threads.@threads for i = 1:n
            with_scratch(scratch) do scr
                @inbounds lw[i] = lW[i] + state.lM(k+1, x_[i], x, scr) + state.lG(k+1, x_[i], x, scr)
            end
        end
        _normalise_log_weights!(w, lw, n)
        @inbounds update!(ref_probs[k], w[ref[k]])
        b = _sample_from_categorical(TaskLocalRNG(), w, n)
        @inbounds accepted[k] += (b != ref[k])
        @inbounds ref[k] = b
        if timing
            @inbounds update!(elapsed_times[k], fwd_times[k] + (Base.time_ns() - start_time)/1000)
        end
    end
    nothing
end

function _pick_particle_bs!(state::AdaptiveCBPFState)
    _pick_particle_indices_bs!(state)
    _save_reference_state!(state)
    nothing
end

function _ancestor_tracing!(B, state::AdaptiveCBPFState)
    T = state.T; A = state.internal.A
    @inbounds for i = 1:state.internal.Ns[T]
        B[T][i] = i
    end
    for k = state.T-1:-1:1
        @inbounds for i = 1:state.internal.Ns[k]
            B[k][i] = A[k][B[k+1][i]]
        end
    end
    nothing
end

function _set_model_param!(gstate::AdaptiveCBPFState, θ) 
    apply_to_all!(gstate.internal.scratch) do scr
        gstate.set_param!(scr, θ)
    end
end

function _reference_log_likelihood(gstate::AdaptiveCBPFState)
    L = 0.0
    @inbounds x_ = gstate.internal.ref_state[1]
    with_scratch(gstate.internal.scratch) do scr
        for k = 1:gstate.T
            x = gstate.internal.ref_state[k]
            L += gstate.lM(k, x_, x, scr)
            L += gstate.lG(k, x_, x, scr)
            x_ = x
        end
    end
    L
end

_init_path_storage(state::AdaptiveCBPFState, nsim) =  [[similar(state.particle) for k=1:state.T] for j=1:nsim]

# Implement adaptation into _post_iteration_hook!
function _post_iteration_hook!(state::AdaptiveCBPFState, i)
    _adapt_number_of_particles!(state, i)
end

function _adapt_number_of_particles!(state, i)
    # If it is time to adapt:
    if state.internal.adapt.adapt_time(i)
        if state.internal.adapt.time_uniform
            # TODO!
            error("Time-uniform adaptation not implemented yet!")
        else
            for t = 1:state.T
                # Find δ from avg accept rate:
                w_0 = state.internal.adapt.ref_probs[t].v
                N_ = state.internal.Ns[t] - 1
                δ = min(1.0, (1.0-w_0)/(w_0*N_))

                # Find minimising N
                N_opt = minimise_ire(δ, state.internal.adapt.costs[t], state.Nmax-1)
                state.internal.Ns[t] = N_opt + 1

                # Reset statistics:
                reset!(state.internal.adapt.ref_probs[t])
            end
            # Activate the sizes:
            _set_sizes!(state)
        end
    end
    nothing
end

function reset_stats!(state::AdaptiveCBPFState)
    for t = 1:state.T
        reset!(state.internal.adapt.ref_probs[t])
        reset!(state.internal.adapt.elapsed_times[t])
        state.internal.stats.accepted .= 0
    end
    nothing
end
