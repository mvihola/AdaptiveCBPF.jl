import ProgressMeter
import Statistics: mean

"""
times = timing!(state, Ns, n_iter; kwargs)

Perform timing of conditional backward sampling particle filter with different
number of particles Ns, and set the computational cost function based on timing.

# Arguments
- `state`: The `AdaptiveCBPFState` data structure
- `Ns`: Vector/tuple containing the number of particles that are timed. 
- `n_iter`: How many iterations.

# Keyword arguments
- `time_uniform`: If true, the timing is global (cost of entire CBPF step);
                  if false, separate timing for each time step.
- `average_overhead`: If true (default), average the overheads (intercepts); 
                      (effective only with time_uniform=false).
- `verbose`: Whether print progress over Ns.

# Output
- timing: If `time_uniform` is true, elapsed times (vector of same length as Ns);
          if false, then array of length(Ns) × n_iter
"""
function timing!(state, N_values, niter; 
    time_uniform=true, verbose=false, average_overhead=true)
    # Save previous value
    _timing = state.internal.adapt.timing[]

    if time_uniform
        times = zeros(length(N_values))
    else
        times = zeros(length(N_values), state.T)
    end

    if length(niter) == 1
        niter_ = ones(length(N_values))*niter
    else
        niter_ = niter
    end

    _initialise_reference!(state)
    
    for (i, N) in enumerate(N_values)
        if verbose print("N=$(N) ") end
        @assert N <= state.Nmax
        state.internal.Ns .= N
        _set_sizes!(state)
        # "Burn-in":
        _iterated_cbpf!(state, 1)
        map(reset!, state.internal.adapt.elapsed_times)
        # Timing:
        if time_uniform
            state.internal.adapt.timing[] = false
        else
            state.internal.adapt.timing[] = true
        end
        t_start = time()
        _iterated_cbpf!(state, niter_[i])
        t_total = time() - t_start
        if verbose println("$(t_total) seconds") end
        if time_uniform
            times[i] = t_total
        else
            times[i, :] .= [et.v for et in state.internal.adapt.elapsed_times]
        end
    end
    if time_uniform
        cost = fit!(LinearModel(), N_values .- 1, times)
        for t = 1:state.T
            copy!(state.internal.adapt.costs[t], cost)
        end
    else
        [fit!(state.internal.adapt.costs[t], N_values .- 1, times[:,t]) for t = 1:state.T]
        if average_overhead
            mean_a = mean([state.internal.adapt.costs[t].a for t = 1:state.T])
            for t = 1:state.T
                state.internal.adapt.costs[t].a = mean_a
            end
        end
    end

    # Restore previous value
    state.internal.adapt.timing[] = _timing

    times
end

 function _iterated_cbpf!(state, niter)
    for i = 1:niter
        _run_csmc!(state, true)
    end
    nothing
end

# Initliaze (reference path):
function _initialise_reference!(state, N_smc = state.Nmax)
    state.internal.Ns .= N_smc
    _set_sizes!(state)
    _run_smc!(state)
    # ... and initialise reference trajectory to a sample from it:
    # (With backward sampling for extra numerical stability)
    _pick_particle_bs!(state)
    nothing
end

"""
    X = adaptive_csmc(state, n_iter; kwargs)

Perform timing of conditional backward sampling particle filter with different number of particles Ns, and set the computational cost function based on timing.

# Arguments
- `state`: The `AdaptiveCBPFState` data structure, *after* `timing!` has been performed.
- `n_iter`: Number of iterations.

# Keyword arguments
`show_progress`: The interval (in seconds) between progress updates; default `2`.
                 Disable progress by `0`.
`thin`: Thinning of output; default `1` (no thinning).
`b`: Burn-in; default 10% of `n_iter`.
`adapt`: Whether to enable adaptation (default: `true`)
`N_smc`: Number of particles for initial SMC run; default `state.Nmax`
`N_init`: Initial number of particles; default ⌊mean(2, `state.Nmax`)⌋

# Returns
`X`: List of simulated trajectories.
"""
function adaptive_csmc(state, n; 
    show_progress = 2, thin = 1, b = floor(Int, 0.1n), 
    N_init::Int = floor(Int, (2 + state.Nmax)/2),
    N_smc::Int = state.Nmax,  adapt=true)

    # Do initialisation for the CSMC state:
    initialise_adaptive_csmc!(state; N_smc=N_smc, N_init=N_init, adapt=adapt)

    # How many samples to record
    nsim = Int(floor((n-b)/thin))

    # Allocate space for simulated paths
    X = _init_path_storage(state, nsim)

    progress = ProgressMeter.Progress(n, dt=Float64(show_progress), enabled = show_progress > 0)

    # Call worker:
    _adaptive_csmc!(X, state, n, progress, thin, b)

    X
end

function initialise_adaptive_csmc!(state; 
    N_smc::Int = state.Nmax,
    N_init::Int = floor(Int, (2 + state.Nmax)/2),
    adapt=true)

    # Initial SMC run
    if N_smc > 0
        _initialise_reference!(state, N_smc)
    end

    # Zero stats:
    reset_stats!(state)

    # Zero adaptation counters:
    if adapt
        enable!(state.internal.adapt.adapt_time)
        reset!(state.internal.adapt.adapt_time)
    else
        disable!(state.internal.adapt.adapt_time)
    end

    # Set initial particle number
    state.internal.Ns .= N_init
    _set_sizes!(state)
    
    # Reset reference probability stats:
    for t = 1:state.T
        reset!(state.internal.adapt.ref_probs[t])
    end
    nothing
end

function _adaptive_csmc!(X, state, n, progress, thin, b)

    for k = 1:n
        # 1) Run CBPF
        _run_csmc!(state, true)

        @inbounds if k>b && rem(k-b, thin)==0
            # Save reference
            _save_reference!(state)
            i = Int((k-b)/thin)
            _copy_reference!(X[i], state)
        end

        # 2) Adapt
        _post_iteration_hook!(state, k)

        ProgressMeter.next!(progress)
    end

    nothing
end
