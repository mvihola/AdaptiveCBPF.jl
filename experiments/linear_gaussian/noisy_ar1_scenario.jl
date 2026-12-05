using AdaptiveCBPF, Random, ProgressMeter, JLD2

include("noisy_ar1_model.jl")
include("noisy_ar1_stats.jl")

Random.seed!(12345)

# Scenario parameters:
T = 100
N_max = 8192
n_iter = 50_000

# Replications:
n_rep = 100

# Timing:
n_timing = 500
N_values = sort(2 .^ (Int(log2(N_max)):-2:2))

# Prototype particle & scratch:
x0 = [0.0]
scratch = MyScratch(
  0.0,                    # μ
  0.9,                    # ρ
  1.0,                    # σ_X
  logrange(3.0, 0.03, T), # σ_Y
  zeros(T)                # y
) 

# Simulate data & set to scratch:
simulate!(scratch)

function run_experiment(state, n_iter, n_rep, scratch; kwargs...)
    results = []
    if typeof(n_rep) == Int
      @showprogress for r = 1:n_rep
          start_time = Base.time()
          X = adaptive_csmc(state, n_iter; show_progress=false, kwargs...)
          elapsed_time = Base.time() - start_time
          stats = ar1_stats(X, scratch)
          push!(results, (elapsed_time = elapsed_time,
                          accepted = copy(state.internal.stats.accepted),
                          N_end = copy(state.internal.Ns), 
                          stats = stats))
      end
    else
      @showprogress for r = 1:length(n_rep)
          start_time = Base.time()
          X = adaptive_csmc(state, n_iter; show_progress=false, N_init=n_rep[r], adapt=false, kwargs...)
          elapsed_time = Base.time() - start_time
          stats = ar1_stats(X, scratch)
          push!(results, (elapsed_time = elapsed_time,
                          accepted = copy(state.internal.stats.accepted),
                          N_end = copy(state.internal.Ns), 
                          stats = stats))
      end
    end
    results
end

