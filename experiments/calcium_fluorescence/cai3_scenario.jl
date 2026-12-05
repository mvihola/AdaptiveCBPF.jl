using AdaptiveCBPF
using Random, JLD2, Statistics

include("calcium_fluorescence_model.jl")
include("calcium_fluorescence_reparam.jl")
include("cai3_read.jl")

include("calcium_stats.jl")

Random.seed!(12346)

# Max number of particles & iterations
N_max = 2048
n_iter = 10_000

include("../common/defaults.jl")

# Replications:
n_rep = 10

# Timing:
n_timing = 20
N_values = sort(2 .^ (Int(log2(N_max)):-2:2))

# Read data
F, N_cai3, Δ, Ts = cai3_read(3, 6)
T = length(F)

scr = FluorescenceScratch(F)
# Set parameters corresponding to the last estimates:
theta_est = cai3_parameters()

parFromTheta_calciumFluorescence!(scr.par, theta_est)
scr.c = merge(scr.c, (Δ = Δ, inflated_poisson=true, λ=0.03))

particle = CalciumParticle(0.0, 0)

state = AdaptiveCBPFState(T, N_max, particle, scr, M_calcium!, lG_fluorescence, lM_calcium; state_defaults...)

function run_experiment(state, n_iter, n_rep, scratch; kwargs...)
    results = []
    t0 = time()
    for r = 1:n_rep
        print("Experiment $(r)/$(n_rep): ")
        start_time = Base.time()
        X = adaptive_csmc(state, n_iter; show_progress=false, kwargs...)
        elapsed_time = Base.time() - start_time
        stats = calcium_stats(X, scratch)
        push!(results, (elapsed_time = elapsed_time,
                        accepted = copy(state.internal.stats.accepted),
                        N_end = copy(state.internal.Ns), 
                        stats = stats))
        println("finished $((time()-t0)/3600) hours from start")
    end
    results
end

