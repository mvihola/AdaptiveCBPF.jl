using Statistics, ComponentArrays, Distributions, CSV, DataFrames, AdaptiveParticleMCMC, Random, JLD2
using AdaptiveCBPF

include("sv_model.jl")
include("sv_stats.jl")

# Scenario:
N_max = 512
n_iter = 50_000
n_rep = 10

include("../common/defaults.jl")

# Timing:
n_timing = 50
N_values = sort(2 .^ (Int(log2(N_max)):-2:3))

##################################################
# Make reproducible:
##################################################
Random.seed!(12345)

##################################################
# Data, particle and scratch:
##################################################
fname = joinpath(@__DIR__,"msci_switzerland.csv")
df = CSV.read(fname, DataFrame)
y = diff(log.(Vector(df.msci)))
scratch = setupSvScratch(y)
Base.copy(s::typeof(scratch)) = (par=copy(s.par), ys=s.ys)

T = length(y)

##################################################
# Create data structures for AdaptiveCBPF:
##################################################
particle = ComponentVector(x = 0.0)

state = AdaptiveCBPFState(T, N_max, particle, scratch, svM!, svLogG, svLogM; set_param! = setSvModelParam!, state_defaults...)

theta0, par0 = initializeParameters(scratch)

function run_experiment(state, n_iter, n_rep, scratch; kwargs...)
    results = []
    t0 = time()
    for r = 1:n_rep
        print("Experiment $(r)/$(n_rep): ")
        start_time = Base.time()
        initialise_adaptive_csmc!(state; kwargs...)
        out = adaptive_pg(theta0, svLogPrior, state, n_iter; show_progress=false, save_paths=true, theta_steps = 16)
        elapsed_time = Base.time() - start_time
        stats = sv_stats(out, scratch)
        push!(results, (elapsed_time = elapsed_time,
                        accepted = copy(state.internal.stats.accepted),
                        N_end = copy(state.internal.Ns), 
                        stats = stats))
        println("finished $((time()-t0)/3600) hours from start")
    end
    results
end


