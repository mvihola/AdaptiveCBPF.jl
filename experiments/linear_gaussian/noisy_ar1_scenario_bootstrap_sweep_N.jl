include("noisy_ar1_scenario.jl")
# Set N to the desired range of values before running this script
include("../common/defaults.jl")

state_bootstrap = AdaptiveCBPFState(T, N_max, x0, scratch, M!, logG, logM; state_defaults...)
res_bootstrap = run_experiment(state_bootstrap, n_iter, N, scratch)
JLD2.jldsave(joinpath(@__DIR__, "bootstrap_sweep_N$(N[1])_$(N[end]).jld2"); 
    res = res_bootstrap)
