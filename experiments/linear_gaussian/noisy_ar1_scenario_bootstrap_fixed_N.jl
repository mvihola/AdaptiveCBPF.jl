include("noisy_ar1_scenario.jl")
include("../common/defaults.jl")
# Set N to the desired value before running this script

state_bootstrap = AdaptiveCBPFState(T, N_max, x0, scratch, M!, logG, logM; state_defaults...)
res_bootstrap = run_experiment(state_bootstrap, n_iter, n_rep, scratch; N_init=N, adapt=false)
JLD2.jldsave(joinpath(@__DIR__, "bootstrap_fixed_N$(N).jld2"); 
    res = res_bootstrap)
