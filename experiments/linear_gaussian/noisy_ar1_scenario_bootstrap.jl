include("noisy_ar1_scenario.jl")
include("../common/defaults.jl")

state_bootstrap = AdaptiveCBPFState(T, N_max, x0, scratch, M!, logG, logM; state_defaults...)
timing_bootstrap = timing!(state_bootstrap, N_values, n_timing; verbose=true)
res_bootstrap = run_experiment(state_bootstrap, n_iter, n_rep, scratch)
JLD2.jldsave(joinpath(@__DIR__, "bootstrap_adapt.jld2"); 
    res = res_bootstrap, 
    timing = timing_bootstrap,
    cost = state_bootstrap.internal.adapt.costs[1])
