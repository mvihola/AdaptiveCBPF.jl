include("noisy_ar1_scenario.jl")
include("../common/defaults.jl")

state_kalman = AdaptiveCBPFState(T, N_max, x0, scratch, M_kalman!, logG_kalman, logM_kalman;  state_defaults...)
timing_kalman = timing!(state_kalman, N_values, n_timing; verbose=true)
res_kalman = run_experiment(state_kalman, n_iter, n_rep, scratch)
JLD2.jldsave(joinpath(@__DIR__, "kalman_adapt.jld2"); 
    res = res_kalman, 
    timing = timing_kalman,
    cost = state_kalman.internal.adapt.costs[1])
