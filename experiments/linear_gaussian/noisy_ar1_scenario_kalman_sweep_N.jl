include("noisy_ar1_scenario.jl")
include("../common/defaults.jl")
# Set N to desired range before running

state_kalman = AdaptiveCBPFState(T, N_max, x0, scratch, M_kalman!, logG_kalman, logM_kalman; state_defaults...)
res_kalman = run_experiment(state_kalman, n_iter, N, scratch)
JLD2.jldsave(joinpath(@__DIR__, "kalman_sweep_N$(N[1])_$(N[end]).jld2"); 
    res = res_kalman)
