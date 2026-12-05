include("noisy_ar1_scenario.jl")
include("../common/defaults.jl")

state_kalman = AdaptiveCBPFState(T, N_max, x0, scratch, M_kalman!, logG_kalman, logM_kalman; state_defaults...)
res_kalman = run_experiment(state_kalman, n_iter, n_rep, scratch; N_init=N, adapt=false)
JLD2.jldsave(joinpath(@__DIR__, "kalman_fixed_N$(N).jld2"); 
    res = res_kalman)
