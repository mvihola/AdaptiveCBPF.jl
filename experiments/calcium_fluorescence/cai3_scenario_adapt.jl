include("cai3_scenario.jl")

timing = timing!(state, N_values, n_timing; verbose=true)
res = run_experiment(state, n_iter, n_rep, scr)
JLD2.jldsave(joinpath(@__DIR__, "cai3_adapt.jld2"); 
    res = res, 
    timing = timing,
    cost = state.internal.adapt.costs[1])
