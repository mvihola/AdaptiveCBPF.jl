include("sv_scenario.jl")

println("Timing:")
timing = timing!(state, N_values, n_timing; time_uniform = true, verbose = true)

println("Adaptive particle Gibbs:")
res = run_experiment(state, n_iter, n_rep, scratch)

JLD2.jldsave(joinpath(@__DIR__, "sv_adapt.jld2"); 
    res = res, 
    timing = timing,
    cost = state.internal.adapt.costs[1])