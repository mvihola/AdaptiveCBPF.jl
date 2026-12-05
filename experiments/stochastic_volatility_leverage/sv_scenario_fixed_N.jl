include("sv_scenario.jl")

# Set N before including this script

println("Adaptive particle Gibbs:")
res = run_experiment(state, n_iter, n_rep, scratch; 
                     N_init = N, adapt = false)

JLD2.jldsave(joinpath(@__DIR__, "sv_fixed_N$(N).jld2"); 
    res = res)