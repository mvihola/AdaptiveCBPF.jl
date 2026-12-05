include("cai3_scenario.jl")

# Set variable N before including this

res = run_experiment(state, n_iter, n_rep, scr; 
                     N_init = N, adapt = false)
JLD2.jldsave(joinpath(@__DIR__, "cai3_fixed_N$(N).jld2"); res = res)
