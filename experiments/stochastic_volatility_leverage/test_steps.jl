include("sv_scenario.jl")

include("../common/initial_sequence_estimator.jl")

println("Timing:")
timing = timing!(state, N_values, n_timing; time_uniform = true, verbose = true)

n_iter = 5000

steps = [4, 8, 16, 32];

outs = []
for (i, theta_steps) in enumerate(steps)
    initialise_adaptive_csmc!(state)
    out = adaptive_pg(theta0, svLogPrior, state, n_iter; show_progress=2, save_paths=false, theta_steps=theta_steps)
    push!(outs, out)
end


using CairoMakie

thm = mapslices(mean, hcat([o.Theta for o in outs]...), dims=2)


function add_out(axs, out)
    for i = 1:4
        th = out.Theta[i,:]
        Makie.lines!(axs[i], th, alpha=0.5)
        print(initial_sequence_estimator(th; mean=thm[i]), " ")
    end
    println()
end

f = Figure()
axs = []
for i = 1:4
    ax = Makie.Axis(f[i,1])
    i < 4 && hidexdecorations!(ax)
    push!(axs, ax)
end
for i=1:length(outs)
    add_out(axs, outs[i])
end
f