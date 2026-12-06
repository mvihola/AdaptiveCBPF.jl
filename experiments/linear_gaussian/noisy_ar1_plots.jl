using JLD2, Statistics

include("noisy_ar1_scenario.jl")
include("../common/plot_tools.jl")

N_bootstrap = 126
N_bootstrap_sweep = 76:375
N_bootstrap_sweep_all = first(N_bootstrap_sweep):last(N_bootstrap_sweep)

N_kalman = 40
N_kalman_sweep = 14:175
N_kalman_sweep_all = first(N_kalman_sweep):last(N_kalman_sweep)

bootstrap = load(joinpath(@__DIR__, "bootstrap_adapt.jld2"))
bootstrap_fixed = load(joinpath(@__DIR__, "bootstrap_fixed_N$(N_bootstrap).jld2"))
bootstrap_sweep = load(joinpath(@__DIR__, "bootstrap_sweep_N$(N_bootstrap_sweep[1])_$(N_bootstrap_sweep[end]).jld2"))

kalman = load(joinpath(@__DIR__, "kalman_adapt.jld2"))
kalman_fixed = load(joinpath(@__DIR__, "kalman_fixed_N$(N_kalman).jld2"))
kalman_sweep = load(joinpath(@__DIR__, "kalman_sweep_N$(N_kalman_sweep[1])_$(N_kalman_sweep[end]).jld2"))


######################################################################
# Timing & smoothing:
######################################################################
cms = (16.6, 4.5)
f = default_figure(cms)

ga = f[1, 4] = GridLayout()
gb = f[1, 1:3] = GridLayout()

axTiming = Makie.Axis(ga[1,1], ylabel=L"\mathrm{time }(s)", xlabel=L"N")
set_default_axis(axTiming)
function timing_plot!(axis, out, label=nothing)
    Makie.scatter!(axis, N_values, out["timing"], label=label, markersize=3)
    cost = out["cost"]
    Makie.ablines!(axis, cost.a-cost.b, cost.b, linewidth=linewidth) # Because model for N-1
end
timing_plot!(axTiming, bootstrap, L"\mathrm{Bootstrap}")
timing_plot!(axTiming, kalman, L"\mathrm{Optimal}")
axislegend(axTiming; position=:lt, framevisible = false, orientation = :vertical, padding=(0,0,0,0), patchsize = (20, 6))

axSmooth = Makie.Axis(gb[1,1], xlabel=L"t", ylabel=L"y_t\ \&\ x_t", xautolimitmargin = (0.01,0.01))
set_default_axis(axSmooth)

function smoothing_plot!(axis, scratch)
    y = scratch.y
    ks = kalman_smoother(scratch)
    T = length(y)
    μ = ks.smooth_mean
    δ = 0.67*sqrt.(ks.smooth_var)
    Δ = 1.96*sqrt.(ks.smooth_var)
    band_lines!(axis, 1:T, μ .- Δ, μ .+ Δ, color=:lightgray, linewidth=0.1, label=L"\pi(x_t)\  95\%")
    band_lines!(axis, 1:T, μ .- δ, μ .+ δ, color=:gray, linewidth=0.1, label=L"\pi(x_t)\ 50\%")
    Makie.scatter!(axis, 1:T, scratch.y, alpha=0.5, markersize=4, label=L"y_t")
end
smoothing_plot!(axSmooth, scratch)

axislegend(axSmooth; position=:rt, framevisible = false, orientation = :vertical, padding=(0,0,0,0), patchsize = (20, 6))

save(joinpath(@__DIR__, "noisy_ar1_timing_scenario.pdf"), f; pt_per_unit=1)


f_scen_trans = default_figure((12, 4))
axSmooth_trans = Makie.Axis(f_scen_trans[1,1], xlabel=L"t", xautolimitmargin = (0.01,0.01))
set_default_axis(axSmooth_trans)

smoothing_plot!(axSmooth_trans, scratch)

axislegend(axSmooth_trans; position=:rt, framevisible = false, orientation = :vertical, padding=(0,0,0,0), patchsize = (20, 6))
f_scen_trans

transparent_background!(f_scen_trans)
save(joinpath(@__DIR__, "noisy_ar1_scenario_transparent.pdf"), f_scen_trans; pt_per_unit=1)



######################################################################
# Results: Ns & IRE
######################################################################
cms = (16.6, 7)
f2 = default_figure(cms)

ga2 = f2[2, 1] = GridLayout()
gb2 = f2[2, 2] = GridLayout()
gc2 = f2[1, 1] = GridLayout()
gd2 = f2[1, 2] = GridLayout()

axNs_boot = Makie.Axis(ga2[1,1], ylabel=L"N_t", yscale = log2, xautolimitmargin = (0.01,0.01), xlabel=L"t")
axNs_kalman = Makie.Axis(gb2[1,1], yscale = log2, xautolimitmargin = (0.01,0.01), xlabel=L"t")

println("Ns, Bootstrap:")
res_plot!(axNs_boot, bootstrap, r -> r.N_end, label=L"\mathrm{Adaptive}", band=true)
Makie.hlines!(axNs_boot, N_bootstrap, label=L"\mathrm{Fixed}", linewidth=linewidth)

println("Ns, Optimal:")
res_plot!(axNs_kalman, kalman, r -> r.N_end, band=true)
Makie.hlines!(axNs_kalman, N_kalman, linewidth=linewidth)

axIact_boot = Makie.Axis(gc2[1,1], xlabel=L"t", title=L"\mathrm{Bootstrap}", ylabel=L"\mathrm{IRE}", xautolimitmargin = (0.01,0.01), 
                       yscale = log10)
axIact_kalman = Makie.Axis(gd2[1,1], xlabel=L"t", title=L"\mathrm{Optimal}", yscale = log10, xautolimitmargin = (0.01,0.01))
ire(r) = r.stats.iact*r.elapsed_time
hidexdecorations!(axIact_boot; grid=false)
hidexdecorations!(axIact_kalman; grid=false)

default_blue = Makie.wong_colors()[1]
println("IREs, Bootstrap:")
res_plot!(axIact_boot, bootstrap, ire; summary=q90, band=true, showmax=true, label=L"\mathrm{Adaptive}")
res_plot!(axIact_boot, bootstrap_fixed, ire; color=default_blue, alpha=0.5, summary=q90, band=true, showmax=true, label=L"\mathrm{Fixed}")
axislegend(axIact_boot; position=:lt, framevisible = false, orientation = :vertical, padding=(0,0,0,0), patchsize = (20, 6))

println("IREs, Optimal:")
res_plot!(axIact_kalman, kalman, ire, summary=q90, band=true, showmax=true)
res_plot!(axIact_kalman, kalman_fixed, ire; color=default_blue, alpha=0.5, summary=q90, band=true, showmax=true)
save(joinpath(@__DIR__, "noisy_ar1_Ns_ires.pdf"), f2; pt_per_unit=1)

transparent_background!(f2)
resize!(f2.scene, cm_to_pt.((12, 5.25)))

save(joinpath(@__DIR__, "noisy_ar1_Ns_ires_transparent.pdf"), f2; pt_per_unit=1)

######################################################################
# Results: Normalised error MSE
######################################################################

cms = (16.6, 6)
f3 = default_figure(cms)

ga3 = f3[1, 1] = GridLayout()
gb3 = f3[2, 1] = GridLayout()
gc3 = f3[1, 2] = GridLayout()
gd3 = f3[2, 2] = GridLayout()
axErr_boot = Makie.Axis(ga3[1,1], title=L"\mathrm{Adaptive}", ylabel=L"\mathrm{MSE,\ Bootstrap}", yscale=log10, xautolimitmargin = (0.01,0.01))
hidexdecorations!(axErr_boot; grid=false)
axErr_boot_fixed = Makie.Axis(gc3[1,1], title=L"\mathrm{Constant\ }N_t", yscale=log10, xautolimitmargin = (0.01,0.01))
hidexdecorations!(axErr_boot; grid=false)
hidexdecorations!(axErr_boot_fixed; grid=false)
hideydecorations!(axErr_boot_fixed; grid=false)
axErr_kalman = Makie.Axis(gb3[1,1], xlabel=L"t", ylabel=L"\mathrm{MSE,\ Optimal}", yscale=log10, xautolimitmargin = (0.01,0.01))
axErr_kalman_fixed = Makie.Axis(gd3[1,1], xlabel=L"t", yscale=log10, xautolimitmargin = (0.01,0.01))
hideydecorations!(axErr_kalman_fixed; grid=false)
linkyaxes!(axErr_boot, axErr_boot_fixed)
linkyaxes!(axErr_kalman, axErr_kalman_fixed)

println("MSE, Bootstrap:")
res_plot!(axErr_boot, bootstrap, r -> r.stats.normalised_error[:].^2; summary=mean, show=:summary, showmax=true)
res_plot!(axErr_boot_fixed, bootstrap_fixed, r -> r.stats.normalised_error[:].^2; summary=mean, show=:summary, showmax=true)
println("MSE, Optimal:")
res_plot!(axErr_kalman, kalman, r -> r.stats.normalised_error[:].^2; summary=mean, show=:summary, showmax=true)
res_plot!(axErr_kalman_fixed, kalman_fixed, r -> r.stats.normalised_error[:].^2; summary=mean, show=:summary, showmax=true)
f3
save(joinpath(@__DIR__, "noisy_ar1_normalised_mse.pdf"), f3; pt_per_unit=1)

println("Elapsed times:")
elapsed_times(bootstrap, "Bootstrap, adapt")
elapsed_times(bootstrap_fixed, "Bootstrap, N=$(N_bootstrap)")
elapsed_times(kalman, "Optimal, adapt")
elapsed_times(kalman_fixed, "Optimal, N=$(N_kalman)")




all_ires(out) = stack([ire(r) for r in out["res"]])

ire_bootstrap_sweep = all_ires(bootstrap_sweep)
ire_bootstrap_sweep_all = ire_bootstrap_sweep


ire_kalman_sweep = all_ires(kalman_sweep)
ire_kalman_sweep_all = ire_kalman_sweep

cms = (16.6, 4)
f4 = default_figure(cms)
markersize=2
n_ma = 7 # window of 15

ax_boot_mean = Makie.Axis(f4[1,1], title=L"\mathrm{Bootstrap,\ average\ }t", ylabel=L"\mathrm{IRE}", xlabel="N")
ax_boot_95 = Makie.Axis(f4[1,2], title=L"\mathrm{Bootstrap,\ }t=95", xlabel="N")
ax_kalman_mean = Makie.Axis(f4[1,3], title=L"\mathrm{Optimal,\ average\ }t", xlabel="N")
ax_kalman_8 = Makie.Axis(f4[1,4], title=L"\mathrm{Optimal,\ }t=8", xlabel="N")

Makie.vlines!(ax_boot_mean, N_bootstrap, color=:gray)
Makie.vlines!(ax_boot_95, N_bootstrap, color=:gray)

time_average(all_ires) = mapslices(mean, all_ires, dims=1)[:]
Makie.scatter!(ax_boot_mean, N_bootstrap_sweep_all, time_average(ire_bootstrap_sweep_all), label=L"\mathrm{Fixed\ }N", markersize=markersize)
moving_average_plot!(ax_boot_mean, N_bootstrap_sweep_all, time_average(ire_bootstrap_sweep_all), n_ma)

Makie.hlines!(ax_boot_mean, mean(aggregate_stats(bootstrap, ire)), color=:black, label=L"\mathrm{Adaptive}")

Makie.scatter!(ax_kalman_mean, N_kalman_sweep_all, time_average(ire_kalman_sweep_all), color=default_blue, markersize=markersize)
moving_average_plot!(ax_kalman_mean, N_kalman_sweep_all, time_average(ire_kalman_sweep_all), n_ma)

Makie.hlines!(ax_kalman_mean, mean(aggregate_stats(kalman, ire)), color=:black, label=L"\mathrm{Adaptive}")
Makie.ylims!(ax_kalman_mean, extrema(mapslices(mean, ire_kalman_sweep, dims=1)[16:end]))

Makie.vlines!(ax_kalman_mean, N_kalman, color=:gray)
Makie.vlines!(ax_kalman_8, N_kalman, color=:gray)

Makie.scatter!(ax_boot_95, N_bootstrap_sweep_all, ire_bootstrap_sweep_all[95,:], label=L"\mathrm{Fixed\ }N", markersize=markersize)
moving_average_plot!(ax_boot_95, N_bootstrap_sweep_all, ire_bootstrap_sweep_all[95,:], n_ma)
Makie.hlines!(ax_boot_95, aggregate_stats(bootstrap, ire)[95], color=:black)

Makie.scatter!(ax_kalman_8, N_kalman_sweep_all, ire_kalman_sweep_all[8,:], label=L"\mathrm{Fixed\ }N", markersize=markersize)
moving_average_plot!(ax_kalman_8, N_kalman_sweep_all, ire_kalman_sweep_all[8,:], n_ma)
Makie.hlines!(ax_kalman_8, aggregate_stats(kalman, ire)[8], color=:black)
Makie.ylims!(ax_kalman_8, extrema(vcat(ire_kalman_sweep[8,1:end], aggregate_stats(kalman, ire)[8]-7))...)

save(joinpath(@__DIR__, "noisy_ar1_adaptive_vs_N_sweep_ire.pdf"), f4; pt_per_unit=1)

resize!(f4.scene, cm_to_pt.((12,3)))
transparent_background!(f4)

save(joinpath(@__DIR__, "noisy_ar1_adaptive_vs_N_sweep_ire_transparent.pdf"), f4; pt_per_unit=1)
