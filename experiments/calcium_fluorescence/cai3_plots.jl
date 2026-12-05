using CairoMakie, JLD2, Statistics

include("cai3_scenario.jl")
include("../common/plot_tools.jl")

out_adapt = load(joinpath(@__DIR__, "cai3_adapt.jld2"))
sampling_frequency = 100
out_N27 = load(joinpath(@__DIR__, "cai3_fixed_N27.jld2"))

function smoothing_plot!(axis, scratch, out; rep=1, markersize=1)
    y = scratch.y
    T = length(y)

    C_est = aggregate_stats(out, r->r.stats.C_est)

    xvalues = (1:T)/sampling_frequency

    Makie.scatter!(axis, xvalues, scratch.y, label=L"F_t", markersize=markersize)

    Makie.lines!(axis, xvalues, C_est, color=:black, alpha=0.5, label=L"C_t\ \mathrm{posterior\ mean}")
end

cms = (16.6, 6)
f = default_figure(cms)

ax = Makie.Axis(f[1:2,1], ylabel=L"F_t\,&\,C_t", xautolimitmargin = (0.01, 0.01))
hidexdecorations!(ax; grid=false)
ax2 = Makie.Axis(f[3,1], ylabel=L"J_t", xlabel=L"t", xautolimitmargin = (0.01, 0.01))

smoothing_plot!(ax, scr, out_adapt)

axislegend(ax; position=:ct, orientation=:horizontal, framevisible = false, padding=(36,0,0,0), patchsize = (20, 6))

res_plot!(ax2, out_adapt, r -> aggregate_window(sum, r.stats.N_est, 25),  sampling_frequency = sampling_frequency, show=:summary2d, band=false)

save(joinpath(@__DIR__, "calcium_scenario_est.pdf"), f; pt_per_unit=1)

resize!(f.scene, cm_to_pt.((12,4.5)))
transparent_background!(f)

save(joinpath(@__DIR__, "calcium_scenario_est_transparent.pdf"), f; pt_per_unit=1)


f2 = default_figure((16.6, 7))
axJ = Makie.Axis(f2[2,1], yscale= log10, ylabel=L"\mathrm{IRE}(C_t)", xlabel=L"t")
axN = Makie.Axis(f2[1,1], yscale=log2, ylabel=L"N_t")
hidexdecorations!(axN; grid=false)

res_plot!(axN, out_adapt, r -> r.N_end)

C_var = aggregate_stats(out_adapt, r-> r.stats.C_var)
res_plot!(axJ, out_adapt, r -> r.stats.C_asvar*r.elapsed_time ./ C_var, sampling_frequency = 100, show=:summary, summary=mean)

N_adapt = aggregate_stats(out_adapt, r-> r.N_end, mean)
_, max_ind = findmax(N_adapt)

max10_ind = partialsortperm(N_adapt, 1:10; rev=true)

default_blue = Makie.wong_colors()[1]

res_plot!(axJ, out_N27, r -> r.stats.C_asvar*r.elapsed_time ./ C_var, sampling_frequency = 100, show=:summary, summary=mean, color=default_blue)

all_ires(out) = stack([r.stats.C_asvar*r.elapsed_time ./ C_var for r in out["res"]])
adapt_ires = all_ires(out_adapt)
fixed_ires = all_ires(out_N27)

save(joinpath(@__DIR__, "calcium_scenario_N_ire_J.pdf"), f2; pt_per_unit=1)


elapsed_times(out_adapt, "Adaptive")
elapsed_times(out_N27, "Fixed")

f_sel = default_figure((16.6, 7))
axSel1 = Makie.Axis(f_sel[1,1], yscale = log10, ylabel=L"\mathrm{IACT}(C_t)")
axSel2 = Makie.Axis(f_sel[1,2], yscale = log10, xlabel=L"t")
axSel3 = Makie.Axis(f_sel[1,3:4], yscale = log10, xautolimitmargin=(0.025,0.025), xticks = Makie.LinearTicks(10))
hideydecorations!(axSel2, grid=false)
hideydecorations!(axSel3, grid=false)

hidexdecorations!(axSel1, grid=false)
hidexdecorations!(axSel2, grid=false)
hidexdecorations!(axSel3, grid=false)

axSelN1 = Makie.Axis(f_sel[2,1], yscale = log2, ylabel=L"N_t")
axSelN2 = Makie.Axis(f_sel[2,2], yscale = log2, xlabel=L"t")
axSelN3 = Makie.Axis(f_sel[2,3:4], yscale = log2, xautolimitmargin=(0.025,0.025), xticks = Makie.LinearTicks(10))
hideydecorations!(axSelN2, grid=false)
hideydecorations!(axSelN3, grid=false)

ind = 6700:6900
ind2 = 7850:8050
ind3 = 15500:15900

fs = sampling_frequency
c_ire(r) = r.stats.C_asvar*r.elapsed_time ./ C_var

res_plot!(axSel1, out_adapt, c_ire, sampling_frequency = fs, ind=ind, band=true)
res_plot!(axSel1, out_N27, c_ire, sampling_frequency = fs,  ind=ind, color=default_blue, band=true, alpha=0.5)

res_plot!(axSelN1, out_adapt, r -> r.N_end, sampling_frequency = fs, ind=ind, band=true)
Makie.hlines!(axSelN1, 27, color=default_blue, linewidth=0.5)

res_plot!(axSel2, out_adapt, c_ire, sampling_frequency = fs, ind=ind2, band=true)
res_plot!(axSel2, out_N27, c_ire, sampling_frequency = fs,  ind=ind2, color=default_blue, band=true, alpha=0.5)

res_plot!(axSelN2, out_adapt, r -> r.N_end, sampling_frequency = fs, ind=ind2, band=true)
Makie.hlines!(axSelN2, 27, color=default_blue, linewidth=0.5)


res_plot!(axSel3, out_adapt, c_ire, sampling_frequency = fs,  ind=ind3, band=true, label=L"\mathrm{Fixed}")
res_plot!(axSel3, out_N27, c_ire, sampling_frequency = fs, ind=ind3, color=default_blue, band=true, alpha=0.5, label=L"\mathrm{Adaptive}")

res_plot!(axSelN3, out_adapt, r -> r.N_end, sampling_frequency = fs, ind=ind3, label=L"\mathrm{Adaptive}", band=true)
Makie.hlines!(axSelN3, 27, color=default_blue, label=L"\mathrm{Fixed}", linewidth=0.5)

axislegend(axSel3; position=:rt, framevisible = false, orientation = :vertical, padding=(0,0,0,0), patchsize = (20, 6))

ylims!(axSel3, (10^(3.6), 10^6.2))

linkyaxes!(axSel1, axSel2, axSel3)
linkyaxes!(axSelN1, axSelN2, axSelN3)

colgap!(f_sel.layout, 10)

save(joinpath(@__DIR__, "calcium_scenario_selected_C_ire.pdf"), f_sel; pt_per_unit=1)

f_sel

resize!(f_sel.scene, cm_to_pt.((14,6)))
transparent_background!(f_sel)

save(joinpath(@__DIR__, "calcium_scenario_selected_C_ire_transparent.pdf"), f_sel; pt_per_unit=1)

