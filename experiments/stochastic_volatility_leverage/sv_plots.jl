using JLD2, Dates

include("sv_scenario.jl")
include("../common/plot_tools.jl")
include("../common/pairplot.jl")

N_fixed = 43
default_blue = Makie.wong_colors()[1]

out_adapt = load(joinpath(@__DIR__, "sv_adapt.jld2"))
out_fixed = load(joinpath(@__DIR__, "sv_fixed_N$(N_fixed).jld2"))

ra = out_adapt["res"][1]
rf = out_fixed["res"][1]

T = length(scratch.ys)


f_scen = default_figure((16.6, 7))

f_ts  = f_scen[1, 1] = GridLayout()
f_pairs = f_scen[1, 2] = GridLayout()

# Give left column more width
colsize!(f_scen.layout, 1, Relative(0.6))
colsize!(f_scen.layout, 2, Relative(0.4))

axData = Makie.Axis(f_ts[2,1], ylabel=L"\mathrm{MSCI}", xlabel=L"t", yscale=log10, xautolimitmargin = (0.016,0.016))
Makie.lines!(axData, df.date, log.(df.msci), linewidth=0.5)
axVol = Makie.Axis(f_ts[1,1], ylabel=L"\mathrm{Volatility}",  xautolimitmargin = (0.016,0.016))
hidexdecorations!(axVol, grid=false)

xv = Dates.value.(DateTime.(df.date))

band_lines!(axVol, xv[2:end], ra.stats.X_qs[:,1], ra.stats.X_qs[:,5], color=:lightgray)
band_lines!(axVol, xv[2:end], ra.stats.X_qs[:,2], ra.stats.X_qs[:,4], color=:gray)
Makie.lines!(axVol, xv[2:end], ra.stats.X_qs[:,3], color=:black, linewidth=0.5)

par = copy(scratch.par)
theta = similar(theta0)
function parFromTheta(theta_)
    theta .= theta_
    parFromTheta!(par, theta)
    [par.mu, par.phi, par.rho, par.sigma]
end

Pars = mapslices(parFromTheta, ra.stats.Theta, dims=1)
pairplot!(GridLayout(f_pairs[1,1]), Pars'; labels=[L"\mu",L"\phi",L"\rho",L"\sigma"], hist2d=true, bins=40, bins2d=40)

rowgap!(f_ts, 5)

save(joinpath(@__DIR__, "sv_scenario_data_inference.pdf"), f_scen; pt_per_unit=1)

f_scen


X_var = aggregate_stats(out_adapt, r -> r.stats.X_var[:])

X_ire(r) = r.stats.X_asvar[:]*r.elapsed_time ./ (X_var * n_iter)


f_IRE = default_figure((16.6, 7))

ind1 = 1:523 # end of 1996
xvalues = DatesToNumeric(df.date[ind1])

axIRE = Makie.Axis(f_IRE[1,1], ylabel=L"\mathrm{IRE}(X_t)", xautolimitmargin = (0.01, 0.01), yscale=log10)
res_plot!(axIRE, out_adapt, X_ire, band=true, ind=ind1, xvalues=xvalues, label=L"\mathrm{Adaptive}")
hidexdecorations!(axIRE, grid=false)

res_plot!(axIRE, out_fixed, X_ire, band=true, color=default_blue, alpha=0.5, ind=ind1, xvalues=xvalues, label=L"\mathrm{Fixed}")

axislegend(axIRE; position=:rt, framevisible = false, orientation = :vertical, padding=(0,0,0,0), patchsize = (20, 6))


axN = Makie.Axis(f_IRE[2,1], ylabel=L"N_t", xlabel=L"t", xautolimitmargin = (0, 0), yscale=log2)
res_plot!(axN, out_adapt, r -> r.N_end, band=true, ind=ind1,xvalues=xvalues)
Makie.hlines!(axN, N_fixed, color=default_blue, linewidth=0.5)

axN.xticks = dateticks(df.date[ind1]; max_ticks=12, from=2)
f_IRE

save(joinpath(@__DIR__, "sv_scenario_X_ire.pdf"), f_IRE; pt_per_unit=1)


Thetas = [r.stats.Theta for r in out_adapt["res"]]
AllThetas = hcat(Thetas...)
Thetas_ = [r.stats.Theta for r in out_fixed["res"]]
AllThetas_ = hcat(Thetas_...)

theta_mean = mapslices(mean, AllThetas, dims=2)
theta_var = mapslices(var, hcat(AllThetas, AllThetas_), dims=2)

standardise_theta(theta) = (theta .- theta_mean[:])./theta_var[:]

Thetas0 = [standardise_theta(theta) for theta in Thetas]
Thetas0_ = [standardise_theta(theta) for theta in Thetas_]

ThetaIACT = [mapslices(x -> initial_sequence_estimator(x; mean=0.0), theta, dims=2) for theta in Thetas]
ThetaIACT_ = [mapslices(x -> initial_sequence_estimator(x; mean=0.0), theta, dims=2) for theta in Thetas_]

nsim = length(out_adapt["res"])
theta_ires = zeros(length(theta0), nsim)
theta_ires_ = similar(theta_ires)
for i = 1:nsim
    theta_ires[:,i] .= ThetaIACT[i] * out_adapt["res"][i].elapsed_time / n_iter
    theta_ires_[:,i] .= ThetaIACT_[i] * out_fixed["res"][i].elapsed_time / n_iter
end

mapslices(extrema, theta_ires, dims=2)
mapslices(extrema, theta_ires_, dims=2)

# Format LaTeX table contents:
fmt(x) = round(x, digits=1)
println("Mean & sd of θ IREs:")
mean_ire = mapslices(mean, theta_ires, dims=2)
sd_ire = mapslices(std, theta_ires, dims=2)
print("        ")
[print(" & $(k)") for k in string.(keys(theta0))]
print("Adaptive")
println(" \\\\")
[print(" & $(fmt(m)) ($(fmt(s)))") for (m, s) in zip(mean_ire, sd_ire)]
println(" \\\\")
mean_ire = mapslices(mean, theta_ires_, dims=2)
sd_ire = mapslices(std, theta_ires_, dims=2)
print("Fixed   ")
[print(" & $(fmt(m)) ($(fmt(s)))") for (m, s) in zip(mean_ire, sd_ire)]
println(" \\\\")
