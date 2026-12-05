using CairoMakie, LaTeXStrings, Distributions

set_theme!(
    Scatter = (markersize = 6,)
)

function cm_to_pt(x)
    x/2.54*72
end

function default_figure(cms)
    Figure(
        size=cm_to_pt.(cms), 
        fontsize=7, 
        figure_padding = (1,3,3,1),
    )
end
linewidth = 0.5
function set_default_axis(a; axiswidth=linewidth)
    a.spinewidth = axiswidth
    a.xtickwidth = axiswidth
    a.ytickwidth = axiswidth
    a.xgridwidth = axiswidth
    a.ygridwidth = axiswidth
end

function band_lines!(ax, x, lower, upper; color=:black, alpha=1.0, linewidth=1, label=nothing)
    xs = vcat(x, reverse(x))
    ys = vcat(upper, reverse(lower))
    Makie.poly!(
    ax,
    Point2f.(xs, ys),
    color = (color, alpha),
    strokecolor = (color, alpha),
    strokewidth = linewidth,
    label=label
    )
end

function res_plot!(axis, out, getvalue; show=:summary2d, color=:black, 
    band=false, alpha=1.0, summary = x -> collect(extrema(x)), 
    showmax=false, label=nothing, sampling_frequency = 1, 
    ind=nothing, markersize=3, linewidth=0.5,
    xvalues = nothing)

    Ns = stack([getvalue(r) for r in out["res"]])
    T = size(Ns, 1)
    if isnothing(ind)
        ind = 1:T
    end
    if isnothing(xvalues)
        xvalues = ind/sampling_frequency
    end
    if show == :summary2d
        Ns_rng = mapslices(summary, Ns, dims=2)
        if band
            band_lines!(axis, xvalues, Ns_rng[ind,1], Ns_rng[ind,2]; color=color, alpha=alpha, label=label, linewidth=linewidth)
        else
            Makie.lines!(axis, xvalues, Ns_rng[ind,1], color=color, alpha=alpha, label=label, linewidth=linewidth)
            Makie.lines!(axis, xvalues, Ns_rng[ind,2], color=color, alpha=alpha, linewidth=linewidth)
        end
        if showmax
            _, i_max = findmax(Ns_rng[ind,2])
            println("Maximum: ($(Ns_rng[i_max,:]), $(i_max))")
        end
    elseif show == :summary
        Ns_sum = mapslices(summary, Ns, dims=2)
        Makie.lines!(axis, xvalues, Ns_sum[ind], color=color, alpha=alpha, label=label, linewidth=linewidth)
        if showmax
            println("Maximum: $(findmax(Ns_sum))")
        end
    else
        for Ns_ in eachcol(Ns)
            Makie.scatter!(axis, xvalues, Ns_[ind], color=color, alpha=alpha, markersize=markersize)
        end
    end
    println("Mean: $(mean(Ns)) (sd: $(std(Ns)))")
end

function aggregate_window(fun, x, n)
    n_x = length(x)
    y = similar(x)
    for i = 1:n_x
        i_start = max(1, i-n)
        i_end = min(n_x, n+i)
        y[i] = fun(x[i_start:i_end])
    end
    y
end

function aggregate_stats(out, getvalue, summary=mean)
    vals = stack([getvalue(r) for r in out["res"]])
    mapslices(summary, vals, dims=2)[:]
end

q90(x) = collect(quantile(x, (0.05, 0.95)))

function moving_average_plot!(ax, xs, data, n; confidence=nothing, linewidth=linewidth)
    m = aggregate_window(mean, data, n)
    Makie.lines!(ax, xs, m, label="Moving average", linewidth=linewidth)
    if !isnothing(confidence)
        sd = aggregate_window(x->sqrt(var(x)/length(x)), data, n)
        b = quantile(Normal(), 1 - (1 - confidence)/2)
        Makie.band!(ax, xs, m - b*sd, m + b*sd)
    end
end

function elapsed_times(out, title)
    et = stack(r.elapsed_time for r in out["res"])
    println("$(title): elapsed times $(mean(et)) (sd $(std(et)))")
end

DatesToNumeric(t) = datetime2rata.(DateTime.(t))

function dateticks(dates; max_ticks=6, fmt="yyyy-mm", from=1)
    dmin = first(dates)
    dmax = last(dates)

    nmonths = month(dmax) - month(dmin) +
              12 * (year(dmax) - year(dmin))

    step = max(1, ceil(Int, nmonths / (max_ticks - 1)))

    ticks = collect(
        Date(year(dmin), month(dmin), 1):Month(step):
        Date(year(dmax), month(dmax), 1)
    )

    x = DatesToNumeric(ticks)

    return x[from:end], Dates.format.(ticks[from:end], fmt)
end

function transparent_background!(fig::Figure)
    transparent = RGBAf(0, 0, 0, 0)

    fig.scene.backgroundcolor[] = transparent

    for block in fig.content
        if block isa Union{Makie.Axis, Makie.Axis3, Makie.PolarAxis}
            block.backgroundcolor[] = transparent
        end
    end

    return fig
end