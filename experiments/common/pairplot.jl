using StatsBase

function pairplot!(
    gl::GridLayout,
    X;
    labels = ["x$i" for i in axes(X,2)],
    markersize = 1,
    color = (:black, 0.5), 
    bins = 5,
    hist2d = false,
    bins2d = 100
)

    p = size(X, 2)
    axes = Matrix{Makie.Axis}(undef, p, p)

    for i in 1:p, j in 1:p
        ax = Makie.Axis(gl[i, j])
        axes[i, j] = ax

        if i == j
            hist!(ax, X[:, i], bins=bins)
        elseif i > j
            if hist2d
                hist2d!(
                    ax,
                    X[:, j],
                    X[:, i];
                    bins = bins2d,
                    colormap = Reverse(:grays)
                )
            else
                scatter!(
                    ax,
                    X[:, j],
                    X[:, i];
                    markersize,
                    color,
                )
            end
        else
            r = cor(X[:, i], X[:, j])

    text!(
        ax,
        0.5,
        0.5;
        text = string(round(r, digits=2)),
        space = :relative,
        align = (:center, :center),
        fontsize = 10,
    )
        end

        # Only show outer tick labels
        if i < p
            hidexdecorations!(ax, grid = false)
        else
            ax.xticks = WilkinsonTicks(2)
            ax.xlabel = labels[j]
        end

        if j > 1
            hideydecorations!(ax, grid = false)
        else
            ax.ylabel = labels[i]
        end
    end

    rowgap!(gl, 2)
    colgap!(gl, 2)

    axes
end

function hist2d!(
    ax,
    x::AbstractVector,
    y::AbstractVector;
    bins = 20,
    colormap = :viridis,
    kwargs...
)
    h = fit(Histogram, (x, y), nbins = (bins, bins))

    hm = heatmap!(
        ax,
        h.edges[1],
        h.edges[2],
        h.weights;
        colormap,
        kwargs...
    )
    return hm
end