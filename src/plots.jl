import CairoMakie

# step coordinates of a histogram: the weight of each bin is repeated at both edges,
# and the line starts and ends at `floor_value`, so that the first and the last bin
# are closed. Each step moves by `shift` into its lower bin (or out of it, if negative)
function _steps(h::Histogram{<:Real,1}, floor_value, shift = 0)
    y = [floor_value; max.(Float64.(h.weights), floor_value); floor_value]
    x = repeat(h.edges[1] .- shift .* sign.(diff(y)); inner = 2)
    return x, [floor_value; repeat(y[2:(end-1)]; inner = 2); floor_value]
end

# the lowest value that is drawn: a logarithmic axis cannot show 0
_floor_value(ax) = ax.yscale[] === log10 ? 1e-9 : 0.0

"""
    plot_hist!(ax, h; filled = false, band = nothing, bandcolor = nothing, kwargs...)

Draw the `Histogram` `h` as a step histogram on the CairoMakie axis `ax`: a line (with
`linewidth = 2` unless set), or a filled area with `filled = true`. The other keyword
arguments, for example `color`, `linewidth` or `label`, go to the CairoMakie function
that draws it (`lines!` or `band!`). Empty bins are drawn at 0, or at a very small value
on a logarithmic axis. Returns the plot object.

With bins of equal width the counts per bin are drawn. With bins of different widths,
for example from [`uniform_binning_with_peaks`](@ref) or a blinded region, each bin is
divided by its width, so the plot shows counts per unit of the x axis (counts per keV
for a spectrum in keV).

With `band = (low, high)`, two `Histogram`s with the bins of `h` (for example one entry
of [`get_posterior_bands`](@ref)), the region between them is filled. Its color is the
color of the line with an opacity of 0.2, or `bandcolor`.
"""
function plot_hist!(
    ax,
    h::Histogram{<:Real,1};
    filled::Bool = false,
    band = nothing,
    bandcolor = nothing,
    kwargs...,
)
    widths = diff(h.edges[1])
    equal_widths = all(w -> w ≈ first(widths), widths)
    per_width(hist) = equal_widths ? hist : Histogram(hist.edges, hist.weights ./ widths)

    floor_value = _floor_value(ax)
    x, y = _steps(per_width(h), floor_value)
    plot = if filled
        CairoMakie.band!(ax, x, fill(floor_value, length(y)), y; kwargs...)
    else
        attributes = merge((linewidth = 2,), NamedTuple(kwargs))
        CairoMakie.lines!(ax, x, y; attributes...)
    end

    if !isnothing(band)
        low, high = band
        low.edges == h.edges == high.edges ||
            throw(ArgumentError("the band and the histogram differ in binning"))
        color = isnothing(bandcolor) ? (plot.color[], 0.2) : bandcolor
        # the line sticks out of the bin edges by half its width: the steps of the band
        # move by as much outwards (on a linear x axis), and at most by half a bin
        polygon = CairoMakie.lift(ax.finallimits, ax.scene.viewport) do limits, viewport
            x_per_pixel = limits.widths[1] / viewport.widths[1]
            shift =
                filled ? 0.0 : min(plot.linewidth[] / 2 * x_per_pixel, minimum(widths) / 2)
            lower = CairoMakie.Point2.(_steps(per_width(low), floor_value, -shift)...)
            upper = CairoMakie.Point2.(_steps(per_width(high), floor_value, shift)...)
            return [lower; reverse(upper)]
        end
        CairoMakie.poly!(ax, polygon; color)
    end
    return plot
end

"""
    mark_blinded!(ax, h; kwargs...)

Mark the empty bins of the `Histogram` `h` on the CairoMakie axis `ax` with a vertical
band. These are the bins that are not fitted, for example the blinded region in the
histograms of [`get_best_fit_histograms`](@ref). The keyword arguments, for example
`color`, go to `CairoMakie.vspan!`, and the default is a grey band.
"""
function mark_blinded!(ax, h::Histogram{<:Real,1}; kwargs...)
    attributes = merge((color = (:grey, 0.5),), NamedTuple(kwargs))
    edges = h.edges[1]
    for i in findall(==(0), h.weights)
        CairoMakie.vspan!(ax, edges[i], edges[i+1]; attributes...)
    end
    return nothing
end

"""
    plot_residuals!(ax, prediction, data; bands = true, kwargs...)

Draw the residuals of the `data` with respect to the `prediction` (both `Histogram`s
with the same bins) as points on the CairoMakie axis `ax`, in units of standard
deviations, see [`normalised_poisson_residual`](@ref). Bins where the prediction is
empty are not fitted and are left out. With `bands = true` the bands of 1, 2 and 3
standard deviations are drawn behind the points. The keyword arguments, for example
`color` or `markersize`, go to `CairoMakie.scatter!`. Returns the plot object.
"""
function plot_residuals!(
    ax,
    prediction::Histogram{<:Real,1},
    data::Histogram{<:Real,1};
    bands::Bool = true,
    kwargs...,
)
    prediction.edges == data.edges ||
        throw(ArgumentError("prediction and data differ in binning"))

    if bands
        CairoMakie.hspan!(ax, -3, 3; color = (:lightcyan, 0.6), label = "3σ")
        CairoMakie.hspan!(ax, -2, 2; color = (:lightskyblue, 0.3), label = "2σ")
        CairoMakie.hspan!(ax, -1, 1; color = (:dodgerblue2, 0.5), label = "1σ")
    end

    fitted = findall(!=(0), prediction.weights)
    edges = prediction.edges[1]
    centers = (edges[1:(end-1)] .+ edges[2:end]) ./ 2
    attributes =
        merge((color = :black, marker = :circle, markersize = 10), NamedTuple(kwargs))
    return CairoMakie.scatter!(
        ax,
        centers[fitted],
        normalised_poisson_residual(prediction.weights[fitted], data.weights[fitted]);
        attributes...,
    )
end

"""
    plot_posterior!(ax, samples, name; level = 0.68, nbins = 50, best = nothing,
                    truth = nothing, kwargs...)
    plot_posterior!(ax, values; weights = nothing, level = 0.68, nbins = 50, best = nothing,
                    truth = nothing, kwargs...)

Draw the marginal posterior distribution of the parameter `name` on the CairoMakie axis
`ax`, as a step histogram normalised to an integral of 1. `samples` are the samples of the
posterior, for example from `bat_sample`: the parameters of each sample are in
`samples.v` and its weight in `samples.weight`. The histogram has `nbins` bins between the
smallest and the largest value.

With `values` in place of `samples` and `name`, the distribution is that of the values of
any quantity for each sample, with their `weights` (all equal by default), for example
from [`background_index`](@ref). Values with units are drawn in the unit of the first, and
`best` and `truth` are then in the same unit.

The bins inside the smallest interval that contains the fraction `level` of the
distribution are filled. This is the same interval as the one saved by
[`write_parameter_values`](@ref) when it comes from `BAT.smallest_credible_intervals`.
The filled region has the color of the histogram with some transparency, or `bandcolor`,
for example `bandcolor = :lightblue`. With `best` (for example `mode(samples)[name]`) a
dashed vertical line marks the best fit, and with `truth` a red line marks the true
value. The lower limit of the y axis is 0. The other keywords, for example `color` or
`label`, go to [`plot_hist!`](@ref).

The plots have labels, so a legend can be added with `CairoMakie.axislegend(ax)`, or in
another place with `CairoMakie.Legend(fig[2, 4], ax)`. To compare the posteriors of a
quantity for several sources, one row each, see [`plot_posteriors!`](@ref).

Returns the interval as `low .. high`.
"""
function plot_posterior!(ax, samples, name::Symbol; kwargs...)
    haskey(first(samples.v), name) || throw(ArgumentError("unknown parameter $name"))
    return plot_posterior!(
        ax,
        [v[name] for v in samples.v];
        weights = samples.weight,
        kwargs...,
    )
end

function plot_posterior!(
    ax,
    values::AbstractVector{<:Number};
    weights::Union{Nothing,AbstractVector{<:Real}} = nothing,
    level::Real = 0.68,
    nbins::Integer = 50,
    best::Union{Nothing,Number} = nothing,
    truth::Union{Nothing,Number} = nothing,
    bandcolor = nothing,
    kwargs...,
)
    0 < level < 1 || throw(ArgumentError("level must be between 0 and 1"))

    # the numbers in the unit of the first value, or the values without units
    unit = Unitful.unit(first(values))
    values = ustrip.(unit, values)
    best = isnothing(best) ? nothing : ustrip(unit, best)
    truth = isnothing(truth) ? nothing : ustrip(unit, truth)
    weights = isnothing(weights) ? ones(length(values)) : Float64.(weights)
    # the last bin includes the largest value
    lowest, highest = extrema(values)
    lowest < highest || throw(ArgumentError("all the values are the same"))
    edges = range(lowest, highest + 1e-9 * (highest - lowest); length = nbins + 1)

    histogram = fit(Histogram, values, Weights(weights), edges)
    density = histogram.weights ./ (sum(histogram.weights) * step(edges))
    posterior = Histogram(edges, density)

    low, high = _smallest_interval(values, weights, level)
    centers = (edges[1:(end-1)] .+ edges[2:end]) ./ 2
    inside = (low .<= centers) .& (centers .<= high)

    attributes = merge((color = :black, label = "Posterior"), NamedTuple(kwargs))
    fill_color = isnothing(bandcolor) ? (attributes.color, 0.4) : bandcolor
    plot_hist!(
        ax,
        Histogram(edges, density .* inside);
        filled = true,
        color = fill_color,
        label = "Smallest $(round(Int, 100 * level))% interval",
    )
    plot_hist!(ax, posterior; attributes...)
    isnothing(best) || CairoMakie.vlines!(
        ax,
        best;
        color = attributes.color,
        linestyle = :dash,
        label = "Best fit",
    )
    isnothing(truth) || CairoMakie.vlines!(ax, truth; color = :red, label = "True value")
    CairoMakie.ylims!(ax; low = 0)  # a density cannot be negative

    return low .. high
end

"""
    plot_spectrum!(ax, samples, model, bin_edges; groups = nothing, n = 10_000,
                   quantiles = (0.16, 0.84), contains = nothing, smallest = nothing,
                   upper_limits = true)

Draw the prediction of the model for the `samples` on the CairoMakie axis `ax`, as in
[`get_posterior_bands`](@ref): for the total and for each source, or each group of
sources with `groups` (see [`group_histograms`](@ref)), the median of the predicted
counts in each bin as a line, with the band of the central 68% interval, or of the
interval chosen with `quantiles`, `contains` or `smallest`. The total is black, the
others take the colors of the palette of the axis in turn. The lines and bands have
labels, so a legend can be added with `CairoMakie.axislegend(ax)`. Returns the bands.

A source or group whose total predicted counts are an upper limit, as in
[`plot_posteriors!`](@ref), for example an activity whose prior is an upper limit, is
drawn without a line, as a band from 0 up to its smallest 90% interval in each bin.
`upper_limits = false` draws it as the others.
"""
function plot_spectrum!(
    ax,
    samples,
    model::Function,
    bin_edges::NamedTuple{(:low, :high)};
    groups::Union{Nothing,AbstractVector{<:Pair}} = nothing,
    n::Integer = 10_000,
    quantiles::Union{Nothing,Tuple{Real,Real}} = nothing,
    contains::Union{Nothing,NamedTuple} = nothing,
    smallest::Union{Nothing,Real} = nothing,
    upper_limits::Bool = true,
)
    bands, predictions, edges = _posterior_bands(
        samples,
        model,
        bin_edges;
        groups,
        n,
        quantiles,
        contains,
        smallest,
    )
    # the sources whose total counts are an upper limit, and the upper edge of their
    # smallest 90% interval in each bin
    limits = Dict(
        name => Histogram(
            edges,
            [last(_smallest_interval(c, 0.9)) for c in eachcol(counts)],
        ) for (name, counts) in predictions if
        upper_limits && name != :total && _is_upper_limit(vec(sum(counts; dims = 2)))
    )

    # the colors of the palette in turn: a band without a line does not take the next one
    theme = ax.scene.theme
    palette =
        haskey(theme, :palette) ? theme[:palette][:color][] : CairoMakie.Makie.wong_colors()
    sources = filter(!=(:total), collect(keys(bands)))
    # the total last, on top of the sources
    for (i, name) in enumerate([sources; :total])
        color = name == :total ? :black : palette[mod1(i, length(palette))]
        label = string(name)
        if haskey(limits, name)
            transparent = (CairoMakie.to_color(color), 0.2)
            plot_hist!(ax, limits[name]; filled = true, color = transparent, label)
        else
            plot_hist!(ax, bands[name].median; band = bands[name], label, color)
        end
    end
    CairoMakie.xlims!(ax, minimum(bin_edges.low), maximum(bin_edges.high))
    CairoMakie.ylims!(ax; low = ax.yscale[] === log10 ? 1e-2 : 0.0)
    return bands
end

"""
    plot_posteriors!(ax, posteriors; labels = string, log = true, color = :steelblue,
                     upper_limits = true)

Draw the posterior distributions of a quantity for several sources on the CairoMakie
axis `ax`, as one violin per row: its width shows how often each value occurs in the
samples. All the rows share the x axis, so they are the same quantity, in the same unit.
To draw the posterior of one parameter of the fit as a histogram, see
[`plot_posterior!`](@ref).

`posteriors` is an ordered dictionary `name => values`, with the values of the quantity
for each sample, for example from [`background_index`](@ref), or from
[`get_predicted_counts`](@ref) divided by the live time for an event rate. The rows go
from the top in the order of `posteriors`. Each violin goes from the smallest to the
largest value. A quantity that is the same in all samples is a vertical line. Values
with units, as those of [`background_index`](@ref), are drawn in the unit of the first
row.

With `log = true`, for values spread over orders of magnitude, the violins show the
distribution of the logarithm of the values, which must be positive, and the ticks of
the x axis are powers of 10. Leave the scale of the axis linear. `labels` gives the text
of each row on the y axis, as a dictionary `name => text` or a function of the name, by
default the name. `color` is the color of all the violins, or a dictionary
`name => color` (`:steelblue` for the names it does not have) or a function of the name.
It is the color of the outline, and of the fill with an opacity of 0.4.

A quantity whose density at 0 is close to its highest density, for example an activity
whose prior is an upper limit, or a measured activity compatible with 0, is drawn as an
upper limit: a dashed arrow, in the color of its violin, from the 90% quantile of its
values to the left edge of the axis. The density at 0 must be at least 70% of the
highest density, which is estimated with windows that each hold 10% of the values: the
lowest one against the shortest one. `upper_limits = false` draws no arrows.
"""
function plot_posteriors!(
    ax,
    posteriors::AbstractDict{Symbol,<:AbstractVector};
    labels = string,
    log::Bool = true,
    color = :steelblue,
    upper_limits::Bool = true,
)
    names = collect(keys(posteriors))
    rows = length(names):-1:1
    # the setting of a row: one for all, from a dictionary or from a function of the name
    pick(setting, name, default) =
        setting isa AbstractDict ? get(setting, name, default) :
        setting isa Function ? setting(name) : setting

    # the numbers in the unit of the first row, or the values without units, and their
    # position on the x axis
    unit = Unitful.unit(first(first(values(posteriors))))
    numbers = [ustrip.(unit, v) for v in values(posteriors)]
    log &&
        !all(v -> all(>(0), v), numbers) &&
        throw(ArgumentError("with log = true the values must be positive"))
    position(value) = log ? log10(value) : value
    x = [position.(v) for v in numbers]
    limits = [extrema(v) for v in x]

    for (row, name, v, (low, high), n) in zip(rows, names, x, limits, numbers)
        c = pick(color, name, :steelblue)
        if allequal(v)
            CairoMakie.linesegments!(
                ax,
                fill(first(v), 2),
                [row - 0.4, row + 0.4];
                color = c,
            )
        else
            CairoMakie.violin!(
                ax,
                fill(row, length(v)),
                v;
                orientation = :horizontal,
                width = 0.9,
                datalimits = (low, high),
                # a solid outline, the fill of the same color and transparent
                color = (CairoMakie.to_color(c), 0.4),
                strokecolor = c,
                strokewidth = 1.5,
            )
            upper_limits && _is_upper_limit(n) || continue
            # from the 90% quantile to the left edge of the axis, which the arrow follows
            # but does not move. The tip of its head is on the edge: the marker, centred
            # on its position, is moved right by half its size
            from = position(quantile(n, 0.9))
            left = CairoMakie.lift(l -> l.origin[1] + 1e-6 * l.widths[1], ax.finallimits)
            CairoMakie.lines!(
                ax,
                CairoMakie.lift(l -> [from, l], left),
                [row, row];
                color = c,
                linewidth = 1.5,
                linestyle = (:dash, :dense),
                xautolimits = false,
            )
            CairoMakie.scatter!(
                ax,
                CairoMakie.lift(l -> [l], left),
                [row];
                marker = '<',
                markersize = 14,
                marker_offset = CairoMakie.Vec2f(5, 0),
                # an outline of the same color makes the < thicker
                color = c,
                strokecolor = c,
                strokewidth = 0.7,
                xautolimits = false,
            )
            CairoMakie.scatter!(ax, [from], [row]; marker = :vline, color = c)
        end
    end

    ax.yticks = (collect(rows), [string(pick(labels, name, name)) for name in names])
    if log
        # a tick at each power of 10 in the range of the violins
        low, high = extrema(Iterators.flatten(limits))
        exponents = floor(Int, low):ceil(Int, high)
        ax.xticks = (
            collect(exponents),
            [CairoMakie.rich("10", CairoMakie.superscript(string(k))) for k in exponents],
        )
    end
    return nothing
end

"""
    fit_axes(; scale = :linear, title = "", ylabel = "Counts", size = nothing, colors,
             grid = false, residuals = true)

Make a CairoMakie figure for the plot of a fit: an axis for the spectra with an axis for
the residuals below it. The energy axes are linked and only the lower one has labels.
Returns `(fig, ax, ax_residuals)`. With `residuals = false`, for spectra without data,
there is only the axis for the spectra and `ax_residuals` is `nothing`.

`size` is the size of the figure in pixels, by default that of CairoMakie. With
`scale = :log` the y axis of `ax` is logarithmic, with `:linear` it is linear. The lines
drawn by [`plot_hist!`](@ref) without a `color` take the next of `colors`, a vector of
colors that repeats after the last one. The default is a color-blind friendly palette of
7 colors. With `grid = true` the axes have grid lines.

Draw on the axes with [`plot_hist!`](@ref), [`mark_blinded!`](@ref) and
[`plot_residuals!`](@ref), and set the limits, for example with
`CairoMakie.xlims!(ax, 100, 4000)`.
"""
function fit_axes(;
    scale::Symbol = :linear,
    title::AbstractString = "",
    ylabel::AbstractString = "Counts",
    size::Union{Nothing,Tuple{Integer,Integer}} = nothing,
    colors::AbstractVector = CairoMakie.Makie.wong_colors(),
    grid::Bool = false,
    residuals::Bool = true,
)
    scale in (:log, :linear) || throw(ArgumentError("scale must be :log or :linear"))

    fig = isnothing(size) ? CairoMakie.Figure() : CairoMakie.Figure(; size)
    ax = CairoMakie.Axis(
        fig[1, 1];
        ylabel,
        yscale = scale == :log ? log10 : identity,
        title,
        palette = (color = colors,),
        xgridvisible = grid,
        ygridvisible = grid,
    )
    residuals || (ax.xlabel = "Energy [keV]"; return fig, ax, nothing)
    ax_res = CairoMakie.Axis(
        fig[2, 1];
        ylabel = "Residual [σ]",
        xlabel = "Energy [keV]",
        xgridvisible = grid,
        ygridvisible = grid,
    )

    CairoMakie.rowsize!(fig.layout, 1, CairoMakie.Relative(0.7))
    CairoMakie.rowgap!(fig.layout, 12)
    CairoMakie.hidexdecorations!(ax; grid = false)
    CairoMakie.linkxaxes!(ax, ax_res)
    return fig, ax, ax_res
end

"""
    group_histograms(hists, groups)

Sum the sources of the best fit into groups, for example to plot fewer lines. `hists` is
the result of [`get_best_fit_histograms`](@ref), or the values for each sample of
[`get_predicted_counts`](@ref) or [`background_index`](@ref), which are added sample by
sample. `groups` is a vector with one `label => selection` for each group. The selection
is one of
- a vector of source names, for example `[:K40_cables, :K40_fibers]`,
- a regular expression that is matched to the source names, for example `r"K40"`,
- `:rest`, for all the sources that no other group selects.

Returns an ordered dictionary in the same format as `hists`, with `:total` followed by
the groups, which are named by their label as a `Symbol`. The label can be any text,
including Unicode such as `"²¹²Pb"` or `"2νββ"`. A source goes into the first
group that selects it, and a group without sources is left out. A name that does not
exist, or a regular expression that matches no source, is an error.

```julia
grouped = group_histograms(
    hists,
    ["K40" => r"K40", "Pb212" => [:Pb212_cables], "other" => :rest],
)
```
"""
function group_histograms(
    hists::AbstractDict{Symbol,<:Union{Histogram{<:Real,1},AbstractVector{<:Number}}},
    groups::AbstractVector{<:Pair},
)
    haskey(hists, :total) || throw(
        ArgumentError(
            "hists must have the key :total, see get_best_fit_histograms or get_predicted_counts",
        ),
    )
    sources = [name for name in keys(hists) if name != :total]

    selected = Dict{Symbol,Vector{Symbol}}()
    taken = Set{Symbol}()
    for (label, selection) in groups
        selection == :rest && continue
        if selection isa Regex
            members = filter(s -> occursin(selection, string(s)), sources)
            isempty(members) &&
                throw(ArgumentError("no source matches $selection for group \"$label\""))
        elseif selection isa AbstractVector && all(s -> s isa Symbol, selection)
            members = collect(Symbol, selection)
            unknown = setdiff(members, sources)
            isempty(unknown) || throw(ArgumentError("unknown sources in groups: $unknown"))
        else
            throw(
                ArgumentError(
                    "the selection of group \"$label\" must be a vector of names, a Regex or :rest",
                ),
            )
        end
        label isa Union{Symbol,AbstractString} ||
            throw(ArgumentError("the label of a group must be a String or a Symbol"))
        selected[Symbol(label)] = filter(!in(taken), members)
        union!(taken, members)
    end

    grouped = OrderedDict{Symbol,valtype(hists)}(:total => hists[:total])
    for (label, selection) in groups
        name = Symbol(label)
        name == :total && throw(ArgumentError("a group cannot be called total"))
        members = selection == :rest ? setdiff(sources, taken) : selected[name]
        parts = [hists[s] for s in members]
        isempty(parts) || (
            grouped[name] =
                eltype(parts) <: Histogram ? add_histograms(parts) : sum(parts)
        )
    end
    return grouped
end

# the values drawn by `plot_hist!`: the weights, divided by the bin widths if the bins
# differ in width
function _drawn_values(h::Histogram{<:Real,1})
    widths = diff(h.edges[1])
    return all(w -> w ≈ first(widths), widths) ? h.weights : h.weights ./ widths
end

# the unit drawn by `plot_hist!` for the histogram `h`: counts per bin for bins of equal
# width, counts per keV otherwise
function _count_unit(h::Histogram{<:Real,1})
    widths = diff(h.edges[1])
    all(w -> w ≈ first(widths), widths) || return "Counts / keV"
    w = first(widths)
    return "Counts / $(isinteger(w) ? Int(w) : w) keV"
end

"""
    plot_best_fit(data, hists; groups = nothing, bands = nothing, colors = Dict(),
             scale = :log, xlims = nothing, exposure = nothing, ylabel = nothing,
             y_min = 0.001, ylims = nothing, title = "", size = (1150, 400))

Plot the measured spectrum `data` and the best fit `hists` (from
[`get_best_fit_histograms`](@ref)) with the residuals, as in the
[Plotting](plotting.md) page. Returns the CairoMakie `Figure`; save it with
`CairoMakie.save("fit.pdf", fig)`.

- `groups`: sum the sources into groups, see [`group_histograms`](@ref). Without it,
  each source is drawn
- `bands`: the uncertainty bands from [`get_posterior_bands`](@ref), with the same
  `groups`
- `colors`: a dictionary from the label of a group or source (a `String`) to its color.
  The others take the colors of a color-blind friendly palette
- `scale`: `:log` or `:linear` y axis
- `xlims`: the energy range in keV, `(low, high)`. The default is the range of the bins
  with a prediction
- `exposure`: divide all spectra by the exposure, in kg yr. The unit of the y axis is
  then also per kg yr
- `ylabel`: the label of the y axis. By default it gives the unit that is drawn: counts
  per bin width for bins of equal width, for example "Counts / 15 keV", and counts per
  keV for bins of different widths (see [`plot_hist!`](@ref))
- `y_min`: the lower edge of the log scale in the unit of the y axis without the
  exposure, divided by `exposure` if given. The upper edge is 1.5 times the highest bin
  of the data in `xlims`
- `ylims`: `(low, high)`, replaces the automatic range of the log scale
"""
function plot_best_fit(
    data::Histogram{<:Real,1},
    hists::AbstractDict{Symbol,<:Histogram{<:Real,1}};
    groups = nothing,
    bands = nothing,
    colors::AbstractDict = Dict(),
    scale::Symbol = :log,
    xlims = nothing,
    exposure::Union{Nothing,Real} = nothing,
    ylabel::Union{Nothing,AbstractString} = nothing,
    y_min::Real = 0.001,
    ylims = nothing,
    title::AbstractString = "",
    size::Tuple{Integer,Integer} = (1150, 400),
)
    per_exposure(h) = isnothing(exposure) ? h : Histogram(h.edges, h.weights ./ exposure)
    band(label) = isnothing(bands) ? nothing : map(per_exposure, bands[label])
    grouped = isnothing(groups) ? hists : group_histograms(hists, groups)
    total = grouped[:total]
    palette = CairoMakie.Makie.wong_colors()

    if isnothing(ylabel)
        ylabel = _count_unit(data) * (isnothing(exposure) ? "" : " / kg / yr")
    end
    fig, ax, ax_res = fit_axes(; ylabel, size, scale, title)

    plot_hist!(
        ax,
        per_exposure(data);
        filled = true,
        alpha = 0.25,
        color = :deepskyblue,
        label = "Data",
    )
    for (i, (label, h)) in enumerate(Iterators.filter(g -> g[1] != :total, grouped))
        color = get(colors, string(label), palette[mod1(i, length(palette))])
        plot_hist!(ax, per_exposure(h); label = string(label), color, band = band(label))
    end
    plot_hist!(
        ax,
        per_exposure(total);
        color = :black,
        label = "Best fit",
        band = band(:total),
    )

    mark_blinded!(ax, total)
    mark_blinded!(ax_res, total)
    plot_residuals!(ax_res, total, data)

    edges = data.edges[1]
    if isnothing(xlims)
        fitted = findall(!=(0), total.weights)
        isempty(fitted) && throw(ArgumentError("the best fit predicts no counts"))
        xlims = (edges[first(fitted)], edges[last(fitted)+1])
    end
    shown = (edges[1:(end-1)] .>= xlims[1]) .& (edges[2:end] .<= xlims[2])
    y_max = maximum(_drawn_values(per_exposure(data))[shown])

    CairoMakie.xlims!(ax, xlims...)
    if scale == :log
        CairoMakie.ylims!(
            ax,
            something(ylims, (y_min / something(exposure, 1), 1.5 * y_max))...,
        )
    else
        CairoMakie.ylims!(ax, 0, 1.2 * y_max)
    end

    # legend: data, best fit, then the groups
    plots, labels = CairoMakie.Makie.get_labeled_plots(ax; merge = false, unique = false)
    order = [1; length(plots); 2:(length(plots)-1)]
    CairoMakie.Legend(
        fig[1, 2],
        plots[order],
        labels[order];
        nbanks = 2,
        framevisible = false,
        valign = :top,
    )
    return fig
end

"""
    plot_parameter_posteriors(samples, names = all parameters; best = nothing,
                    xlabel = name -> "Value", ncols = 4)

Plot the marginal posterior of each parameter in `names` with
[`plot_posterior!`](@ref), on a grid of `ncols` columns, with a legend in the next
cell. `samples` are the samples of the posterior, for example from `bat_sample`. With
`best`, the parameters of the best fit (for example `mode(samples)`), a dashed line
marks the best fit of each parameter.

`xlabel` is a function that gives the label of the x axis of a parameter from its name,
for example `name -> startswith(string(name), "alpha") ? "Counts / keV" : "Activity [mBq]"`.
Returns the CairoMakie `Figure`.
"""
function plot_parameter_posteriors(
    samples,
    names = sort(collect(keys(first(samples.v))));
    best = nothing,
    xlabel::Function = name -> "Value",
    ncols::Integer = 4,
)
    isempty(names) && throw(ArgumentError("no parameters to plot"))
    ncells = length(names) + 1  # one more for the legend
    ncols = min(ncols, ncells)
    nrows = cld(ncells, ncols)

    fig = CairoMakie.Figure(size = (325 * ncols, 350 * nrows))
    for (i, name) in enumerate(names)
        ax = CairoMakie.Axis(
            fig[fld1(i, ncols), mod1(i, ncols)];
            title = string(name),
            xlabel = xlabel(name),
            ylabel = "Probability density",
            xticks = CairoMakie.LinearTicks(3),
        )
        plot_posterior!(
            ax,
            samples,
            name;
            best = isnothing(best) ? nothing : best[name],
            bandcolor = :lightblue,
        )
    end

    CairoMakie.Legend(
        fig[fld1(ncells, ncols), mod1(ncells, ncols)],
        fig.content[1];
        framevisible = false,
    )
    return fig
end
