# Plotting

The spectra, the best fit and its sources, and the posterior distributions are plotted
with [CairoMakie](https://docs.makie.org/), by the functions of this package. The
[tutorial](tutorial.md) shows them for a complete fit.

```@setup demo
include("example_data.jl")

using Refit
import CairoMakie

# the forward model page, with the true activities as the best fit
norm = 1e-3 * livetime
model, bin_edges = build_forward_model(
    mc_dict;
    e_low = 500,
    e_high = 3200,
    # 2010 to 2070 keV is blinded: it is left out between the two ranges
    binning = [500:10:2010, 2070:10:3200],
    norm,
)
best = true_activities
```

Loading [LegendMakie.jl](https://legend-exp.github.io/LegendMakie.jl/stable/) changes
all CairoMakie plots to the LEGEND style. It is not needed, and it also needs `Format`
to be loaded:

```@example demo
using LegendMakie
import Format
```

## Histograms of the best fit

The plots compare the measured spectrum with the prediction of the best fit as
histograms in the bins of the fit. `counts_to_histogram` turns the measured counts into a
histogram, and `get_best_fit_histograms` makes the histograms of the prediction for the
parameters `best` (for example `mode(samples)`): the total in the key `:total`, followed
by the contribution of each source. The bins outside of the fit range and in the
blinded region, left out by the binning, are empty.

The fake (pseudo) data of this example has no statistical fluctuation, so
[`generate_fake_data`](@ref) draws each bin from a Poisson distribution around its
value. It also makes fake data sets from the best fit of a measured spectrum, for
example to study the sensitivity of a fit:

```@example demo
using Random, Distributions

Random.seed!(1)
data_fluctuated = generate_fake_data(data)

data_hist = counts_to_histogram(get_counts(data_fluctuated, bin_edges), bin_edges)
hists = get_best_fit_histograms(best, model, bin_edges)

keys(hists)
```

### Grouping the sources

A fit can have many sources, and `group_histograms` sums them into a few groups to plot
fewer lines. A group is a label with the sources that go into it, one of
- a list of source names, for example `[:K40_hpge_bulk]`,
- a regular expression that is matched to the names, for example `r"K40"`,
- `:rest`, for all the sources that no other group selects.

A source goes into the first group that selects it. The labels can be any text,
including Unicode characters such as superscripts and Greek letters, and they are the
names in the legend. The result has the same format as `hists`, with the total followed
by the groups:

```@example demo
grouped = group_histograms(
    hists,
    ["⁴⁰K" => r"K40", "²¹²Pb" => [:Pb212_to_Pb208_hpge_bulk], "other" => :rest],
)

keys(grouped)
```

## Plotting the best fit

The plot is made with a few functions that draw on a CairoMakie axis:
- `fit_axes` makes the figure, with an axis for the spectra and one for the residuals,
- `plot_hist!(ax, h)` draws the histogram `h` as a line, or filled with `filled = true`.
  Bins of different widths are divided by their width. Here the blinded bin is wider
  than the others, so the plot shows counts per keV. The other keywords (`color`, `linewidth`, `linestyle`, `label`, ...) go to Makie, and a
  line without a `color` gets the next color of the palette,
- `mark_blinded!(ax, h)` draws the grey band over the empty bins of `h`,
- `plot_residuals!(ax, prediction, data)` draws the residuals in units of standard
  deviations, with the bands of 1, 2 and 3 standard deviations unless `bands = false`.

An example, with the data filled in light blue, the sources as colored lines and the
best fit as a thicker black line, and with larger fonts:

```@example demo
import CairoMakie

# larger fonts for the axes and the legends
CairoMakie.update_theme!(
    Axis = (xlabelsize = 26, ylabelsize = 26, xticklabelsize = 22, yticklabelsize = 22),
    Legend = (labelsize = 22,),
)

fig, ax, ax_res = fit_axes(; scale = :log, ylabel = "Counts per keV", size = (1300, 800), grid = true)

# the data, the groups of sources (with the colors of the palette) and the best fit
plot_hist!(ax, data_hist; filled = true, color = :lightblue, label = "Data")
for (label, h) in grouped
    label == :total || plot_hist!(ax, h; label = string(label))
end
plot_hist!(ax, grouped[:total]; color = :black, linewidth = 4, label = "Best fit")

# the blinded region (the empty bins) and the residuals
mark_blinded!(ax, grouped[:total])
mark_blinded!(ax_res, grouped[:total])
plot_residuals!(ax_res, grouped[:total], data_hist)

CairoMakie.xlims!(ax, 500, 3200)
CairoMakie.ylims!(ax, 0.1, 1e3)
CairoMakie.ylims!(ax_res, -6, 6)
CairoMakie.axislegend(ax; nbanks = 3)
CairoMakie.axislegend(ax_res; nbanks = 3)
fig
```

!!! note
    The plot can be customised. The example is only a choice of style: the colors, line
    styles, line widths, labels and limits are keywords of `plot_hist!` and of the Makie
    functions on the axes, so any of them can be changed, and elements can be left out or
    added with other Makie functions. See the [Makie documentation](https://docs.makie.org/)
    for the options.

The `Figure` can be saved with `CairoMakie.save("fit.png", fig)`.

### Plotting the best fit reconstruction

`plot_best_fit(data_hist, hists)` makes this plot in one call, with the style above, the
legend on the right and the energy range of the fitted bins. It returns the `Figure`.
Its keywords set the `groups`, the `bands`, the `colors` of chosen groups, a `:linear`
scale, the energy range `xlims` in keV, and the spectrum divided by an `exposure` in
kg yr. They are all described in the API documentation of [`plot_best_fit`](@ref).

```@example demo
plot_best_fit(data_hist, hists; groups = ["⁴⁰K" => r"K40", "other" => :rest], colors = Dict("⁴⁰K" => :red))
```

### Uncertainty bands

The uncertainty of the prediction comes from the posterior samples.
`get_posterior_bands(samples, model, bin_edges)` draws `n` samples (default 10000) from
the posterior, with a probability proportional to their weight, and computes the
prediction of each one. In each bin, the band goes from the 16% to the 84% quantile of
the predicted counts (or other `quantiles`). The result has the same keys as
`get_best_fit_histograms`, or as `group_histograms` with the same `groups`, with the lower
and the upper edge of the band for each key.

The best fit (the global mode of the posterior) can lie outside this central interval,
for example when an activity is close to 0. With `contains = best`, each band contains
the prediction at `best` and holds the same probability: where the prediction is outside
the central interval, the band is moved the least needed to reach it.

The keyword `band` of `plot_hist!` fills the region between the two edges, with the color
of the line and an opacity of 0.2 (or `bandcolor`). Here the samples are made up, with a
spread of 10% around the true activities:

```@example demo
samples = (
    v = [map(a -> a * (1 + 0.1 * randn()), true_activities) for _ in 1:20_000],
    weight = ones(Int, 20_000),
)
groups = ["⁴⁰K" => r"K40", "²¹²Pb" => [:Pb212_to_Pb208_hpge_bulk], "other" => :rest]
bands = get_posterior_bands(samples, model, bin_edges; groups)

fig, ax, ax_res = fit_axes(; scale = :log, ylabel = "Counts per keV", size = (1300, 800), grid = true)
plot_hist!(ax, data_hist; filled = true, color = :lightblue, label = "Data")
for (label, h) in grouped
    label == :total || plot_hist!(ax, h; band = bands[label], label = string(label))
end
plot_hist!(
    ax,
    grouped[:total];
    band = bands[:total],
    color = :black,
    linewidth = 4,
    label = "Best fit",
)
mark_blinded!(ax, grouped[:total])
mark_blinded!(ax_res, grouped[:total])
plot_residuals!(ax_res, grouped[:total], data_hist)

CairoMakie.xlims!(ax, 500, 3200)
CairoMakie.ylims!(ax, 0.1, 1e3)
CairoMakie.ylims!(ax_res, -6, 6)
CairoMakie.axislegend(ax; nbanks = 3)
fig
```

### Prediction without data

`plot_spectrum!(ax, samples, model, bin_edges; groups)` draws the prediction of the
samples alone: the median of the predicted counts in each bin as a line, with the band of
the central 68% interval, for the total in black and for each source or group. With
samples drawn from the prior, it is the spectrum expected before a fit.
`fit_axes(; residuals = false)` makes a figure without the panel of the residuals:

```@example demo
fig, ax, _ = fit_axes(; scale = :log, residuals = false, size = (800, 450))
plot_spectrum!(ax, samples, model, bin_edges; groups)
CairoMakie.Legend(fig[1, 2], ax)
fig
```

## Posterior distributions

`plot_posterior!(ax, samples, name)` draws the marginal posterior of the parameter `name` on
a CairoMakie axis. `samples` are the samples from `bat_sample`: the parameters of each
sample are in `samples.v` and its weight in `samples.weight`. The bins inside the smallest
68% interval (or another `level`) are filled, and `bandcolor` sets the color of the filled
band (light blue here, by default the color of the line with some transparency). The
keywords `best` and `truth` draw a dashed line at the best fit and a red line at a true
value. The plots have labels for a legend, which `CairoMakie.axislegend(ax)` adds to one
axis. The function returns the interval. Here the samples are made up:

```@example demo
Random.seed!(2)
samples = (
    v = [(K40_hpge_bulk = x,) for x in 40 .+ 5 .* randn(20_000)],
    weight = ones(Int, 20_000),
)

fig = CairoMakie.Figure(size = (700, 400))
ax = CairoMakie.Axis(
    fig[1, 1];
    xlabel = "K40 activity [mBq]",
    ylabel = "Probability density",
)
interval =
    plot_posterior!(ax, samples, :K40_hpge_bulk; best = 40, truth = 42, bandcolor = :lightblue)
CairoMakie.axislegend(ax)
fig
```

`plot_parameter_posteriors(samples, names; best)` draws the posterior of each
parameter in `names` (by default all) with `plot_posterior!`, in a grid, with a legend in
the last cell. `xlabel` is a function that gives the label of the x axis from the name
of the parameter:

```@example demo
plot_parameter_posteriors(samples; best = (K40_hpge_bulk = 40,), xlabel = name -> "Activity [mBq]")
```

`plot_posterior!(ax, values)` draws the posterior of any quantity from its value in each
sample, for example the counts of [`get_predicted_counts`](@ref) (see
[Running the fit](fit.md)). `plot_posteriors!(ax, posteriors)` draws the posteriors of a
quantity for several sources or groups, one violin per row, from an ordered dictionary
`name => values`. The violins show the logarithm of the values, which often span orders
of magnitude, unless `log = false`. `labels` and `color` set the text and the color of
each row. Here for the counts predicted between 1400 and 1500 keV by made-up samples:

```@example demo
using IntervalSets

samples = (
    v = [map(a -> a * (1 + 0.1 * randn()), true_activities) for _ in 1:20_000],
    weight = ones(Int, 20_000),
)
counts = get_predicted_counts(samples, model, bin_edges, 1400 .. 1500)

labels = Dict(:K40_hpge_bulk => "⁴⁰K", :Pb212_to_Pb208_hpge_bulk => "²¹²Pb", :two_vbb_hpge_bulk => "2νββ")
fig = CairoMakie.Figure(size = (800, 700))
ax = CairoMakie.Axis(fig[1, 1]; xlabel = "Counts in 1400–1500 keV")
plot_posteriors!(ax, counts; labels)
ax_total = CairoMakie.Axis(fig[2, 1]; xlabel = "Total counts in 1400–1500 keV", ylabel = "Probability density")
plot_posterior!(ax_total, counts[:total])
fig
```

BAT.jl also has plot recipes for Plots.jl, for example for the correlation of two
parameters. See the [plotting section of the BAT.jl manual](https://bat.github.io/BAT.jl/stable/plotting/).
