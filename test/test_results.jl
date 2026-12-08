import CairoMakie
using Distributions
using IntervalSets
using Random
using Refit
using StatsBase
using Test
using Unitful

@testset "best fit histograms" begin
    edges = 0.0:100.0:1000.0
    pdfs =
        Dict(:a => Histogram(edges, fill(10.0, 10)), :b => Histogram(edges, fill(5.0, 10)))
    model, bin_edges = build_forward_model(
        pdfs;
        e_low = 100,
        e_high = 900,
        # 400 to 600 keV left out, as a blinded region
        binning = [100:100:400, 600:100:900],
        norm = 1e-3,
    )
    parameters = (a = 2.0, b = 4.0)

    hists = get_best_fit_histograms(parameters, model, bin_edges)
    @test Set(keys(hists)) == Set([:total, :a, :b])
    @test all(h -> h isa Histogram, values(hists))

    # the sources add up to the total
    @test hists[:total].weights ≈ hists[:a].weights .+ hists[:b].weights
    @test hists[:a].weights ≈
          model((a = 2.0, b = 0.0)) |> x -> counts_to_histogram(x, bin_edges).weights

    # outside of the fit and in the blinded region the bins are empty
    @test hists[:total].edges[1][1] == 100.0
    @test hists[:total].edges[1][end] == 900.0
    @test any(==(0), hists[:total].weights)
    @test sum(hists[:total].weights) ≈ sum(model(parameters))

    # the order of the parameters does not matter
    reversed = get_best_fit_histograms((b = 4.0, a = 2.0), model, bin_edges)
    @test reversed[:total].weights ≈ hists[:total].weights

    clash, clash_edges = build_forward_model(Dict(:total => pdfs[:a]); e_low = 100)
    @test_throws ArgumentError get_best_fit_histograms((total = 1.0,), clash, clash_edges)
    @test_throws ArgumentError get_predicted_counts(
        (v = [(total = 1.0,)], weight = [1.0]),
        clash,
        clash_edges,
        100 .. 200;
        n = 1,
    )

    # components with an activity function and a shared parameter
    shared, shared_edges = build_forward_model(
        Dict(
            :a => (pdf = pdfs[:a], activity = p -> p.s),
            :b => (pdf = pdfs[:b], activity = p -> 2 * p.s),
        );
        e_low = 100,
        e_high = 900,
    )
    parts = get_best_fit_histograms((s = 2.0,), shared, shared_edges)
    @test Set(keys(parts)) == Set([:total, :a, :b])
    @test parts[:total].weights ≈ parts[:a].weights .+ parts[:b].weights

    # an analytic component is drawn like the others
    with_flat, flat_edges = build_forward_model(
        Dict(:a => pdfs[:a], :flat => (analytic = (E, p) -> p.rate,));
        e_low = 100,
        e_high = 900,
    )
    flat_parts = get_best_fit_histograms((a = 1.0, rate = 0.5), with_flat, flat_edges)
    @test Set(keys(flat_parts)) == Set([:total, :a, :flat])
    @test flat_parts[:total].weights ≈ flat_parts[:a].weights .+ flat_parts[:flat].weights
end

@testset "normalised_poisson_residual" begin
    # Gaussian regime (mu >= 50): (x - mu) / sqrt(mu)
    @test normalised_poisson_residual(100.0, 100) ≈ 0.0 atol = 1e-10
    @test normalised_poisson_residual(100.0, 110) ≈ 1.0 atol = 1e-10
    @test normalised_poisson_residual(100.0, 90) ≈ -1.0 atol = 1e-10

    # no counts expected and none seen
    @test normalised_poisson_residual(0.3, 0) == 0.0
    @test normalised_poisson_residual(0.3, 0.5) == 0.0

    # low-mu regime: below the mode the residual is negative, above it positive
    @test normalised_poisson_residual(5.0, 1) < 0.0
    @test normalised_poisson_residual(5.0, 10) > 0.0

    # the p-value converted into standard deviations
    let μ = 5.0, x = 10
        prob = 1 - cdf(Poisson(μ), x - 1)
        @test normalised_poisson_residual(μ, x) ≈ quantile(Normal(), 1 - prob) atol = 1e-10
    end
    let μ = 5.0, x = 1
        prob = cdf(Poisson(μ), x)
        @test normalised_poisson_residual(μ, x) ≈ -quantile(Normal(), 1 - prob) atol = 1e-10
    end

    # arrays
    res = normalised_poisson_residual([100.0, 100.0, 5.0], [110, 90, 0])
    @test res isa AbstractVector
    @test res[1] ≈ 1.0 atol = 1e-10
    @test res[2] ≈ -1.0 atol = 1e-10
    @test res[3] < 0.0
    @test normalised_poisson_residual(100.0, 100) isa Float64
    @test normalised_poisson_residual(5, 3) isa Float64
    @test res isa Vector{Float64}
    @test_throws DimensionMismatch normalised_poisson_residual([1.0, 2.0], [1, 2, 3])
    @test_throws MethodError normalised_poisson_residual(1.0, [1, 2])
end

@testset "group_histograms" begin
    edges = 0.0:100.0:1000.0
    pdfs = Dict(
        :K40_cables => Histogram(edges, fill(10.0, 10)),
        :K40_fibers => Histogram(edges, fill(5.0, 10)),
        :alpha => Histogram(edges, fill(1.0, 10)),
    )
    model, bin_edges = build_forward_model(pdfs; e_low = 100, e_high = 900, norm = 1e-3)
    hists = get_best_fit_histograms(
        (K40_cables = 2e4, K40_fibers = 4e4, alpha = 1e3),
        model,
        bin_edges,
    )

    # the best fit histograms are ordered: the total, then the sources in the order of the parameters
    @test collect(keys(hists)) == [:total, :K40_cables, :K40_fibers, :alpha]

    # a regular expression, a list of names and the rest, in a list of mixed types
    grouped = group_histograms(
        hists,
        ["K40" => r"K40", "fibers" => [:K40_fibers], "other" => :rest],
    )
    @test collect(keys(grouped)) == [:total, :K40, :other]  # the K40 sources are all in the first group
    @test grouped[:total] == hists[:total]
    @test grouped[:K40].weights ≈ hists[:K40_cables].weights .+ hists[:K40_fibers].weights
    @test grouped[:other].weights == hists[:alpha].weights

    # the order of the groups is kept, and a group without sources is left out
    grouped = group_histograms(hists, [:other => :rest, "alpha" => [:alpha]])
    @test collect(keys(grouped)) == [:total, :other, :alpha]
    @test grouped[:other].weights ≈ hists[:K40_cables].weights .+ hists[:K40_fibers].weights
    grouped = group_histograms(hists, ["all" => r".", "other" => :rest])
    @test collect(keys(grouped)) == [:total, :all]

    @test_throws ArgumentError group_histograms(hists, ["x" => [:nothing]])
    @test_throws ArgumentError group_histograms(hists, ["x" => r"nothing"])
    @test_throws ArgumentError group_histograms(hists, ["x" => 1.5])
    @test_throws ArgumentError group_histograms(hists, ["total" => r"K40"])
    @test_throws ArgumentError group_histograms(Dict(:a => hists[:alpha]), ["x" => :rest])
end

@testset "get_posterior_bands" begin
    edges = 0.0:100.0:1000.0
    pdfs =
        Dict(:a => Histogram(edges, fill(10.0, 10)), :b => Histogram(edges, fill(5.0, 10)))
    model, bin_edges = build_forward_model(
        pdfs;
        e_low = 100,
        e_high = 900,
        binning = [100:100:400, 600:100:900],
        norm = 1e-3,
    )

    # a is 1 or 3 with equal probability (weights 1 and 3), b is always 4
    Random.seed!(3)
    samples = (
        v = [(a = 1.0, b = 4.0), (a = 3.0, b = 4.0), (a = 3.0, b = 4.0)],
        weight = [2, 1, 1],
    )
    bands = get_posterior_bands(samples, model, bin_edges; n = 2000)
    @test collect(keys(bands)) == [:total, :a, :b]

    low = get_best_fit_histograms((a = 1.0, b = 4.0), model, bin_edges)
    high = get_best_fit_histograms((a = 3.0, b = 4.0), model, bin_edges)
    for name in keys(bands)
        @test bands[name].low.edges == low[name].edges
        @test bands[name].low.weights ≈ low[name].weights
        @test bands[name].high.weights ≈ high[name].weights
    end

    # the groups of group_histograms
    grouped = get_posterior_bands(
        samples,
        model,
        bin_edges;
        n = 100,
        groups = ["all" => [:a, :b]],
    )
    @test collect(keys(grouped)) == [:total, :all]
    @test grouped[:all].low.weights ≈ grouped[:total].low.weights

    # a band that contains the prediction for given parameters: a is 1 to 10 with equal
    # probability, and the prediction at a = 10 is above the central 68% interval
    samples = (v = [(a = Float64(a), b = 4.0) for a = 1:10], weight = ones(Int, 10))
    # the prediction of a for this value, in the fitted bins (the others are empty)
    at(a) = get_best_fit_histograms((a = a, b = 4.0), model, bin_edges)
    fitted = at(1.0)[:a].weights .> 0
    # the same draws from the posterior in each call
    function draw_bands(; kwargs...)
        Random.seed!(3)
        return get_posterior_bands(samples, model, bin_edges; n = 2000, kwargs...)
    end
    central = draw_bands()
    moved = draw_bands(; contains = (a = 10.0, b = 4.0))
    # the median of a is between 5 and 6
    @test all(
        at(5.0)[:a].weights[fitted] .<=
        central[:a].median.weights[fitted] .<=
        at(6.0)[:a].weights[fitted],
    )
    @test all(central[:a].high.weights[fitted] .< at(10.0)[:a].weights[fitted])
    # the band goes from the quantile 0.32 (a between 3 and 5) to the prediction at a = 10
    @test moved[:a].high.weights ≈ at(10.0)[:a].weights
    @test all(
        at(3.0)[:a].weights[fitted] .<
        moved[:a].low.weights[fitted] .<
        at(5.0)[:a].weights[fitted],
    )
    @test moved[:b].low.weights ≈ moved[:b].high.weights ≈ at(10.0)[:b].weights

    # the smallest interval: with a from 1 to 10 less and less probable, the shortest
    # interval with 68% goes from a = 1 to 5, which hold 40/55 of the probability
    falling = (v = samples.v, weight = collect(10:-1:1))
    Random.seed!(3)
    shortest = get_posterior_bands(falling, model, bin_edges; n = 2000, smallest = 0.68)
    @test shortest[:a].low.weights ≈ at(1.0)[:a].weights
    @test shortest[:a].high.weights ≈ at(5.0)[:a].weights
    @test_throws ArgumentError get_posterior_bands(
        falling,
        model,
        bin_edges;
        smallest = 0.68,
        quantiles = (0.1, 0.9),
    )
    @test_throws ArgumentError get_posterior_bands(
        falling,
        model,
        bin_edges;
        smallest = 0.68,
        contains = (a = 1.0, b = 4.0),
    )
    @test_throws ArgumentError get_posterior_bands(
        falling,
        model,
        bin_edges;
        smallest = 1.5,
    )

    # a prediction inside the central interval does not change the band
    inside = draw_bands(; contains = (a = 5.0, b = 4.0))
    @test inside[:a].low.weights ≈ central[:a].low.weights
    @test inside[:a].high.weights ≈ central[:a].high.weights

    # with groups, the band contains the prediction of each group
    grouped = draw_bands(; groups = ["all" => [:a, :b]], contains = (a = 10.0, b = 4.0))
    @test grouped[:all].high.weights ≈ at(10.0)[:total].weights

    @test_throws ArgumentError get_posterior_bands(samples, model, bin_edges; n = 0)
    @test_throws ArgumentError get_posterior_bands(
        samples,
        model,
        bin_edges;
        quantiles = (0.84, 0.16),
    )
end

@testset "fit_axes" begin
    fig, ax, ax_res = fit_axes(; title = "test", ylabel = "Counts per 20 keV")
    @test fig isa CairoMakie.Figure
    @test ax isa CairoMakie.Axis
    @test ax_res isa CairoMakie.Axis
    @test ax.yscale[] === identity
    @test ax.title[] == "test"
    @test !ax.xgridvisible[] && !ax_res.ygridvisible[]
    @test fit_axes(; grid = true)[2].ygridvisible[]

    # the size of the figure
    fig_big, _, _ = fit_axes(; size = (800, 700))
    @test Tuple(fig_big.scene.viewport[].widths) == (800, 700)

    # lines without a color cycle through the colors
    _, ax_colors, _ = fit_axes(; colors = [:red, :blue])
    h = Histogram(0.0:1.0:3.0, [1.0, 2.0, 3.0])
    @test plot_hist!(ax_colors, h).color[] == CairoMakie.to_color(:red)
    @test plot_hist!(ax_colors, h).color[] == CairoMakie.to_color(:blue)

    _, ax_log, _ = fit_axes(; scale = :log)
    @test ax_log.yscale[] === log10
    @test_throws ArgumentError fit_axes(; scale = :sqrt)

    # without data, no axis for the residuals
    fig_one, ax_one, no_res = fit_axes(; residuals = false)
    @test isnothing(no_res)
    @test ax_one.xlabel[] == "Energy [keV]"
    @test count(c -> c isa CairoMakie.Axis, fig_one.content) == 1
end

@testset "plot blocks" begin
    edges = 0.0:100.0:1000.0
    pdfs = Dict(:a => Histogram(edges, fill(10.0, 10)))
    model, bin_edges = build_forward_model(
        pdfs;
        e_low = 100,
        e_high = 900,
        # 400 to 600 keV left out, as a blinded region
        binning = [100:100:400, 600:100:900],
        norm = 1e-3,
    )
    total = counts_to_histogram(model((a = 2e4,)), bin_edges)
    data = counts_to_histogram(round.(model((a = 2e4,))), bin_edges)

    fig = CairoMakie.Figure()
    ax = CairoMakie.Axis(fig[1, 1])
    ax_log = CairoMakie.Axis(fig[2, 1]; yscale = log10)
    ax_res = CairoMakie.Axis(fig[3, 1])

    # a line or a filled area, on a linear and on a logarithmic axis (with empty bins)
    @test plot_hist!(ax, total; color = :black, linewidth = 2, label = "line") isa
          CairoMakie.Makie.AbstractPlot
    @test plot_hist!(ax, data; filled = true, color = :lightblue) isa
          CairoMakie.Makie.AbstractPlot
    @test plot_hist!(ax_log, total) isa CairoMakie.Makie.AbstractPlot

    # the lines have a default width that can be changed
    @test plot_hist!(ax, total).linewidth[] == 2
    @test plot_hist!(ax, total; linewidth = 5).linewidth[] == 5
    @test plot_hist!(ax_log, data; filled = true) isa CairoMakie.Makie.AbstractPlot

    # a band around the line, with the color of the line and an opacity of 0.2
    band = (low = Histogram(total.edges, 0.9 .* total.weights), high = total)
    nplots = length(ax.scene.plots)
    plot_hist!(ax, total; color = :red, band)
    @test length(ax.scene.plots) == nplots + 2
    @test CairoMakie.to_color(ax.scene.plots[end].color[]) ==
          CairoMakie.to_color((:red, 0.2))
    plot_hist!(ax_log, total; band, bandcolor = :grey)
    @test CairoMakie.to_color(ax_log.scene.plots[end].color[]) == CairoMakie.to_color(:grey)
    @test_throws ArgumentError plot_hist!(
        ax,
        total;
        band = (low = Histogram(0.0:1.0:2.0, [1.0, 2.0]), high = total),
    )

    # the band goes half the line width, here 1 pixel, beyond the first and last edge
    fig_band = CairoMakie.Figure(; size = (400, 300))
    ax_band = CairoMakie.Axis(fig_band[1, 1])
    h = Histogram(0.0:1.0:2.0, [5.0, 5.0])
    plot_hist!(ax_band, h; band = (low = h, high = h))
    CairoMakie.limits!(ax_band, 0, 2, 0, 10)
    x_band = first.(ax_band.scene.plots[end][1][])
    px = ax_band.scene.viewport[].widths[1] / 2  # pixels per unit of x
    @test collect(extrema(x_band)) ≈ [-1 / px, 2 + 1 / px]

    # the steps move by `shift` into the lower bin
    @test first(Refit._steps(Histogram((0.0:1.0:2.0,), [3.0, 4.0]), 0.0, 0.1)) ≈
          [-0.1, -0.1, 0.9, 0.9, 2.1, 2.1]

    # the step line goes up at the first edge and down at the last one
    x, y = Refit._steps(Histogram((0.0:1.0:2.0,), [3.0, 4.0]), 0.0)
    @test x == [0, 0, 1, 1, 2, 2]
    @test y == [0, 3, 3, 4, 4, 0]

    # bins of equal width are drawn as counts, of different widths as counts per keV
    heights(h) = [p[2] for p in plot_hist!(ax, h)[1][]]
    @test heights(Histogram((0.0:2.0:4.0,), [3.0, 4.0])) == [0, 3, 3, 4, 4, 0]
    @test heights(Histogram(([0.0, 1.0, 5.0],), [3.0, 4.0])) == [0, 3, 3, 1, 1, 0]

    # the empty bins of the prediction are not drawn as residuals
    @test mark_blinded!(ax, total; color = :red) === nothing
    scatter = plot_residuals!(ax_res, total, data; markersize = 10)
    @test length(scatter[1][]) == count(!=(0), total.weights)
    @test plot_residuals!(ax_res, total, data; bands = false) isa
          CairoMakie.Makie.AbstractPlot

    file = tempname() * ".png"
    CairoMakie.save(file, fig)
    @test filesize(file) > 0

    other_bins = counts_to_histogram(fill(1.0, 3), (low = [0.0, 1, 2], high = [1.0, 2, 3]))
    @test_throws ArgumentError plot_residuals!(ax_res, total, other_bins)
end

@testset "plot_posterior!" begin
    # the shortest interval of a skewed distribution starts at its lowest values
    x = collect(0.0:99.0)
    weights = 100.0 .- x
    low, high = Refit._smallest_interval(x, weights, 0.68)
    @test low == 0.0
    # brute force: the shortest of all the intervals that contain 68% of the weight
    widths = [
        (x[j] - x[i], i, j) for i in eachindex(x) for
        j = i:length(x) if sum(weights[i:j]) >= 0.68 * sum(weights)
    ]
    @test (high - low) == minimum(first.(widths))

    # a symmetric distribution: the same as the central interval, within the bin
    Random.seed!(1)
    gauss = randn(100_000)
    low, high = Refit._smallest_interval(gauss, ones(length(gauss)), 0.6827)
    @test low ≈ -1 atol = 0.05
    @test high ≈ 1 atol = 0.05
    @test_throws DimensionMismatch Refit._smallest_interval([1.0, 2.0], [1.0], 0.68)

    # samples in the format of bat_sample: the parameters in v and the weights
    samples = (v = [(a = x, b = 2x) for x in gauss[1:20_000]], weight = rand(1:3, 20_000))
    fig = CairoMakie.Figure()
    ax = CairoMakie.Axis(fig[1, 1])
    interval = plot_posterior!(ax, samples, :a; best = 0.0, truth = 0.5, color = :blue)
    @test ax.limits[][2][1] == 0  # the y axis starts at 0
    @test interval isa ClosedInterval
    @test interval.left < 0 < interval.right
    @test interval.right - interval.left ≈ 2 atol = 0.15

    # the other parameter is twice as wide, and a different level and number of bins
    ax_b = CairoMakie.Axis(fig[2, 1])
    interval_b =
        plot_posterior!(ax_b, samples, :b; level = 0.95, nbins = 20, bandcolor = :lightblue)
    @test interval_b.right - interval_b.left ≈ 8 atol = 0.5

    # the filled band has the color of the line with transparency, or bandcolor
    bands(axis) = [p for p in axis.scene.plots if p isa CairoMakie.Makie.Band]
    @test only(bands(ax)).color[] == (:blue, 0.4)
    @test only(bands(ax_b)).color[] == :lightblue

    # the plots have labels for a legend
    @test only(bands(ax)).label[] == "Smallest 68% interval"
    @test only(bands(ax_b)).label[] == "Smallest 95% interval"
    legend = CairoMakie.axislegend(ax)
    @test length(legend.entrygroups[][1][2]) == 4  # posterior, interval, best fit, truth

    file = tempname() * ".png"
    CairoMakie.save(file, fig)
    @test filesize(file) > 0

    @test_throws ArgumentError plot_posterior!(ax, samples, :c)
    @test_throws ArgumentError plot_posterior!(ax, samples, :a; level = 1.0)
    constant = (v = [(a = 1.0,), (a = 1.0,)], weight = [1, 1])
    @test_throws ArgumentError plot_posterior!(ax, constant, :a)

    # the values of any quantity, with weights: the same as the parameter a
    values = [v.a for v in samples.v]
    ax_values = CairoMakie.Axis(fig[3, 1])
    @test plot_posterior!(ax_values, values; weights = samples.weight) == interval
    # with units, in the unit of the first value, also for best and truth
    ax_units = CairoMakie.Axis(fig[4, 1])
    in_g = plot_posterior!(
        ax_units,
        values .* 1000u"g";
        weights = samples.weight,
        best = 0.5u"kg",
    )
    @test in_g.left ≈ 1000 * interval.left && in_g.right ≈ 1000 * interval.right
    @test only(filter(p -> p isa CairoMakie.VLines, ax_units.scene.plots))[1][] == 500.0
    @test_throws ArgumentError plot_posterior!(ax, [1.0, 1.0])
end

@testset "plot_spectrum!" begin
    edges = 0.0:100.0:1000.0
    pdfs =
        Dict(:a => Histogram(edges, fill(10.0, 10)), :b => Histogram(edges, fill(5.0, 10)))
    model, bin_edges = build_forward_model(pdfs; e_low = 100, e_high = 900, norm = 1e-3)
    samples = (v = [(a = Float64(a), b = 4.0) for a = 1:10], weight = ones(10))

    # a line for the total and each source, the total in black, with a band each
    fig, ax, _ = fit_axes(; residuals = false)
    bands = plot_spectrum!(ax, samples, model, bin_edges; n = 500)
    @test collect(keys(bands)) == [:total, :a, :b]
    lines = filter(p -> p isa CairoMakie.Lines, ax.scene.plots)
    @test [l.label[] for l in lines] == ["a", "b", "total"]
    @test CairoMakie.to_color(lines[end].color[]) == CairoMakie.to_color(:black)
    @test length(ax.scene.plots) == 6
    # the x axis goes from the first to the last bin edge
    @test ax.finallimits[].origin[1] ≈ 100
    @test ax.finallimits[].widths[1] ≈ 800
    # and the y axis from 0
    @test ax.finallimits[].origin[2] ≈ 0 atol = 1e-12

    grouped =
        plot_spectrum!(ax, samples, model, bin_edges; n = 100, groups = ["all" => r"."])
    @test collect(keys(grouped)) == [:total, :all]

    # a source whose activity is an upper limit is a band from 0, without a line, and as
    # the others with upper_limits = false
    Random.seed!(5)
    with_limit = (
        v = [(a = 5.0 + randn(), b = rand(half_normal_limit(4, 0.9))) for _ = 1:2000],
        weight = ones(2000),
    )
    lines_of(ax) = [p.label[] for p in ax.scene.plots if p isa CairoMakie.Lines]
    _, ax_limit, _ = fit_axes(; residuals = false)
    plot_spectrum!(ax_limit, with_limit, model, bin_edges; n = 1000)
    @test lines_of(ax_limit) == ["a", "total"]
    @test any(p -> p isa CairoMakie.Band && p.label[] == "b", ax_limit.scene.plots)
    _, ax_all, _ = fit_axes(; residuals = false)
    plot_spectrum!(ax_all, with_limit, model, bin_edges; n = 1000, upper_limits = false)
    @test lines_of(ax_all) == ["a", "b", "total"]
end

@testset "plot_posteriors!" begin
    values = Refit.OrderedDict(
        :a => 10 .^ range(-3, 1; length = 100),
        :b => fill(2.0, 100),
        :c => collect(1.0:100.0),
    )
    fig = CairoMakie.Figure()
    ax = CairoMakie.Axis(fig[1, 1])

    # the rows from the top in the order of the values, with the labels given; a violin
    # for each spread of values, a line for one value
    plot_posteriors!(ax, values; labels = Dict(:a => "source a"))
    @test ax.yticks[][1] == [3, 2, 1]
    @test ax.yticks[][2] == ["source a", "b", "c"]
    @test count(p -> p isa CairoMakie.Violin, ax.scene.plots) == 2
    @test count(p -> p isa CairoMakie.LineSegments, ax.scene.plots) == 1
    # a tick at each power of 10 between the smallest and the largest value of all the
    # rows, here 1e-3 to 1e2
    @test ax.xticks[][1] == collect(-3:2)
    violin = first(filter(p -> p isa CairoMakie.Violin, ax.scene.plots))
    @test all(violin.datalimits[] .≈ (-3, 1))

    # the values themselves on a linear axis
    ax_lin = CairoMakie.Axis(fig[1, 2])
    plot_posteriors!(ax_lin, values; log = false, labels = name -> uppercase(string(name)))
    @test ax_lin.yticks[][2] == ["A", "B", "C"]
    violin = first(filter(p -> p isa CairoMakie.Violin, ax_lin.scene.plots))
    @test maximum(violin[2][]) == 10

    # the color of each row, by name
    ax_color = CairoMakie.Axis(fig[1, 3])
    plot_posteriors!(ax_color, values; color = Dict(:c => :black))
    violins = filter(p -> p isa CairoMakie.Violin, ax_color.scene.plots)
    # the outline in the color, the fill in the same color with an opacity of 0.4
    @test CairoMakie.to_color(violins[1].strokecolor[]) == CairoMakie.to_color(:steelblue)
    @test CairoMakie.to_color(violins[2].strokecolor[]) == CairoMakie.to_color(:black)
    @test CairoMakie.to_color(violins[2].color[]) == CairoMakie.to_color((:black, 0.4))
    plot_posteriors!(ax_color, values; color = name -> name == :a ? :red : :blue)
    violins = filter(p -> p isa CairoMakie.Violin, ax_color.scene.plots)
    @test CairoMakie.to_color(violins[3].strokecolor[]) == CairoMakie.to_color(:red)

    # values with units, in the unit of the first row
    ax_units = CairoMakie.Axis(fig[1, 4])
    with_units =
        Refit.OrderedDict(:a => [1.0, 2.0] .* u"kg", :b => [3000.0, 4000.0] .* u"g")
    plot_posteriors!(ax_units, with_units; log = false)
    violins = filter(p -> p isa CairoMakie.Violin, ax_units.scene.plots)
    @test violins[2][2][] ≈ [3.0, 4.0]

    @test_throws ArgumentError plot_posteriors!(ax, Refit.OrderedDict(:a => [0.0, 1.0]))

    # an upper limit, highest at 0, gets an arrow from its 90% quantile to the left edge of
    # the axis; a measured value away from 0 does not, nor anything with
    # upper_limits = false
    Random.seed!(4)
    limit_and_value = Refit.OrderedDict(
        :limit => rand(half_normal_limit(10, 0.9), 10^4),
        :value => rand(truncated(Normal(10, 2); lower = 0), 10^4),
    )
    arrows(ax) = filter(p -> p isa CairoMakie.Lines, ax.scene.plots)
    ax_limit = CairoMakie.Axis(fig[2, 1])
    plot_posteriors!(ax_limit, limit_and_value)
    from, to = only(arrows(ax_limit))[1][]
    @test from ≈ CairoMakie.Point2(log10(quantile(limit_and_value[:limit], 0.9)), 2)
    @test to[1] ≈ ax_limit.finallimits[].origin[1] atol = 1e-3
    ax_none = CairoMakie.Axis(fig[2, 2])
    plot_posteriors!(ax_none, limit_and_value; upper_limits = false)
    @test isempty(arrows(ax_none))
    @test Refit._is_upper_limit(limit_and_value[:limit])
    @test !Refit._is_upper_limit(limit_and_value[:value])
    # values spread evenly from 0 are an upper limit, the same values far from 0 are not
    @test Refit._is_upper_limit(collect(range(0, 1; length = 10^4)))
    @test !Refit._is_upper_limit(collect(range(100, 101; length = 10^4)))
end

@testset "plot_best_fit and plot_parameter_posteriors" begin
    edges = 0.0:100.0:1000.0
    pdfs =
        Dict(:a => Histogram(edges, fill(10.0, 10)), :b => Histogram(edges, fill(5.0, 10)))
    model, bin_edges = build_forward_model(
        pdfs;
        e_low = 100,
        e_high = 900,
        binning = [100:100:400, 600:100:900],
        norm = 1e-3,
    )
    best = (a = 2e4, b = 1e4)
    hists = get_best_fit_histograms(best, model, bin_edges)
    data = counts_to_histogram(round.(model(best)), bin_edges)

    fig = plot_best_fit(data, hists)
    @test fig isa CairoMakie.Figure
    ax = fig.content[1]
    # the default energy range is that of the fitted bins
    @test ax.limits[][1] == (100.0, 900.0)

    groups = ["A" => [:a], "B" => :rest]
    bands = Refit.OrderedDict(
        k => (low = h, high = h) for (k, h) in group_histograms(hists, groups)
    )
    fig = plot_best_fit(
        data,
        hists;
        groups,
        bands,
        colors = Dict("A" => :red),
        exposure = 2.0,
        scale = :linear,
        xlims = (100, 400),
    )
    ax = fig.content[1]
    @test ax.ylabel[] == "Counts / keV / kg / yr"

    # with bins of equal width, counts per bin
    equal_model, equal_edges =
        build_forward_model(pdfs; e_low = 100, e_high = 900, norm = 1e-3)
    fig = plot_best_fit(
        counts_to_histogram(round.(equal_model(best)), equal_edges),
        get_best_fit_histograms(best, equal_model, equal_edges),
    )
    @test fig.content[1].ylabel[] == "Counts / 100 keV"
    @test ax.limits[][1] == (100, 400)
    # 1.2 times the highest bin of the data per keV per exposure: 250 counts in 100 keV
    @test ax.limits[][2][1] == 0
    @test ax.limits[][2][2] ≈ 1.2 * 250 / 100 / 2.0

    Random.seed!(1)
    samples =
        (v = [(a = randn(), b = 1 + randn()) for _ = 1:1000], weight = ones(Int, 1000))
    fig = plot_parameter_posteriors(
        samples;
        best = (a = 0.0, b = 1.0),
        xlabel = name -> "x $name",
    )
    @test fig isa CairoMakie.Figure
    @test fig.content[1].xlabel[] == "x a"
    @test plot_parameter_posteriors(samples, [:b]) isa CairoMakie.Figure
    @test_throws ArgumentError plot_parameter_posteriors(samples, Symbol[])
end

@testset "summed spectra" begin
    edges = 0.0:1000.0:3000.0
    data = Histogram(edges, [5.0, 6.0, 7.0])
    a = Dict(:x => Histogram(edges, [1.0, 2.0, 3.0]))
    b = Dict(
        :x => Histogram(edges, [1.0, 1.0, 1.0]),
        :y => Histogram(edges, [2.0, 2.0, 2.0]),
    )
    # the counts, model and bin edges of the data for the components
    function spectrum(components; kwargs...)
        model, bin_edges = build_forward_model(components; kwargs...)
        return (counts = get_counts(data, bin_edges), model, bin_edges)
    end
    spectrum_a = spectrum(a; e_low = 1000, e_high = 3000)
    spectrum_b = spectrum(b; e_low = 1000, e_high = 3000)
    @test spectrum_a.counts == [6.0, 7.0]
    @test spectrum_a.bin_edges == (low = [1000.0, 2000.0], high = [2000.0, 3000.0])

    total = sum_spectra([spectrum_a, spectrum_b])
    p = (x = 1.0, y = 2.0)
    @test total.counts == [12.0, 14.0]
    @test total.bin_edges == spectrum_a.bin_edges
    @test total.model(p) ≈ [2.0 + 1.0 + 4.0, 3.0 + 1.0 + 4.0]
    parts = total.model(p, Val(:by_component))
    @test keys(parts) == (:x, :y)
    @test parts.x ≈ [3.0, 4.0]
    @test parts.y ≈ [4.0, 4.0]

    other = spectrum(a; e_low = 0, e_high = 3000)
    @test_throws ArgumentError sum_spectra([spectrum_a, other])
    @test_throws ArgumentError sum_spectra([])
end
