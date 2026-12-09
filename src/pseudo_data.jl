"""
    generate_fake_data(prediction; rng = Random.default_rng(), norm_factor = 1)

Draw a fake measured spectrum from `prediction`, a `Histogram` of the expected counts,
for example `get_best_fit_histograms(best, model, bin_edges)[:total]`. The counts in
each bin are drawn from a Poisson distribution with mean `norm_factor` times the
prediction, for example `norm_factor = 2` for twice the livetime. Bins that are predicted
empty, such as a blinded region or the bins outside the fit, stay empty.

The result has the bins of `prediction`, so it can only be fitted with the same bins.
"""
function generate_fake_data(
    prediction::Histogram{<:Real,1};
    rng::Random.AbstractRNG = Random.default_rng(),
    norm_factor::Real = 1,
)
    norm_factor >= 0 || throw(ArgumentError("norm_factor cannot be negative"))
    mean = norm_factor .* prediction.weights
    return Histogram(
        prediction.edges[1],
        Float64.(rand.(rng, Distributions.Poisson.(mean))),
    )
end
