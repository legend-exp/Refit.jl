# Optional functions that help to build particular models. They are not needed to use
# the rest of the package.

"""
    sum_constrained_activities(total, sources)

The activity functions of `sources` whose activities add up to the fit parameter
`total`. Each source has a weight, the fit parameter `w_<source>`, and the activity
`total * w_<source> / sum(w)`. Only the ratios of the weights matter. Returns a
dictionary from each source to its activity as a function of the fit parameters `p`,
for the `activity` of its component.

A small number (1e-7) is added to the sum of the weights, so that the activities stay
finite when all weights are 0.
"""
function sum_constrained_activities(total::Symbol, sources::AbstractVector{Symbol})
    weight = (p, s) -> getproperty(p, Symbol("w_", s))
    weight_sum = p -> sum(weight(p, s) for s in sources) + 1e-7
    return Dict(
        s => (p -> getproperty(p, total) * weight(p, s) / weight_sum(p)) for s in sources
    )
end
