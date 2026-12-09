# Convenience functions for common models

These functions are optional. They are not needed to build or fit a model: they make
some common models simpler to write. Each one returns plain inputs of the rest of the
package, such as a component or the activity functions of components, so a model can
always be written without them.

## Sources with a shared total activity

Several sources can share a total activity, for example when the fit can only measure
their sum. [`sum_constrained_activities`](@ref) gives each source a weight, the fit
parameter `w_<source>`, and the activity `total * w_<source> / sum(w)`:

```julia
activity = sum_constrained_activities(:K42_total, [:K42_nplus, :K42_pplus])
components[:K42_nplus] = (pdf = h_nplus, activity = activity[:K42_nplus])
components[:K42_pplus] = (pdf = h_pplus, activity = activity[:K42_pplus])
```

The fit parameters are then `K42_total`, `w_K42_nplus` and `w_K42_pplus`. Only the
ratios of the weights matter, so their priors can be any range of positive numbers, for
example `0 .. 1`. [`get_priors`](@ref) skips these components, like all components with
an activity function.

## Scaling a component

[`scale_component`](@ref) multiplies the spectrum of a component by an analytic function
of the energy and the fit parameters, and keeps its activity. For example, a cut keeps a
fraction `eff` of the events of a source, and the other events go to a second spectrum.
A plain histogram has no activity function, so its copy under a new name needs one:

```julia
components[:K42_holder] = scale_component(h_K42, (E, p) -> p.eff)
components[:K42_holder_cut] =
    scale_component(h_K42_cut, (E, p) -> 1 - p.eff; activity = p -> p.K42_holder)
```

## Functions on this page

```@docs
sum_constrained_activities
scale_component
```
