using Refit
using StatsBase
using Test

@testset "sum_constrained_activities" begin
    activity = sum_constrained_activities(:total, [:a, :b])
    p = (total = 3.0, w_a = 0.2, w_b = 0.4)
    @test activity[:a](p) ≈ 1.0 atol = 1e-6
    @test activity[:b](p) ≈ 2.0 atol = 1e-6
    @test activity[:a](p) + activity[:b](p) ≈ 3.0 atol = 1e-6
    # all weights 0: finite activities
    @test activity[:a]((total = 3.0, w_a = 0.0, w_b = 0.0)) == 0
end

@testset "scale_component" begin
    edges = 0.0:1000.0:3000.0
    h = Histogram(edges, [1.0, 2.0, 3.0])
    half(E, p) = p.f
    predict(components) =
        first(build_forward_model(components; e_low = 0, e_high = 3000))((a = 2.0, f = 0.5))

    # a histogram keeps the fit parameter with its name as activity, or gets `activity`
    @test predict(Dict(:a => scale_component(h, half))) ≈ [1.0, 2.0, 3.0]
    @test predict(Dict(:b => scale_component(h, half; activity = p -> p.a))) ≈
          [1.0, 2.0, 3.0]

    # an existing analytic function and activity function are kept
    c = (pdf = h, activity = p -> 3 * p.a, analytic = (E, p) -> E / 1000)
    scaled = scale_component(c, half; activity = p -> p.a)
    @test predict(Dict(:b => scaled)) ≈ 0.5 .* predict(Dict(:b => c))

    # an analytic component with no simulation stays without activity
    flat = scale_component((analytic = (E, p) -> 1.0,), half)
    @test keys(flat) == (:analytic,)
    flat_model, _ =
        build_forward_model(Dict(:flat => flat); e_low = 0, e_high = 3000, edges)
    @test flat_model((f = 0.5,)) ≈ [500.0, 500.0, 500.0]

    @test_throws ArgumentError scale_component((activity = p -> 1.0,), half)
end
