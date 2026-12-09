using Refit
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
