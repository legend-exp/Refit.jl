using Random
using Refit
using StatsBase
using Test

@testset "generate_fake_data" begin
    prediction = Histogram(0.0:100.0:400.0, [0.0, 50.0, 1e4, 0.0])
    fake = generate_fake_data(prediction; rng = Xoshiro(1))
    @test fake.edges == prediction.edges
    @test all(isinteger, fake.weights)
    # bins predicted empty stay empty
    @test fake.weights[[1, 4]] == [0.0, 0.0]
    @test abs(fake.weights[3] - 1e4) < 5 * sqrt(1e4)

    # the same random numbers give the same data
    @test generate_fake_data(prediction; rng = Xoshiro(1)).weights == fake.weights
    # twice the livetime, twice the counts on average
    double = generate_fake_data(prediction; rng = Xoshiro(2), livetime_factor = 2)
    @test abs(double.weights[3] - 2e4) < 5 * sqrt(2e4)

    @test_throws ArgumentError generate_fake_data(prediction; livetime_factor = -1)
end
