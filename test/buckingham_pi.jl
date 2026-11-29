using ModelingToolkit, Test
using DynamicQuantities: @us_str

@testset "Buckingham π examples" begin
    variables = @variables begin
        ρ, [unit = us"g/m^3"]
        μ, [unit = us"g/m/s"]
        u, [unit = us"m/s"]
        ℓ, [unit = us"m"]
    end
    @test isequal(ModelingToolkit.buckingham_pi(variables), [μ / (u * ρ * ℓ)])

    variables = @variables begin
        ℓ, [unit = us"m"]
        g, [unit = 9.8us"m/s^2"]
        m, [unit = us"g"]
        T, [unit = us"s"]
        v, [unit = us"m/s"]
        θ
    end
    @test isequal(ModelingToolkit.buckingham_pi(variables), [g * T^2 / ℓ, v^2 / (g * ℓ), θ])
end
