using ModelingToolkit, Test
using DynamicQuantities: @u_str, @us_str, dimension, ulength
using LinearAlgebra: I, rank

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

@testset "Validation of Buckingham π groups" begin
    variables = @variables begin
        d, [unit = us"m^300"]
        e, [unit = us"m^301"]
        y
    end
    group = only(ModelingToolkit.buckingham_pi(variables[1:2]))
    @test isequal(group, d^301 / e^300)
    @test dimension(ModelingToolkit.get_unit(group)) == dimension(u"1")
    @test ModelingToolkit.validate(y ~ group) === true
end

@testset "Product dimensions exceed the default width" begin
    @variables a [unit = us"m^50000"] b [unit = us"m^50000"]
    @test Rational{BigInt}(ulength(ModelingToolkit.get_unit(a * b))) == 100_000
end

@testset "Buckingham π input collections" begin
    variables = @variables a [unit = us"m"] b [unit = us"m"]
    @test isequal(ModelingToolkit.buckingham_pi(Tuple(variables)), [a / b])
    @test_throws ArgumentError ModelingToolkit.buckingham_pi(reshape(variables, 1, 2))
    @test_throws ArgumentError("buckingham_pi requires distinct variables and received a more than once") ModelingToolkit.buckingham_pi([a, a])
    @test_throws ArgumentError ModelingToolkit.buckingham_pi((a, Symbolics.unwrap(a)))
end

function monomial_exponent(group, variables, index)
    # Evaluate at 2 for this variable and 1 for every other variable.
    values = Dict(v => (big(i == index ? 2 : 1) // 1) for (i, v) in enumerate(variables))
    evaluated = Symbolics.value(substitute(group, values; fold = Val(true)))
    num, den = numerator(evaluated), denominator(evaluated)
    @test ispow2(num) && ispow2(den)
    return ndigits(num; base = 2) - ndigits(den; base = 2)
end

function test_ratio_basis(
        variables, dimensions, expected_exponents = [zeros(Int, length(variables) - 2); 1; -1]
    )
    groups = ModelingToolkit.buckingham_pi(variables)
    @test length(groups) == 1
    exponents = [
        monomial_exponent(group, variables, i)
            for i in eachindex(variables), group in groups
    ]
    @test rank(exponents) == 1
    @test all(iszero, dimensions * exponents)
    ratio_exponents = reshape(expected_exponents, :, 1)
    return @test exponents == ratio_exponents || exponents == -ratio_exponents
end

@testset "Buckingham π regression" begin
    @testset "Eight high-power quantities" begin
        variables = @variables begin
            a, [unit = us"m^64"]
            b, [unit = us"kg^64"]
            c, [unit = us"s^64"]
            d, [unit = us"A^64"]
            e, [unit = us"K^64"]
            f, [unit = us"cd^64"]
            g, [unit = us"mol^64"]
            h, [unit = us"mol^64"]
        end
        dimensions = hcat(64 * Matrix{BigInt}(I, 7, 7), [zeros(BigInt, 6); 64])
        test_ratio_basis(variables, dimensions)
    end

    @testset "Two identical fractional dimensions" begin
        variables = @variables begin
            g, [unit = us"mol"^(1 // 2)]
            h, [unit = us"mol"^(1 // 2)]
        end
        test_ratio_basis(variables, Rational{BigInt}[1 // 2 1 // 2])
    end

    @testset "Distinct fractional dimensions" begin
        variables = @variables begin
            g, [unit = us"m"^(1 // 2)]
            h, [unit = us"m"^(3 // 4)]
        end
        test_ratio_basis(variables, Rational{BigInt}[1 // 2 3 // 4], [3, -2])
    end

    @testset "Empty input" begin
        @test isempty(ModelingToolkit.buckingham_pi(Num[]))
    end
end
