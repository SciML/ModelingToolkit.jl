using ModelingToolkit, Test
using DynamicQuantities: @u_str, @us_str, dimension
using LinearAlgebra: I, rank
using DynamicQuantities: Dimensions, Quantity
using ModelingToolkitBase: VariableUnit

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

@testset "Buckingham π group with large powers" begin
    variables = @variables begin
        d, [unit = us"m^300"]
        e, [unit = us"m^301"]
    end
    group = only(ModelingToolkit.buckingham_pi(variables))
    @test isequal(group, d^301 / e^300)
end

@testset "Buckingham π input collections" begin
    variables = @variables a [unit = us"m"] b [unit = us"m"]
    @test isequal(ModelingToolkit.buckingham_pi(Tuple(variables)), [a / b])
    @test_throws ArgumentError ModelingToolkit.buckingham_pi(reshape(variables, 1, 2))
    @test_throws ArgumentError("buckingham_pi requires distinct variables and received a more than once") ModelingToolkit.buckingham_pi([a, a])
    @test_throws ArgumentError ModelingToolkit.buckingham_pi((a, Symbolics.unwrap(a)))
    @variables y z[1:2]
    @test_throws ArgumentError ModelingToolkit.buckingham_pi([y, 0])
    @test_throws ArgumentError ModelingToolkit.buckingham_pi((y, a + b))
    @test_throws ArgumentError ModelingToolkit.buckingham_pi((y, z))
end

@testset "Buckingham π unsupported symbolic variant" begin
    @syms s vartype = SafeReal
    @test_throws ArgumentError ModelingToolkit.buckingham_pi([s])
end

@testset "Buckingham π input representations" begin
    @variables a [unit = us"m"] b [unit = us"cm"] y
    raw_a, raw_b = Symbolics.unwrap.((a, b))
    for (description, variables, expected) in (
            ("Unwrapped vector", [raw_a, raw_b], [a / b]),
            ("Unwrapped tuple", (raw_a, raw_b), [a / b]),
            ("Mixed tuple", (a, raw_b), [a / b]),
            ("Unitless unwrapped singleton", [Symbolics.unwrap(y)], [y]),
        )
        @testset "$description" begin
            @test isequal(ModelingToolkit.buckingham_pi(variables), expected)
        end
    end
end

struct BuckinghamRecord
    leaf::Float64
end
@symstruct BuckinghamRecord

@testset "Buckingham π scalar record fields" begin
    @variables rec::BuckinghamRecord x [unit = us"m"]
    # Use the accessor for rec.leaf directly to avoid the generated getproperty method.
    leaf = Symbolics.SymbolicGetproperty{BuckinghamRecord, :leaf}()(rec)
    @test isequal(ModelingToolkit.buckingham_pi([leaf]), [leaf])

    leaf = Symbolics.setmetadata(leaf, VariableUnit, us"cm")
    @test isequal(ModelingToolkit.buckingham_pi([leaf, x]), [leaf / x])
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
    @testset "Integer-backed symbolic centimetres" begin
        variables = @variables a [unit = Quantity(1, dimension(us"cm"))] b [unit = u"m"]
        test_ratio_basis(variables, [1 1])
    end

    @testset "SI expansion of compound symbolic units" begin
        wide_length = Quantity(1.0, Dimensions{Rational{BigInt}}(length = 100_000))
        @variables c [unit = us"m^50000*cm^50000"] w [unit = wide_length]
        @test_throws ArgumentError("The symbolic unit of c expands inexactly to SI dimensions") ModelingToolkit.buckingham_pi([c, w])
        @variables indexed[1:2] [unit = us"m^50000*cm^50000"]
        @test_throws ArgumentError("The symbolic unit of indexed expands inexactly to SI dimensions") ModelingToolkit.buckingham_pi([indexed[2], w])

        # The same expansion fits at 40_000 + 40_000.
        exact_length = Quantity(1.0, Dimensions{Rational{BigInt}}(length = 80_000))
        @variables a [unit = us"m^40000*cm^40000"] b [unit = exact_length]
        test_ratio_basis([a, b], BigInt[80_000 80_000])
    end

    @testset "Indexed variable unit inheritance" begin
        @variables indexed[1:2] [unit = us"m"] x [unit = us"cm"]
        @test isequal(ModelingToolkit.buckingham_pi([indexed[2], x]), [indexed[2] / x])
    end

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

    @testset "Independent dimensions" begin
        variables = @variables x [unit = us"m"] t [unit = us"s"]
        @test isempty(ModelingToolkit.buckingham_pi(variables))
    end
end
