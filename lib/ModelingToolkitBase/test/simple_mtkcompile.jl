using ModelingToolkitBase
using ModelingToolkitBase: t_nounits as t, D_nounits as D

@testset "User-provided `observed` is respected" begin
    @variables x(t) y(t) z(t)
    @mtkcompile sys = System([D(x) ~ 2x, z ~ y + x], t; observed = [y ~ 2x + 3])
    @test length(equations(sys)) == 1
    @test isequal(observed(sys), [y ~ 2x + 3, z ~ y + x])

    @testset "In nonlinear system" begin
        @variables X1(t) X2(t) X3(t)
        @parameters Γ[1:1] k1 k2 k3 k4
        nleqs = [
            0 ~ -k1 * X1 + k2 * X2 - k3 * X2 * X1 + (1 // 2) * k4 * (X3^2),
            0 ~ k1 * X1 - k2 * X2 - k3 * X2 * X1 + (1 // 2) * k4 * (X3^2),
        ]
        @mtkcompile sys = System(nleqs; observed = [X3 ~ Γ[1] - X1 - X2])
        @test issetequal(equations(sys), nleqs)
        @test isequal(only(observed(sys)), X3 ~ Γ[1] - X1 - X2)
    end
end

@testset "Isolate a linear derivative on the left-hand side" begin
    @variables x(t) y(t)
    @parameters p d

    @mtkcompile sys = System([D(x) / 2 ~ p - d * x], t)
    @test isequal(only(equations(sys)), D(x) ~ (p - d * x) / (1 // 2))

    D2 = Differential(t, 2)
    @mtkcompile scaled = System([D2(x) / 2 ~ p - D(x)], t)
    @mtkcompile explicit = System([D2(x) ~ (p - D(x)) / (1 // 2)], t)
    @test isequal(equations(scaled), equations(explicit))

    @named nonlinear = System([D(x)^2 ~ p], t)
    @test_throws ArgumentError mtkcompile(nonlinear)

    @named coupled = System([D(x) + D(y) ~ p, y ~ x], t)
    @test_throws ArgumentError mtkcompile(coupled)

    @named repeated = System([D(x) / 2 ~ D(x) + p], t)
    @test_throws ArgumentError mtkcompile(repeated)

    @mtkcompile residual = System([D(x) ~ p, D(x) / 2 ~ y], t)
    @test isequal(first(equations(residual)), D(x) ~ p)
    @test isequal(last(equations(residual)), 0 ~ y - p / 2)
end
