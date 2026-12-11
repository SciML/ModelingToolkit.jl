using ModelingToolkit, Test
using ModelingToolkit: D_nounits as D, t_nounits as t
using Symbolics
using Symbolics.DomainSets: ClosedInterval
using StaticArrays

array_total(a::AbstractVector) = sum(a)
@register_symbolic array_total(a::AbstractVector)

rhs(eq) = simplify(eq.rhs)

@testset "input_affine_form" begin
    # Test with simple linear system
    @testset "Simple linear system" begin
        @variables x1 x2 u1 u2
        state = [x1, x2]
        inputs = [u1, u2]

        eqs = D.(state) .~ [
            -x1 + 2 * x2 + u1,
            x1 * x2 - x2 + u1 + 2 * u2,
        ]

        f, g = input_affine_form(eqs, inputs)

        # Verify reconstruction
        eqs_reconstructed = f + g * inputs
        @test isequal(Symbolics.simplify.(eqs_reconstructed), rhs.(eqs))

        # Check dimensions
        @test length(f) == length(eqs)
        @test size(g) == (length(eqs), length(inputs))
    end

    # Test with Segway dynamics example
    @testset "Segway dynamics" begin
        # Segway parameters
        grav = 9.81
        R = 0.195
        M = 2 * 2.485
        Jc = 2 * 0.0559
        L = 0.169
        m = 44.798
        Jg = 3.836
        m0 = 52.71
        J0 = 5.108
        Km = 2 * 1.262
        bt = 2 * 1.225

        # Dynamics of Segway in Euler-Lagrange form
        Dq(q) = [m0 m * L * cos(q[2]); m * L * cos(q[2]) J0]
        function H(q, q̇)
            return SA[
                -m * L * sin(q[2]) * q̇[2] + bt * (q̇[1] - R * q̇[2]) / R,
                -m * grav * L * sin(q[2]) - bt * (q̇[1] - R * q̇[2]),
            ]
        end
        B(q) = SA[Km / R, -Km]

        # Convert to control affine form
        function f_seg(x)
            q, q̇ = x[SA[1, 2]], x[SA[3, 4]]
            return [q̇; -Dq(q) \ H(q, q̇)]
        end
        function g_seg(x)
            q, q̇ = x[SA[1, 2]], x[SA[3, 4]]
            return [SA[0, 0]; Dq(q) \ B(q)]
        end

        # Trace dynamics symbolically
        @variables q1 q2 qd1 qd2 u
        x = [q1; q2; qd1; qd2]
        inputs = [u]
        eqs = D.(x) .~ f_seg(x) + g_seg(x) * u

        # Extract control-affine form
        fe, ge = input_affine_form(eqs, inputs)

        # Compare against the numerical drift and gain.
        f2, _ = build_function(fe, x, expression = false)
        g2, _ = build_function(ge, x, expression = false)

        for i in 1:10
            x_val = rand(length(x))
            @test f2(x_val) ≈ f_seg(x_val) rtol = 1.0e-10
            @test g2(x_val) ≈ g_seg(x_val) rtol = 1.0e-10
        end
    end

    # Test with multiple inputs
    @testset "Multiple inputs" begin
        @variables x1 x2 x3 u1 u2
        state = [x1, x2, x3]
        inputs = [u1, u2]

        eqs = D.(state) .~ [
            x2,
            x3,
            -x1 - 2 * x2 - x3 + u1 + 3 * u2,
        ]

        f, g = input_affine_form(eqs, inputs)

        # Expected results
        f_expected = [x2, x3, -x1 - 2 * x2 - x3]
        g_expected = [0 0; 0 0; 1 3]

        @test isequal(Symbolics.simplify.(f), Symbolics.simplify.(f_expected))

        # Test g matrix elements
        for i in 1:size(g, 1), j in 1:size(g, 2)

            @test isequal(Symbolics.simplify(g[i, j]), g_expected[i, j])
        end
    end

    # Test with nonlinear state dynamics
    @testset "Nonlinear state dynamics" begin
        @variables x1 x2 u
        state = [x1, x2]
        inputs = [u]

        eqs = D.(state) .~ [
            x2,
            -sin(x1) - x2 + u,
        ]

        f, g = input_affine_form(eqs, inputs)

        # Expected results
        f_expected = [x2, -sin(x1) - x2]
        g_expected = reshape([0, 1], 2, 1)

        @test isequal(Symbolics.simplify.(f), Symbolics.simplify.(f_expected))
        @test isequal(g, g_expected)
    end

    @testset "Jointly affine dynamics" begin
        @variables x y u v
        inputs = [u, v]
        dynamics = [sin(x) + (x + 2) * u - 3 * v, x * y + 4 * v]
        eqs = D.([x, y]) .~ dynamics
        f, g = input_affine_form(eqs, inputs)
        @test all(iszero, simplify.(f + g * inputs - dynamics; expand = true))
    end

    @testset "Input dependence" begin
        @variables x u v
        @test_throws "The system is not affine in the inputs" input_affine_form([D(x) ~ u * v], [u, v])
        @test_throws "The system is not affine in the inputs" input_affine_form([D(x) ~ ifelse(u > 0, u, 0)], [u])
        @test_throws "The system is not affine in the inputs" input_affine_form([D(x) ~ ifelse(u > 0, 1, -1)], [u])

        # These complementary branches sum to u if Symbolics can simplify them.
        branches = ifelse(u > 0, u, 0) + ifelse(u > 0, 0, u)
        result = try
            input_affine_form([D(x) ~ branches], [u])
        catch err
            err
        end
        if result isa Exception
            @test result == ErrorException("The system is not affine in the inputs.")
        else
            @test isequal(result, ([0], ones(Int, 1, 1)))
        end

        f, g = input_affine_form([D(x) ~ ifelse(x > 0, u, 0)], [u])
        @test iszero(only(f))
        @test isequal(only(g), ifelse(x > 0, 1, 0))

        f, g = input_affine_form([D(x) ~ u * (u + x) - u^2], [u])
        @test iszero(only(f))
        @test isequal(only(g), x)
    end

    @testset "Reconstruction after expansion" begin
        @variables x y u
        sign = ifelse(x > 0, 1, -1)
        dynamics = sign * (ifelse(x > 0, u + 1, u - 1) - u)

        result = try
            input_affine_form([D(y) ~ dynamics], [u])
        catch err
            err
        end
        if result isa Exception
            @test result == ErrorException("The system is not affine in the inputs.")
        else
            f, g = result
            @test iszero(only(g))
        end

        for x_value in (-1, 1)
            point = Dict(x => x_value, u => 2)
            @test Symbolics.value(substitute(dynamics, point; fold = Val(true))) == 1
            if !(result isa Exception)
                f, g = result
                reconstruction = only(f) + only(g) * u
                @test Symbolics.value(substitute(reconstruction, point; fold = Val(true))) == 1
            end
        end
    end

    @testset "Reconstruction above branch thresholds" begin
        @variables x y u
        b = ifelse(x > 10, 2, 1)
        rhs = b * (ifelse(x > 10, u + 2, u + 1) - u)
        points = ((20, 0), (20, 20), (0, 0), (0, 20))

        @testset "$label" for (label, dynamics, expected) in (
                ("State threshold", rhs, (4, 4, 1, 1)),
                ("State and input thresholds", ifelse(u > 10, rhs, b), (2, 4, 1, 1)),
            )
            result = try
                input_affine_form([D(y) ~ dynamics], [u])
            catch err
                err
            end
            reconstruction = if result isa Exception
                @test result == ErrorException("The system is not affine in the inputs.")
                nothing
            else
                f, g = result
                only(f) + only(g) * u
            end

            for ((x_value, u_value), expected_value) in zip(points, expected)
                point = Dict(x => x_value, u => u_value)
                @test Symbolics.value(substitute(dynamics, point; fold = Val(true))) == expected_value
                if reconstruction !== nothing
                    @test Symbolics.value(substitute(reconstruction, point; fold = Val(true))) == expected_value
                end
            end
        end
    end

    @testset "Array equations" begin
        @variables X(t)[1:2] Y(t)[1:2] u(t)
        y = Symbolics.scalarize(Y)

        f, g = input_affine_form([D(X) ~ Y], [u])
        @test isequal(f, y)
        @test isequal(g, zeros(Int, 2, 1))

        f, g = input_affine_form([D(X) ~ Y * u], [u])
        @test isequal(f, [0, 0])
        @test isequal(g, reshape(y, 2, 1))
    end

    @testset "Indexed inputs" begin
        @variables x U[1:3] i::Int
        inputs = [U[1]]
        @test_throws "The system is not affine in the inputs" input_affine_form(
            [D(x) ~ ifelse(Num(U[i]) > 0, U[1], 0)], inputs
        )

        for array in (U, U[1:2])
            @test_throws "The system is not affine in the inputs" input_affine_form(
                [D(x) ~ ifelse(array_total(array) > 0, U[1], 0)], inputs
            )
        end

        f, g = input_affine_form([D(x) ~ U[2] + U[1]], inputs)
        @test isequal(f, [U[2]])
        @test isequal(only(g), 1)
    end

    @testset "Integral bounds" begin
        @variables x y u s
        @test_throws "Expected an explicit differential equation" input_affine_form(
            [D(x) ~ Integral(s in ClosedInterval(0, D(y)))(s)], Num[]
        )
        @test_throws "The system is not affine in the inputs" input_affine_form(
            [D(x) ~ Integral(s in ClosedInterval(0, u^2))(s)], [u]
        )

        integral = Integral(s in ClosedInterval(0, x))(s)
        f, g = input_affine_form([D(x) ~ integral + u], [u])
        @test isequal(f, [integral])
        @test isequal(only(g), 1)
    end

    @testset "Symbolic inputs" begin
        @variables x
        @test_throws ArgumentError("Expected symbolic input variables.") input_affine_form([D(x) ~ 2], [2])
    end

    @testset "Higher-order equation" begin
        @variables x(t) u(t)
        f, g = input_affine_form([D(D(x)) ~ -x + u], [u])
        @test isequal(f, [-x])
        @test isequal(only(g), 1)
    end

    @testset "Empty equations or inputs" begin
        @variables x u

        f, g = input_affine_form([D(x) ~ x], [])
        @test isequal(f, [x])
        @test size(g) == (1, 0)

        f, g = input_affine_form([], [u])
        @test isempty(f)
        @test size(g) == (0, 1)
    end

    @testset "Requires explicit differential equations" begin
        @variables x y u
        for eq in [D(x) + u^2 ~ 0, 2 * D(x) ~ u, u ~ D(x), x ~ u, D(x + y) ~ u, D(x) ~ D(y)]
            @testset "$eq" begin
                @test_throws "Expected an explicit differential equation" input_affine_form([eq], [u])
            end
        end
    end
end
