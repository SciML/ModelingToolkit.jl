using ModelingToolkit, Test
using ModelingToolkit: t_nounits as t, D_nounits as D
using Symbolics
using StaticArrays
using ForwardDiff
using Symbolics.DomainSets: ClosedInterval

# Evaluate the expressions `exprs` at the values `vals` of the variables.
function evaluate(exprs, vals)
    return [Symbolics.value(Symbolics.substitute(e, vals; fold = Val(true))) for e in exprs]
end

# The reconstruction f + g*u agrees with the right-hand sides at random values.
function test_reconstruction(eqs, f, g, vars, inputs; n = 5)
    for _ in 1:n
        vals = Dict(v => randn() for v in [vars; inputs])
        uvals = [vals[v] for v in inputs]
        @test evaluate(f, vals) + evaluate(g, vals) * uvals ≈
            evaluate([eq.rhs for eq in eqs], vals) rtol = 1.0e-10
    end
    return
end

@testset "input_affine_form" begin
    @testset "Simple system" begin
        @variables x1(t) x2(t) u1(t) u2(t)
        inputs = [u1, u2]
        eqs = [
            D(x1) ~ -x1 + 2 * x2 + u1
            D(x2) ~ x1 * x2 - x2 + u1 + 2 * u2
        ]
        f, g = input_affine_form(eqs, inputs)
        @test isequal(simplify.(f + g * inputs), simplify.([eq.rhs for eq in eqs]))
        @test length(f) == 2
        @test size(g) == (2, 2)
        @test isequal(g, Num[1 0; 1 2])
        test_reconstruction(eqs, f, g, [x1, x2], inputs)
    end

    @testset "Multiple inputs" begin
        @variables x1(t) x2(t) x3(t) u1(t) u2(t)
        eqs = D.([x1, x2, x3]) .~ [x2, x3, -x1 - 2 * x2 - x3 + u1 + 3 * u2]
        f, g = input_affine_form(eqs, [u1, u2])
        @test isequal(simplify.(f), simplify.([x2, x3, -x1 - 2 * x2 - x3]))
        @test isequal(g, Num[0 0; 0 0; 1 3])
    end

    @testset "Nonlinear state dynamics" begin
        @variables x1(t) x2(t) u(t)
        eqs = D.([x1, x2]) .~ [x2, -sin(x1) - x2 + u]
        f, g = input_affine_form(eqs, [u])
        @test isequal(simplify.(f), simplify.([x2, -sin(x1) - x2]))
        @test isequal(g, reshape(Num[0, 1], 2, 1))
    end

    @testset "Gain depending on the state variables" begin
        @variables x(t) y(t) u(t) v(t)
        eqs = [D(x) ~ sin(x) + (x + 2) * u - 3v, D(y) ~ x * y + 4v]
        f, g = input_affine_form(eqs, [u, v])
        test_reconstruction(eqs, f, g, [x, y], [u, v])
        vals = Dict(x => 0.5, y => -2.0)
        @test evaluate(g, vals) ≈ [2.5 -3; 0 4]
        # Terms that cancel
        eqs = [D(x) ~ u * (u + x) - u^2]
        f, g = input_affine_form(eqs, [u])
        @test isequal(simplify.(f), Num[0])
        @test isequal(simplify.(g), reshape(Num[x], 1, 1))
    end

    @testset "Conditional expressions" begin
        @variables x(t) u(t)
        eqs = [D(x) ~ -x + ifelse(x > 0, u, 0)]
        f, g = input_affine_form(eqs, [u])
        test_reconstruction(eqs, f, g, [x], [u])
        @test evaluate(g, Dict(x => 1.0)) == reshape([1.0], 1, 1)
        @test evaluate(g, Dict(x => -1.0)) == reshape([0.0], 1, 1)
        eqs = [D(x) ~ 2 * ifelse(x > 0, x + 3u, -u) + u]
        f, g = input_affine_form(eqs, [u])
        test_reconstruction(eqs, f, g, [x], [u])
        @test evaluate(g, Dict(x => 1.0)) == reshape([7.0], 1, 1)
        @test evaluate(g, Dict(x => -1.0)) == reshape([-1.0], 1, 1)
    end

    @testset "Shared subexpressions" begin
        @variables x(t) u(t)
        r = unwrap(x)
        for i in 1:16
            r = unwrap(sin(r) + cos(r))
        end
        visits = 0
        ModelingToolkit._any_subexpression(r) do e
            visits += 1
            nothing
        end
        @test visits < 5000

        r = x
        for i in 1:10
            r = sin(r) + cos(r)
        end
        eqs = [D(x) ~ r + u]
        f, g = input_affine_form(eqs, [u])
        @test isequal(g, Num[1;;])
        test_reconstruction(eqs, f, g, [x], [u]; n = 2)

        r = u
        for i in 1:12
            r = ifelse(x > i, r + 1, r - 1)
        end
        eqs = [D(x) ~ r]
        f, g = input_affine_form(eqs, [u])
        test_reconstruction(eqs, f, g, [x], [u]; n = 2)
    end

    @testset "Input-independent factors stay compact" begin
        @variables x(t) u(t) X(t)[1:8]
        z = sum(Symbolics.scalarize(X))
        factor = z^4
        eqs = [D(x) ~ u * factor]
        f, g = input_affine_form(eqs, [u])
        @test isequal(g[1, 1], factor)
        @test length(string(g[1, 1])) < 1000
        @test isequal(f, Num[0])
        test_reconstruction(eqs, f, g, [x; Symbolics.scalarize(X)], [u]; n = 2)
    end

    @testset "Equations that are not affine in the inputs" begin
        @variables x(t) u(t) v(t)
        for rhs in [
                u * v, u^2, sin(u), 1 / (1 + u), ifelse(u > 0, u, 0),
                ifelse(u > 0, 1, -1), ifelse(x > 0, u^2, u),
            ]
            @test_throws ArgumentError input_affine_form([D(x) ~ rhs], [u, v])
        end
    end

    @testset "Equations that are not of the form D(x) ~ F(x, u)" begin
        @variables x(t) u(t)
        @test_throws ArgumentError input_affine_form([D(x) + u^2 ~ 0], [u])
        @test_throws ArgumentError input_affine_form([2 * D(x) ~ u], [u])
        @test_throws ArgumentError input_affine_form([u ~ D(x)], [u])
        @test_throws ArgumentError input_affine_form([x ~ u], [u])
    end

    @testset "Empty equations and inputs" begin
        @variables x(t) u(t)
        f, g = input_affine_form(Equation[], [u])
        @test isempty(f)
        @test f isa Vector{Num}
        @test g isa Matrix{Num}
        @test size(g) == (0, 1)
        @test isempty(f + g * [u])
        f, g = input_affine_form([D(x) ~ -x], Num[])
        @test isequal(f, Num[-x])
        @test size(g) == (1, 0)
        @test g isa Matrix{Num}
        @test isequal(f + g * Num[], Num[-x])
        f, g = input_affine_form(Equation[], Num[])
        @test isempty(f)
        @test f isa Vector{Num}
        @test g isa Matrix{Num}
        @test size(g) == (0, 0)
        @test isempty(f + g * Num[])
    end

    @testset "Inlined linear system of equations" begin
        @variables x(t) = 0.0 y1(t) y2(t) y3(t) u(t) [input = true]
        @parameters a = 2.0
        # The coefficients depend on the state variable, so that the linear system of
        # equations in y is not solved by tearing but inlined by `mtkcompile`.
        @named sys = System(
            [
                D(x) ~ -x + y1 + y2 * x + y3
                (2 + cos(x)) * y1 + a * y2 ~ u + x
                y1 + (2 + sin(x)) * y2 + x * y3 ~ sin(x)
                x^2 * y2 + (3 + cos(x)) * y3 ~ 2u
            ], t
        )
        reassemble_alg = StructuralTransformations.DefaultReassembleAlgorithm(;
            inline_linear_sccs = true, analytical_linear_scc_limit = 1
        )
        ssys = mtkcompile(sys; inputs = [u], reassemble_alg)
        eqs = full_equations(ssys)
        @test length(eqs) == 1
        @test occursin("safe_ldiv", string(eqs[1].rhs))
        f, g = input_affine_form(eqs, [ssys.u])
        @test size(g) == (1, 1)
        function reference(xv, uv, av)
            Y = [2 + cos(xv) av 0; 1 2 + sin(xv) xv; 0 xv^2 3 + cos(xv)]
            y = Y \ [uv + xv, sin(xv), 2uv]
            return -xv + y[1] + y[2] * xv + y[3]
        end
        fn = build_function(f, [ssys.x], [ssys.a]; expression = Val(false))[1]
        gn = build_function(g, [ssys.x], [ssys.a]; expression = Val(false))[1]
        for (xv, uv, av) in [(0.3, -1.2, 2.0), (-0.7, 0.4, 0.5)]
            @test only(fn([xv], [av])) ≈ reference(xv, 0.0, av) rtol = 1.0e-10
            @test only(fn([xv], [av]) + gn([xv], [av]) * [uv]) ≈ reference(xv, uv, av) rtol = 1.0e-10
        end
        # A right-hand side that is not affine in the input
        @named sys2 = System(
            [
                D(x) ~ -x + y1 + y2 * x + y3
                (2 + cos(x)) * y1 + a * y2 ~ u^2 + x
                y1 + (2 + sin(x)) * y2 + x * y3 ~ sin(x)
                x^2 * y2 + (3 + cos(x)) * y3 ~ 2u
            ], t
        )
        ssys2 = mtkcompile(sys2; inputs = [u], reassemble_alg)
        @test_throws ArgumentError input_affine_form(full_equations(ssys2), [ssys2.u])

        # Coefficients that depend on parameters only. The right-hand side contains the
        # elements of the solution in the numerator of a quotient, and is affine in the
        # state variable as well as in the input.
        @parameters b = 3.0 c = 0.5
        @named sys3 = System(
            [
                D(x) ~ -x + y1 + y2 + y3
                a * y1 + y2 + c * y3 ~ u + x
                y1 + b * y2 + y3 ~ 2x
                c * y1 + y2 + a * y3 ~ u
            ], t
        )
        ssys3 = mtkcompile(sys3; inputs = [u], reassemble_alg)
        eqs3 = full_equations(ssys3)
        @test occursin("safe_ldiv", string(eqs3[1].rhs))
        f3, g3 = input_affine_form(eqs3, [ssys3.x, ssys3.u])
        Y = [2.0 1 0.5; 1 3 1; 0.5 1 2]
        pmap = Dict(ssys3.a => 2.0, ssys3.b => 3.0, ssys3.c => 0.5)
        val(e) = Symbolics.value(substitute(e, pmap; fold = Val(true)))
        @test val(g3[1, 1]) ≈ sum(Y \ [1.0, 2, 0]) - 1 rtol = 1.0e-10
        @test val(g3[1, 2]) ≈ sum(Y \ [1.0, 0, 1]) rtol = 1.0e-10
        @test abs(val(f3[1])) < 1.0e-12
    end

    @testset "Array variables" begin
        @variables x(t) X(t)[1:2] U(t)[1:2]
        f, g = input_affine_form([D(x) ~ sum(U)], U)
        @test isequal(g, Num[1 1])
        @test_throws ArgumentError input_affine_form([D(x) ~ sum(U)^2], [U[1]])
        f, g = input_affine_form([D(X) ~ -X + U], U)
        @test isequal(g, Num[1 0; 0 1])
        @test isequal(f, Num[-X[1], -X[2]])
        @test_throws ArgumentError input_affine_form([D(x * X[1]) ~ U[1]], U)
        # A raw broadcast of equations, as opposed to a collected one
        @variables XM(t)[1:2, 1:2] UM(t)[1:2, 1:2]
        fb, gb = input_affine_form(D.(XM) .~ (-XM + UM), UM)
        fc, gc = input_affine_form(collect(D.(XM) .~ (-XM + UM)), UM)
        @test isequal(fb, fc) && isequal(gb, gc)
        @test isequal(gb, Num[1 0 0 0; 0 1 0 0; 0 0 1 0; 0 0 0 1])
    end

    @testset "Linear systems of equations" begin
        @variables x(t) y(t) z(t) v(t) w(t) u(t) [input = true]
        safe_ldiv = ModelingToolkit.MTKTearing.safe_ldiv
        # A singular matrix gives the minimum-norm least-squares solution, as in the
        # inlined linear systems of equations.
        L = Symbolics.wrap(safe_ldiv(Num[x 1; 1 x], Num[u, u]))
        f, g = input_affine_form([D(x) ~ L[1]], [u])
        gn = build_function(g, [x]; expression = Val(false))[1]
        @test only(gn([1.0])) ≈ first(safe_ldiv(ones(2, 2), ones(2)))
        @test only(gn([2.0])) ≈ 1 / 3
        # A linear system of equations that does not depend on the input, alone and in the
        # matrix of another linear system of equations.
        reassemble_alg = StructuralTransformations.DefaultReassembleAlgorithm(;
            analytical_linear_scc_limit = 1, inline_linear_sccs = true
        )
        algebraic = [(x + 2) * y + (x + 1) * z ~ x, (x + 1) * y + (x + 3) * z ~ 1]
        yref(xv) = first([xv + 2 xv + 1; xv + 1 xv + 3] \ [xv, 1])
        function compiled(rhs, extra = Equation[])
            @named model = System([D(x) ~ rhs; algebraic; extra], t)
            ssys = mtkcompile(model; inputs = [u], reassemble_alg)
            f, g = input_affine_form(full_equations(ssys), [ssys.u])
            fc = build_function(f, [ssys.x]; expression = Val(false))[1]
            gc = build_function(g, [ssys.x]; expression = Val(false))[1]
            return xv -> only(fc([xv])), xv -> only(gc([xv]))
        end
        fn, gn = compiled(y + u)
        @test fn(0.5) ≈ yref(0.5)
        @test gn(0.5) ≈ 1
        fn, gn = compiled(y * u)
        @test fn(0.5) ≈ 0 atol = 1.0e-14
        @test gn(0.5) ≈ yref(0.5)
        fn, gn = compiled(ifelse(y > 0, u, 0))
        @test fn(2.0) ≈ 0 atol = 1.0e-14
        @test gn(2.0) ≈ 1
        @test gn(0.0) ≈ 0 atol = 1.0e-14
        fn, gn = compiled(v, [(2 + y^2) * v + (x + 1) * w ~ u, (x + 1) * v + (x + 3) * w ~ u + x])
        vref(xv, uv) = first([2 + yref(xv)^2 xv + 1; xv + 1 xv + 3] \ [uv, uv + xv])
        @test fn(0.5) ≈ vref(0.5, 0.0)
        @test fn(0.5) + gn(0.5) * 0.7 ≈ vref(0.5, 0.7)
    end

    @testset "References to the array of an input element" begin
        @variables x(t) U(t)[1:3] s
        @parameters i::Int
        array_total(a) = sum(a)
        # `sum(a)` is not traced, since the registered function receives the array.
        total = Symbolics.wrap(Symbolics.term(array_total, Symbolics.unwrap(U); type = Real))
        @test_throws ArgumentError input_affine_form([D(x) ~ ifelse(total > 0, U[1], 0)], [U[1]])
        @test_throws ArgumentError input_affine_form([D(x) ~ ifelse(U[i] > 0, U[1], 0)], [U[1]])
        f, g = input_affine_form([D(x) ~ U[2] + U[1]], [U[1]])
        @test isequal(f, Num[U[2]])
        @test isequal(g, Num[1;;])
    end

    @testset "Derivatives and integrals in the right-hand side" begin
        @variables x(t) y(t) u(t) s
        @test_throws ArgumentError input_affine_form([D(x) ~ D(y) + u], [u])
        @test_throws ArgumentError input_affine_form(
            [D(x) ~ Integral(s in ClosedInterval(0, D(y)))(s)], [u]
        )
        @test_throws ArgumentError input_affine_form(
            [D(x) ~ Integral(s in ClosedInterval(0, u^2))(s)], [u]
        )
        # Derivatives of composite expressions are derivatives all the same
        for rhs in [D(x + y) + u, D(x * y) + u, D(2x) + u, D(D(x + y)) + u]
            @test_throws ArgumentError input_affine_form([D(x) ~ rhs], [u])
        end
        @test_throws ArgumentError input_affine_form(
            [D(x) ~ Integral(s in ClosedInterval(0, D(x + y)))(s)], [u]
        )
        integral = Integral(s in ClosedInterval(0, x))(s)
        f, g = input_affine_form([D(x) ~ integral + u], [u])
        @test isequal(f, Num[integral])
        @test isequal(g, Num[1;;])
    end

    @testset "Higher-order equations and inputs that are not variables" begin
        @variables x(t) y(t) u(t)
        f, g = input_affine_form([D(D(x)) ~ -x + u], [u])
        @test isequal(f, Num[-x])
        @test isequal(g, Num[1;;])
        @test_throws ArgumentError input_affine_form([D(x + y) ~ u], [u])
        @test_throws ArgumentError input_affine_form([D(x) ~ 2], [2])
    end

    @testset "Two-wheeled inverted pendulum dynamics" begin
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

        # Dynamics of the two-wheeled inverted pendulum in Euler-Lagrange form
        Dq(q) = [m0 m * L * cos(q[2]); m * L * cos(q[2]) J0]
        function H(q, q̇)
            return SA[
                -m * L * sin(q[2]) * q̇[2] + bt * (q̇[1] - R * q̇[2]) / R,
                -m * grav * L * sin(q[2]) - bt * (q̇[1] - R * q̇[2]),
            ]
        end
        B(q) = SA[Km / R, -Km]
        function f_seg(x)
            q, q̇ = x[SA[1, 2]], x[SA[3, 4]]
            return [q̇; -Dq(q) \ H(q, q̇)]
        end
        function g_seg(x)
            q, q̇ = x[SA[1, 2]], x[SA[3, 4]]
            return [SA[0, 0]; Dq(q) \ B(q)]
        end

        @variables q1 q2 qd1 qd2 u
        x = [q1; q2; qd1; qd2]
        eqs = D.(x) .~ f_seg(x) + g_seg(x) * u
        fe, ge = input_affine_form(eqs, [u])

        f2, _ = build_function(fe, x, expression = false)
        g2, _ = build_function(ge, x, expression = false)
        for i in 1:10
            x_val = rand(length(x))
            @test f2(x_val) ≈ f_seg(x_val) rtol = 1.0e-10
            @test g2(x_val) ≈ g_seg(x_val) rtol = 1.0e-10
        end
    end

    @testset "Subexpressions replaced during the decomposition" begin
        @variables x(t) u(t) __affine_form_placeholder_1
        p = __affine_form_placeholder_1
        c = ifelse(x > 0, 2, 3)
        # A variable whose name resembles a generated name
        @test_throws ArgumentError input_affine_form([D(x) ~ (c - p) * p^2], [p])
        f, g = input_affine_form([D(x) ~ p * u + c * u], [u])
        @test Symbolics.value(simplify(g[1, 1] - (p + c))) == 0
        # A Boolean conditional expression
        b = ifelse(x > 0, x > 1, x < -1)
        f, g = input_affine_form([D(x) ~ (!b) * u], [u])
        @test isequal(g[1, 1], !b)
        # An input that contains a conditional expression
        @variables h(::Real)
        v = h(c)
        f, g = input_affine_form([D(x) ~ v], [v])
        @test isequal(g, Num[1;;])
        @test isequal(f, Num[0])
    end

    @testset "Linear systems of equations with integer coefficients" begin
        @variables x(t) u(t)
        safe_ldiv = ModelingToolkit.MTKTearing.safe_ldiv
        L = Symbolics.wrap(safe_ldiv([2 1; 1 3], Num[x, u]))
        f, g = input_affine_form([D(x) ~ L[1]], [u])
        val(e) = Symbolics.value(substitute(e, Dict(x => 1); fold = Val(true)))
        @test val(g[1, 1]) ≈ ([2 1; 1 3] \ [0, 1])[1]
        @test val(f[1]) ≈ ([2 1; 1 3] \ [1, 0])[1]

        A32 = Float32[2 1; 1 3]
        bmixed = [1.0, 2.0]
        xmixed = ModelingToolkit.affine_form_ldiv(A32, bmixed)
        @test eltype(xmixed) == Float64
        @test xmixed ≈ A32 \ bmixed

        Adual = [ForwardDiff.Dual(2.0, 0.1) 1.0; 0.5 ForwardDiff.Dual(3.0, 0.2)]
        bdual = [1.0, 2.0]
        xdual = ModelingToolkit.affine_form_ldiv(Adual, bdual)
        refdual = Adual \ bdual
        @test eltype(xdual) == eltype(refdual)
        @test ForwardDiff.value.(xdual) ≈ ForwardDiff.value.(refdual)
        @test only.(ForwardDiff.partials.(xdual)) ≈ only.(ForwardDiff.partials.(refdual))
    end
end
