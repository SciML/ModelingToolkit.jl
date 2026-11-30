using ModelingToolkit, Test
using OrdinaryDiffEqTsit5: Tsit5
using ModelingToolkit: D_nounits as D, t_nounits as t, unwrap, SU, StateSelection

function residuals(sys, values)
    replacements = Dict(unwrap(k) => v for (k, v) in values)
    return map([equations(sys); observed(sys)]) do eq
        SU.unwrap_const(substitute(eq.rhs - eq.lhs, replacements))
    end
end

@testset "Singleton elimination preserves the original system" begin
    @variables x(t) y(t) z(t)
    @parameters p

    @testset "Explicitly possibly-zero coefficient" begin
        raw = System([0 ~ p * x], t; name = :homogeneous, maybe_zeros = [p])
        for options in ((;), (; allow_parameter = false))
            sys = mtkcompile(raw; options...)
            @test any(isequal(x), unknowns(sys))
            @test all(iszero, residuals(sys, Dict(p => 0, x => 7)))
            @test all(iszero, residuals(sys, Dict(p => 2, x => 0)))
            @test any(!iszero, residuals(sys, Dict(p => 2, x => 7)))
        end

        raw = System([p * x ~ 1], t; name = :inhomogeneous, maybe_zeros = [p])
        sys = mtkcompile(raw)
        @test any(isequal(x), unknowns(sys))
        @test abs(only(residuals(sys, Dict(p => 0, x => 7)))) == 1
        @test all(iszero, residuals(sys, Dict(p => 2, x => 1 // 2)))
    end

    @testset "Zero coefficient after eliminating x" begin
        raw = System([0 ~ 2x, 0 ~ x * y], t; name = :chain)
        for options in ((;), (; fully_determined = false))
            sys = mtkcompile(raw; options...)
            @test all(iszero, residuals(sys, Dict(x => 0, y => 7)))
            @test all(iszero, residuals(sys, Dict(x => 0, y => -3)))
            @test any(!iszero, residuals(sys, Dict(x => 1, y => 0)))
        end
    end

    @testset "Eliminated derivative in a DAE" begin
        raw = System([0 ~ 2x + 3t + 4, 0 ~ D(x) + D(z) + 2z], t; name = :dae)
        sys = mtkcompile(raw)
        @test all(equations(sys)) do eq
            !SU.query(isequal(unwrap(D(x))), eq.lhs) && !SU.query(isequal(unwrap(D(x))), eq.rhs)
        end
        @test isequal(unknowns(sys), [z])
        prob = ODEProblem(sys, [z => 0.0], (0.0, 2.0))
        for (zi, ti) in ((0.0, 0.0), (0.5, 0.5), (1.25, 1.5))
            dz = similar(prob.u0)
            prob.f(dz, [zi], prob.p, ti)
            @test only(dz) ≈ 3 / 2 - 2zi
        end
        times = range(0.0, 2.0; length = 9)
        sol = solve(prob, Tsit5(); saveat = times, abstol = 1.0e-11, reltol = 1.0e-11)
        @test sol[z] ≈ (3 / 4) .* (1 .- exp.(-2 .* times)) atol = 1.0e-9
    end

    @testset "Secondary residuals" begin
        raw = System([0 ~ 2x - 2, 0 ~ 3x - 6], t; name = :contradiction)
        @test_throws StateSelection.ExtraEquationsSystemException mtkcompile(raw)
        raw = System([0 ~ 2x, 0 ~ 3x - 3], t; name = :zero_pivot_contradiction)
        @test_throws StateSelection.ExtraEquationsSystemException mtkcompile(raw)
        raw = System([0 ~ 2x, 0 ~ 2y, 0 ~ x + y - 1], t; name = :two_zero_pivots)
        @test_throws StateSelection.ExtraEquationsSystemException mtkcompile(raw)
        raw = System([0 ~ 2x, D(x) ~ 1], t; name = :contradictory_derivative)
        @test_throws StateSelection.ExtraEquationsSystemException mtkcompile(raw)
        raw = System([0 ~ 2x, 0 ~ 3x], t; name = :redundancy)
        sys = mtkcompile(raw)
        @test all(iszero, residuals(sys, Dict(x => 0)))
        @test any(!iszero, residuals(sys, Dict(x => 1)))

        for (name, identity) in ((:identity, abs(t)^2 - t^2), (:parameter_identity, p^2 - abs(p)^2))
            @testset "$name" begin
                raw = System([0 ~ 2x, 0 ~ 3x + identity, D(z) ~ -z], t; name)
                sys = mtkcompile(raw)
                @test isequal(equations(sys), [D(z) ~ -z])
                @test isequal(unknowns(sys), [z])
                @test isequal(observed(sys), [x ~ 0])
            end
        end

        @testset "Polynomial identity in a DAE" begin
            identity = (p + 1)^2 - p^2 - 2p - 1
            raw = System([0 ~ 2x, 0 ~ 3x + identity, D(z) ~ -z], t; name = :polynomial_identity)
            sys = mtkcompile(raw)
            @test isequal(equations(sys), [D(z) ~ -z])
            @test isequal(unknowns(sys), [z])
            @test isequal(observed(sys), [x ~ 0])
        end

        @testset "Large polynomial identity in a DAE" begin
            @parameters a b c d e f g h
            rest = b + c + d + e + f + g + h
            s = a + rest
            identity = s^8 - a * s^7 - rest * s^7
            raw = System([0 ~ 2x, 0 ~ 3x + identity, D(z) ~ -z], t; name = :large_polynomial_identity)
            sys = mtkcompile(raw)
            @test isequal(equations(sys), [D(z) ~ -z])
            @test isequal(unknowns(sys), [z])
            @test isequal(observed(sys), [x ~ 0])
        end
    end
end

@testset "Shifted recurrence with a zero singleton" begin
    @variables x(t) y(t)
    k = ShiftIndex(t)
    raw = System([0 ~ 2x, y ~ y(k - 1) + x + 1], t; name = :recurrence)
    sys = mtkcompile(raw)
    prob = DiscreteProblem(sys, [y(k - 1) => 3.0], (0, 3))
    u = prob.u0
    @test only(u) == 4
    for (step, expected) in enumerate(5:7)
        next = similar(u)
        prob.f(next, u, prob.p, step - 1)
        @test only(next) == expected
        u = next
    end
end
