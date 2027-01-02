using ModelingToolkitBase, OrdinaryDiffEq, StochasticDiffEq, SymbolicIndexingInterface
using OrdinaryDiffEqBDF: DFBDF
using OrdinaryDiffEqFunctionMap: FunctionMap
using OffsetArrays: OffsetArray
import Logging
using ModelingToolkitBase: t_nounits as t, D_nounits as D, ASSERTION_LOG_VARIABLE
import DiffEqNoiseProcess
import SparseConnectivityTracer as SCT
using Symbolics: Num
using Test

@testset "Assertion sparsity tracing" begin
    f = u -> ModelingToolkitBase._nan_condition(u[1] * u[2] > 0)
    detector = SCT.TracerSparsityDetector()
    @test SCT.jacobian_sparsity(u -> [f(u)], [1.0, 2.0], detector) == falses(1, 2)
    @test SCT.hessian_sparsity(f, [1.0, 2.0], detector) == falses(2, 2)
end

@variables x(t)
@brownians a
@named inner_ode = System(D(x) ~ -sqrt(x), t; assertions = [(x > 0) => "ohno"])
@named inner_sde = System([D(x) ~ -10sqrt(x) + 0.01a], t; assertions = [(x > 0) => "ohno"])
sys_ode = mtkcompile(inner_ode)
sys_sde = mtkcompile(inner_sde)
SEED = 42

@testset "assertions are present in generated `f`" begin
    @testset "$(Problem)" for (Problem, sys, alg) in [
            (ODEProblem, sys_ode, Tsit5()), (SDEProblem, sys_sde, ImplicitEM()),
        ]
        kwargs = Problem == SDEProblem ? (; seed = SEED) : (;)
        @test !is_parameter(sys, ASSERTION_LOG_VARIABLE)
        prob = Problem(sys, [x => 0.1], (0.0, 5.0); kwargs...)
        sol = solve(prob, alg)
        @test !SciMLBase.successful_retcode(sol)
        @test isnan(prob.f.f([0.0], prob.p, sol.t[end])[1])
    end
end

@testset "`debug_system` adds logging" begin
    @testset "$(Problem)" for (Problem, sys, alg) in [
            (ODEProblem, sys_ode, Tsit5()), (SDEProblem, sys_sde, ImplicitEM()),
        ]
        kwargs = Problem == SDEProblem ? (; seed = SEED) : (;)
        dsys = debug_system(sys; functions = [])
        @test is_parameter(dsys, ASSERTION_LOG_VARIABLE)
        prob = Problem(dsys, [x => 0.1], (0.0, 5.0); kwargs...)
        sol = @test_logs (:error, r"ohno") match_mode = :any solve(prob, alg)
        @test !SciMLBase.successful_retcode(sol)
        prob.ps[ASSERTION_LOG_VARIABLE] = false
        sol = @test_logs min_level = Logging.Error solve(prob, alg)
        @test !SciMLBase.successful_retcode(sol)
    end
end

@testset "Hierarchical system" begin
    @testset "$(Problem)" for (ctor, Problem, inner, alg) in [
            (System, ODEProblem, inner_ode, Tsit5()),
            (System, SDEProblem, inner_sde, ImplicitEM()),
        ]
        kwargs = Problem == SDEProblem ? (; seed = SEED) : (;)
        @mtkcompile outer = ctor(Equation[], t; systems = [inner])
        dsys = debug_system(outer; functions = [])
        @test is_parameter(dsys, ASSERTION_LOG_VARIABLE)
        prob = Problem(dsys, [inner.x => 0.1], (0.0, 5.0); kwargs...)
        sol = @test_logs (:error, r"ohno") match_mode = :any solve(prob, alg)
        @test !SciMLBase.successful_retcode(sol)
        prob.ps[ASSERTION_LOG_VARIABLE] = false
        sol = @test_logs min_level = Logging.Error solve(prob, alg)
        @test !SciMLBase.successful_retcode(sol)
    end
end

@testset "Issue#3500: assertions of a subsystem in a discrete system" begin
    k = ShiftIndex(t)
    @variables x(t) = 1.0 u(t) y(t)::Bool
    @named conversion = System(
        [y ~ u != 0], t, [u, y], [];
        assertions = [((u == 1.0) | (u == 0.0)) => "not a Boolean"]
    )
    # `x` stays at `1.0` and satisfies the assertion only if `rate == 1.0`
    @testset "rate = $rate" for (rate, valid) in [(1.0, true), (0.99, false)]
        @mtkcompile sys = System(
            [x(k) ~ rate * x(k - 1), conversion.u ~ x], t; systems = [conversion]
        )
        sol = solve(DiscreteProblem(sys, [], (0, 10)), FunctionMap())
        @test SciMLBase.successful_retcode(sol) == valid

        prob = DiscreteProblem(debug_system(sys; functions = []), [], (0, 10))
        sol = if valid
            @test_logs min_level = Logging.Error solve(prob, FunctionMap())
        else
            @test_logs (:error, r"not a Boolean") match_mode = :any solve(prob, FunctionMap())
        end
        @test SciMLBase.successful_retcode(sol) == valid
    end
end

@testset "Empty system doesn't error when generating assertions" begin
    @variables x(t) y(t)
    eqs = [
        0 ~ x - y
        0 ~ 2y - x
    ]

    @mtkcompile sys = System(eqs, t; assertions = [(x == 0) => "HEY!"])
    @test_nowarn generate_rhs(sys)
end

@testset "Assertions in an equation-free ODEProblem" begin
    @variables y(t) u(t)
    @named flow = System([y ~ 2u], t; assertions = [(u > 0.0) => "Oops!"])
    @mtkcompile sys = System([flow.u ~ -t], t; systems = [flow])

    @test_throws ["assertions", "no equations", "callback"] ODEProblem(
        sys, [], (0.0, 10.0)
    )
end

@testset "Symbolic instability diagnosis with array unknowns" begin
    diagnose = SciMLBase.diagnose_symbolic_instability
    @testset "rank-2 array unknown, not mtkcompiled" begin
        @variables (x(t))[1:2, 1:2]
        @named sys = System([D(x) ~ x .^ 2], t)
        sys = complete(sys)
        # the flat state vector is column-major, so `x[2, 1]` is the second entry
        report = diagnose(sys, [1.5, 2.5, 0.5, 3.5], [1.5, 2.5, 0.5, 3.5])
        @test occursin("Symbolic Analysis of MTK System", report)
        @test occursin("(x(t))[1, 1] ≈ 1.5) raised to power 2", report)
        @test occursin("(x(t))[2, 1] ≈ 2.5) raised to power 2", report)
        @test !occursin("(x(t))[1, 2] ≈", report)
        @test occursin("(x(t))[2, 2] ≈ 3.5) raised to power 2", report)

        prob = DAEProblem(
            sys, [x => ones(2, 2), D(x) => ones(2, 2)], (0.0, 2.0); build_initializeprob = false
        )
        sol = solve(prob, DFBDF())
        @test sol.retcode == SciMLBase.ReturnCode.Unstable
    end
    @testset "rank-1 array unknown" begin
        @variables (v(t))[1:3]
        @named sys = System([D(v) ~ v .^ 2], t)
        report = diagnose(complete(sys), [0.5, 2.0, 0.5], [0.5, 2.0, 0.5])
        @test occursin("(v(t))[2] ≈ 2) raised to power 2", report)
        @test !occursin("(v(t))[1] ≈", report)
        @test !occursin("(v(t))[3] ≈", report)
    end
    @testset "array unknown with non-one-based axes" begin
        @variables (v(t))[0:1]
        @named sys = System([D(v) ~ v .^ 2], t)
        report = diagnose(complete(sys), [0.5, 2.0], [0.5, 2.0])
        @test occursin("(v(t))[1] ≈ 2) raised to power 2", report)
        @test !occursin("(v(t))[0] ≈", report)
    end
    @testset "state vector with non-one-based indices" begin
        @variables y(t) z(t) (v(t))[1:2] (x(t))[1:2, 1:2]
        @named sys = System([D(y) ~ y^2, D(z) ~ -z], t)
        u = OffsetArray([3.0, 0.5], 0:1)
        report = diagnose(complete(sys), u, u)
        @test occursin("(y(t) ≈ 3) raised to power 2", report)
        @test !occursin("z(t) ≈", report)

        @named sys = System([D(v) ~ v .^ 2], t)
        u = OffsetArray([0.5, 2.0], 0:1)
        report = diagnose(complete(sys), u, u)
        @test occursin("(v(t))[2] ≈ 2) raised to power 2", report)
        @test !occursin("(v(t))[1] ≈", report)

        @named sys = System([D(x) ~ x .^ 2], t)
        u = OffsetArray([1.5, 0.5, 2.5, 0.5], 5:8)
        report = diagnose(complete(sys), u, u)
        @test occursin("(x(t))[1, 1] ≈ 1.5) raised to power 2", report)
        @test occursin("(x(t))[1, 2] ≈ 2.5) raised to power 2", report)
        @test !occursin("(x(t))[2, 1] ≈", report)
    end
    @testset "array and scalar unknowns of different shapes" begin
        @variables (x(t))[1:2, 1:2] y(t) (v(t))[1:2]
        @named sys = System([D(x) ~ x .^ 2, D(y) ~ y^2, D(v) ~ v .^ 2], t)
        sys = complete(sys)
        @test length(unknowns(sys)) == 3
        u = [0.1, 0.2, 0.3, 0.4, 5.0, 0.5, 7.0]
        report = diagnose(sys, u, u)
        @test occursin("(y(t) ≈ 5) raised to power 2", report)
        @test occursin("(v(t))[2] ≈ 7) raised to power 2", report)
        @test !occursin("(x(t))", report)
        @test !occursin("(v(t))[1] ≈", report)
    end
    @testset "scalar unknowns" begin
        @variables y(t) z(t)
        @named sys = System([D(y) ~ y^2, D(z) ~ -z], t)
        report = diagnose(complete(sys), [3.0, 0.1], [3.0, 0.1])
        @test occursin("(y(t) ≈ 3) raised to power 2", report)
        @test !occursin("z(t) ≈", report)
    end
    @testset "mtkcompiled" begin
        @variables (x(t))[1:2]
        @mtkcompile sys = System([D(x) ~ x .^ 2], t)
        report = diagnose(sys, [2.0, 0.5], [2.0, 0.5])
        @test occursin("(x(t))[1] ≈ 2) raised to power 2", report)
        @test !occursin("(x(t))[2] ≈", report)
    end
end

@testset "Declared bounds with complex state values" begin
    @variables x(t) [bounds = (0.0, 1.0)]
    @mtkcompile sys = System([D(x) ~ 1.0], t)
    prob = ODEProblem(sys, [x => 0.5 + 0.5im], (0.0, 1.0))
    sol = solve(prob, Tsit5(); dt = 0.1, unstable_check = (dt, u, p, t) -> true)
    @test sol.retcode == SciMLBase.ReturnCode.Unstable
end

@testset "Declared bounds diagnosis with rational state values" begin
    @variables q(t) [bounds = (-1 // 10_000_000_001, 1 // 10_000_000_001)]
    @mtkcompile sys = System([D(q) ~ 1], t)
    for (value, violation) in (
            (1 // 10_000_000_000, "exceeded its upper bound 1//10000000001"),
            (-1 // 10_000_000_000, "fell below its lower bound -1//10000000001"),
        )
        u = [value]
        @test occursin(
            "$q $violation (value: $value)", SciMLBase.diagnose_symbolic_instability(sys, u, u)
        )
    end
end

@testset "Declared bounds diagnosis follows the flat state" begin
    diagnose = SciMLBase.diagnose_symbolic_instability

    @testset "Scalar after an array" begin
        @variables (v(t))[1:2] y(t) [bounds = (-1.0, 1.0)]
        @named sys = System([D(v) ~ -v, D(y) ~ -y], t, [v, y], [])
        sys = complete(sys)
        u = [0.0, 0.0, 2.0]
        report = diagnose(sys, u, u)
        @test occursin("$y exceeded its upper bound 1.0", report)
        @test !occursin(string(v), report)
        u = [0.0, 2.0, 0.0]
        @test isempty(diagnose(sys, u, u))
    end

    @testset "Array element" begin
        @variables (v(t))[1:2] [bounds = ([-1.0, -2.0], [1.0, 2.0])]
        @named sys = System([D(v) ~ -v], t, [v], [])
        sys = complete(sys)
        u = [0.0, -3.0]
        report = diagnose(sys, u, u)
        @test occursin("$(v[2]) fell below its lower bound -2.0", report)
        @test !occursin(string(v[1]), report)
    end

    @testset "Offset-indexed state" begin
        @variables x(t) [bounds = (0.0, 1.0)]
        @mtkcompile sys = System([D(x) ~ -x], t)
        u = [2.0]
        offset_u = OffsetArray(u, 0:0)
        report = diagnose(sys, u, u)
        @test occursin("$x exceeded its upper bound 1.0", report)
        @test diagnose(sys, offset_u, offset_u) == report
    end
end

@testset "Declared bounds compose with a caller's domain predicate" begin
    @variables x(t) [bounds = (0.0, 1.0)]
    @mtkcompile sys = System([D(x) ~ 1.0], t)
    op = [x => 0.5]
    tspan = (0.0, 1.0)
    caller_isoutofdomain = (u, p, t) -> u[1] < 0.25
    prob = ODEProblem(sys, op, tspan; enforce_bounds = true, isoutofdomain = caller_isoutofdomain)
    predicate = prob.kwargs[:isoutofdomain]
    @test predicate([1.25], prob.p, 0.0)
    @test predicate([0.0], prob.p, 0.0)
    @test !predicate([0.5], prob.p, 0.0)

    prob = ODEProblem(sys, op, tspan)
    @test !haskey(prob.kwargs, :isoutofdomain)
    expr = ODEProblem(sys, op, tspan; enforce_bounds = true, expression = Val{true})
    @test !haskey(Core.eval(@__MODULE__, expr).kwargs, :isoutofdomain)
end

@testset "Bounds on an eliminated variable" begin
    @variables x(t) y(t) [bounds = (-1.0, 1.0)]
    @mtkcompile sys = System([D(x) ~ 1.0, y ~ 4x], t)
    prob = @test_logs (:warn, r"y\(t\).*eliminated") ODEProblem(
        sys, [x => 0.0], (0.0, 1.0); enforce_bounds = true
    )
    @test !haskey(prob.kwargs, :isoutofdomain)
end

@testset "Wrapped and parameter-dependent bounds" begin
    @parameters hi = 1.0
    @variables x(t) [bounds = (Num(0.0), Num(1.0))] y(t) [bounds = (0.0, hi)]
    @mtkcompile sys = System([D(x) ~ 1.0, D(y) ~ 1.0], t)
    prob = @test_logs (:warn, r"y\(t\).*symbolic bounds") ODEProblem(
        sys, [x => 0.0, y => 0.0], (0.0, 1.0); enforce_bounds = true
    )
    predicate = prob.kwargs[:isoutofdomain]
    @test predicate([2.0, 0.0], prob.p, 0.0)
    @test !predicate([0.0, 2.0], prob.p, 0.0)
    report = SciMLBase.diagnose_symbolic_instability(sys, [2.0, 2.0], prob.u0)
    @test occursin("$x exceeded its upper bound 1.0", report)
    @test !occursin(string(y), report)
end
