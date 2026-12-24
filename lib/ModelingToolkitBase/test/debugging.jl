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

@testset "Symbolic instability analysis prints only the terms that blow up" begin
    diagnose = SciMLBase.diagnose_symbolic_instability

    # a singularity through an observed variable names the term and the equation's
    # left-hand side, not the equation
    @variables y(t)
    @mtkcompile sys = System([D(x) ~ 1 / y, y ~ x - 1], t)
    msg = diagnose(sys, [1.0], [1.0])
    @test occursin("in the equation for ", msg)
    @test occursin("division by very small value y(t) ≈ 0", msg)
    @test !occursin("1 / y(t)", msg)
    @test isempty(diagnose(sys, [3.0], [3.0]))

    # subexpressions with parameters cannot be evaluated without their values, and are
    # skipped rather than substituted into
    @parameters p = 1.0
    @mtkcompile psys = System([D(x) ~ x / (p - x)], t)
    @test isempty(diagnose(psys, [1.0], [1.0]))
    # but a parameter bound to a number has a value
    @parameters pb
    @mtkcompile bsys = System([D(x) ~ 1 / (x - pb)], t; bindings = [pb => 1.0])
    @test occursin("division by very small value", diagnose(bsys, [1.0], [1.0]))
    @test isempty(diagnose(bsys, [3.0], [3.0]))
    # a variable bound to a number is valued from the state, not from its binding
    @variables xb(t)
    @mtkcompile xbsys = System([D(xb) ~ 1 / xb], t; bindings = [xb => 1.0])
    @test occursin("division by very small value xb(t)", diagnose(xbsys, [0.0], [0.0]))
    @test isempty(diagnose(xbsys, [1.0], [1.0]))
    @mtkcompile xb0sys = System([D(xb) ~ 1 / xb], t; bindings = [xb => 0.0])
    @test isempty(diagnose(xb0sys, [1.0], [1.0]))
    # a bound parameter array keeps its axes
    @parameters kk[0:2]
    @mtkcompile kksys = System([D(x) ~ 1 / (x - kk[0])], t; bindings = [kk => [1.0, 2.0, 3.0]])
    @test occursin("division by very small value", diagnose(kksys, [1.0], [1.0]))
    @test isempty(diagnose(kksys, [3.0], [3.0]))

    # a term whose value is not finite although its arguments are
    @mtkcompile esys = System([D(x) ~ exp(y), y ~ 900 + x], t)
    msg = diagnose(esys, [0.0], [0.0])
    @test occursin("exp(y(t)) = Inf is not finite (arguments: 900)", msg)
    # and the terms that contain it are not reported
    @test count("is not finite", msg) == 1

    # a deep chain of observed equations, each using the previous one three times: its
    # `full_equations` print exponentially large, but the terms are small
    function chain(N)
        @variables z(t) = 1.0 w(t)[1:N]
        @parameters c[1:N] = collect(range(0.5, 1.5; length = N))
        eqs = [
            D(z) ~ -z + w[N]; w[1] ~ z / (1 + c[1] * z^2);
            [w[i] ~ (w[i - 1] + c[i]) / (1 + c[i] * w[i - 1]^2) + sqrt(c[i] + w[i - 1]^2) for i in 2:N]
        ]
        return mtkcompile(System(eqs, t; name = :chain))
    end
    csys = chain(200)
    diagnose(csys, [3.0], [3.0])
    stats = @timed diagnose(csys, [3.0], [3.0])
    @test stats.bytes < 50_000_000
    @test count("raised to power", stats.value) == 1
    @test length(stats.value) < 500

    # at most `DIAGNOSIS_MAX_FINDINGS` findings are listed
    n = ModelingToolkitBase.DIAGNOSIS_MAX_FINDINGS + 10
    @variables q(t)[1:n]
    @mtkcompile qsys = System([D(q[i]) ~ -q[i]^2 for i in 1:n], t)
    msg = diagnose(qsys, fill(2.0, n), fill(2.0, n))
    @test count("raised to power", msg) == ModelingToolkitBase.DIAGNOSIS_MAX_FINDINGS
    @test occursin("(and 10 more of these)", msg)
    # a term that blows up is listed even when the large terms being amplified fill the cap
    @variables r(t)
    @mtkcompile rsys = System([[D(q[i]) ~ -q[i]^2 for i in 1:n]; D(r) ~ 1 / r], t)
    state = [isequal(v, r) ? 0.0 : 2.0 for v in ModelingToolkitBase.flat_unknowns(rsys)]
    msg = diagnose(rsys, state, state)
    @test occursin("division by very small value r(t) ≈ 0", msg)
    @test count("raised to power", msg) == ModelingToolkitBase.DIAGNOSIS_MAX_FINDINGS - 1
    @test occursin("(and 11 more of these)", msg)
    # a power that overflows blows up, and is listed with the terms that do
    @mtkcompile powsys = System([[D(q[i]) ~ -q[i]^2 for i in 1:n]; D(r) ~ -r^400], t)
    state = [isequal(v, r) ? 10.0 : 2.0 for v in ModelingToolkitBase.flat_unknowns(powsys)]
    msg = diagnose(powsys, state, state)
    @test occursin("(r(t) ≈ 10) raised to power 400", msg)
end

struct UnprintableError <: Exception end
Base.showerror(::IO, ::UnprintableError) = error("cannot print this error")
throws_unprintable(x) = x < 0 ? throw(UnprintableError()) : x
@register_symbolic throws_unprintable(x)

@testset "Symbolic instability analysis does not throw" begin
    diagnose = SciMLBase.diagnose_symbolic_instability
    @variables y(t) z(t)

    # an observed variable that the equations do not use cannot be why the integration
    # failed: it is not checked, even if it cannot be evaluated
    @mtkcompile sys = System([D(x) ~ -x, y ~ sqrt(x)], t)
    @test isempty(diagnose(sys, [-1.0], [-1.0]))
    # the solver's result is returned, not an error
    prob = ODEProblem(sys, [x => -1.0], (0.0, 10.0); build_initializeprob = false)
    sol = solve(prob, Tsit5(); maxiters = 1)
    @test sol.retcode == ReturnCode.MaxIters

    # an observed variable that is used and cannot be evaluated: the innermost term that
    # throws is reported, once, and the analysis goes on
    @mtkcompile sys2 = System([D(x) ~ 1 / x + z, z ~ log(1 + sqrt(x))], t)
    msg = diagnose(sys2, [-1.0e-12], [-1.0e-12])
    @test occursin("in the equation for z(t): sqrt(x(t)) threw DomainError at the last accepted state (arguments: -1e-12)", msg)
    @test count("threw", msg) == 1
    # and not again by the check for `sqrt`
    @test !occursin("sqrt of", msg)
    @test occursin("division by very small value x(t)", msg)

    # a term that throws in several equations is reported once
    @variables ys(t)[1:5]
    @named msys = System([D(ys[i]) ~ i + sqrt(x) for i in 1:5], t, [collect(ys); x], [])
    msys = complete(msys)
    @test count("threw", diagnose(msys, [ones(5); -1.0], [ones(5); -1.0])) == 1

    # the branch of an `ifelse` that its condition does not take is not evaluated
    @variables ya(t) a(t)
    @named isys = System(
        [D(x) ~ 1.0, D(ya) ~ 1 / a], t, [x, ya], [];
        observed = [a ~ ifelse(x > 0, sqrt(x), 0.0)]
    )
    isys = complete(isys)
    msg = diagnose(isys, [-1.0, 1.0], [-1.0, 1.0])
    @test occursin("division by very small value a(t) ≈ 0", msg)
    @test !occursin("threw", msg)
    @test isempty(diagnose(isys, [4.0, 1.0], [4.0, 1.0]))

    # an error whose message cannot be printed
    @mtkcompile usys = System([D(x) ~ -x + y, y ~ throws_unprintable(x)], t)
    @test occursin("throws_unprintable(x(t)) threw UnprintableError", diagnose(usys, [-1.0], [-1.0]))

    # assertions at a complex state
    @mtkcompile asys = System([D(x) ~ -x], t; assertions = [(x != 0) => "nonzero"])
    msg = diagnose(asys, [0.0 + 0.0im], [0.0 + 0.0im])
    @test occursin("Assertion violated", msg)
    @test !occursin("Assertion violated", diagnose(asys, [1.0 + 1.0im], [1.0 + 1.0im]))
    @mtkcompile asys = System([D(x) ~ -x], t; assertions = [(x > 0) => "positive"])
    @test !occursin("Assertion violated", diagnose(asys, [1.0 + 1.0im], [1.0 + 1.0im]))
end

@testset "Symbolic instability analysis of array equations" begin
    diagnose = SciMLBase.diagnose_symbolic_instability
    @variables q(t)[1:2]
    # array equations are not scalarized by `complete`; the analysis checks their elements
    function array_system(rhs)
        @named asys = System([D(q) ~ rhs], t, collect(q), [])
        return complete(asys)
    end

    msg = diagnose(array_system(1 ./ q), [0.0, 1.0], [0.0, 1.0])
    @test occursin("division by very small value (q(t))[1] ≈ 0", msg)
    @test !occursin("(q(t))[2]", msg)
    @test isempty(diagnose(array_system(1 ./ q), [1.0, 1.0], [1.0, 1.0]))
    msg = diagnose(array_system(sqrt.(q)), [0.0, 1.0], [0.0, 1.0])
    @test occursin("sqrt of (q(t))[1] = 0", msg)
    msg = diagnose(array_system(log.(q)), [1.0, 0.0], [1.0, 0.0])
    @test occursin("log of (q(t))[2] = 0", msg)
    msg = diagnose(array_system(inv.(q)), [1.0, 0.0], [1.0, 0.0])
    @test occursin("(q(t))[2]", msg)
    @test !occursin("(q(t))[1]", msg)
    # only the denominator needs a value
    @parameters c
    msg = diagnose(array_system(c ./ q), [0.0, 1.0], [0.0, 1.0])
    @test occursin("division by very small value (q(t))[1] ≈ 0", msg)

    # array-valued observed variables, after scalarization
    @variables w(t)[1:2]
    @mtkcompile osys = System([D(q) ~ 1 ./ w, w ~ q .- 1], t)
    msg = diagnose(osys, [1.0, 2.0], [1.0, 2.0])
    @test count("division by very small value", msg) == 1
    @test occursin("(w(t))[1]", msg)

    # an array-valued observed variable used by an unscalarized equation
    @named wsys = System([D(q) ~ 1 ./ w], t, collect(q), []; observed = [w ~ q .- 1])
    wsys = complete(wsys)
    msg = diagnose(wsys, [1.0, 2.0], [1.0, 2.0])
    @test occursin("division by very small value (w(t))[1] ≈ 0", msg)
    @test isempty(diagnose(wsys, [3.0, 2.0], [3.0, 2.0]))

    # an equation that uses one element of an observed array variable does not use the
    # equations of its other elements
    @variables s(t) v(t)[1:2]
    @mtkcompile vsys = System([D(x) ~ -x, D(s) ~ 1 / v[2], v ~ [sqrt(x), s - 1]], t)
    state = [isequal(u, x) ? -1.0 : 1.0 for u in ModelingToolkitBase.flat_unknowns(vsys)]
    msg = diagnose(vsys, state, state)
    @test occursin("division by very small value (v(t))[2] ≈ 0", msg)
    @test !occursin("sqrt", msg)

    # a term that uses a whole observed array variable
    @named ssys = System([D(x) ~ 1 / sum(w)], t, [x], []; observed = [w ~ [x - 1, x - 1]])
    ssys = complete(ssys)
    msg = diagnose(ssys, [1.0], [1.0])
    @test occursin("division by very small value", msg)
    @test occursin("w(t)", msg)
    @test isempty(diagnose(ssys, [3.0], [3.0]))
    # and an observed variable that uses a whole observed array
    @variables zs(t)
    @named zsys = System([D(x) ~ 1 / zs], t, [x], []; observed = [w ~ [x - 1, x - 1], zs ~ sum(w)])
    zsys = complete(zsys)
    @test occursin("division by very small value zs(t)", diagnose(zsys, [1.0], [1.0]))
    # a reduction that overflows although the elements are finite
    @named osys2 = System([D(x) ~ -zs], t, [x], []; observed = [w ~ [x * 1e200, x * 1e200], zs ~ sum(w)])
    osys2 = complete(osys2)
    @test occursin("= Inf is not finite", diagnose(osys2, [1e108], [1e108]))
    @test isempty(diagnose(zsys, [3.0], [3.0]))
    @mtkcompile zcsys = System([D(x) ~ 1 / zs, w ~ [x - 1, x - 1], zs ~ sum(w)], t)
    @test occursin("division by very small value", diagnose(zcsys, [1.0], [1.0]))
    @test isempty(diagnose(zcsys, [3.0], [3.0]))

    # an observed array equation that nothing uses is not scalarized, however large
    @variables big(t)[1:100_000]
    @named bsys = System([D(x) ~ 1 / x], t, [x], []; observed = [big ~ fill(x, 100_000)])
    bsys = complete(bsys)
    diagnose(bsys, [0.0], [0.0])
    stats = @timed diagnose(bsys, [0.0], [0.0])
    @test occursin("division by very small value x(t)", stats.value)
    @test stats.bytes < 10_000_000

    # the analysis does not grow the system's IR
    ir = ModelingToolkitBase.get_irstructure(osys)
    nir = length(ir)
    for k in 1:5
        diagnose(osys, [k, 2.0], [k, 2.0])
    end
    @test length(ir) == nir
end
