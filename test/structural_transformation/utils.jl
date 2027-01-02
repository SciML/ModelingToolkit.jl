using Test
using ModelingToolkit
using Graphs
using SparseArrays
using UnPack
using ModelingToolkit: t_nounits as t, D_nounits as D, default_toterm, SymbolicDiscreteCallback
using Symbolics: unwrap
using DataInterpolations
using OrdinaryDiffEq, NonlinearSolve, StochasticDiffEq
import DiffEqNoiseProcess
import BipartiteGraphs
import ModelingToolkitBase
import SymbolicUtils as SU
import StateSelection
import ModelingToolkitTearing as MTKTearing
const ST = StructuralTransformations

# Define some variables
@parameters L g
@variables x(t) y(t) w(t) z(t) T(t)

# Simple pendulum in cartesian coordinates
eqs = [
    D(x) ~ w,
    D(y) ~ z,
    D(w) ~ T * x,
    D(z) ~ T * y - g,
    0 ~ x^2 + y^2 - L^2,
]
pendulum = System(eqs, t, [x, y, w, z, T], [L, g], name = :pendulum)
state = TearingState(pendulum; sort_eqs = false)
StateSelection.find_solvables!(state)
sss = state.structure
@unpack graph, solvable_graph, var_to_diff = sss
sym_incidence = [[D(x), w], [D(y), z], [D(w), T, x], [D(z), T, y], [x, y]]
@test all([issetequal(state.fullvars[v], sym_incidence[i]) for (i, v) in enumerate(graph.fadjlist)])
@test length(graph.badjlist) == 9
@test ne(graph) == nnz(incidence_matrix(graph)) == 12
@test nv(solvable_graph) == 9 + 5
let N = nothing
    @test var_to_diff == [N, N, N, N, 1, 2, 3, 4, N]
end

se = collect(StructuralTransformations.edges(graph))
@test se == mapreduce(vcat, enumerate(graph.fadjlist)) do (s, d)
    BipartiteGraphs.BipartiteEdge.(s, d)
end

@testset "observed2graph handles unknowns inside callable parameters" begin
    @variables x(t) y(t)
    @parameters p(::Real)
    @named sys = System(Equation[], t, [x, y], [p])
    g, _ = ModelingToolkit.observed2graph(sys, [y ~ p(x), x ~ 0], unwrap.([y, x]))
    @test ModelingToolkit.𝑠neighbors(g, 1) == [2]
    @test ModelingToolkit.𝑑neighbors(g, 2) == [1]
end

@testset "array observed used unscalarized in another observed" begin
    @variables x(t) y(t)[1:2] z(t)[1:2]
    @parameters foo(::AbstractVector)[1:2]
    _tmp_fn(x) = 2x
    @mtkcompile sys = System(
        [D(x) ~ z[1] + z[2] + foo(z)[1], y[1] ~ 2t, y[2] ~ 3t, z ~ foo(y)], t
    )
    @test length(equations(sys)) == 1
    @test length(observed(sys)) == 6
    @test any(obs -> isequal(obs, y), observables(sys))
    @test any(obs -> isequal(obs, z), observables(sys))
    prob = ODEProblem(sys, [x => 1.0, foo => _tmp_fn], (0.0, 1.0))
    @test_nowarn prob.f(prob.u0, prob.p, 0.0)

    isys = ModelingToolkit.generate_initializesystem(sys)
    @test length(unknowns(isys)) == 2
    @test length(equations(isys)) == 1
    @test !any(equations(isys)) do eq
        iscall(eq.rhs) && operation(eq.rhs) in [MTKTearing.change_origin]
    end
end

@testset "array hack can be disabled" begin
    reassemble_alg = StructuralTransformations.DefaultReassembleAlgorithm(; array_hack = false)
    @testset "fully_determined = true" begin
        @variables x(t) y(t)[1:2] z(t)[1:2]
        @parameters foo(::AbstractVector)[1:2]
        _tmp_fn(x) = 2x
        @named sys = System(
            [D(x) ~ z[1] + z[2] + foo(z)[1], y[1] ~ 2t, y[2] ~ 3t, z ~ foo(y)], t
        )

        sys2 = mtkcompile(sys; reassemble_alg)
        @test length(observed(sys2)) == 4
        @test !any(observed(sys2)) do eq
            iscall(eq.rhs) && operation(eq.rhs) == MTKTearing.change_origin
        end
    end

    @testset "fully_determined = false" begin
        @variables x(t) y(t)[1:2] z(t)[1:2] w(t)
        @parameters foo(::AbstractVector)[1:2]
        _tmp_fn(x) = 2x
        @named sys = System(
            [D(x) ~ z[1] + z[2] + foo(z)[1] + w, y[1] ~ 2t, y[2] ~ 3t, z ~ foo(y)], t
        )

        sys2 = mtkcompile(sys; reassemble_alg, fully_determined = false)
        @test length(observed(sys2)) == 4
        @test !any(observed(sys2)) do eq
            iscall(eq.rhs) && operation(eq.rhs) == MTKTearing.change_origin
        end
    end
end

@testset "additional passes" begin
    @variables x(t) y(t)
    @named sys = System([D(x) ~ x, y ~ x + t], t)
    value = Ref(0)
    pass(sys; kwargs...) = (value[] += 1; return sys)
    mtkcompile(sys; additional_passes = [pass])
    @test value[] == 1
end

@testset "Distribute shifts" begin
    @variables x(t) y(t) z(t)
    @parameters a b c
    k = ShiftIndex(t)

    # Expand shifts
    @test isequal(
        ModelingToolkitBase.distribute_shift(Shift(t, -1)(x + y)),
        Shift(t, -1)(x) + Shift(t, -1)(y)
    )

    expr = a * Shift(t, -2)(x) + Shift(t, 2)(y) + b
    @test isequal(
        ModelingToolkitBase.simplify_shifts(
            ModelingToolkitBase.distribute_shift(Shift(t, 2)(expr))
        ),
        a * x + Shift(t, 4)(y) + b
    )
    @test isequal(
        ModelingToolkitBase.distribute_shift(Shift(t, 2)(exp(z))), exp(Shift(t, 2)(z))
    )
    @test isequal(
        ModelingToolkitBase.distribute_shift(Shift(t, 2)(exp(a) + b)), exp(a) + b
    )

    expr = a^x - log(b * y) + z * x
    @test isequal(
        ModelingToolkitBase.distribute_shift(Shift(t, -3)(expr)),
        a^(Shift(t, -3)(x)) - log(b * Shift(t, -3)(y)) + Shift(t, -3)(z) * Shift(t, -3)(x)
    )

    expr = x(k + 1) ~ x + x(k - 1)
    @test isequal(
        ModelingToolkitBase.distribute_shift(Shift(t, -1)(expr)), x ~ x(k - 1) + x(k - 2)
    )
end

@testset "`map_variables_to_equations`" begin
    @testset "Requires simplified system" begin
        @variables x(t) y(t)
        @named sys = System([D(x) ~ x, y ~ 2x], t)
        sys = complete(sys)
        @test_throws ArgumentError map_variables_to_equations(sys)
    end
    @testset "`ODESystem`" begin
        @variables x(t) y(t) z(t)
        @mtkcompile sys = System([D(x) ~ 2x + y, y ~ x + z, z^3 + x^3 ~ 12], t)
        mapping = map_variables_to_equations(sys)
        @test isequal(mapping[x].lhs, D(x))
        @test mapping[y] == (y ~ x + z)
        @test mapping[z] == (0 ~ 12 - z^3 - x^3)
        @test length(mapping) == 3

        @testset "With dummy derivatives" begin
            @parameters g
            @variables x(t) y(t) [state_priority = 10] λ(t)
            eqs = [
                D(D(x)) ~ λ * x
                D(D(y)) ~ λ * y - g
                x^2 + y^2 ~ 1
            ]
            reassemble_alg = StructuralTransformations.DefaultReassembleAlgorithm(; inline_linear_sccs = false)
            @mtkcompile sys = System(eqs, t) reassemble_alg = reassemble_alg
            mapping = map_variables_to_equations(sys)

            yt = default_toterm(unwrap(D(y)))
            xt = default_toterm(unwrap(D(x)))
            xtt = default_toterm(unwrap(D(D(x))))
            @test mapping[x] == (0 ~ 1 - x^2 - y^2)
            @test mapping[y] == (D(y) ~ yt)
            @test mapping[D(y)] == (D(yt) ~ -g + y * λ)
            @test mapping[D(x)] == (0 ~ -2xt * x - 2yt * y)
            @test mapping[D(D(x))] == (xtt ~ x * λ)
            @test mapping[λ] == (0 ~ -2yt^2 - 2x * xtt - 2xt^2 - 2(-g + y * λ) * y)
            @test length(mapping) == 6

            @testset "`rename_dummy_derivatives = false`" begin
                mapping = map_variables_to_equations(sys; rename_dummy_derivatives = false)

                @test mapping[x] == (0 ~ 1 - x^2 - y^2)
                @test mapping[y] == (D(y) ~ yt)
                @test mapping[yt] == (D(yt) ~ -g + y * λ)
                @test mapping[xt] == (0 ~ -2xt * x - 2yt * y)
                @test mapping[xtt] == (xtt ~ x * λ)
                @test mapping[λ] == (0 ~ -2yt^2 - 2x * xtt - 2xt^2 - 2(-g + y * λ) * y)
                @test length(mapping) == 6
            end
        end
        @testset "DDEs" begin
            function oscillator(; name, k = 1.0, τ = 0.01)
                @parameters k = k τ = τ
                @variables x(..) = 0.1 y(t) = 0.1 jcn(t) = 0.0 [state_priority = -1] delx(t)
                eqs = [
                    D(x(t)) ~ y,
                    D(y) ~ -k * x(t - τ) + jcn,
                    delx ~ x(t - τ),
                ]
                return System(eqs, t; name = name)
            end

            systems = @named begin
                osc1 = oscillator(k = 1.0, τ = 0.01)
                osc2 = oscillator(k = 2.0, τ = 0.04)
            end
            eqs = [
                osc1.jcn ~ osc2.delx,
                osc2.jcn ~ osc1.delx,
            ]
            @named coupledOsc = System(eqs, t)
            @mtkcompile sys = compose(coupledOsc, systems)
            mapping = map_variables_to_equations(sys)
            x1 = operation(unwrap(osc1.x))
            x2 = operation(unwrap(osc2.x))
            @test mapping[sys.osc1.x] == (D(sys.osc1.x) ~ sys.osc1.y)
            @test mapping[sys.osc1.y] == (D(sys.osc1.y) ~ sys.osc2.delx - sys.osc1.k * x1(t - sys.osc1.τ))
            @test mapping[sys.osc1.delx] == (sys.osc1.delx ~ x1(t - sys.osc1.τ))
            @test mapping[sys.osc1.jcn] == (sys.osc1.jcn ~ sys.osc2.delx)
            @test mapping[sys.osc2.x] == (D(sys.osc2.x) ~ sys.osc2.y)
            @test mapping[sys.osc2.y] == (D(sys.osc2.y) ~ sys.osc1.delx - sys.osc2.k * x2(t - sys.osc2.τ))
            @test mapping[sys.osc2.delx] == (sys.osc2.delx ~ x2(t - sys.osc2.τ))
            @test mapping[sys.osc2.jcn] == (sys.osc2.jcn ~ sys.osc1.delx)
            @test length(mapping) == 8
        end
    end
    @testset "`NonlinearSystem`" begin
        @variables x y z
        @mtkcompile sys = System([x^2 ~ 2y^2 + 1, sin(z) ~ y, z^3 + 4z + 1 ~ 0])
        mapping = map_variables_to_equations(sys)
        @test mapping[x] == (0 ~ 2y^2 + 1 - x^2)
        @test mapping[y] == (y ~ sin(z))
        @test mapping[z] == (0 ~ -1 - 4z - z^3)
        @test length(mapping) == 3
    end
end

@testset "Issue#3480: Derivatives of time-dependent parameters" begin
    @component function FilteredInput(; name, x0 = 0, T = 0.1)
        params = @parameters begin
            T = T
        end
        discs = @discretes begin
            k(t) = x0
        end
        vars = @variables begin
            x(t) = k
            dx(t) = 0
            ddx(t)
        end
        systems = []
        eqs = [
            D(x) ~ dx
            D(dx) ~ ddx
            dx ~ (k - x) / T
        ]
        evt = SymbolicDiscreteCallback([1.0], [k ~ x]; discrete_parameters = [k])
        return System(eqs, t, [vars; discs], params; systems, name, discrete_events = [evt])
    end

    @component function FilteredInputExplicit(; name, x0 = 0, T = 0.1)
        params = @parameters begin
            T = T
        end
        discs = @discretes begin
            k(t)[1:1] = [x0]
        end
        vars = @variables begin
            x(t) = k[1]
            dx(t) = 0
            ddx(t)
        end
        systems = []
        eqs = [
            D(x) ~ dx
            D(dx) ~ ddx
            D(k[1]) ~ 1.0
            dx ~ (k[1] - x) / T
        ]
        evt = SymbolicDiscreteCallback([1.0], [k[1] ~ x]; discrete_parameters = [k])
        return System(eqs, t, [vars; discs], params; systems, name, discrete_events = [evt])
    end

    @component function FilteredInputErr(; name, x0 = 0, T = 0.1)
        params = @parameters begin
            T = T
        end
        discs = @discretes begin
            k(t) = x0
        end
        vars = @variables begin
            x(t) = k
            dx(t) = 0
            ddx(t)
        end
        systems = []
        eqs = [
            D(x) ~ dx
            D(dx) ~ ddx
            dx ~ (k - x) / T
            D(k) ~ missing
        ]
        evt = SymbolicDiscreteCallback([1.0], [k ~ x]; discrete_parameters = [k])
        return System(eqs, t, [vars; discs], params; systems, name, discrete_events = [evt])
    end

    @named sys = FilteredInputErr()
    @test_throws ["derivative of discrete variable", "k(t)"] mtkcompile(sys)

    @mtkcompile sys = FilteredInput()
    vs = Set()
    for eq in equations(sys)
        SU.search_variables!(vs, eq)
    end
    for eq in observed(sys)
        SU.search_variables!(vs, eq)
    end

    @test !(D(sys.k) in vs)

    @mtkcompile sys = FilteredInputExplicit()
    obsfn1 = ModelingToolkit.build_explicit_observed_function(sys, sys.ddx)
    obsfn2 = ModelingToolkit.build_explicit_observed_function(sys, sys.dx)
    u = [1.0]
    p = MTKParameters(sys, [sys.k => [2.0], sys.T => 3.0])
    @test obsfn1(u, p, 0.0) ≈ (1 - obsfn2(u, p, 0.0)) / 3.0

    @testset "Called parameter still has derivative" begin
        @component function FilteredInput2(; name, x0 = 0, T = 0.1)
            ts = collect(0.0:0.1:10.0)
            spline = LinearInterpolation(ts .^ 2, ts)
            params = @parameters begin
                (k::LinearInterpolation)(..) = spline
                T = T
            end
            vars = @variables begin
                x(t) = k(t)
                dx(t) = 0
                ddx(t)
            end
            systems = []
            eqs = [
                D(x) ~ dx
                D(dx) ~ ddx
                dx ~ (k(t) - x) / T
            ]
            return System(eqs, t, vars, params; systems, name)
        end

        @mtkcompile sys = FilteredInput2()
        vs = Set()
        for eq in equations(sys)
            SU.search_variables!(vs, eq)
        end
        for eq in observed(sys)
            SU.search_variables!(vs, eq)
        end

        @test D(sys.k(t)) in vs
    end
end

@testset "Don't rely on metadata" begin
    @testset "ODESystem" begin
        @variables x(t) p
        @parameters q
        @discretes y(t)
        @mtkcompile sys = System(
            [D(x) ~ x * q, x^2 + y^2 ~ p], t, [x, y],
            [p, q]; initialization_eqs = [p + q ~ 3],
            bindings = [p => missing], guesses = [p => 1.0, y => 1.0]
        )
        @test length(equations(sys)) == 2
        @test length(parameters(sys)) == 2
        prob = ODEProblem(sys, [x => 1.0, q => 2.0], (0.0, 1.0))
        integ = init(prob, Rodas5P(); abstol = 1.0e-10, reltol = 1.0e-8)
        @test integ.ps[p] ≈ 1.0 atol = 1.0e-6
        @test integ[y] ≈ 0.0 atol = 1.0e-5
    end

    @testset "NonlinearSystem" begin
        @variables x p
        @parameters y q
        @mtkcompile sys = System(
            [0 ~ p * x + y, x^3 + y^3 ~ q], [x, y],
            [p, q]; initialization_eqs = [p ~ q + 1],
            guesses = [p => 1.0], bindings = [p => missing]
        )
        @test length(equations(sys)) == length(unknowns(sys)) == 1
        @test length(observed(sys)) == 1
        @test observed(sys)[1].lhs in Set([x, y])
        @test length(parameters(sys)) == 2
        prob = NonlinearProblem(sys, [x => 1.0, y => 1.0, q => 1.0])
        integ = init(prob, NewtonRaphson())
        @test prob.ps[p] ≈ 2.0
    end

    @testset "SDESystem" begin
        @variables x(t) p a
        @parameters q b
        @discretes y(t)
        @brownians c
        @mtkcompile sys = System(
            [D(x) ~ x + q * a, D(y) ~ y + p * b + c], t, [x, y],
            [p, q], [a, b, c]; initialization_eqs = [p + q ~ 4],
            guesses = [p => 1.0], bindings = [p => missing]
        )
        @test length(equations(sys)) == 2
        @test issetequal(unknowns(sys), [x, y])
        @test issetequal(parameters(sys), [p, q])
        @test isempty(brownians(sys))
        neqs = ModelingToolkit.get_noise_eqs(sys)
        @test issetequal(sum.(eachrow(neqs)), [q, 1 + p])
        prob = SDEProblem(sys, [x => 1.0, y => 1.0, q => 1.0], (0.0, 1.0))
        integ = init(prob, ImplicitEM())
        @test integ.ps[p] ≈ 3.0
    end

    # https://github.com/SciML/ModelingToolkit.jl/issues/4878
    @testset "Higher-order SDE" begin
        noise_by_lhs(sys) = Dict(
            eq.lhs => row for (eq, row) in
                zip(equations(sys), eachrow(ModelingToolkit.get_noise_eqs(sys)))
        )
        @parameters ω = 1.0 Q = 100.0
        @variables x(t) = 1.0 v(t) = 0.0 y(t) = 1.0
        @brownians B B2
        xt = unwrap(default_toterm(unwrap(D(x))))
        xtt = unwrap(default_toterm(unwrap(D(D(x)))))

        @mtkcompile sys = System([D(D(x)) + ω / Q * D(x) + ω^2 * x ~ B], t)
        rows = noise_by_lhs(sys)
        @test length(rows) == 2
        @test all(SU._iszero, rows[unwrap(D(x))])
        @test SU.unwrap_const(only(rows[unwrap(D(xt))])) == 1

        # Matches the same model written by hand in first order
        @mtkcompile sys1 = System([D(x) ~ v, D(v) ~ -ω / Q * v - ω^2 * x + B], t)
        prob = SDEProblem(sys, [xt => 0.0], (0.0, 1.0); seed = 1)
        prob1 = SDEProblem(sys1, [], (0.0, 1.0); seed = 1)
        sol = solve(prob, EM(); dt = 0.01)
        sol1 = solve(prob1, EM(); dt = 0.01)
        @test ModelingToolkit.SciMLBase.successful_retcode(sol)
        @test sol[x] ≈ sol1[x]

        @mtkcompile sys = System([D(D(D(x))) ~ -x + B], t)
        rows = noise_by_lhs(sys)
        @test length(rows) == 3
        @test all(SU._iszero, rows[unwrap(D(x))])
        @test all(SU._iszero, rows[unwrap(D(xt))])
        @test SU.unwrap_const(only(rows[unwrap(D(xtt))])) == 1

        @mtkcompile sys = System([D(D(x)) ~ -x + B, D(y) ~ -y + B + 2B2], t)
        rows = noise_by_lhs(sys)
        @test all(SU._iszero, rows[unwrap(D(x))])
        @test SU.unwrap_const.(rows[unwrap(D(xt))]) == [1, 0]
        @test SU.unwrap_const.(rows[unwrap(D(y))]) == [1, 2]

        @mtkcompile sys = System([D(x) ~ -D(D(x)) - x + 3B], t)
        rows = noise_by_lhs(sys)
        @test all(SU._iszero, rows[unwrap(D(x))])
        @test SU.unwrap_const(only(rows[unwrap(D(xt))])) == 3

        mixed_order_drift = [D(x) ~ -x, D(y) ~ D(D(x)) - y]
        mixed_order_systems = (
            brownian = System([D(x) ~ -x + 3B, D(y) ~ D(D(x)) - y + 5B2], t; name = :brownian),
            residual = System([0 ~ -D(x) - x + 3B, D(y) ~ D(D(x)) - y + 5B2], t; name = :residual),
            matrix = SDESystem(mixed_order_drift, [3 0; 0 5], t; name = :matrix),
            diagonal = SDESystem(mixed_order_drift, [3, 5], t; name = :diagonal),
        )
        @testset "Mixed-order SDE with $form noise" for (form, system) in pairs(mixed_order_systems)
            rows = noise_by_lhs(mtkcompile(system))
            @test SU.unwrap_const.(rows[unwrap(D(x))]) == [3]
            @test SU.unwrap_const.(rows[unwrap(D(y))]) == [5]
        end
    end
end

@testset "Deprecated `mtkcompile` and `@mtkcompile`" begin
    @variables x(t)
    @test_deprecated @mtkbuild sys = System([D(x) ~ x], t)
    @named sys = System([D(x) ~ x], t)
    @test_deprecated structural_simplify(sys)
end

@testset "`DifferentiatedVariableNotUnknownError` message" begin
    @variables q(t)
    uq = unwrap(q)
    err = ModelingToolkit.DifferentiatedVariableNotUnknownError(unwrap(D(q)), uq)
    @test sprint(showerror, err) ==
        "Variable $uq occurs differentiated as $(unwrap(D(q))) but is not an unknown of the system."

    scoped = unwrap(ModelingToolkit.ParentScope(ModelingToolkit.ParentScope(q)))
    err = ModelingToolkit.DifferentiatedVariableNotUnknownError(unwrap(D(scoped)), scoped)
    @test occursin("expects 2 more levels in the hierarchy", sprint(showerror, err))

    @test ModelingToolkit.expected_scope_depth(ModelingToolkit.LocalScope()) == 0
    @test ModelingToolkit.expected_scope_depth(ModelingToolkit.GlobalScope()) == -1
    @test ModelingToolkit.expected_scope_depth(
        ModelingToolkit.ParentScope(ModelingToolkit.LocalScope())
    ) == 1
end
