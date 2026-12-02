# Exercise discrete compiler handoff and postpasses through mtkcompile and structural_simplify.
using ModelingToolkit, Test, SymbolicUtils
import Graphs
import ModelingToolkitTearing as MTKTearing
import Symbolics
using Setfield: @set!
using ModelingToolkit: D_nounits as D, t_nounits as t, SymbolicContinuousCallback, SymbolicDiscreteCallback

struct CaptureDiscreteCompiler{F}
    capture::F
end

ModelingToolkit.discrete_compile_pass(::CaptureDiscreteCompiler) = true

function (pass::CaptureDiscreteCompiler)(sys, partitions, inputs, ci, clocks)
    pass.capture(partitions, inputs, ci, clocks)
    return sys
end

@testset "Sample intervals passed to the discrete compiler" begin
    @variables x(t) y(t) z(t)
    fast, slow = ShiftIndex(0.125), ShiftIndex(0.25)
    clocked_equations = [
        x(fast) ~ x(fast - 1) + SampleTime(),
        y(slow) ~ y(slow - 1) + SampleTime(),
    ]
    expected_original = Dict(
        Clock(0.125) => (x(fast) ~ x(fast - 1) + 0.125),
        Clock(0.25) => (y(slow) ~ y(slow - 1) + 0.25),
    )
    expected_working = Dict(
        Clock(0.125) => (0 ~ x(fast) + 0.125 - x(fast + 1)),
        Clock(0.25) => (0 ~ y(slow) + 0.25 - y(slow + 1)),
    )
    for hybrid in (false, true), reverse_order in (false, true)
        @testset "hybrid=$hybrid, reverse_order=$reverse_order" begin
            eqs = reverse_order ? reverse(clocked_equations) : clocked_equations
            @named sys = System(hybrid ? [D(z) ~ -z; eqs] : eqs, t)
            calls = Ref(0)
            pass = CaptureDiscreteCompiler() do partitions, inputs, ci, clocks
                calls[] += 1
                @test length(partitions) == 2
                @test Dict(clocks[i] => only(equations(part)) for (i, part) in enumerate(partitions)) ==
                    expected_working
                @test Dict(clocks[i] => only(part.original_eqs) for (i, part) in enumerate(partitions)) ==
                    expected_original
            end
            structural_simplify(sys; additional_passes = [pass])
            @test calls[] == 1
        end
    end
end

@testset "Conflicting periodic clocks" begin
    @variables x(t) y(t)
    fast, slow = ShiftIndex(0.125), ShiftIndex(0.25)
    for eq in (x(fast) ~ y(slow) + SampleTime(), y(slow) ~ x(fast) + SampleTime())
        @named sys = System([eq], t)
        calls = Ref(0)
        pass = CaptureDiscreteCompiler((partitions, inputs, ci, clocks) -> (calls[] += 1))
        @test_throws r"ArgumentError: Found clock partition with multiple associated clocks\." structural_simplify(
            sys; additional_passes = [pass]
        )
        @test calls[] == 0
    end
end

@testset "Brownian compilation applies the postpass once" begin
    @variables x(t)
    @brownians w
    @named brownian = System([D(x) ~ -x + 2w], t)
    @named explicit_noise = System([D(x) ~ -x], t; noise_eqs = [2;;])
    for sys in (brownian, explicit_noise)
        @testset "$(nameof(sys))" begin
            calls = Ref(0)
            function count_stochastic_pass(compiled)
                calls[] += 1
                noise = ModelingToolkit.get_noise_eqs(compiled)
                @test noise !== nothing && map(SymbolicUtils.unwrap_const, noise) == [2;;]
                return compiled
            end
            compiled = structural_simplify(sys; additional_passes = (count_stochastic_pass,))
            @test calls[] == 1
            @test equations(compiled) == [D(x) ~ -x]
        end
    end
end

@testset "Mixed Brownian and discrete compilation" begin
    @variables x(t) y(t)
    @brownians w
    k = ShiftIndex(0.125)
    st = SampleTime()
    for (rhs, expected) in ((1, 1), (st, 0.125))
        @testset "periodic RHS = $expected" begin
            @named sys = System([D(y) ~ -y + 2w, x(k) ~ rhs], t)
            calls = Symbol[]
            compiler = CaptureDiscreteCompiler() do partitions, inputs, ci, clocks
                push!(calls, :compiler)
                @test clocks[1] == Clock(0.125)
                part = only(partitions)
                eq = only(part.original_eqs)
                @test isequal(eq.rhs - eq.lhs, Symbolics.unwrap(expected - x(k)))
                @test !any(isequal(st), unknowns(part.sys))
                @test !any(isequal(st), unknowns(ci.ts.sys))
            end
            function count_stochastic_pass(compiled)
                push!(calls, :postpass)
                noise = ModelingToolkit.get_noise_eqs(compiled)
                @test noise !== nothing && map(SymbolicUtils.unwrap_const, noise) == [2;;]
                return compiled
            end
            compiled = mtkcompile(sys; additional_passes = [compiler, count_stochastic_pass])
            @test calls == [:compiler, :postpass]
            @test equations(compiled) == [D(y) ~ -y]
        end
    end
end

@testset "Mixed Brownian compilation reuses additional_passes" begin
    @variables x(t) y(t)
    @brownians w
    k = ShiftIndex(0.125)
    @named sys = System([D(y) ~ -y + 2w, x(k) ~ SampleTime()], t)
    calls = Symbol[]
    compiler = CaptureDiscreteCompiler() do partitions, inputs, ci, clocks
        push!(calls, :compiler)
    end
    function count_stochastic_pass(compiled)
        push!(calls, :postpass)
        @test equations(compiled) == [D(y) ~ -y]
        @test map(SymbolicUtils.unwrap_const, ModelingToolkit.get_noise_eqs(compiled)) == [2;;]
        return compiled
    end

    for passes in ((compiler, count_stochastic_pass), [compiler, count_stochastic_pass])
        @testset "$(passes isa Tuple ? "Tuple" : "Vector")" begin
            for attempt in 1:2
                @testset "compilation $attempt" begin
                    empty!(calls)
                    @test mtkcompile(sys; additional_passes = passes) isa System
                    @test calls == [:compiler, :postpass]
                    @test length(passes) == 2
                    @test Tuple(passes) === (compiler, count_stochastic_pass)
                end
            end
        end
    end
end

@testset "Additional passes traverse lazy iterators once" begin
    @variables x(t) y(t)
    @brownians w
    k = ShiftIndex(0.125)
    @named continuous = System([D(y) ~ -y], t)
    @named mixed = System([D(y) ~ -y + 2w, x(k) ~ SampleTime()], t)
    for (sys, discrete) in ((continuous, false), (mixed, true))
        @testset "$(nameof(sys))" begin
            predicate_calls = Ref(0)
            pass_calls = Ref(0)
            function count_postpass(compiled)
                pass_calls[] += 1
                return compiled
            end
            pass = discrete ?
                CaptureDiscreteCompiler((partitions, inputs, ci, clocks) -> (pass_calls[] += 1)) :
                count_postpass
            passes = Iterators.filter(_ -> (predicate_calls[] += 1) == 1, (pass,))
            @test mtkcompile(sys; additional_passes = passes) isa System
            @test pass_calls[] == 1
            @test predicate_calls[] == 1
        end
    end
end

@testset "SampleTime is removed from the discrete compiler inputs and structure" begin
    @variables x(t) z(t)
    k = ShiftIndex(0.125)
    st = SampleTime()
    sample = Sample(0.125)(z)
    initialized_sample_time = SampleTime(; init = 0.0)
    @named sys = System(
        [D(z) ~ -z, x(k) ~ x(k - 1) + sample + st + initialized_sample_time], t;
        initialization_eqs = [x(k) ~ SampleTime()],
    )
    calls = Ref(0)
    compiler = CaptureDiscreteCompiler() do partitions, inputs, ci, clocks
        calls[] += 1
        @test clocks[1] == Clock(0.125)
        part = only(partitions)
        @test initialization_equations(part.sys) == [x(k) ~ 0.125]
        @test any(isequal(Symbolics.unwrap(sample)), inputs[1])
        @test !any(isequal(st), inputs[1])
        @test any(isequal(initialized_sample_time), inputs[1])
        @test !any(isequal(st), part.fullvars)
        graph = part.structure.graph
        @test ModelingToolkit.ndsts(graph) == length(part.fullvars)
        @test Set(part.fullvars[ModelingToolkit.𝑠neighbors(graph, 1)]) ==
            Set(Symbolics.unwrap.((x(k), x(k + 1), sample, initialized_sample_time)))
        @test !any(isequal(st), ci.ts.fullvars)
        @test length(ci.var_domain) == length(ci.ts.fullvars)
        vertex_indices = Set(
            i for i in 1:(length(ci.ts.fullvars) + 1) if
                Graphs.has_vertex(ci.inference_graph, MTKTearing.ClockVertex.Variable(i))
        )
        @test vertex_indices == Set(eachindex(ci.ts.fullvars))
    end
    structural_simplify(sys; additional_passes = [compiler])
    @test calls[] == 1
end

@testset "SampleTime in discrete initialization equations" begin
    @variables x(t) y(t)
    fast, slow = ShiftIndex(0.125), ShiftIndex(0.25)
    @named sys = System(
        [x(fast) ~ x(fast - 1) + 1, y(slow) ~ y(slow - 1) + 1], t;
        initialization_eqs = [y(slow) ~ SampleTime(), x(fast) ~ SampleTime()],
    )
    calls = Ref(0)
    compiler = CaptureDiscreteCompiler() do partitions, inputs, ci, clocks
        calls[] += 1
        @test Dict(clocks[i] => only(initialization_equations(part.sys)) for (i, part) in enumerate(partitions)) ==
            Dict(Clock(0.125) => (x(fast) ~ 0.125), Clock(0.25) => (y(slow) ~ 0.25))
    end
    mtkcompile(sys; additional_passes = [compiler])
    @test calls[] == 1
end

@testset "SampleTime still supplies a continuous hold" begin
    @variables x(t) y(t)
    k = ShiftIndex(0.125)
    st = SampleTime()
    held = Hold(st)
    @named sys = System([x(k) ~ x(k - 1) + st, D(y) ~ -y + held], t)
    calls = Ref(0)
    compiler = CaptureDiscreteCompiler() do partitions, inputs, ci, clocks
        calls[] += 1
        part = only(partitions)
        @test clocks == [Clock(0.125), ModelingToolkit.ContinuousClock()]
        @test any(isequal(st), inputs[1])
        @test any(isequal(st), part.fullvars)
        @test any(isequal(held), inputs[2])
        @test only(part.original_eqs) == (x(k) ~ x(k - 1) + 0.125)
        @test only(equations(part)) == (0 ~ x(k) + 0.125 - x(k + 1))
        @test Set(part.fullvars[ModelingToolkit.𝑠neighbors(part.structure.graph, 1)]) ==
            Set(Symbolics.unwrap.((x(k), x(k + 1))))
    end
    mtkcompile(sys; additional_passes = [compiler])
    @test calls[] == 1
end

@testset "SampleTime cancellation updates incidence" begin
    @variables x(t) y(t) z(t)
    k = ShiftIndex(0.125)
    st = SampleTime()
    @named sys = System([x(k) ~ x(k - 1) + (st - 0.125) * y(k), y(k) ~ 2, D(z) ~ -z], t)
    calls = Ref(0)
    compiler = CaptureDiscreteCompiler() do partitions, inputs, ci, clocks
        calls[] += 1
        part = only(partitions)
        i = findfirst(eq -> isequal(eq.lhs, Symbolics.unwrap(x(k))), part.original_eqs)
        @test part.original_eqs[i] == (x(k) ~ x(k - 1))
        @test equations(part)[i] == (0 ~ x(k) - x(k + 1))
        @test Set(part.fullvars[ModelingToolkit.𝑠neighbors(part.structure.graph, i)]) ==
            Set(Symbolics.unwrap.((x(k), x(k + 1))))
        @test any(isequal(Symbolics.unwrap(y(k + 1))), part.fullvars)

        j = findfirst(eq -> isequal(eq.lhs, Symbolics.unwrap(x(k))), ci.ts.original_eqs)
        @test Set(ci.ts.fullvars[ModelingToolkit.𝑠neighbors(ci.ts.structure.graph, j)]) ==
            Set(Symbolics.unwrap.((x(k), x(k - 1))))
        y_idx = findfirst(isequal(Symbolics.unwrap(y(k))), ci.ts.fullvars)
        @test !(j in ModelingToolkit.𝑑neighbors(ci.ts.structure.graph, y_idx))
    end
    structural_simplify(sys; additional_passes = [compiler])
    @test calls[] == 1
end

@testset "SampleTime in initialization values" begin
    @variables x(t)
    k = ShiftIndex(0.125)
    st = SampleTime()
    for (field, value, expected) in (
            (:initial_conditions, st, 0.125),
            (:guesses, 1 + 2st, 1.25),
        )
        @testset "$field" begin
            options = NamedTuple{(field,)}(([x(k) => value],))
            @named sys = System([x(k) ~ x(k - 1) + st], t; options...)
            calls = Ref(0)
            compiler = CaptureDiscreteCompiler() do partitions, inputs, ci, clocks
                calls[] += 1
                part = only(partitions)
                values = field === :initial_conditions ? initial_conditions(part.sys) : guesses(part.sys)
                @test isequal(SymbolicUtils.unwrap_const(values[Symbolics.unwrap(x(k))]), expected)
                @test !any(isequal(st), only(inputs))
                @test !any(isequal(st), part.fullvars)
                @test only(part.original_eqs) == (x(k) ~ x(k - 1) + 0.125)
            end
            structural_simplify(sys; additional_passes = [compiler])
            @test calls[] == 1
        end
    end
end

@testset "SampleTime only in initialization values" begin
    @variables x(t) y(t)
    fast, slow = ShiftIndex(0.125), ShiftIndex(0.25)
    for field in (:initial_conditions, :guesses)
        @testset "$field" begin
            values = [x(fast) => SampleTime(), y(slow) => 1 + 2SampleTime()]
            @named sys = System(
                [x(fast) ~ x(fast - 1) + 1, y(slow) ~ y(slow - 1) + 1], t;
                NamedTuple{(field,)}((values,))...
            )
            calls = Ref(0)
            compiler = CaptureDiscreteCompiler() do partitions, inputs, ci, clocks
                calls[] += 1
                @test length(partitions) == 2
                for part in partitions
                    resolved = field === :initial_conditions ? initial_conditions(part.sys) : guesses(part.sys)
                    @test isequal(SymbolicUtils.unwrap_const(resolved[Symbolics.unwrap(x(fast))]), 0.125)
                    @test isequal(SymbolicUtils.unwrap_const(resolved[Symbolics.unwrap(y(slow))]), 1.5)
                end
            end
            mtkcompile(sys; additional_passes = [compiler])
            @test calls[] == 1
        end
    end
end

@testset "SampleTime in parameter bindings" begin
    @variables x(t)
    @parameters gain
    k = ShiftIndex(0.125)
    st = SampleTime()
    @named sys = System([x(k) ~ x(k - 1) + st + gain], t; bindings = [gain => 2st])
    calls = Ref(0)
    compiler = CaptureDiscreteCompiler() do partitions, inputs, ci, clocks
        calls[] += 1
        part = only(partitions)
        @test isequal(SymbolicUtils.unwrap_const(bindings(part.sys)[Symbolics.unwrap(gain)]), 0.25)
        @test !any(isequal(st), only(inputs))
    end
    mtkcompile(sys; additional_passes = [compiler])
    @test calls[] == 1
end

@testset "SampleTime still used by a nested initialization value" begin
    @variables x(t)
    k = ShiftIndex(0.125)
    st = SampleTime()
    guess = Hold(st)
    @named sys = System([x(k) ~ x(k - 1) + st], t; guesses = [x(k) => guess])
    calls = Ref(0)
    compiler = CaptureDiscreteCompiler() do partitions, inputs, ci, clocks
        calls[] += 1
        part = only(partitions)
        @test isequal(guesses(part.sys)[Symbolics.unwrap(x(k))], Symbolics.unwrap(guess))
        @test any(isequal(st), only(inputs))
        @test any(isequal(st), part.fullvars)
        @test only(part.original_eqs) == (x(k) ~ x(k - 1) + 0.125)
    end
    structural_simplify(sys; additional_passes = [compiler])
    @test calls[] == 1
end

@testset "SampleTime in event conditions and affects" begin
    @variables x(t) y(t)
    k = ShiftIndex(0.125)
    st = SampleTime()
    for (condition, expected_condition, keep_source) in (
            (t > st, t > 0.125, false),
            (t > Hold(st), t > Hold(st), true),
        )
        @testset "retained source = $keep_source" begin
            @named sys = System(
                [x(k) ~ x(k - 1) + st, D(y) ~ -y], t;
                discrete_events = [condition => [y ~ 2st]],
            )
            calls = Ref(0)
            compiler = CaptureDiscreteCompiler() do partitions, inputs, ci, clocks
                calls[] += 1
                event = only(discrete_events(only(partitions).sys))
                @test isequal(event.conditions, Symbolics.unwrap(expected_condition))
                @test event.affect.affect == [y ~ 0.25]
                @test any(isequal(st), inputs[1]) == keep_source
            end
            mtkcompile(sys; additional_passes = [compiler])
            @test calls[] == 1
        end
    end
end

struct InstallClockCallbacks{F}
    install::F
end
ModelingToolkit.discrete_compile_pass(::InstallClockCallbacks) = true
(p::InstallClockCallbacks)(sys, partitions, inputs, ci, clocks) = p.install(sys, only(partitions).sys)

@testset "Brownian assembly preserves discrete compiler callbacks and initialization" begin
    @variables x(t) y(t)
    @parameters p q
    @brownians w
    k = ShiftIndex(0.125)
    @named mixed = System(
        [D(y) ~ -p * y + q + 2w, x(k) ~ 1], t; initialization_eqs = [x(k) ~ SampleTime()],
    )
    compiler = InstallClockCallbacks() do sys, partition
        init = initialization_equations(partition)
        @test init == [x(k) ~ 0.125]
        sys = set_defaults(sys, (p => 2q, y => 3.0))
        @set! sys.guesses = merge(guesses(sys), Dict(Symbolics.unwrap(y) => 4.0))
        @set! sys.initialization_eqs = init
        @set! sys.discrete_events = [SymbolicDiscreteCallback([0.125] => [y ~ 1]; iv = t)]
        @set! sys.continuous_events = [SymbolicContinuousCallback([y ~ 2], [y ~ 0]; iv = t)]
        return sys
    end
    compiled = mtkcompile(mixed; additional_passes = [compiler])
    @test [(cb.conditions, observed(cb.affect.system)) for cb in discrete_events(compiled)] ==
        [([0.125], [y ~ 1])]
    @test [(cb.conditions, observed(cb.affect.system)) for cb in continuous_events(compiled)] ==
        [([y ~ 2], [y ~ 0])]
    @test initialization_equations(compiled) == [x(k) ~ 0.125]
    @test isequal(get(bindings(compiled), Symbolics.unwrap(p), nothing), Symbolics.unwrap(2q))
    @test isequal(SymbolicUtils.unwrap_const(get(initial_conditions(compiled), Symbolics.unwrap(y), nothing)), 3.0)
    @test isequal(SymbolicUtils.unwrap_const(get(guesses(compiled), Symbolics.unwrap(y), nothing)), 4.0)
    @test map(SymbolicUtils.unwrap_const, ModelingToolkit.get_noise_eqs(compiled)) == [2;;]
end

# Accessing this metadata through the array interface would execute user code.
struct ClockMetadataArray <: AbstractVector{Any}
    stored::Any
end
Base.getproperty(::ClockMetadataArray, ::Symbol) = error("unexpected metadata access")
Base.size(::ClockMetadataArray) = error("unexpected metadata access")
Base.getindex(::ClockMetadataArray, ::Int) = error("unexpected metadata access")
SymbolicUtils.unwrap(::ClockMetadataArray) = error("unexpected metadata access")

@testset "SampleTime references in user metadata" begin
    @variables x(t)
    k = ShiftIndex(0.125)
    st = SampleTime()
    partial = Vector{Any}(undef, 2)
    partial[2] = st
    cycle = Any[nothing, st]
    cycle[1] = cycle
    for (label, payload, keep_source) in (
            ("unassigned", Vector{Any}(undef, 1), false),
            ("partially assigned", partial, true),
            ("unassigned reference", Ref{Any}(), false),
            ("cycle", cycle, true),
            ("custom array", ClockMetadataArray(st), true),
        )
        @testset "$label" begin
            @named sys = System([x(k) ~ x(k - 1) + st], t; metadata = [Int => payload])
            calls = Ref(0)
            compiler = CaptureDiscreteCompiler() do partitions, inputs, ci, clocks
                calls[] += 1
                @test any(isequal(st), only(inputs)) == keep_source
                @test only(only(partitions).original_eqs) == (x(k) ~ x(k - 1) + 0.125)
            end
            mtkcompile(sys; additional_passes = [compiler])
            @test calls[] == 1
        end
    end
end
