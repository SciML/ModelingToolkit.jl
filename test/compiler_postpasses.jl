using ModelingToolkit, Test, SymbolicUtils
using ModelingToolkit: D_nounits as D, t_nounits as t

struct CaptureDiscreteCompiler{F}
    capture::F
end

ModelingToolkit.discrete_compile_pass(::CaptureDiscreteCompiler) = true

function (pass::CaptureDiscreteCompiler)(sys, partitions, inputs, ci, clocks)
    pass.capture(partitions, clocks)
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
            pass = CaptureDiscreteCompiler() do partitions, clocks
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
        pass = CaptureDiscreteCompiler((partitions, clocks) -> (calls[] += 1))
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
