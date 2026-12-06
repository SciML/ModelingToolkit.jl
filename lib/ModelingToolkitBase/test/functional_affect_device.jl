# Not part of any test group. Run it in an environment with ModelingToolkitBase, OpenCL,
# SciMLBase, SymbolicIndexingInterface, Test and an OpenCL driver such as pocl_jll (CPU):
#     julia +1.11 --project=<env> -e 'using pocl_jll; include("test/functional_affect_device.jl")'
using ModelingToolkitBase, OpenCL, Test
using ModelingToolkitBase: ImperativeAffect, SymbolicDiscreteCallback, without_parameter_hooks,
    t_nounits as t, D_nounits as D
using SymbolicIndexingInterface: state_values, parameter_values, current_time, parameter_index
import SciMLBase, SymbolicIndexingInterface

include("replay_affect.jl")

struct DeviceAffectProvider{U, P, T}
    state::U
    parameters::P
    time::T
end

SymbolicIndexingInterface.state_values(provider::DeviceAffectProvider) = provider.state
SymbolicIndexingInterface.parameter_values(provider::DeviceAffectProvider) = provider.parameters
SymbolicIndexingInterface.current_time(provider::DeviceAffectProvider) = provider.time

# The affect is a type parameter so that the compiler removes the disabled jump reset
function run_affect_kernel(::Val{affect}, state, parameters) where {affect}
    affect(DeviceAffectProvider(state, parameters, 0.5f0))
    return
end

legacy_affect(m, o, ctx, provider) = (; x = o.value, k = m.k + 1.0f0)

function extended_affect(m, o, ctx, provider, observed_at)
    point = observed_at(state_values(provider), parameter_values(provider), current_time(provider) + 1.0f0)
    return (; x = point.value, k = m.k + 1.0f0)
end

@testset verbose = true "hook-free FunctionalAffect on $(cl.device().name)" begin
    @variables x(t) = 2.0f0 [irreducible = true]
    @parameters k = 3.0f0
    for (name, (f, expected)) in pairs(
            (
                legacy_affect = (legacy_affect, 5.5f0),
                extended_affect = (ReplayAffect(extended_affect), 6.5f0),
            )
        )
        @testset "$name" begin
            effect = ImperativeAffect(f; modified = (; x, k), observed = (; value = x + k + t))
            event = SymbolicDiscreteCallback([0.5], effect; reinitializealg = SciMLBase.NoInit())
            @named model = System([D(x) ~ k], t, [x], [k]; discrete_events = [event])
            sys = mtkcompile(model; split = false)
            captured = Ref{Any}()
            function strip_hooks(affect, event, sys; role)
                return captured[] = without_parameter_hooks(affect)
            end
            prob = ODEProblem(sys, [], (0.0f0, 1.0f0); affect_transform = strip_hooks)
            state = CLArray(Float32.(prob.u0))
            expected_parameters = Float32.(prob.p)
            parameters = CLArray(expected_parameters)
            affect = captured[]
            @test isbits(affect)
            @opencl global_size = 1 run_affect_kernel(Val(affect), state, parameters)
            @test Array(state) == [expected]
            expected_parameters[parameter_index(sys, k)] = 4.0f0
            @test Array(parameters) == expected_parameters
        end
    end
end
