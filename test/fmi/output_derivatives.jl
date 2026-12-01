using ModelingToolkit: FMIComponent, build_function, equations, iscall, operation, arguments, value
using ModelingToolkit: System, MTKParameters, @variables, mtkcompile, unknowns,
    generate_rhs, expand_derivatives, Differential, ODEProblem
using ModelingToolkit: t_nounits as t, D_nounits as D
import ModelingToolkit
import FMIImport as FMI
using Test

const CUBIC_DERIVATIVE_CALLS = Ref(0)
const CUBIC_BATCHES = Vector{Int32}[]

# Native entry points for y = t^3, sampled at the communication point t = 1.
function cubic_output_derivative(_, refs, nrefs, orders, values)
    batch = Int32[]
    for i in 1:nrefs
        unsafe_load(refs, i) == 17 || return FMI.fmi2StatusError
        order = unsafe_load(orders, i)
        order in (1, 2) || return FMI.fmi2StatusError
        push!(batch, order)
        unsafe_store!(values, order == 1 ? 3.0 : 6.0, i)
    end
    push!(CUBIC_BATCHES, batch)
    CUBIC_DERIVATIVE_CALLS[] += 1
    return FMI.fmi2StatusOK
end

function cubic_output_derivative_fmi3(instance, refs, nrefs, orders, values, nvalues)
    nvalues == nrefs || return FMI.fmi3StatusError
    return cubic_output_derivative(instance, refs, nrefs, orders, values)
end

function cubic_fmu(::Val{2}, path; with_input = false, mixed = false, unused_output = false, stateful = false)
    input = with_input ? """
        <ScalarVariable name="u" valueReference="19" causality="input" variability="continuous">
            <Real start="0"/>
        </ScalarVariable>
        """ : ""
    bias = mixed ? """<ScalarVariable name="bias" valueReference="20" causality="output" variability="constant"><Real start="4"/></ScalarVariable>""" : ""
    unused = unused_output ? """<ScalarVariable name="other" valueReference="21" causality="output" variability="continuous"><Real/></ScalarVariable>""" : ""
    extra = join("""<Unknown index="$idx"/>""" for idx in 3:(2 + mixed + unused_output))
    state_index = 3 + mixed + unused_output + with_input
    states = stateful ? """
        <ScalarVariable name="s" valueReference="22" variability="continuous" initial="exact"><Real start="0"/></ScalarVariable>
        <ScalarVariable name="der(s)" valueReference="23" variability="continuous"><Real derivative="$state_index"/></ScalarVariable>
        """ : ""
    derivatives = stateful ? """<Derivatives><Unknown index="$(state_index + 1)"/></Derivatives>""" : ""
    write(
        path,
        """
        <fmiModelDescription fmiVersion="2.0" modelName="Cubic" guid="cubic">
            <CoSimulation modelIdentifier="Cubic" maxOutputDerivativeOrder="2"/>
            <ModelVariables>
                <ScalarVariable name="y" valueReference="17" causality="output" variability="continuous">
                    <Real/>
                </ScalarVariable>
                <ScalarVariable name="gain" valueReference="18" causality="parameter" variability="fixed">
                    <Real start="1"/>
                </ScalarVariable>
                $bias
                $unused
                $input
                $states
            </ModelVariables>
            <ModelStructure><Outputs><Unknown index="1"/>$extra</Outputs>$derivatives</ModelStructure>
        </fmiModelDescription>
        """
    )
    fmu = FMI.FMU2()
    fmu.modelDescription = FMI.fmi2LoadModelDescription(path)
    fmu.cGetRealOutputDerivatives = @cfunction(
        cubic_output_derivative, FMI.fmi2Status,
        (
            FMI.fmi2Component, Ptr{FMI.fmi2ValueReference}, Csize_t,
            Ptr{FMI.fmi2Integer}, Ptr{FMI.fmi2Real},
        )
    )
    return fmu
end

function cubic_fmu(::Val{3}, path; with_input = false, mixed = false, unused_output = false, stateful = false)
    input = with_input ? """
        <Float64 name="u" valueReference="19" causality="input" variability="continuous" start="0"/>
        """ : ""
    bias = mixed ? """<Float64 name="bias" valueReference="20" causality="output" variability="constant" start="4"/>""" : ""
    unused = unused_output ? """<Float64 name="other" valueReference="21" causality="output" variability="continuous"/>""" : ""
    extra = (mixed ? """<Output valueReference="20"/>""" : "") * (unused_output ? """<Output valueReference="21"/>""" : "")
    states = stateful ? """
        <Float64 name="s" valueReference="22" variability="continuous" initial="exact" start="0"/>
        <Float64 name="der(s)" valueReference="23" variability="continuous" derivative="22"/>
        """ : ""
    derivatives = stateful ? """<ContinuousStateDerivative valueReference="23"/>""" : ""
    write(
        path,
        """
        <fmiModelDescription fmiVersion="3.0" modelName="Cubic" instantiationToken="cubic">
            <CoSimulation modelIdentifier="Cubic" maxOutputDerivativeOrder="2"/>
            <ModelVariables>
                <Float64 name="y" valueReference="17" causality="output" variability="continuous"/>
                <Float64 name="gain" valueReference="18" causality="parameter" variability="fixed" start="1"/>
                $bias
                $unused
                $input
                $states
            </ModelVariables>
            <ModelStructure><Output valueReference="17"/>$extra$derivatives</ModelStructure>
        </fmiModelDescription>
        """
    )
    fmu = FMI.FMU3()
    fmu.modelDescription = FMI.fmi3LoadModelDescription(path)
    fmu.cGetOutputDerivatives = @cfunction(
        cubic_output_derivative_fmi3, FMI.fmi3Status,
        (
            FMI.fmi3Instance, Ptr{FMI.fmi3ValueReference}, Csize_t,
            Ptr{FMI.fmi3Int32}, Ptr{FMI.fmi3Float64}, Csize_t,
        )
    )
    return fmu
end

include("output_derivative_sampling.jl")

@testset "CoSimulation output derivatives" begin
    @testset "FMI $version CoSimulation output derivatives" for version in (2, 3)
        mktempdir() do dir
            ext = Base.get_extension(ModelingToolkit, :MTKFMIExt)
            fmu = install_mock_output!(cubic_fmu(Val(version), joinpath(dir, "modelDescription.xml")))
            component = FMIComponent(
                Val(version); fmu, type = :CS, name = :cubic, communication_step_size = 0.1
            )
            rhs = only(eq.rhs for eq in equations(component) if iscall(eq.lhs) && operation(eq.lhs) isa Differential)
            args = arguments(rhs)
            @test value(args[3]) === 1
            gain = getproperty(component, :gain; namespace = false)

            empty_refs = UInt32[]
            outputs = UInt32[17]
            params = UInt32[18]
            if version == 2
                functor = ext.FMI2CSFunctor(empty_refs, outputs, Ref(2.0))
                wrapper = ext.FMI2InstanceWrapper(fmu, empty_refs, empty_refs, outputs, params, empty_refs, 1.0e-6)
                wrapper.instance = FMI.FMU2Component(C_NULL, fmu)
                wrapper.instance.type = FMI.fmi2TypeCoSimulation
            else
                functor = ext.FMI3CSFunctor(empty_refs, outputs, Ref(2.0))
                wrapper = ext.FMI3InstanceWrapper(fmu, empty_refs, empty_refs, outputs, params, empty_refs)
                wrapper.instance = FMI.FMU3Instance(C_NULL, fmu)
                wrapper.instance.type = FMI.fmi3TypeCoSimulation
            end
            wrapper.instance.t = 1.0

            initial_outputs, = build_function(
                [eq.rhs for eq in ModelingToolkit.initialization_equations(component)],
                getproperty(component, :functor; namespace = false), args[1], gain, t;
                expression = Val(false)
            )
            samples = ext.OutputDerivativeSamples(UInt32[17], Int32[1], [NaN])
            ext.sample_output_derivatives!(wrapper, samples)
            second = ext.OutputDerivativeSamples(UInt32[17], Int32[2], [NaN])
            ext.sample_output_derivatives!(wrapper, second)
            @test [initial_outputs(functor, wrapper, 1.0, 1.0); samples.values; second.values] == [1.0, 3.0, 6.0]
            first_derivative = build_function(rhs, args[1], args[5], t; expression = Val(false))
            @test first_derivative(wrapper, samples, 1.0) === 3.0
            @test ext.getOutputDerivative(wrapper, UInt32(17), 2, 1.0, second) === 6.0
            @test ext.getOutputDerivative(wrapper, UInt32(17), Int32(1), 1.0, samples) === 3.0

            @testset "Symbolic higher orders" begin
                second_rhs = expand_derivatives(D(rhs))
                @test operation(second_rhs) === operation(rhs)
                @test value(arguments(second_rhs)[3]) === 2
                second_derivative = build_function(
                    second_rhs, args[1], args[5], t; expression = Val(false)
                )
                @test second_derivative(wrapper, second, 1.0) === 6.0

                third_rhs = expand_derivatives(D(second_rhs))
                @test value(arguments(third_rhs)[3]) === 3
                third_derivative = build_function(
                    third_rhs, args[1], args[5], t; expression = Val(false)
                )
                @test_throws ["FMU \"Cubic\"", "output \"y\"", "order 3", "maximum 2"] third_derivative(
                    wrapper, samples, 1.0
                )
            end

            @variables x(t) z(t)
            @testset "Composed explicit derivative" begin
                model = System([D(x) ~ D(component.y)], t; systems = [component], name = :parent)
                calls = CUBIC_DERIVATIVE_CALLS[]
                sys = mtkcompile(model)
                p = MTKParameters(
                    sys, [
                        component.wrapper => wrapper, component.functor => functor,
                        component.__mtk_internal_o => [1.0], held_parameter(sys) => samples, x => 0.5,
                    ]; t0 = 1.0
                )
                rhs_function = generate_rhs(sys; expression = Val{false}, wrap_gfw = Val{true})
                @test CUBIC_DERIVATIVE_CALLS[] == calls
                @test only(rhs_function([0.5], p, 1.0)) ≈ 3.0
                @test CUBIC_DERIVATIVE_CALLS[] == calls
            end

            @testset "Composed index reduction" begin
                model = System(
                    [D(x) ~ z, 0 ~ sin(x) - component.y], t; systems = [component], name = :parent
                )
                calls = CUBIC_DERIVATIVE_CALLS[]
                sys = mtkcompile(model)
                p = MTKParameters(
                    sys, [
                        component.wrapper => wrapper, component.functor => functor,
                        component.__mtk_internal_o => [1.0], held_parameter(sys) => samples, x => 0.5,
                    ]; t0 = 1.0
                )
                rhs_function = generate_rhs(sys; expression = Val{false}, wrap_gfw = Val{true})
                @test CUBIC_DERIVATIVE_CALLS[] == calls
                # At x = 0.5 the differentiated constraint is cos(x) * x′ - 3 = 0.
                # The held cubic output equals 1, so the original constraint is off manifold.
                u = [isequal(var, x) ? 0.5 : 3.0 / cos(0.5) for var in unknowns(sys)]
                @test rhs_function(u, p, 1.0) ≈ [sin(0.5) - 1.0, 0.0]
                u_zero_slope = [isequal(var, x) ? 0.5 : 0.0 for var in unknowns(sys)]
                @test rhs_function(u_zero_slope, p, 1.0) ≈ [sin(0.5) - 1.0, -3.0]
                @test CUBIC_DERIVATIVE_CALLS[] == calls
            end

            wrapper.instance = nothing
            fmu.modelDescription.coSimulation.maxOutputDerivativeOrder = 1
            @test_throws ["FMU \"Cubic\"", "output \"y\"", "order 2", "maximum 1"] ext.getOutputDerivative(
                wrapper, UInt32(17), 2, 1.0, second
            )
            @test wrapper.instance === nothing
        end
    end
end
