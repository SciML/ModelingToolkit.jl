using Test, ModelingToolkit, FMI, FMIZoo

const FMIExt = Base.get_extension(ModelingToolkit, :MTKFMIExt)

@testset "FMI $version functor" for (version, binding) in ((2, :FMI2CSFunctor), (3, :FMI3CSFunctor))
    # Julia emits binding deprecations outside the logging system.
    @test Base.isdeprecated(FMIExt, binding)
    Functor = getproperty(FMIExt, binding)
    refs = UInt32[]
    t_end = Ref(NaN)
    if version == 2
        fmu = loadFMU(joinpath(@__DIR__, "fmus", "SimpleAdder.fmu"); type = :CS)
        outputs = fmu.modelDescription.outputValueReferences
        inputs = fmu.modelDescription.inputValueReferences
        wrapper = FMIExt.FMI2InstanceWrapper(fmu, refs, refs, outputs, refs, inputs, 1.0e-6)
    else
        fmu = loadFMU("Feedthrough", "ModelicaReferenceFMUs", "0.0.39", "3.0"; type = :CS)
        outputs = filter(fmu.modelDescription.outputValueReferences) do ref
            FMI.dataTypeForValueReference(fmu, ref) === Float64
        end
        inputs = filter(fmu.modelDescription.inputValueReferences) do ref
            FMI.dataTypeForValueReference(fmu, ref) === Float64
        end
        wrapper = FMIExt.FMI3InstanceWrapper(fmu, refs, refs, outputs, refs, inputs)
    end
    selected_outputs = [last(outputs)]
    functor = Functor(refs, selected_outputs, t_end)
    @test functor isa Functor
    @test functor.state_value_references === refs
    @test functor.output_value_references === selected_outputs
    @test functor.t_end === t_end

    empty_values = Float64[]
    input_values = [2.0, 3.0]
    @test length(outputs) > 1
    try
        actual = functor(wrapper, (), view(input_values, :), (), 0.0)
        all_outputs = FMIExt.CSFunctor(length(outputs), nothing, 0.01)
        expected = all_outputs(wrapper, empty_values, input_values, empty_values, 0.0)
        @test first(expected) != last(expected)
        @test actual == last(expected)
        @test Functor(refs, reverse(outputs), t_end)(wrapper, (), input_values, (), 0.0) == reverse(expected)
        @test isempty(Functor(refs, refs, t_end)(wrapper, (), input_values, (), 0.0))
    finally
        FMIExt.reset_instance!(wrapper)
    end
end
