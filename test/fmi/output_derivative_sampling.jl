using OrdinaryDiffEq: Tsit5, init, solve!

const MTKBase = ModelingToolkit.ModelingToolkitBase
const SII = MTKBase.SymbolicIndexingInterface

# Supply the value-provider methods used by the compiled callback without a solver.
mutable struct SamplingIntegrator{P, F}
    u::Vector{Float64}
    p::P
    t::Float64
    f::F
end
SII.state_values(integrator::SamplingIntegrator) = integrator.u
SII.parameter_values(integrator::SamplingIntegrator) = integrator.p
SII.current_time(integrator::SamplingIntegrator) = integrator.t

function held_parameter(sys, wrapper = nothing)
    callbacks = ModelingToolkit.discrete_events(sys)
    if wrapper !== nothing
        callbacks = filter(callbacks) do cb
            init = cb.initialize
            isequal(init.obs[findfirst(==(:wrapper), init.obs_syms)], value(wrapper))
        end
    end
    init = only(callbacks).initialize
    return init.modified[findfirst(==(:output_derivatives), init.mod_syms)]
end

const NATIVE_CALLS = Ref(0)
const NATIVE_WRITES = Ref(0)
const NATIVE_INPUT = Ref(0.0)
const COMMUNICATION_POINT = Ref(0.0)
const SAMPLED_POINTS = Float64[]

function mock_ok(args...)
    NATIVE_CALLS[] += 1
    return FMI.fmi2StatusOK
end
function mock_instantiate(args...)
    NATIVE_CALLS[] += 1
    return Ptr{Cvoid}(NATIVE_CALLS[])
end
function mock_free(_)
    NATIVE_CALLS[] += 1
    return nothing
end
function mock_init(_, _, _, start, _, _)
    COMMUNICATION_POINT[] = start
    return mock_ok()
end
function mock_set_real(_, refs, nrefs, values)
    NATIVE_WRITES[] += 1
    for i in 1:nrefs
        unsafe_load(refs, i) == 19 && (NATIVE_INPUT[] = unsafe_load(values, i))
    end
    return mock_ok()
end
mock_set_float64(instance, refs, nrefs, values, _) = mock_set_real(instance, refs, nrefs, values)

function mock_get_real(_, refs, nrefs, values)
    for i in 1:nrefs
        ref = unsafe_load(refs, i)
        ref in (17, 20, 21, 22) || return FMI.fmi2StatusError
        unsafe_store!(values, ref == 22 ? 0.0 : ref == 17 ? 1.0 : 4.0, i)
    end
    return mock_ok()
end
mock_get_float64(instance, refs, nrefs, values, _) = mock_get_real(instance, refs, nrefs, values)

function mock_get_derivative(_, refs, nrefs, orders, values)
    nrefs == 1 && unsafe_load(refs) == 17 && unsafe_load(orders) == 1 || return FMI.fmi2StatusError
    push!(SAMPLED_POINTS, COMMUNICATION_POINT[])
    unsafe_store!(values, NATIVE_INPUT[])
    return mock_ok()
end
function mock_get_derivative_fmi3(instance, refs, nrefs, orders, values, _)
    return mock_get_derivative(instance, refs, nrefs, orders, values)
end

function mock_step(_, start, dt, _)
    COMMUNICATION_POINT[] = start + dt
    return mock_ok()
end
function mock_step_fmi3(instance, start, dt, set_state, _, _, _, last_successful)
    unsafe_store!(last_successful, start + dt)
    return mock_step(instance, start, dt, set_state)
end

function install_mock_output!(fmu::FMI.FMU2)
    fmu.cGetReal = @cfunction(
        mock_get_real, FMI.fmi2Status,
        (FMI.fmi2Component, Ptr{FMI.fmi2ValueReference}, Csize_t, Ptr{FMI.fmi2Real})
    )
    return fmu
end

function install_mock_output!(fmu::FMI.FMU3)
    fmu.cGetFloat64 = @cfunction(
        mock_get_float64, FMI.fmi3Status,
        (FMI.fmi3Instance, Ptr{FMI.fmi3ValueReference}, Csize_t, Ptr{FMI.fmi3Float64}, Csize_t)
    )
    return fmu
end

function install_sampling_mock!(fmu::FMI.FMU2)
    fmu.type = FMI.fmi2TypeCoSimulation
    fmu.fmuResourceLocation = ""
    fmu.executionConfig = deepcopy(fmu.executionConfig)
    fmu.executionConfig.externalCallbacks = false
    fmu.cInstantiate = @cfunction(
        mock_instantiate, FMI.fmi2Component,
        (
            FMI.fmi2String, FMI.fmi2Type, FMI.fmi2String, FMI.fmi2String,
            Ptr{FMI.fmi2CallbackFunctions}, FMI.fmi2Boolean, FMI.fmi2Boolean,
        )
    )
    fmu.cSetupExperiment = @cfunction(
        mock_init, FMI.fmi2Status,
        (FMI.fmi2Component, FMI.fmi2Boolean, FMI.fmi2Real, FMI.fmi2Real, FMI.fmi2Boolean, FMI.fmi2Real)
    )
    fmu.cEnterInitializationMode = @cfunction(mock_ok, FMI.fmi2Status, (FMI.fmi2Component,))
    fmu.cExitInitializationMode = fmu.cEnterInitializationMode
    fmu.cTerminate = fmu.cEnterInitializationMode
    fmu.cFreeInstance = @cfunction(mock_free, Cvoid, (FMI.fmi2Component,))
    fmu.cSetReal = @cfunction(
        mock_set_real, FMI.fmi2Status,
        (FMI.fmi2Component, Ptr{FMI.fmi2ValueReference}, Csize_t, Ptr{FMI.fmi2Real})
    )
    install_mock_output!(fmu)
    fmu.cGetRealOutputDerivatives = @cfunction(
        mock_get_derivative, FMI.fmi2Status,
        (FMI.fmi2Component, Ptr{FMI.fmi2ValueReference}, Csize_t, Ptr{FMI.fmi2Integer}, Ptr{FMI.fmi2Real})
    )
    fmu.cDoStep = @cfunction(
        mock_step, FMI.fmi2Status, (FMI.fmi2Component, FMI.fmi2Real, FMI.fmi2Real, FMI.fmi2Boolean)
    )
    return fmu
end

function install_sampling_mock!(fmu::FMI.FMU3)
    fmu.type = FMI.fmi3TypeCoSimulation
    fmu.fmuResourceLocation = ""
    fmu.cInstantiateCoSimulation = @cfunction(
        mock_instantiate, FMI.fmi3Instance,
        (
            FMI.fmi3String, FMI.fmi3String, FMI.fmi3String, FMI.fmi3Boolean, FMI.fmi3Boolean,
            FMI.fmi3Boolean, FMI.fmi3Boolean, Ptr{FMI.fmi3ValueReference}, Csize_t,
            FMI.fmi3InstanceEnvironment, Ptr{Cvoid}, Ptr{Cvoid},
        )
    )
    fmu.cEnterInitializationMode = @cfunction(
        mock_init, FMI.fmi3Status,
        (FMI.fmi3Instance, FMI.fmi3Boolean, FMI.fmi3Float64, FMI.fmi3Float64, FMI.fmi3Boolean, FMI.fmi3Float64)
    )
    fmu.cExitInitializationMode = @cfunction(mock_ok, FMI.fmi3Status, (FMI.fmi3Instance,))
    fmu.cTerminate = fmu.cExitInitializationMode
    fmu.cFreeInstance = @cfunction(mock_free, Cvoid, (FMI.fmi3Instance,))
    fmu.cSetFloat64 = @cfunction(
        mock_set_float64, FMI.fmi3Status,
        (FMI.fmi3Instance, Ptr{FMI.fmi3ValueReference}, Csize_t, Ptr{FMI.fmi3Float64}, Csize_t)
    )
    install_mock_output!(fmu)
    fmu.cGetOutputDerivatives = @cfunction(
        mock_get_derivative_fmi3, FMI.fmi3Status,
        (
            FMI.fmi3Instance, Ptr{FMI.fmi3ValueReference}, Csize_t,
            Ptr{FMI.fmi3Int32}, Ptr{FMI.fmi3Float64}, Csize_t,
        )
    )
    fmu.cDoStep = @cfunction(
        mock_step_fmi3, FMI.fmi3Status,
        (
            FMI.fmi3Instance, FMI.fmi3Float64, FMI.fmi3Float64, FMI.fmi3Boolean,
            Ptr{FMI.fmi3Boolean}, Ptr{FMI.fmi3Boolean}, Ptr{FMI.fmi3Boolean}, Ptr{FMI.fmi3Float64},
        )
    )
    return fmu
end

@testset "CoSimulation sampling regressions" begin
    @testset "Held CoSimulation outputs" begin
        @testset "FMI $version, maximum $maximum_order" for version in (2, 3), maximum_order in (nothing, 0)
            mktempdir() do dir
                fmu = cubic_fmu(Val(version), joinpath(dir, "modelDescription.xml"))
                fmu.modelDescription.coSimulation.maxOutputDerivativeOrder = maximum_order
                component = FMIComponent(Val(version); fmu, type = :CS, name = :cubic, communication_step_size = 0.1)
                @variables x(t)
                sys = mtkcompile(System([D(x) ~ x + D(component.y)], t; systems = [component], name = :parent))
                p = MTKParameters(sys, [component.__mtk_internal_o => [1.0], x => 0.5]; t0 = 1.0)
                rhs = generate_rhs(sys; expression = Val{false}, wrap_gfw = Val{true})
                @test only(rhs([0.5], p, 1.0)) ≈ 0.5
            end
        end
    end

    @testset "CoSimulation derivative sampling" begin
        @testset "FMI $version" for version in (2, 3)
            mktempdir() do dir
                empty!(SAMPLED_POINTS)
                fmu = install_sampling_mock!(cubic_fmu(Val(version), joinpath(dir, "modelDescription.xml"); with_input = true))
                fmu.modelDescription.coSimulation.maxOutputDerivativeOrder = 1
                component = FMIComponent(
                    Val(version); fmu, type = :CS, name = :cubic, communication_step_size = 0.1, stop_time = 2.0
                )
                @variables x(t)
                sys = mtkcompile(
                    System(
                        [D(x) ~ D(component.y), component.u ~ 2.0 + 60.0 * (t - 1.0)],
                        t; systems = [component], name = :parent
                    )
                )
                callback = only(ModelingToolkit.discrete_events(sys))
                initialize = MTKBase.without_parameter_hooks(MTKBase.compile_functional_affect(callback.initialize, sys))
                step! = MTKBase.without_parameter_hooks(MTKBase.compile_functional_affect(callback.affect, sys))
                finalize! = MTKBase.without_parameter_hooks(MTKBase.compile_functional_affect(callback.finalize, sys))

                parameters_at_start = [component.__mtk_internal_o => [1.0], x => 0.5]
                p = MTKParameters(sys, parameters_at_start; t0 = 1.0)
                rhs = generate_rhs(sys; expression = Val{false}, wrap_gfw = Val{true})
                integrator = SamplingIntegrator([0.5], p, 1.0, (; sys))
                initialize(integrator)
                try
                    @test SAMPLED_POINTS ≈ [1.0]
                    counts = (NATIVE_CALLS[], NATIVE_WRITES[])
                    @test only(rhs(integrator.u, p, 1.0)) ≈ 2.0
                    @test only(rhs(integrator.u, p, 1.05)) ≈ 2.0
                    @test (NATIVE_CALLS[], NATIVE_WRITES[]) == counts

                    integrator.t = 1.1
                    step!(integrator)
                    @test SAMPLED_POINTS ≈ [1.0, 1.1]
                    counts = (NATIVE_CALLS[], NATIVE_WRITES[])
                    @test only(rhs(integrator.u, p, 1.15)) ≈ 8.0
                    @test (NATIVE_CALLS[], NATIVE_WRITES[]) == counts
                finally
                    finalize!(integrator)
                end

                prob = ODEProblem(sys, [x => 0.5], (1.0, 1.15))
                try
                    @test prob.u0 == [0.5]
                finally
                    finalize!(SamplingIntegrator(prob.u0, prob.p, 1.0, prob.f))
                end

                empty!(SAMPLED_POINTS)
                sol = ModelingToolkit.solve(ODEProblem(sys, [x => 0.5], (1.0, 1.25)), Tsit5())
                @test sol.u[end][1] ≈ 2.2
                @test SAMPLED_POINTS ≈ [1.0, 1.1, 1.2]
                held = held_parameter(sys)
                @test only(sol(1.05; idxs = held).values) ≈ 2.0
                @test only(sol(1.15; idxs = held).values) ≈ 8.0
            end
        end
    end
end

@testset "CoSimulation derivatives during problem initialization" begin
    @testset "FMI $version" for version in (2, 3)
        mktempdir() do dir
            fmu = install_sampling_mock!(cubic_fmu(Val(version), joinpath(dir, "modelDescription.xml"); with_input = true))
            component = FMIComponent(Val(version); fmu, type = :CS, name = :source, communication_step_size = 0.1)
            @variables x(t) z(t)
            sys = mtkcompile(
                System(
                    [D(x) ~ x, z ~ D(component.y), component.u ~ 2.0], t;
                    initialization_eqs = [x ~ z], systems = [component], name = :parent
                )
            )
            @test_throws [
                "FMI CoSimulation component \"source\"", "output \"y\"", "derivative order 1",
                "derivative samples are available from the first integrator step",
            ] ODEProblem(sys, [], (1.0, 1.15))
        end
    end
end

@testset "Mixed CoSimulation output values" begin
    @testset "FMI $version" for version in (2, 3)
        mktempdir() do dir
            fmu = install_sampling_mock!(cubic_fmu(Val(version), joinpath(dir, "modelDescription.xml"); mixed = true))
            component = FMIComponent(Val(version); fmu, type = :CS, name = :mixed, communication_step_size = 0.1, stop_time = 2.0)
            @variables x(t)
            sys = mtkcompile(System([D(x) ~ component.y + component.bias], t; systems = [component], name = :parent))
            prob = ODEProblem(sys, [x => 0.0], (1.0, 1.15))
            @test only(prob.f(prob.u0, prob.p, 1.0)) ≈ 5.0
            sol = ModelingToolkit.solve(prob, Tsit5())
            @test sol.u[end][1] ≈ 0.75
        end
    end
end

@testset "CoSimulation derivative demand" begin
    @testset "FMI $version" for version in (2, 3)
        mktempdir() do dir
            for maximum_order in (UInt32(1), typemax(UInt32)), use_slope in (false, true)
                empty!(SAMPLED_POINTS)
                fmu = install_sampling_mock!(cubic_fmu(Val(version), joinpath(dir, "modelDescription.xml"); with_input = true, unused_output = true))
                fmu.modelDescription.coSimulation.maxOutputDerivativeOrder = maximum_order
                component = FMIComponent(Val(version); fmu, type = :CS, name = :cubic, communication_step_size = 0.1, stop_time = 2.0)
                @variables x(t)
                slope = use_slope ? D(component.y) : component.y
                sys = mtkcompile(System([D(x) ~ slope, component.u ~ 2.0], t; systems = [component], name = :parent))
                sol = ModelingToolkit.solve(ODEProblem(sys, [x => 0.0], (1.0, 1.15)), Tsit5())
                @test sol.u[end][1] ≈ (use_slope ? 0.3 : 0.15)
                expected = use_slope ? [1.0, 1.1] : Float64[]
                @test SAMPLED_POINTS ≈ expected
                frame = sol(1.1; idxs = held_parameter(sys))
                @test length(frame.values) == Int(use_slope)
                @test frame.refs == (use_slope ? UInt32[17] : UInt32[])
                # An eager implementation must fail the small case before trying the large maximum.
                isempty(expected) && !isempty(SAMPLED_POINTS) && return
            end
        end
    end
end

function cubic_solver_component(version, dir)
    fmu = cubic_fmu(Val(version), joinpath(dir, "modelDescription.xml"))
    getter = version == 2 ? :cGetRealOutputDerivatives : :cGetOutputDerivatives
    cubic_getter = getproperty(fmu, getter)
    install_sampling_mock!(fmu)
    setproperty!(fmu, getter, cubic_getter)
    return FMIComponent(Val(version); fmu, type = :CS, name = :cubic, communication_step_size = 0.1, stop_time = 2.0)
end

@testset "Namespaced copies of a CoSimulation component" begin
    @testset "FMI $version, second copy order $order" for version in (2, 3), order in (0, 2)
        mktempdir() do dir
            c = cubic_solver_component(version, dir)
            left = System(ModelingToolkit.Equation[], t; systems = [c], name = :left)
            right = System(ModelingToolkit.Equation[], t; systems = [c], name = :right)
            @variables x(t) z(t)
            slope = order == 0 ? right.cubic.y : D(D(right.cubic.y))
            sys = mtkcompile(System([D(x) ~ D(left.cubic.y), D(z) ~ slope], t; systems = [left, right], name = :parent))
            empty!(CUBIC_BATCHES)
            prob = ODEProblem(sys, [x => 0.0, z => 0.0], (1.0, 1.05))
            integrator = init(prob, Tsit5())
            @test integrator.ps[left.cubic.wrapper].instance.addr != integrator.ps[right.cubic.wrapper].instance.addr
            sol = solve!(integrator)
            @test sol[x][end] ≈ 0.15
            @test sol[z][end] ≈ (order == 0 ? 0.05 : 0.3)
            # Index reduction can retain the lower derivative as an observable of the right copy.
            left_frame = sol(1.025; idxs = held_parameter(sys, left.cubic.wrapper))
            right_frame = sol(1.025; idxs = held_parameter(sys, right.cubic.wrapper))
            @test left_frame.orders == [1]
            @test order == 0 ? isempty(right_frame.orders) : 2 in right_frame.orders
            @test length(CUBIC_BATCHES) == (order == 0 ? 1 : 2)
        end
    end
end

@testset "Batched CoSimulation derivative orders" begin
    @testset "FMI $version" for version in (2, 3)
        mktempdir() do dir
            c = cubic_solver_component(version, dir)
            @variables x(t) z(t)
            sys = mtkcompile(System([D(x) ~ D(c.y), D(z) ~ D(D(c.y))], t; systems = [c], name = :parent))
            empty!(CUBIC_BATCHES)
            sol = ModelingToolkit.solve(ODEProblem(sys, [x => 0.0, z => 0.0], (1.0, 1.05)), Tsit5())
            @test sort(only(CUBIC_BATCHES)) == [1, 2]
            @test sol[x][end] ≈ 0.15
            @test sol[z][end] ≈ 0.3
        end
    end
end

@testset "Stateful CoSimulation value-only initialization" begin
    @testset "FMI $version" for version in (2, 3)
        mktempdir() do dir
            empty!(SAMPLED_POINTS)
            fmu = install_sampling_mock!(
                cubic_fmu(Val(version), joinpath(dir, "modelDescription.xml"); with_input = true, unused_output = true, stateful = true)
            )
            component = FMIComponent(Val(version); fmu, type = :CS, name = :stateful, communication_step_size = 0.1)
            @variables x(t)
            sys = mtkcompile(
                System([D(x) ~ component.y + component.other, component.u ~ 2.0], t; systems = [component], name = :parent)
            )
            # Leave the FMU's internal state unspecified.
            prob = ODEProblem(sys, [x => 0.0], (1.0, 1.15))
            sol = ModelingToolkit.solve(prob, Tsit5())
            @test sol[x][end] ≈ 0.75
            @test isempty(SAMPLED_POINTS)
        end
    end
end

const FATAL_DERIVATIVE_INSTANCE = Ref(C_NULL)
const TERMINATED_FATAL_INSTANCE = Ref(false)

function mock_fatal_derivative(instance, _, _, _, _)
    FATAL_DERIVATIVE_INSTANCE[] = instance
    return FMI.fmi2StatusFatal
end

function mock_fatal_derivative(instance, _, _, _, _, _)
    FATAL_DERIVATIVE_INSTANCE[] = instance
    return FMI.fmi3StatusFatal
end

function mock_terminate_after_read(instance)
    TERMINATED_FATAL_INSTANCE[] |= instance == FATAL_DERIVATIVE_INSTANCE[]
    return mock_ok()
end

function install_fatal_getter!(fmu::FMI.FMU2)
    fmu.cGetRealOutputDerivatives = @cfunction(
        mock_fatal_derivative, FMI.fmi2Status,
        (FMI.fmi2Component, Ptr{FMI.fmi2ValueReference}, Csize_t, Ptr{FMI.fmi2Integer}, Ptr{FMI.fmi2Real})
    )
    fmu.cTerminate = @cfunction(mock_terminate_after_read, FMI.fmi2Status, (FMI.fmi2Component,))
    return fmu.components
end

function install_fatal_getter!(fmu::FMI.FMU3)
    fmu.cGetOutputDerivatives = @cfunction(
        mock_fatal_derivative, FMI.fmi3Status,
        (FMI.fmi3Instance, Ptr{FMI.fmi3ValueReference}, Csize_t, Ptr{FMI.fmi3Int32}, Ptr{FMI.fmi3Float64}, Csize_t)
    )
    fmu.cTerminate = @cfunction(mock_terminate_after_read, FMI.fmi3Status, (FMI.fmi3Instance,))
    return fmu.instances
end

@testset "Fatal CoSimulation derivative read frees the instance" begin
    @testset "FMI $version" for version in (2, 3)
        mktempdir() do dir
            FATAL_DERIVATIVE_INSTANCE[] = C_NULL
            TERMINATED_FATAL_INSTANCE[] = false
            fmu = install_sampling_mock!(cubic_fmu(Val(version), joinpath(dir, "modelDescription.xml")))
            instances = install_fatal_getter!(fmu)
            component = FMIComponent(Val(version); fmu, type = :CS, name = :fatal, communication_step_size = 0.1)
            @variables x(t)
            sys = mtkcompile(System([D(x) ~ D(component.y)], t; systems = [component], name = :parent))
            prob = ODEProblem(sys, [x => 0.0], (1.0, 1.15))
            @test_throws ["fmi$(version)StatusFatal"] init(prob, Tsit5())
            @test FATAL_DERIVATIVE_INSTANCE[] != C_NULL
            @test isempty(instances)
            @test !TERMINATED_FATAL_INSTANCE[]
        end
    end
end
