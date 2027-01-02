using Test, ModelingToolkit, FMI, FMIZoo, OrdinaryDiffEq
using ModelingToolkit: SciMLBase, t_nounits as t, D_nounits as D
import ModelingToolkit as MTK

const FIXTURE_FMUS = joinpath(@__DIR__, "fmus")

function load_feedthrough()
    fmu = loadFMU("Feedthrough", "ModelicaReferenceFMUs", "0.0.39", "3.0"; type = :CS)
    md = fmu.modelDescription
    # Use the Float64 ports to exercise communication independently of typed ports.
    for refs in (md.inputValueReferences, md.outputValueReferences, md.parameterValueReferences)
        filter!(ref -> FMI.dataTypeForValueReference(fmu, ref) === Float64, refs)
    end
    return fmu
end

function feedthrough_step_hook(step; stop_time = nothing, status = FMI.fmi3StatusOK, early_return = false)
    # Feedthrough has no state to advance. Supply a communication clock for arbitrary intervals.
    function do_step(instance, point, h, no_reset, event, terminate, early, last_time)
        unsafe_store!(event, UInt8(0))
        unsafe_store!(terminate, UInt8(0))
        unsafe_store!(early, UInt8(early_return))
        achieved = step(point, h)
        if stop_time !== nothing && point + h > stop_time[]
            return Cuint(FMI.fmi3StatusError)
        end
        unsafe_store!(last_time, achieved)
        return Cuint(status)
    end
    return @cfunction(
        $do_step, Cuint,
        (Ptr{Cvoid}, Cdouble, Cdouble, UInt8, Ptr{UInt8}, Ptr{UInt8}, Ptr{UInt8}, Ptr{Cdouble})
    )
end

function feedthrough_init_hook(fmu, limit)
    original_enter = fmu.cEnterInitializationMode
    function enter_init(instance, tolerance_defined, tolerance, t0, stop_defined, stop)
        limit[] = iszero(stop_defined) ? Inf : stop
        return ccall(
            original_enter, Cuint, (Ptr{Cvoid}, UInt8, Cdouble, Cdouble, UInt8, Cdouble),
            instance, tolerance_defined, tolerance, t0, stop_defined, stop
        )
    end
    return @cfunction($enter_init, Cuint, (Ptr{Cvoid}, UInt8, Cdouble, Cdouble, UInt8, Cdouble))
end

function adder_system(fmu; stop_time = nothing, communication_step_size = 0.01)
    @named adder = MTK.FMIComponent(Val(2); fmu, type = :CS, communication_step_size, stop_time)
    @variables z(t) = 0.0
    @mtkcompile sys = System([adder.a ~ 1.0, adder.b ~ 2.0, D(z) ~ 1.0], t; systems = [adder])
    return sys
end

function feedthrough_problem(fmu, tspan; communication_step_size = 0.01, stop_time = nothing)
    @named ports = MTK.FMIComponent(Val(3); fmu, type = :CS, communication_step_size, stop_time)
    inputs = [
        getproperty(ports, MTK.getname(v)) ~ 0.0
            for v in unknowns(ports) if MTK.isinput(v)
    ]
    @variables z(t) = 0.0
    @mtkcompile sys = System([inputs; D(z) ~ 1.0], t; systems = [ports])
    return ODEProblem(sys, [], tspan)
end

@testset "Co-Simulation scheduling and limits" begin
    function instrumented_adder(; fixed = true, strict = false)
        fmu = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :CS)
        fmu.modelDescription.coSimulation.canHandleVariableCommunicationStepSize = !fixed
        requests = Tuple{Float64, Float64}[]
        limit = Ref(Inf)
        original_setup = fmu.cSetupExperiment
        original_step = fmu.cDoStep
        function setup(instance, tolerance_defined, tolerance, t0, stop_defined, stop)
            limit[] = iszero(stop_defined) ? Inf : stop
            return ccall(
                original_setup, Cuint, (Ptr{Cvoid}, Cint, Cdouble, Cdouble, Cint, Cdouble),
                instance, tolerance_defined, tolerance, t0, stop_defined, stop
            )
        end
        function do_step(instance, point, h, no_reset)
            push!(requests, (point, h))
            strict && h != 0.01 && return Cuint(FMI.fmi2StatusError)
            return ccall(original_step, Cuint, (Ptr{Cvoid}, Cdouble, Cdouble, Cint), instance, point, h, no_reset)
        end
        setup_hook = @cfunction($setup, Cuint, (Ptr{Cvoid}, Cint, Cdouble, Cdouble, Cint, Cdouble))
        step_hook = @cfunction($do_step, Cuint, (Ptr{Cvoid}, Cdouble, Cdouble, Cint))
        fmu.cSetupExperiment = Base.unsafe_convert(Ptr{Cvoid}, setup_hook)
        fmu.cDoStep = Base.unsafe_convert(Ptr{Cvoid}, step_hook)
        return fmu, requests, limit, (setup_hook, step_hook)
    end

    @testset "Co-Simulation communication reaches the solve endpoint" begin
        @testset "FMI 2, $start to $finish" for (start, finish) in ((0.0, 0.025), (0.0, 1.0e-9), (1.0e8, 1.0e8 + 0.025))
            fmu = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :CS)
            sys = adder_system(fmu; stop_time = start + 0.05)
            sol = solve(ODEProblem(sys, [sys.adder.c => 0.0], (start, finish)), Tsit5())
            @test SciMLBase.successful_retcode(sol)
            @test sol[sys.adder.c][end] ≈ 4 * (finish - start)
        end
        @testset "FMI 2, 0 to 2" begin
            fmu = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :CS)
            sys = adder_system(fmu; communication_step_size = 0.02)
            sol = solve(ODEProblem(sys, [sys.adder.c => 0.0], (0.0, 2.0)), Tsit5())
            @test SciMLBase.successful_retcode(sol)
            @test sol.t[end] == 2.0
            @test sol[sys.adder.c][end] ≈ 8.0
            @test sol[sys.adder.out2][end] ≈ 16.0
        end
        @testset "FMI 3, $start to $finish, variable steps: $variable" for (start, finish, variable) in (
                (0.0, 0.025, true), (0.0, 1.0e-9, true), (1.0e8, 1.0e8 + 0.025, true), (0.0, 0.02, false),
            )
            fmu = load_feedthrough()
            fmu.modelDescription.coSimulation.canHandleVariableCommunicationStepSize = variable
            requests = Tuple{Float64, Float64}[]
            hook = feedthrough_step_hook() do point, h
                push!(requests, (point, h))
                return point + h
            end
            fmu.cDoStep = Base.unsafe_convert(Ptr{Cvoid}, hook)
            GC.@preserve hook begin
                prob = feedthrough_problem(fmu, (start, finish); stop_time = start + 0.05)
                sol = solve(prob, Tsit5())
                @test SciMLBase.successful_retcode(sol)
                @test sol.t[end] == finish
                @test sum(last, requests; init = 0.0) ≈ finish - start
                if !variable
                    @test requests == [(0.0, 0.01), (0.01, 0.01)]
                    offgrid = solve(remake(prob; tspan = (0.0, 0.025)), Tsit5())
                    @test SciMLBase.successful_retcode(offgrid)
                end
            end
        end
    end

    @testset "SimpleAdder Co-Simulation parameter remake" begin
        path = joinpath(FIXTURE_FMUS, "SimpleAdder.fmu")
        tspan = (0.0, 1.0)
        sys = adder_system(loadFMU(path; type = :CS))
        prob = ODEProblem(sys, [sys.adder.c => 0.0], tspan)
        initial = solve(prob, Tsit5())
        @test SciMLBase.successful_retcode(initial)
        @test initial[sys.adder.out2][end] ≈ 8.0

        remade = solve(remake(prob; p = [sys.adder.value => 5.0]), Tsit5())
        @test SciMLBase.successful_retcode(remade)
        remade_out2 = remade[sys.adder.out2][end]
        @test remade_out2 ≈ 16.0

        fresh_sys = adder_system(loadFMU(path; type = :CS))
        fresh = solve(
            ODEProblem(fresh_sys, [fresh_sys.adder.c => 0.0, fresh_sys.adder.value => 5.0], tspan),
            Tsit5()
        )
        @test SciMLBase.successful_retcode(fresh)
        fresh_out2 = fresh[fresh_sys.adder.out2][end]
        @test fresh_out2 ≈ 16.0
        @test fresh_out2 ≈ remade_out2
    end

    @testset "Experiment limit before $finish, fixed steps: $fixed" for fixed in (false, true), finish in (0.025, 10.0)
        fmu, requests, limit, hooks = instrumented_adder(; fixed)
        stop_time = 0.023
        GC.@preserve hooks begin
            sys = adder_system(fmu; stop_time)
            sol = solve(ODEProblem(sys, [sys.adder.c => 0.0], (0.0, finish)), Tsit5(); maxiters = 100)
            @test sol.retcode == SciMLBase.ReturnCode.Success
            @test sol.t[end] == finish
            @test limit[] == stop_time
            expected = [(0.0, 0.01), (0.01, 0.01)]
            last_sample = fixed ? 0.02 : stop_time
            fixed || push!(expected, (0.02, stop_time - 0.02))
            @test requests == expected
            @test last_sample in sol.t
            @test sol(last_sample; idxs = sys.adder.c, continuity = :right) ≈ 4 * last_sample
            @test sol[sys.adder.c][end] ≈ 4 * last_sample
            @test sol[sys.adder.out2][end] ≈ 8 * last_sample
        end
    end

    @testset "Copied parameters, fixed steps: $fixed" for fixed in (false, true)
        fmu, requests, limit, hooks = instrumented_adder(; fixed)
        last_sample = fixed ? 0.03 : 0.023
        stop_time = fixed ? nothing : last_sample
        GC.@preserve hooks begin
            sys = adder_system(fmu; stop_time)
            prob = ODEProblem(sys, [sys.adder.c => 0.0], (0.0, 0.035))
            sol = solve(prob, Tsit5(); alias = SciMLBase.ODEAliasSpecifier(; alias_p = false))
            @test SciMLBase.successful_retcode(sol)
            @test sol.t[end] == 0.035
            @test limit[] == something(stop_time, Inf)
            last_width = fixed ? 0.01 : last_sample - 0.02
            @test requests == [(0.0, 0.01), (0.01, 0.01), (0.02, last_width)]
            @test sol(last_sample; idxs = sys.adder.c, continuity = :right) ≈ 4 * last_sample
            @test sol[sys.adder.c][end] ≈ 4 * last_sample
            @test sol[sys.adder.out2][end] ≈ 8 * last_sample
        end
    end

    @testset "Variable communication rounding at the experiment limit" begin
        start, finish = 0.001, 0.01
        @test start + (finish - start) > finish
        @testset "stop_time = $stop_time" for stop_time in (nothing, NaN, finish)
            fmu = load_feedthrough()
            fmu.modelDescription.coSimulation.canHandleVariableCommunicationStepSize = true
            limit, reported_fraction = Ref(NaN), Ref(1.0)
            requests = Tuple{Float64, Float64}[]
            init_hook = feedthrough_init_hook(fmu, limit)
            step_hook = feedthrough_step_hook(; stop_time = limit) do point, h
                push!(requests, (point, h))
                return point + h * reported_fraction[]
            end
            fmu.cEnterInitializationMode = Base.unsafe_convert(Ptr{Cvoid}, init_hook)
            fmu.cDoStep = Base.unsafe_convert(Ptr{Cvoid}, step_hook)
            GC.@preserve init_hook step_hook begin
                prob = feedthrough_problem(fmu, (start, finish); stop_time)
                sol = solve(prob, Tsit5())
                @test SciMLBase.successful_retcode(sol)
                @test sol.t[end] == finish
                @test limit[] == (isequal(stop_time, finish) ? finish : Inf)
                @test length(requests) == 1
                point, h = only(requests)
                @test point == start && h > 0
                @test prevfloat(finish) <= point + h <= finish
                reported_fraction[] = 0.5
                empty!(requests)
                short_sol = solve(prob, Tsit5())
                @test SciMLBase.successful_retcode(short_sol)
                @test short_sol.t[end] == finish
                @test requests == [(point, h)]
            end
        end
    end

    @testset "FMI 3 reports its internal time" begin
        start = 1.0e8
        h = 4 * eps(start)
        finish = start + 2h
        fmu = load_feedthrough()
        fmu.modelDescription.coSimulation.canHandleVariableCommunicationStepSize = false
        requests = Tuple{Float64, Float64}[]
        hook = feedthrough_step_hook() do point, width
            push!(requests, (point, width))
            return prevfloat(point + width)
        end
        fmu.cDoStep = Base.unsafe_convert(Ptr{Cvoid}, hook)
        GC.@preserve hook begin
            prob = feedthrough_problem(fmu, (start, finish); communication_step_size = h)
            sol = solve(prob, Tsit5())
            @test SciMLBase.successful_retcode(sol)
            @test sol.t[end] == finish
            @test requests == [(start, h), (start + h, h)]
        end
    end

    @testset "FMI 3 rejects $diagnostic" for (status, early_return, diagnostic) in (
            (FMI.fmi3StatusError, false, "FMU Error in fmi3DoStep!: status $(FMI.fmi3StatusError)"),
            (FMI.fmi3StatusOK, true, "returned early"),
        )
        fmu = load_feedthrough()
        hook = feedthrough_step_hook(+; status, early_return)
        fmu.cDoStep = Base.unsafe_convert(Ptr{Cvoid}, hook)
        GC.@preserve hook begin
            prob = feedthrough_problem(fmu, (0.0, 0.01))
            @test_throws diagnostic solve(prob, Tsit5())
        end
    end

    @testset "Fixed-step Co-Simulation endpoint grid" begin
        @testset "Float32 period on a Float64 host grid" begin
            period = 0.01f0
            h = Float64(period)
            fmu, requests, limit, hooks = instrumented_adder()
            GC.@preserve hooks begin
                sys = adder_system(fmu; communication_step_size = period)
                sol = solve(ODEProblem(sys, [sys.adder.c => 0.0], (0.0, 0.056)), Tsit5())
                @test SciMLBase.successful_retcode(sol)
                @test limit[] == Inf
                @test requests == [(i * h, h) for i in 0:4]
                @test sol[sys.adder.c][end] ≈ 4 * 5 * h
            end
        end
        @testset "Invalid native period $period" for period in (big"1e-400", big"1e400")
            fmu = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :CS)
            fmu.modelDescription.coSimulation.canHandleVariableCommunicationStepSize = false
            @test_throws r"positive and finite" adder_system(fmu; communication_step_size = period)
        end
        @testset "endpoint $finish" for finish in (0.02, nextfloat(0.02), 0.025)
            fmu, requests, _, hooks = instrumented_adder()
            GC.@preserve hooks begin
                sys = adder_system(fmu; stop_time = 0.05)
                sol = solve(ODEProblem(sys, [sys.adder.c => 0.0], (0.0, finish)), Tsit5())
                @test SciMLBase.successful_retcode(sol)
                @test requests == [(0.0, 0.01), (0.01, 0.01)]
                @test sol[sys.adder.c][end] ≈ 0.08
            end
        end
        @testset "off-grid endpoint with experiment stop at the last communication" begin
            fmu, requests, _, hooks = instrumented_adder()
            GC.@preserve hooks begin
                sys = adder_system(fmu; stop_time = 0.02)
                sol = solve(ODEProblem(sys, [sys.adder.c => 0.0], (0.0, 0.025)), Tsit5())
                @test SciMLBase.successful_retcode(sol)
                @test sol.t[end] == 0.025
                @test requests == [(0.0, 0.01), (0.01, 0.01)]
                @test sol[sys.adder.c][end] ≈ 0.08
            end
        end
        @testset "strict fixed-step native requests" begin
            fmu, requests, _, hooks = instrumented_adder(; strict = true)
            GC.@preserve hooks begin
                sys = adder_system(fmu; stop_time = 0.05)
                sol = solve(ODEProblem(sys, [sys.adder.c => 0.0], (0.0, 0.035)), Tsit5())
                @test SciMLBase.successful_retcode(sol)
                @test requests == [(0.0, 0.01), (0.01, 0.01), (0.02, 0.01)]
                @test sol[sys.adder.c][end] ≈ 0.12
            end
            start = 1.0e8
            finish = start + 2 * 0.01
            fmu, requests, _, hooks = instrumented_adder(; strict = true)
            GC.@preserve hooks begin
                sys = adder_system(fmu; stop_time = start + 0.05)
                sol = solve(ODEProblem(sys, [sys.adder.c => 0.0], (start, finish)), Tsit5())
                @test SciMLBase.successful_retcode(sol)
                @test requests == [(start, 0.01), (start + 0.01, 0.01)]
                @test sol[sys.adder.c][end] ≈ 4 * (finish - start) atol = 8eps(start)
            end
            fmu3 = load_feedthrough()
            fmu3.modelDescription.coSimulation.canHandleVariableCommunicationStepSize = false
            requests3 = Tuple{Float64, Float64}[]
            hook3 = feedthrough_step_hook() do point, h
                push!(requests3, (point, h))
                return point + h
            end
            fmu3.cDoStep = Base.unsafe_convert(Ptr{Cvoid}, hook3)
            GC.@preserve hook3 begin
                prob = feedthrough_problem(fmu3, (start, finish); stop_time = start + 0.05)
                sol = solve(prob, Tsit5())
                @test SciMLBase.successful_retcode(sol)
                @test requests3 == [(start, 0.01), (start + 0.01, 0.01)]
            end
            coarse_h = 3.5 * eps(start)
            coarse_finish = start + 2 * coarse_h
            fmu3_coarse = load_feedthrough()
            fmu3_coarse.modelDescription.coSimulation.canHandleVariableCommunicationStepSize = false
            coarse_requests = Tuple{Float64, Float64}[]
            coarse_limit = Ref(NaN)
            init_hook = feedthrough_init_hook(fmu3_coarse, coarse_limit)
            coarse_hook = feedthrough_step_hook(; stop_time = coarse_limit) do point, step_h
                push!(coarse_requests, (point, step_h))
                return point + 0.5 * step_h
            end
            fmu3_coarse.cDoStep = Base.unsafe_convert(Ptr{Cvoid}, coarse_hook)
            fmu3_coarse.cEnterInitializationMode = Base.unsafe_convert(Ptr{Cvoid}, init_hook)
            native_finish = (start + coarse_h) + coarse_h
            GC.@preserve coarse_hook init_hook begin
                @testset "coarse fixed steps (stop_time = $stop_time)" for stop_time in (nothing, coarse_finish)
                    @test native_finish > coarse_finish
                    empty!(coarse_requests)
                    coarse_prob = feedthrough_problem(
                        fmu3_coarse, (start, coarse_finish); communication_step_size = coarse_h, stop_time
                    )
                    coarse_sol = solve(coarse_prob, Tsit5())
                    @test SciMLBase.successful_retcode(coarse_sol)
                    @test coarse_sol.t[end] == coarse_finish
                    @test coarse_limit[] == something(stop_time, Inf)
                    expected = stop_time === nothing ?
                        [(start, coarse_h), (start + coarse_h, coarse_h)] : [(start, coarse_h)]
                    @test coarse_requests == expected
                end
            end
        end
    end
end

@testset "Co-Simulation post-communication samples, FMI $ver" for ver in (2, 3)
    model = ver == 2 ? "SimpleAdder" : "StateSpace"
    fmu = loadFMU(joinpath(FIXTURE_FMUS, "$model.fmu"); type = :CS)
    @named ports = MTK.FMIComponent(
        Val(ver); fmu, type = :CS, communication_step_size = 0.001
    )
    @variables clock(t) = 0.0
    if ver == 2
        @mtkcompile sys = System(
            [ports.a ~ 1.0, ports.b ~ 2.0, D(clock) ~ 1.0], t; systems = [ports]
        )
        prob = ODEProblem(sys, [ports.c => 0.0], (0.0, 0.02))
        state, output, rate = ports.c, ports.out2, 4.0
    else
        @mtkcompile sys = System([ports.u ~ 3.0, D(clock) ~ 1.0], t; systems = [ports])
        prob = ODEProblem(
            sys, [ports.x => 0.0, ports.x0 => 0.0, ports.A => 0.0, ports.C => 2.0, ports.D => 0.0],
            (0.0, 0.02)
        )
        state, output, rate = ports.x, ports.y, 3.0
    end
    times = [0.0, 0.01, 0.02]
    @testset "saveat = $saveat" for saveat in (Float64[], 0.0:0.005:0.02)
        sol = solve(prob, Tsit5(); saveat)
        @test SciMLBase.successful_retcode(sol)
        # Constant inputs give a constant state derivative and output = 2 * state.
        @test sol(times; idxs = state, continuity = :right).u ≈ rate .* times atol = 1.0e-12
        @test sol(times; idxs = [state, output], continuity = :right).u ≈
            [[rate * time, 2 * rate * time] for time in times] atol = 1.0e-12
        for time in times
            @test sol(time; idxs = output, continuity = :right) ≈ 2 * rate * time atol = 1.0e-12
        end
    end
end

@testset "ME initial state events, FMI $ver" for ver in (2, 3)
    fmu = loadFMU(joinpath(FIXTURE_FMUS, "BouncingBall$ver.fmu"); type = :ME)
    @named ball = MTK.FMIComponent(Val(ver); fmu, type = :ME)
    @variables clock(t) = 0.0
    @mtkcompile sys = System([D(clock) ~ 1.0], t; systems = [ball])
    prob = ODEProblem(sys, [ball.h => 0.0, ball.v => -1.0], (0.0, 0.02))
    ext = Base.get_extension(MTK, :MTKFMIExt)
    par = only(p for p in parameters(sys) if MTK.hasmetadata(p, ext.FMUEventMetadata))
    independent = deepcopy(prob)
    first = init(prob, Tsit5())
    second = init(independent, Tsit5())
    w1 = ext.SII.getp(sys, par)(first)
    w2 = ext.SII.getp(sys, par)(second)
    @test w1 !== w2
    @test w1.event_state_scratch !== w2.event_state_scratch
    @test w1.event_input_scratch !== w2.event_input_scratch
    ext.reset_instance!(w1)
    ext.reset_instance!(w2)
    for problem in (prob, remake(prob))
        sol = solve(problem, Tsit5(); abstol = 1.0e-10, reltol = 1.0e-10)
        @test SciMLBase.successful_retcode(sol)
        @test isapprox(sol(0.0; idxs = ball.v, continuity = :right), 0.7)
        @test isapprox(sol(0.02; idxs = ball.h), 0.012038; atol = 1.0e-7)
    end
end

function discrete_error2(instance, info)
    return Cuint(FMI.fmi2StatusError)
end
function discrete_error3(instance, needs, terminate, nominals, values, defined, time)
    return Cuint(FMI.fmi3StatusError)
end

@testset "Event iteration errors clear the instance, FMI $ver" for ver in (2, 3)
    ext = Base.get_extension(MTK, :MTKFMIExt)
    fmu = loadFMU(joinpath(FIXTURE_FMUS, "BouncingBall$ver.fmu"); type = :ME)
    @named ball = MTK.FMIComponent(Val(ver); fmu, type = :ME)
    wrapper = MTK.getdefault(only(p for p in parameters(ball) if MTK.getname(p) == :wrapper))
    field = ver == 2 ? :cNewDiscreteStates : :cUpdateDiscreteStates
    original = getproperty(fmu, field)
    hook = if ver == 2
        @cfunction(discrete_error2, Cuint, (Ptr{Cvoid}, Ptr{Cvoid}))
    else
        @cfunction(discrete_error3, Cuint, (Ptr{Cvoid}, Ptr{UInt8}, Ptr{UInt8}, Ptr{UInt8}, Ptr{UInt8}, Ptr{UInt8}, Ptr{Cdouble}))
    end
    fmu.executionConfig.assertOnError = false
    try
        setproperty!(fmu, field, hook)
        @test_throws "FMU Error" wrapper([1.0, 0.0], Float64[], Float64[], 0.0)
        @test wrapper.instance === nothing
    finally
        setproperty!(fmu, field, original)
        ext.reset_instance!(wrapper)
    end
end

@testset "Rejected CS early return clears wrapper" begin
    ext = Base.get_extension(MTK, :MTKFMIExt)
    fmu = load_feedthrough()
    @named feed = MTK.FMIComponent(Val(3); fmu, type = :CS, communication_step_size = 0.01)
    wrapper = MTK.getdefault(only(p for p in parameters(feed) if MTK.getname(p) == :wrapper))
    hook = feedthrough_step_hook(+; early_return = true)
    original = fmu.cDoStep
    GC.@preserve hook begin
        try
            fmu.cDoStep = Base.unsafe_convert(Ptr{Cvoid}, hook)
            ext.get_instance_CS!(
                wrapper, Float64[], zeros(length(wrapper.input_value_references)),
                zeros(length(wrapper.param_value_references)), 0.0, nothing
            )
            @test_throws "returned early" ext.do_cs_step!(wrapper, 0.0, 0.01)
            @test wrapper.instance === nothing
        finally
            fmu.cDoStep = original
            ext.reset_instance!(wrapper)
        end
    end
end

@testset "Calculated FMI3 states are not set during initialization" begin
    ext = Base.get_extension(MTK, :MTKFMIExt)
    fmu = loadFMU("SpringPendulum1D", "Dymola", "2023x", "3.0"; type = :ME)
    @named pendulum = MTK.FMIComponent(Val(3); fmu, type = :ME)
    wrapper = MTK.getdefault(only(p for p in parameters(pendulum) if MTK.getname(p) == :wrapper))
    calculated = Set(
        ref for ref in wrapper.state_value_references if
            all(v -> v.initial == FMI.fmi3InitialCalculated, FMI.modelVariablesForValueReference(fmu, ref))
    )
    @test !isempty(calculated)
    original = fmu.cSetFloat64
    forbidden = Ref(0)
    function strict_set(instance, refs, nrefs, values, nvalues)
        if any(ref -> ref in calculated, unsafe_wrap(Vector{UInt32}, refs, Int(nrefs)))
            forbidden[] += 1
            return Cuint(FMI.fmi3StatusError)
        end
        return ccall(
            original, Cuint,
            (Ptr{Cvoid}, Ptr{UInt32}, Csize_t, Ptr{Cdouble}, Csize_t),
            instance, refs, nrefs, values, nvalues
        )
    end
    hook = @cfunction(
        $strict_set, Cuint,
        (Ptr{Cvoid}, Ptr{UInt32}, Csize_t, Ptr{Cdouble}, Csize_t)
    )
    GC.@preserve hook begin
        try
            fmu.cSetFloat64 = Base.unsafe_convert(Ptr{Cvoid}, hook)
            ext.get_instance_ME!(wrapper, Float64[], Float64[], 0.0, [0.5, 0.0])
            @test forbidden[] == 0
            @test wrapper.instance !== nothing
        finally
            fmu.cSetFloat64 = original
            ext.reset_instance!(wrapper)
        end
    end
end

@testset "Pending initial events do not freeze later state evaluations" begin
    ext = Base.get_extension(MTK, :MTKFMIExt)
    for ver in (2, 3)
        fmu = loadFMU(joinpath(FIXTURE_FMUS, "BouncingBall$ver.fmu"); type = :ME)
        @named ball = MTK.FMIComponent(Val(ver); fmu, type = :ME)
        wrapper = MTK.getdefault(only(p for p in parameters(ball) if MTK.getname(p) == :wrapper))
        params = Float64[FMI.getStartValue(fmu, ref) for ref in wrapper.param_value_references]
        try
            wrapper([0.0, -1.0], Float64[], params, 0.0)
            @test wrapper.initial_event_pending
            result = wrapper([1.0, 2.0], Float64[], params, 0.0)
            @test isapprox(result[1], 2.0)
        finally
            ext.reset_instance!(wrapper)
        end
    end
end
