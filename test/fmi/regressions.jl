using Test, ModelingToolkit, FMI, FMIZoo, OrdinaryDiffEq, Sundials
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

rejects_limit(t0, stop_defined, stop) = !iszero(stop_defined) && !(isfinite(stop) && stop > t0)

function feedthrough_init_hook(fmu, limit, calls = nothing; validate = false)
    original_enter = fmu.cEnterInitializationMode
    function enter_init(instance, tolerance_defined, tolerance, t0, stop_defined, stop)
        limit[] = iszero(stop_defined) ? Inf : stop
        calls === nothing || push!(calls, (t0, !iszero(stop_defined), stop))
        limit[] < t0 && return Cuint(FMI.fmi3StatusError)
        validate && rejects_limit(t0, stop_defined, stop) && return Cuint(FMI.fmi3StatusError)
        return ccall(
            original_enter, Cuint, (Ptr{Cvoid}, UInt8, Cdouble, Cdouble, UInt8, Cdouble),
            instance, tolerance_defined, tolerance, t0, stop_defined, stop
        )
    end
    return @cfunction($enter_init, Cuint, (Ptr{Cvoid}, UInt8, Cdouble, Cdouble, UInt8, Cdouble))
end

function adder_system(fmu; communication_step_size = 0.01, kwargs...)
    @named adder = MTK.FMIComponent(Val(2); fmu, type = :CS, communication_step_size, kwargs...)
    @variables z(t) = 0.0
    @mtkcompile sys = System([adder.a ~ 1.0, adder.b ~ 2.0, D(z) ~ 1.0], t; systems = [adder])
    return sys
end

function feedthrough_system(fmu; input_value = 0.0, communication_step_size = 0.01, kwargs...)
    @named ports = MTK.FMIComponent(Val(3); fmu, type = :CS, communication_step_size, kwargs...)
    inputs = [
        getproperty(ports, MTK.getname(v)) ~ input_value
            for v in unknowns(ports) if MTK.isinput(v)
    ]
    @variables z(t) = 0.0
    @mtkcompile sys = System([inputs; D(z) ~ 1.0], t; systems = [ports])
    return sys
end

function feedthrough_problem(fmu, tspan; kwargs...)
    return ODEProblem(feedthrough_system(fmu; kwargs...), [], tspan)
end

@testset "Co-Simulation scheduling and limits" begin
    function instrumented_adder(; fixed = true, strict = false, calls = nothing, validate = false, permissive = false)
        fmu = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :CS)
        fmu.modelDescription.coSimulation.canHandleVariableCommunicationStepSize = !fixed
        requests = Tuple{Float64, Float64}[]
        limit = Ref(Inf)
        original_setup = fmu.cSetupExperiment
        original_step = fmu.cDoStep
        function setup(instance, tolerance_defined, tolerance, t0, stop_defined, stop)
            limit[] = iszero(stop_defined) ? Inf : stop
            calls === nothing || push!(calls, (t0, !iszero(stop_defined), stop))
            limit[] < t0 && return Cuint(FMI.fmi2StatusError)
            validate && rejects_limit(t0, stop_defined, stop) && return Cuint(FMI.fmi2StatusError)
            # SimpleAdder rejects steps past a defined stop, as FMI 2 requires.
            native_stop_defined = permissive ? Cint(0) : stop_defined
            return ccall(
                original_setup, Cuint, (Ptr{Cvoid}, Cint, Cdouble, Cdouble, Cint, Cdouble),
                instance, tolerance_defined, tolerance, t0, native_stop_defined, stop
            )
        end
        function do_step(instance, point, h, no_reset)
            push!(requests, (point, h))
            strict && (h != 0.01 || point + h > limit[]) && return Cuint(FMI.fmi2StatusError)
            return ccall(original_step, Cuint, (Ptr{Cvoid}, Cdouble, Cdouble, Cint), instance, point, h, no_reset)
        end
        setup_hook = @cfunction($setup, Cuint, (Ptr{Cvoid}, Cint, Cdouble, Cdouble, Cint, Cdouble))
        step_hook = @cfunction($do_step, Cuint, (Ptr{Cvoid}, Cdouble, Cdouble, Cint))
        fmu.cSetupExperiment = Base.unsafe_convert(Ptr{Cvoid}, setup_hook)
        fmu.cDoStep = Base.unsafe_convert(Ptr{Cvoid}, step_hook)
        return fmu, requests, limit, (setup_hook, step_hook)
    end

    function instrumented_feedthrough(; fixed, calls, validate = false)
        fmu = load_feedthrough()
        fmu.modelDescription.coSimulation.canHandleVariableCommunicationStepSize = !fixed
        requests = Tuple{Float64, Float64}[]
        init_hook = feedthrough_init_hook(fmu, Ref(NaN), calls; validate)
        step_hook = feedthrough_step_hook() do point, h
            push!(requests, (point, h))
            return point + h
        end
        fmu.cEnterInitializationMode = Base.unsafe_convert(Ptr{Cvoid}, init_hook)
        fmu.cDoStep = Base.unsafe_convert(Ptr{Cvoid}, step_hook)
        return fmu, requests, (init_hook, step_hook)
    end

    @testset "Default experiment schedule" begin
        @testset "Task handoff with stop options: $options" for options in ((;), (; stop_time = NaN), (; stop_time = 0.07))
            period = 0.015625
            finish = 0.07
            fmu, requests, _, hooks = instrumented_adder()
            GC.@preserve hooks begin
                sys = adder_system(fmu; communication_step_size = period, options...)
                prob = ODEProblem(sys, [sys.adder.c => 0.0], (0.0, finish))
                integrator = init(prob, Tsit5(); save_everystep = false)
                fetch(@async solve!(integrator))
                sol = integrator.sol
                @test SciMLBase.successful_retcode(sol)
                @test sol.t[end] == finish
                expected_requests = [(i * period, period) for i in 0:3]
                @test requests == expected_requests
                @test sol[sys.adder.c][end] ≈ 16 * period
            end
        end

        @testset "Sundials CVODE_BDF with stop options: $options" for options in ((;), (; stop_time = NaN), (; stop_time = 0.07))
            period = 0.015625
            finish = 0.07
            fmu, requests, _, hooks = instrumented_adder()
            GC.@preserve hooks begin
                sys = adder_system(fmu; communication_step_size = period, options...)
                prob = ODEProblem(sys, [sys.adder.c => 0.0], (0.0, finish))
                sol = solve(prob, CVODE_BDF(); save_everystep = false)
                @test SciMLBase.successful_retcode(sol)
                @test sol.t[end] == finish
                @test requests == [(i * period, period) for i in 0:3]
                @test sol[sys.adder.c][end] ≈ 16 * period
            end
        end

        @testset "Restart ending at $finish" for (finish, samples) in ((0.046875, 3), (0.0390625, 2))
            period = 0.015625
            fmu, requests, _, hooks = instrumented_adder()
            GC.@preserve hooks begin
                sys = adder_system(fmu; communication_step_size = period)
                prob = ODEProblem(sys, [sys.adder.c => 0.0], (0.0, 5 * period))
                integrator = init(prob, Tsit5(); save_everystep = false)
                reinit!(integrator; tf = finish)
                solve!(integrator)
                sol = integrator.sol
                @test sol.retcode == SciMLBase.ReturnCode.Success
                @test sol.t[end] == finish
                @test requests == [(i * period, period) for i in 0:(samples - 1)]
                @test sol(finish; idxs = sys.adder.c, continuity = :right) ≈ 4 * samples * period
            end
        end

        @testset "Host stop added after a restart, options: $options" for options in ((;), (; stop_time = NaN))
            period = 0.015625
            fmu, requests, _, hooks = instrumented_adder()
            GC.@preserve hooks begin
                sys = adder_system(fmu; communication_step_size = period, options...)
                prob = ODEProblem(sys, [sys.adder.c => 0.0], (0.0, 5 * period))
                integrator = init(prob, Tsit5(); save_everystep = false)
                reinit!(integrator; tf = period / 2)
                SciMLBase.add_tstop!(integrator, period)
                solve!(integrator)
                sol = integrator.sol
                @test sol.retcode == SciMLBase.ReturnCode.Success
                @test sol.t[end] == period
                @test requests == [(0.0, period)]
                @test sol(period; idxs = sys.adder.c, continuity = :right) ≈ 4 * period
            end
        end

        @testset "Restart past the problem endpoint $endpoint with options: $options" for (endpoint, steps) in ((0.035, 5), (0.03, 2)),
                options in ((;), (; stop_time = NaN))
            calls = Tuple{Float64, Bool, Float64}[]
            fmu, requests, _, hooks = instrumented_adder(; calls, permissive = true)
            GC.@preserve hooks begin
                sys = adder_system(fmu; options...)
                prob = ODEProblem(sys, [sys.adder.c => 0.0], (0.0, endpoint))
                integrator = init(prob, Tsit5(); save_everystep = false)
                finish = 0.055
                reinit!(integrator; tf = finish)
                solve!(integrator)
                sol = integrator.sol
                @test sol.retcode == SciMLBase.ReturnCode.Success
                @test sol.t[end] == finish
                @test last(calls) == (0.0, true, endpoint)
                times = [i * 0.01 for i in 1:steps]
                @test requests == [(time - 0.01, 0.01) for time in times]
                @test sol(finish; idxs = sys.adder.c, continuity = :right) ≈ 4 * steps * 0.01
            end
        end

        @testset "Iteration limit with options: $options" for options in ((;), (; stop_time = NaN))
            fmu, requests, _, hooks = instrumented_adder()
            GC.@preserve hooks begin
                sys = adder_system(fmu; options...)
                prob = ODEProblem(sys, [sys.adder.c => 0.0], (0.0, 0.025))
                sol = solve(prob, Tsit5(); adaptive = false, dt = 0.01, maxiters = 1)
                @test sol.retcode == SciMLBase.ReturnCode.MaxIters
                @test sol.t[end] == 0.01
                @test isempty(requests)
                @test sol[sys.adder.c][end] == 0.0
            end
        end

        @testset "FMI $version, fixed steps: $fixed, options: $options" for version in (2, 3),
                fixed in (false, true), options in ((;), (; stop_time = NaN))
            calls = Tuple{Float64, Bool, Float64}[]
            if version == 2
                fmu, requests, _, hooks = instrumented_adder(; fixed, calls)
                sys = adder_system(fmu; options...)
                variables = [sys.adder.c => 0.0]
                output = sys.adder.c
            else
                fmu, requests, hooks = instrumented_feedthrough(; fixed, calls)
                sys = feedthrough_system(fmu; input_value = t, options...)
                variables = []
                output = sys.ports.Float64_continuous_output
            end
            GC.@preserve hooks begin
                for (start, finish, steps) in ((0.004, 0.029, 2), (0.0, 0.06, 5))
                    @testset "$start to $finish" begin
                        empty!(calls)
                        empty!(requests)
                        prob = ODEProblem(sys, variables, (start, finish))
                        sol = solve(prob, Tsit5())
                        @test SciMLBase.successful_retcode(sol)
                        @test sol.t[end] == finish
                        @test length(calls) > 1
                        @test all(isequal((start, true, NaN)), calls[1:(end - 1)])
                        @test last(calls) == (start, true, finish)
                        times = [start + i * 0.01 for i in 1:steps]
                        @test requests == [(time - 0.01, 0.01) for time in times]
                        @test all(in(sol.t), times)
                        samples = version == 2 ? [4 * i * 0.01 for i in 1:steps] : times
                        @test sol(times; idxs = output, continuity = :right).u ≈ samples
                        @test sol(finish; idxs = output, continuity = :right) ≈ last(samples)
                    end
                end

                @testset "Restarted communication grid" begin
                    empty!(calls)
                    empty!(requests)
                    prob = ODEProblem(sys, variables, (0.0, 0.035))
                    integrator = init(prob, Tsit5(); save_everystep = false)
                    start = 0.005
                    reinit!(integrator; t0 = start)
                    solve!(integrator)
                    @test SciMLBase.successful_retcode(integrator.sol)
                    @test last(calls) == (start, true, 0.035)
                    @test abs(first(requests)[1] - start) <= eps(start)
                    @test first(requests)[2] == 0.01
                    @test first(filter(>(start), integrator.sol.t)) == start + 0.01
                end

                @testset "No communication sample at the iteration limit" begin
                    empty!(requests)
                    prob = ODEProblem(sys, variables, (0.0, 0.025))
                    sol = solve(
                        prob, Tsit5(); adaptive = false, dt = 0.01, maxiters = 1,
                        save_everystep = false, save_end = false
                    )
                    @test sol.retcode == SciMLBase.ReturnCode.MaxIters
                    @test isempty(requests)
                    @test 0.01 ∉ sol.t
                    @test !isempty(sol.discretes)
                    @test all(partition -> 0.01 ∉ partition.t, sol.discretes)
                end
            end
        end
    end

    @testset "Native experiment stop time" begin
        @testset "FMI $version, stop_time = $stop_time" for version in (2, 3), stop_time in (nothing, NaN, 0.05, Inf)
            calls = Tuple{Float64, Bool, Float64}[]
            default_stop = stop_time === nothing || isnan(stop_time)
            validate = !default_stop && isfinite(stop_time)
            if version == 2
                fmu, requests, _, hooks = instrumented_adder(; fixed = false, calls, validate)
            else
                fmu, requests, hooks = instrumented_feedthrough(; fixed = false, calls, validate)
            end
            GC.@preserve hooks begin
                tspan = (0.0, 0.025)
                prob = if version == 2
                    sys = adder_system(fmu; stop_time)
                    ODEProblem(sys, [sys.adder.c => 0.0], tspan)
                else
                    feedthrough_problem(fmu, tspan; stop_time)
                end
                event = SciMLBase.DiscreteCallback((u, t, integrator) -> t == 0.025, SciMLBase.terminate!)
                for (start, finish) in (tspan, (0.0, 0.015), (0.04, 0.075), (0.04, 0.04), (0.0, Inf))
                    @testset "$start to $finish" begin
                        empty!(requests)
                        current_prob = (start, finish) == tspan ? prob : remake(prob; tspan = (start, finish))
                        if isinf(finish)
                            sol = solve(current_prob, Tsit5(); callback = event, tstops = [0.025])
                            @test sol.retcode == SciMLBase.ReturnCode.Terminated
                            @test sol.t[end] == 0.025
                            @test length(requests) == 2
                        else
                            sol = solve(current_prob, Tsit5())
                            @test sol.retcode == SciMLBase.ReturnCode.Success
                            @test sol.t[end] == finish
                            @test isempty(requests) == (start == finish)
                        end
                        configured = (start, true, something(stop_time, NaN))
                        resolved = (start, true, default_stop ? finish : stop_time)
                        @test !isempty(calls)
                        @test last(calls) == resolved
                        @test all(isequal(configured), calls[1:(end - 1)])
                        empty!(calls)
                    end
                end
            end
        end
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
            sys = adder_system(fmu; communication_step_size = 0.02, stop_time = 2.0)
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
        tspan = (0.0, 1.005) # Include the periodic sample at 1.0.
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
            @test limit[] == something(stop_time, 0.035)
            last_width = fixed ? 0.01 : last_sample - 0.02
            last_start = fixed ? 0.03 - 0.01 : 0.02
            @test requests == [(0.0, 0.01), (0.01, 0.01), (last_start, last_width)]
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
                @test limit[] == finish
                if stop_time === finish
                    @test length(requests) == 1
                    point, h = only(requests)
                    @test point == start && h > 0
                    @test prevfloat(finish) <= point + h <= finish
                else
                    @test isempty(requests)
                end
                reported_fraction[] = 0.5
                expected = copy(requests)
                empty!(requests)
                short_sol = solve(prob, Tsit5())
                @test SciMLBase.successful_retcode(short_sol)
                @test short_sol.t[end] == finish
                @test requests == expected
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
            prob = feedthrough_problem(fmu, (start, finish); communication_step_size = h, stop_time = finish)
            sol = solve(prob, Tsit5())
            @test SciMLBase.successful_retcode(sol)
            @test sol.t[end] == finish
            @test requests == [(start, h), (start + h, h)]
        end
    end

    @testset "FMI 3 rejects $diagnostic" for (status, early_return, diagnostic) in (
            (FMI.fmi3StatusError, false, "FMU Error in fmi3DoStep!: status $(FMI.fmi3StatusError)"),
            (FMI.fmi3StatusOK, true, "early_return"),
        )
        fmu = load_feedthrough()
        hook = feedthrough_step_hook(+; status, early_return)
        fmu.cDoStep = Base.unsafe_convert(Ptr{Cvoid}, hook)
        GC.@preserve hook begin
            prob = feedthrough_problem(fmu, (0.0, 0.01); stop_time = 0.01)
            @test_throws diagnostic solve(prob, Tsit5())
        end
    end

    @testset "Fixed-step Co-Simulation endpoint grid" begin
        @testset "Default period must advance the clock" begin
            start, period = 1.7e9, 1.0e-8
            fmu, requests, _, hooks = instrumented_adder()
            GC.@preserve hooks begin
                sys = adder_system(fmu; communication_step_size = period)
                prob = ODEProblem(sys, [sys.adder.c => 0.0], (start, start + 2.0e-6))
                @test_throws ArgumentError("The FMU communication period must advance time at $start.") solve(prob, Tsit5())
                @test isempty(requests)
            end
        end

        @testset "On-grid endpoint with stop_time = $stop_time" for stop_time in (nothing, 0.06)
            fmu, requests, limit, hooks = instrumented_adder(; strict = true)
            GC.@preserve hooks begin
                sys = adder_system(fmu; stop_time)
                sol = solve(ODEProblem(sys, [sys.adder.c => 0.0], (0.0, 0.06)), Tsit5())
                @test sol.retcode == SciMLBase.ReturnCode.Success
                @test sol.t[end] == 0.06
                @test limit[] == 0.06
                points = stop_time === nothing ? [i * 0.01 - 0.01 for i in 1:5] : [i * 0.01 for i in 0:4]
                @test requests == [(point, 0.01) for point in points]
                @test sol[sys.adder.c][end] ≈ 0.2
            end
        end
        @testset "Float32 period on a Float64 host grid" begin
            period = 0.01f0
            h = Float64(period)
            fmu, requests, limit, hooks = instrumented_adder()
            GC.@preserve hooks begin
                sys = adder_system(fmu; communication_step_size = period)
                sol = solve(ODEProblem(sys, [sys.adder.c => 0.0], (0.0, 0.056)), Tsit5())
                @test SciMLBase.successful_retcode(sol)
                @test limit[] == 0.056
                @test requests == [(i * h - h, h) for i in 1:5]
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
                    @test coarse_limit[] == coarse_finish
                    point = stop_time === nothing ? (start + coarse_h) - coarse_h : start
                    expected = [(point, coarse_h)]
                    @test coarse_requests == expected
                end
            end
        end
    end
end
