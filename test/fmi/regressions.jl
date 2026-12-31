using Test, ModelingToolkit, FMI, FMIZoo, OrdinaryDiffEq, NonlinearSolve, Sundials
using LinearAlgebra: Diagonal, diag
using StaticArrays: SVector
using ModelingToolkit: SciMLBase, t_nounits as t, D_nounits as D
import ModelingToolkit as MTK
import ModelingToolkitBase as MTKBase
import FiniteDiff
using DiffEqCallbacks: PresetTimeCallback, SavedValues, SavingCallback

const FIXTURE_FMUS = joinpath(@__DIR__, "fmus")

_nan_to_one(x) = isnan(x) ? 1.0 : x
@register_symbolic _nan_to_one(x)

function load_feedthrough()
    return loadFMU("Feedthrough", "ModelicaReferenceFMUs", "0.0.39", "3.0"; type = :CS)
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

function adder_system(
        fmu, type = :CS; initialization_eq = false, stop_time = nothing, communication_step_size = 0.01
    )
    @named adder = MTK.FMIComponent(Val(2); fmu, type, communication_step_size, stop_time)
    @variables z(t) = 0.0
    @mtkcompile sys = System(
        [adder.a ~ 1.0, adder.b ~ 2.0, D(z) ~ 1.0], t; systems = [adder],
        initialization_eqs = initialization_eq ? [adder.c ~ 3.0] : []
    )
    return sys
end

function feedthrough_problem(fmu, tspan; communication_step_size = 0.01, stop_time = nothing)
    @named ports = MTK.FMIComponent(Val(3); fmu, type = :CS, communication_step_size, stop_time)
    inputs = [
        getproperty(ports, name) ~ (name == :Enumeration_input ? 1.0 : 0.0)
            for name in (MTK.getname(v) for v in unknowns(ports) if MTK.isinput(v))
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
            (FMI.fmi3StatusOK, true, "early_return"),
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

@testset "Explicit FMU initialization equations" begin
    @testset "$type, $source" for type in (:ME, :CS), source in (:system, :problem)
        fmu = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type)
        sys = adder_system(fmu, type; initialization_eq = source == :system)
        eqs = source == :problem ? [sys.adder.c ~ 3.0] : []
        sol = solve(
            ODEProblem(sys, Dict(), (0.0, 0.1); fully_determined = true, initialization_eqs = eqs), Tsit5()
        )
        @test SciMLBase.successful_retcode(sol)
        @test sol[sys.adder.c][1] == 3.0
    end
end

@testset "FMI 2 references in different base types" begin
    fmu = loadFMU("Feedthrough", "ModelicaReferenceFMUs", "0.0.39", "2.0"; type = :ME)
    md = fmu.modelDescription
    ri, bi = map(("Float64_continuous_input", "Boolean_input")) do name
        only(filter(mv -> mv.name == name, md.modelVariables))
    end
    real_ref, bool_ref = ri.valueReference, bi.valueReference
    bi.valueReference = real_ref
    md.stringValueReferences[bi.name] = real_ref
    replace!(md.inputValueReferences, bool_ref => real_ref)
    original = fmu.cSetBoolean
    function set_boolean(instance, refs, n, values)
        refs = [ref == real_ref ? bool_ref : ref for ref in unsafe_wrap(Vector{UInt32}, refs, Int(n))]
        return ccall(original, Cuint, (Ptr{Cvoid}, Ptr{UInt32}, Csize_t, Ptr{Cint}), instance, refs, n, values)
    end
    hook = @cfunction($set_boolean, Cuint, (Ptr{Cvoid}, Ptr{UInt32}, Csize_t, Ptr{Cint}))
    fmu.cSetBoolean = Base.unsafe_convert(Ptr{Cvoid}, hook)
    GC.@preserve hook begin
        @named ports = MTK.FMIComponent(Val(2); fmu, type = :ME)
        @test MTK.isinput(ports.Float64_continuous_input)
        @test MTK.isinput(ports.Boolean_input)
        values = Dict(:Float64_continuous_input => 1.5, :Boolean_input => Float64(false), :Enumeration_input => 1.0)
        eqs = [
            getproperty(ports, name) ~ get(values, name, 0.0)
                for name in (MTK.getname(v) for v in unknowns(ports) if MTK.isinput(v))
        ]
        @mtkcompile sys = System(eqs, t; systems = [ports])
        sol = solve(ODEProblem(sys, [], (0.0, 0.02)), Tsit5())
        @test SciMLBase.successful_retcode(sol)
        @test sol[sys.ports.Float64_continuous_output][end] == 1.5
        @test sol[sys.ports.Boolean_output][end] == 0.0
    end
end

@testset "FMI 3 wide integer ports and range diagnostics" begin
    @testset "$type" for type in (:ME, :CS)
        fmu = loadFMU("Feedthrough", "ModelicaReferenceFMUs", "0.0.39", "3.0"; type)
        step = type == :CS ? (; communication_step_size = 0.1) : (;)
        @named ports = MTK.FMIComponent(Val(3); fmu, type, step...)
        @test MTK.isinput(ports.Int64_input)
        @test MTK.isinput(ports.UInt64_input)
        @variables z(t) = 0.0
        function port_problem(i64, u64)
            values = Dict{Symbol, Integer}(
                :Int64_input => i64, :UInt64_input => u64, :Int32_input => typemax(Int32),
                :UInt32_input => typemax(UInt32), :Enumeration_input => 1
            )
            eqs = [
                getproperty(ports, name) ~ get(values, name, 0)
                    for name in (MTK.getname(v) for v in unknowns(ports) if MTK.isinput(v))
            ]
            @mtkcompile sys = System([eqs; D(z) ~ 1.0], t; systems = [ports])
            return sys, ODEProblem(sys, [], (0.0, 0.2))
        end
        sys, prob = port_problem(-137, UInt64(251))
        sol = solve(prob, Tsit5())
        @test sol.retcode == SciMLBase.ReturnCode.Success
        @test sol[sys.ports.Int64_output][end] == -137
        @test sol[sys.ports.UInt64_output][end] == 251
        @test sol[sys.ports.Int32_output][end] == typemax(Int32)
        @test sol[sys.ports.UInt32_output][end] == typemax(UInt32)
        exact_bound = Int64(maxintfloat(Float64))
        exact_sys, exact_prob = port_problem(-exact_bound, UInt64(exact_bound))
        exact_sol = solve(exact_prob, Tsit5())
        @test SciMLBase.successful_retcode(exact_sol)
        @test exact_sol[exact_sys.ports.Int64_output][end] == -Float64(exact_bound)
        @test exact_sol[exact_sys.ports.UInt64_output][end] == Float64(exact_bound)
        @test_throws r"Int64.*Int64_input.*9007199254740993" solve(last(port_problem(exact_bound + 1, 0)), Tsit5())
        @test_throws r"UInt64.*UInt64_input.*9007199254740993" solve(last(port_problem(0, UInt64(exact_bound) + UInt64(1))), Tsit5())
        if type == :ME
            fmu_nan = loadFMU("Feedthrough", "ModelicaReferenceFMUs", "0.0.39", "3.0"; type = :ME)
            @named ports_nan = MTK.FMIComponent(Val(3); fmu = fmu_nan, type = :ME)
            @variables z_nan(t) = 0.0
            eqs_nan = [
                getproperty(ports_nan, name) ~ (name == :Int32_input ? NaN : 0)
                    for name in (MTK.getname(v) for v in unknowns(ports_nan) if MTK.isinput(v))
            ]
            @mtkcompile sys_nan = System([eqs_nan; D(z_nan) ~ 1.0], t; systems = [ports_nan])
            orig_term_nan = fmu_nan.cTerminate
            orig_free_nan = fmu_nan.cFreeInstance
            terminated_nan = Ref(0)
            freed_nan = Ref(0)
            function term_nan(instance)
                terminated_nan[] += 1
                return ccall(orig_term_nan, Cuint, (Ptr{Cvoid},), instance)
            end
            function free_nan(instance)
                freed_nan[] += 1
                return ccall(orig_free_nan, Cvoid, (Ptr{Cvoid},), instance)
            end
            term_hook_nan = @cfunction($term_nan, Cuint, (Ptr{Cvoid},))
            free_hook_nan = @cfunction($free_nan, Cvoid, (Ptr{Cvoid},))
            fmu_nan.cTerminate = Base.unsafe_convert(Ptr{Cvoid}, term_hook_nan)
            fmu_nan.cFreeInstance = Base.unsafe_convert(Ptr{Cvoid}, free_hook_nan)
            GC.@preserve term_hook_nan free_hook_nan begin
                try
                    @test_throws InexactError solve(ODEProblem(sys_nan, [], (0.0, 0.2)), Tsit5())
                    @test terminated_nan[] == 0
                    @test freed_nan[] == 1
                    @test isempty(fmu_nan.instances)
                finally
                    fmu_nan.cTerminate = orig_term_nan
                    fmu_nan.cFreeInstance = orig_free_nan
                end
            end
        end
    end
end

@testset "Model Exchange snapshots event-dependent continuous outputs" begin
    fmu = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    completed = Ref(0)
    original_get = fmu.cGetReal
    original_enter = fmu.cEnterEventMode
    output_ref = fmu.modelDescription.stringValueReferences["out2"]
    offsets = Dict{Ptr{Cvoid}, Float64}()
    function complete(instance, no_reset, event, terminate)
        completed[] += 1
        first_step = completed[] == 1
        unsafe_store!(event, Cint(first_step))
        unsafe_store!(terminate, Cint(0))
        return zero(Cuint)
    end
    function enter(instance)
        offsets[instance] = 100.0
        return ccall(original_enter, Cuint, (Ptr{Cvoid},), instance)
    end
    function get_real(instance, refs, n, values)
        status = ccall(original_get, Cuint, (Ptr{Cvoid}, Ptr{UInt32}, Csize_t, Ptr{Cdouble}), instance, refs, n, values)
        for i in 1:Int(n)
            if unsafe_load(refs, i) == output_ref
                unsafe_store!(values, unsafe_load(values, i) + get(offsets, instance, 0.0), i)
            end
        end
        return status
    end
    complete_hook = @cfunction($complete, Cuint, (Ptr{Cvoid}, Cint, Ptr{Cint}, Ptr{Cint}))
    enter_hook = @cfunction($enter, Cuint, (Ptr{Cvoid},))
    get_hook = @cfunction($get_real, Cuint, (Ptr{Cvoid}, Ptr{UInt32}, Csize_t, Ptr{Cdouble}))
    fmu.cCompletedIntegratorStep = Base.unsafe_convert(Ptr{Cvoid}, complete_hook)
    fmu.cEnterEventMode = Base.unsafe_convert(Ptr{Cvoid}, enter_hook)
    fmu.cGetReal = Base.unsafe_convert(Ptr{Cvoid}, get_hook)
    GC.@preserve complete_hook enter_hook get_hook begin
        sys = adder_system(fmu, :ME)
        prob = ODEProblem(sys, [sys.adder.c => 0.0], (0.0, 0.05))
        sol = solve(prob, Tsit5(); dt = 0.01, adaptive = false, saveat = [0.0, 0.005, 0.025, 0.05])
        @test sol.retcode == SciMLBase.ReturnCode.Success
        @test sol(0.005; idxs = sys.adder.out2) ≈ 0.04
        @test sol(0.01; idxs = sys.adder.out2, continuity = :left) ≈ 0.08
        @test sol(0.01; idxs = sys.adder.out2, continuity = :right) ≈ 100.08
        @test sol(0.025; idxs = sys.adder.out2) ≈ 100.2
        @test sol(0.05; idxs = sys.adder.out2) ≈ 100.4
        @test_throws r"FMI.*snapshot.*0\.035" sol(0.035; idxs = sys.adder.out2)
        empty!(offsets)
        again = solve(remake(prob; u0 = [sys.adder.c => 2.0]), Tsit5(); dt = 0.01, adaptive = false)
        @test again.retcode == SciMLBase.ReturnCode.Success
        @test again(0.05; idxs = sys.adder.out2) ≈ 4.4
        @test sol(0.05; idxs = sys.adder.out2) ≈ 100.4
    end
end

@testset "Model Exchange respects announced time events" begin
    fmu = loadFMU("Stair", "ModelicaReferenceFMUs", "0.0.39", "2.0"; type = :ME)
    original_set_time = fmu.cSetTime
    original_enter = fmu.cEnterEventMode
    event_count = Ref(0)
    overshoots = Float64[]
    function set_time(instance, time)
        time > event_count[] + 1 && push!(overshoots, time)
        return ccall(original_set_time, Cuint, (Ptr{Cvoid}, Cdouble), instance, time)
    end
    function enter(instance)
        event_count[] += 1
        return ccall(original_enter, Cuint, (Ptr{Cvoid},), instance)
    end
    set_hook = @cfunction($set_time, Cuint, (Ptr{Cvoid}, Cdouble))
    enter_hook = @cfunction($enter, Cuint, (Ptr{Cvoid},))
    fmu.cSetTime = Base.unsafe_convert(Ptr{Cvoid}, set_hook)
    fmu.cEnterEventMode = Base.unsafe_convert(Ptr{Cvoid}, enter_hook)
    GC.@preserve set_hook enter_hook begin
        @mtkcompile sys = MTK.FMIComponent(Val(2); fmu, type = :ME)
        prob = ODEProblem(sys, [], (0.0, 2.5))
        sol = solve(prob, Tsit5(); dt = 0.6, adaptive = false)
        @test SciMLBase.successful_retcode(sol)
        @test sol[sys.counter][end] == 3
        @test event_count[] == 2
        @test isempty(overshoots)
    end
end

@testset "Scheduled events respect a shortened integration interval" begin
    fmu = loadFMU("Stair", "ModelicaReferenceFMUs", "0.0.39", "2.0"; type = :ME)
    @mtkcompile sys = MTK.FMIComponent(Val(2); fmu, type = :ME)
    prob = ODEProblem(sys, [], (0.0, 3.5))
    integ = init(prob, Tsit5(); dt = 0.4, adaptive = false)
    SciMLBase.reinit!(integ; tf = 0.5)
    sol = solve!(integ)
    @test SciMLBase.successful_retcode(sol)
    @test sol.t[end] == 0.5
    @test sol[sys.counter][end] == 1

    fmu_cvode = loadFMU("Stair", "ModelicaReferenceFMUs", "0.0.39", "2.0"; type = :ME)
    @mtkcompile sys_cvode = MTK.FMIComponent(Val(2); fmu = fmu_cvode, type = :ME)
    prob_cvode = ODEProblem(sys_cvode, [], (0.0, 3.5))
    integ_cvode = init(prob_cvode, CVODE_BDF())
    SciMLBase.reinit!(integ_cvode; tf = 0.5)
    sol_cvode = solve!(integ_cvode)
    @test SciMLBase.successful_retcode(sol_cvode)
    @test sol_cvode.t[end] == 0.5
    @test sol_cvode[sys_cvode.counter][end] == 1
end

@testset "Simultaneous Model Exchange time events" begin
    fmu2 = loadFMU("Stair", "ModelicaReferenceFMUs", "0.0.39", "2.0"; type = :ME)
    fmu3 = loadFMU("Stair", "ModelicaReferenceFMUs", "0.0.39", "3.0"; type = :ME)
    @named a = MTK.FMIComponent(Val(2); fmu = fmu2, type = :ME, reinitializealg = SciMLBase.NoInit())
    @named b = MTK.FMIComponent(Val(3); fmu = fmu3, type = :ME, reinitializealg = SciMLBase.CheckInit())
    @variables z(t) = 0.0
    @mtkcompile sys = System([D(z) ~ 1.0], t; systems = [a, b])
    sol = solve(ODEProblem(sys, [], (0.0, 2.5)), Tsit5(); dt = 0.6, adaptive = false)
    @test SciMLBase.successful_retcode(sol)
    @test [sol[sys.a.counter][end], sol[sys.b.counter][end]] == [3, 3]
end

@testset "Model Exchange cleanup on FMI 3 $cause" for cause in (:error, :initialize)
    fmu = loadFMU("Stair", "ModelicaReferenceFMUs", "0.0.39", "3.0"; type = :ME)
    @mtkcompile sys = MTK.FMIComponent(Val(3); fmu, type = :ME)
    prob = ODEProblem(sys, [], (0.0, 1.5))
    failed = Ref{Ptr{Cvoid}}(C_NULL)
    original_enter = fmu.cEnterEventMode
    original_free = fmu.cFreeInstance
    original_terminate = fmu.cTerminate
    original_update = fmu.cUpdateDiscreteStates
    freed = Ref(0)
    terminated = Ref(0)
    function enter(instance)
        failed[] = instance
        return Cuint(FMI.fmi3StatusError)
    end
    function update(instance, needed, stop, nominals, values, defined, next_time)
        status = ccall(
            original_update, Cuint, (Ptr{Cvoid}, Ptr{UInt8}, Ptr{UInt8}, Ptr{UInt8}, Ptr{UInt8}, Ptr{UInt8}, Ptr{Cdouble}),
            instance, needed, stop, nominals, values, defined, next_time
        )
        failed[] = instance
        unsafe_store!(stop, UInt8(1))
        return status
    end
    function terminate(instance)
        instance == failed[] && (terminated[] += 1)
        return ccall(original_terminate, Cuint, (Ptr{Cvoid},), instance)
    end
    function free_instance(instance)
        instance == failed[] && (freed[] += 1)
        return ccall(original_free, Cvoid, (Ptr{Cvoid},), instance)
    end
    enter_hook = @cfunction($enter, Cuint, (Ptr{Cvoid},))
    update_hook = @cfunction($update, Cuint, (Ptr{Cvoid}, Ptr{UInt8}, Ptr{UInt8}, Ptr{UInt8}, Ptr{UInt8}, Ptr{UInt8}, Ptr{Cdouble}))
    terminate_hook = @cfunction($terminate, Cuint, (Ptr{Cvoid},))
    free_hook = @cfunction($free_instance, Cvoid, (Ptr{Cvoid},))
    if cause === :error
        fmu.cEnterEventMode = Base.unsafe_convert(Ptr{Cvoid}, enter_hook)
    else
        fmu.cUpdateDiscreteStates = Base.unsafe_convert(Ptr{Cvoid}, update_hook)
    end
    fmu.cTerminate = Base.unsafe_convert(Ptr{Cvoid}, terminate_hook)
    fmu.cFreeInstance = Base.unsafe_convert(Ptr{Cvoid}, free_hook)
    GC.@preserve enter_hook update_hook terminate_hook free_hook begin
        msg = cause === :error ? r"FMU Error in fmi3EnterEventMode" : r"terminate during initialization"
        @test_throws msg solve(prob, Tsit5(); dt = 0.4, adaptive = false)
        @test failed[] != C_NULL
        @test freed[] == 1
        cause === :error && @test terminated[] == 0
    end
    if cause === :error
        fmu.cEnterEventMode = original_enter
        fmu.cTerminate = original_terminate
        fmu.cFreeInstance = original_free
        recovery = solve(prob, Tsit5(); dt = 0.4, adaptive = false)
        @test SciMLBase.successful_retcode(recovery)
        @test recovery[sys.counter][end] == 2
    end
end

@testset "Model Exchange frees a failed instance" begin
    fmu = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    failed = Ref{Ptr{Cvoid}}(C_NULL)
    original_free = fmu.cFreeInstance
    original_terminate = fmu.cTerminate
    freed = Ref(0)
    terminated = Ref(0)
    function completed(instance, no_reset, event, terminate)
        failed[] = instance
        return Cuint(FMI.fmi2StatusFatal)
    end
    function terminate(instance)
        instance == failed[] && (terminated[] += 1)
        return ccall(original_terminate, Cuint, (Ptr{Cvoid},), instance)
    end
    function free_instance(instance)
        instance == failed[] && (freed[] += 1)
        return ccall(original_free, Cvoid, (Ptr{Cvoid},), instance)
    end
    completed_hook = @cfunction($completed, Cuint, (Ptr{Cvoid}, Cint, Ptr{Cint}, Ptr{Cint}))
    terminate_hook = @cfunction($terminate, Cuint, (Ptr{Cvoid},))
    free_hook = @cfunction($free_instance, Cvoid, (Ptr{Cvoid},))
    fmu.cCompletedIntegratorStep = Base.unsafe_convert(Ptr{Cvoid}, completed_hook)
    fmu.cTerminate = Base.unsafe_convert(Ptr{Cvoid}, terminate_hook)
    fmu.cFreeInstance = Base.unsafe_convert(Ptr{Cvoid}, free_hook)
    GC.@preserve completed_hook terminate_hook free_hook begin
        sys = adder_system(fmu, :ME)
        prob = ODEProblem(sys, [sys.adder.c => 0.0], (0.0, 0.02))
        @test_throws r"fmi2StatusFatal" solve(prob, Tsit5(); dt = 0.01, adaptive = false)
        @test failed[] != C_NULL
        @test freed[] == 1
        @test terminated[] == 0
    end
end

@testset "Model Exchange accepted-step event iteration" begin
    @testset "$cause" for cause in (:step, :input, :terminate)
        fmu = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
        notified = Ref(0)
        events = Ref(0)
        reset_pending = Ref(false)
        original_enter = fmu.cEnterEventMode
        original_update = fmu.cNewDiscreteStates
        original_get = fmu.cGetContinuousStates
        function completed_step(instance, no_reset, event, terminate)
            notified[] += 1
            unsafe_store!(event, Cint(cause == :step && notified[] == 1))
            unsafe_store!(terminate, Cint(cause == :terminate && notified[] == 1))
            return zero(Cuint)
        end
        function enter_event(instance)
            events[] += 1
            reset_pending[] = true
            return ccall(original_enter, Cuint, (Ptr{Cvoid},), instance)
        end
        function discrete_states(instance, info)
            status = ccall(original_update, Cuint, (Ptr{Cvoid}, Ptr{Cvoid}), instance, info)
            if reset_pending[]
                # valuesOfContinuousStatesChanged is the fourth fmi2Boolean in fmi2EventInfo.
                unsafe_store!(Ptr{Cint}(info), 1, 4)
            end
            return status
        end
        function get_states(instance, values, n)
            status = ccall(original_get, Cuint, (Ptr{Cvoid}, Ptr{Cdouble}, Csize_t), instance, values, n)
            if reset_pending[]
                unsafe_store!(values, 10.0)
                reset_pending[] = false
            end
            return status
        end
        complete_hook = @cfunction($completed_step, Cuint, (Ptr{Cvoid}, Cint, Ptr{Cint}, Ptr{Cint}))
        enter_hook = @cfunction($enter_event, Cuint, (Ptr{Cvoid},))
        discrete_hook = @cfunction($discrete_states, Cuint, (Ptr{Cvoid}, Ptr{Cvoid}))
        get_hook = @cfunction($get_states, Cuint, (Ptr{Cvoid}, Ptr{Cdouble}, Csize_t))
        fmu.cCompletedIntegratorStep = Base.unsafe_convert(Ptr{Cvoid}, complete_hook)
        fmu.cEnterEventMode = Base.unsafe_convert(Ptr{Cvoid}, enter_hook)
        fmu.cNewDiscreteStates = Base.unsafe_convert(Ptr{Cvoid}, discrete_hook)
        fmu.cGetContinuousStates = Base.unsafe_convert(Ptr{Cvoid}, get_hook)
        if cause == :input
            only(filter(v -> v.name == "a", fmu.modelDescription.modelVariables)).variability = FMI.fmi2VariabilityDiscrete
        end
        GC.@preserve complete_hook enter_hook discrete_hook get_hook begin
            @named adder = MTK.FMIComponent(Val(2); fmu, type = :ME)
            input = cause == :input ? ifelse(t >= 0.015, 1.0, 0.0) : 1.0
            @mtkcompile sys = System([adder.a ~ input, adder.b ~ 2.0], t; systems = [adder])
            prob = ODEProblem(sys, [sys.adder.c => 0.0], (0.0, 0.04))
            sol = solve(prob, Tsit5(); dt = 0.01, adaptive = false)
            @test notified[] == sol.stats.naccept
            if cause == :terminate
                @test sol.retcode == SciMLBase.ReturnCode.Terminated
                @test sol.t[end] == 0.01
                @test events[] == 0
                @test sol[sys.adder.out][end] ≈ 4.0
                @test isempty(fmu.components)
            else
                event_time = cause == :step ? 0.01 : 0.02
                @test SciMLBase.successful_retcode(sol)
                @test events[] == 1
                @test minimum(sol.t[findall(==(10.0), sol[sys.adder.c])]; init = Inf) == event_time
                @test sol[sys.adder.c][end] ≈ 10.0 + 4.0 * (0.04 - event_time)
            end
        end
    end
end

@testset "Model Exchange snapshots use the saved parameter values (discrete input = $discrete_input)" for discrete_input in (true, false)
    fmu = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    if discrete_input
        only(filter(v -> v.name == "a", fmu.modelDescription.modelVariables)).variability = FMI.fmi2VariabilityDiscrete
    end
    completed = Ref(0)
    event_step = discrete_input ? 2 : 1
    original_complete = fmu.cCompletedIntegratorStep
    function complete_step(instance, no_reset, event, terminate)
        completed[] += 1
        status = ccall(
            original_complete, Cuint,
            (Ptr{Cvoid}, Cint, Ptr{Cint}, Ptr{Cint}), instance, no_reset, event, terminate
        )
        unsafe_store!(event, Cint(completed[] == event_step))
        return status
    end
    complete_hook = @cfunction($complete_step, Cuint, (Ptr{Cvoid}, Cint, Ptr{Cint}, Ptr{Cint}))
    fmu.cCompletedIntegratorStep = Base.unsafe_convert(Ptr{Cvoid}, complete_hook)
    GC.@preserve complete_hook begin
        @named adder = MTK.FMIComponent(Val(2); fmu, type = :ME)
        @discretes host_a(t) = 1.0
        set_host_a(modified, observed, ctx, integrator) = (; host_a = 5.0)
        host_event = MTKBase.SymbolicDiscreteCallback(
            [0.02], MTKBase.ImperativeAffect(set_host_a; modified = (; host_a));
            reinitializealg = SciMLBase.NoInit()
        )
        @mtkcompile sys = System(
            [adder.a ~ host_a, adder.b ~ 0.0], t; systems = [adder], discrete_events = [host_event]
        )
        prob = ODEProblem(
            sys, [sys.adder.c => 0.0, sys.adder.value => 0.0], (0.0, 0.04)
        )
        sol = solve(prob, Tsit5(); dt = 0.01, adaptive = false, saveat = [0.015, 0.025])
        @test SciMLBase.successful_retcode(sol)
        event_indices = findall(==(0.02), sol.t)
        @test sol[sys.adder.out][first(event_indices)] == 1.0
        @test sol[sys.adder.out][last(event_indices)] == 5.0
        @test sol(0.02; idxs = sys.adder.out, continuity = :left) == 1.0
        @test sol(0.02; idxs = sys.adder.out, continuity = :right) == 5.0
        @test sol(0.015; idxs = sys.host_a) == 1.0
        @test sol(0.015; idxs = sys.adder.out) == 1.0
        @test sol(0.025; idxs = sys.host_a) == 5.0
        @test sol(0.025; idxs = sys.adder.out) == 5.0
        @test_throws r"FMI.*snapshot.*0\.035" sol(0.035; idxs = sys.adder.out)
    end
end

function adder_with_completed_step_event()
    fmu = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    completed = Ref(0)
    original_complete = fmu.cCompletedIntegratorStep
    function complete_step(instance, no_reset, event, terminate)
        completed[] += 1
        status = ccall(
            original_complete, Cuint,
            (Ptr{Cvoid}, Cint, Ptr{Cint}, Ptr{Cint}), instance, no_reset, event, terminate
        )
        unsafe_store!(event, Cint(completed[] == 1))
        return status
    end
    complete_hook = @cfunction($complete_step, Cuint, (Ptr{Cvoid}, Cint, Ptr{Cint}, Ptr{Cint}))
    fmu.cCompletedIntegratorStep = Base.unsafe_convert(Ptr{Cvoid}, complete_hook)
    return fmu, complete_hook
end

@testset "Restart Model Exchange (erase_sol = $erase_sol, terminate = $terminate)" for (erase_sol, terminate) in
    ((true, true), (false, true), (false, false))
    fmu, complete_hook = if terminate
        adder_with_completed_step_event()
    else
        loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME), nothing
    end
    requests = Float64[]
    original = fmu.cSetTime
    function record_time(instance, time)
        push!(requests, time)
        return ccall(original, Cuint, (Ptr{Cvoid}, Cdouble), instance, time)
    end
    time_hook = @cfunction($record_time, Cuint, (Ptr{Cvoid}, Cdouble))
    fmu.cSetTime = Base.unsafe_convert(Ptr{Cvoid}, time_hook)
    GC.@preserve complete_hook time_hook begin
        @named adder = MTK.FMIComponent(Val(2); fmu, type = :ME)
        @parameters p = 1.0
        @variables x(t) = 1.0 [irreducible = true]
        @mtkcompile sys = System([adder.a ~ p * x, adder.b ~ 0.0, D(x) ~ 0.0], t; systems = [adder])
        set_p! = MTKBase.setp(sys, p)
        function change!(integ)
            if integ.t == 0.03
                set_p!(integ, 5.0)
                SciMLBase.terminate!(integ)
            else
                set_p!(integ, 11.0)
            end
            return nothing
        end
        callback = DiscreteCallback(
            (u, t, integ) -> (terminate && t == 0.03) || t == 0.05, change!; save_positions = (true, true), initializealg = SciMLBase.NoInit()
        )
        tf = terminate ? 0.06 : 0.03
        prob = ODEProblem(sys, [sys.adder.c => 0.0, sys.adder.value => 0.0], (0.0, tf); callback)
        integ = init(prob, Tsit5(); dt = 0.01, adaptive = false, tstops = [0.03])
        sol = solve!(integ)
        @test sol.retcode == (terminate ? SciMLBase.ReturnCode.Terminated : SciMLBase.ReturnCode.Success)
        @test isempty(fmu.components)
        old = copy(sol[sys.adder.out])
        @test unique(old) == (terminate ? [1.0, 5.0] : [1.0])

        set_p!(integ, 9.0)
        empty!(requests)
        SciMLBase.reinit!(integ; t0 = 0.03, tf = 0.06, erase_sol, tstops = [0.05])
        @test length(fmu.components) == 1
        restarted = solve!(integ)
        @test SciMLBase.successful_retcode(restarted)
        @test isempty(fmu.components)
        @test all(>=(0.03), requests)
        offset = erase_sol ? 0 : length(old)
        @test length(restarted.t) > offset
        values = restarted[sys.adder.out]
        @test values[1:offset] == old[1:offset]
        @test unique(values[(offset + 1):end]) == [9.0, 11.0]
        @test restarted(0.05; idxs = sys.adder.out, continuity = :left) == 9.0
        @test restarted(0.05; idxs = sys.adder.out, continuity = :right) == 11.0
        @test restarted(0.03; idxs = sys.adder.out, continuity = :left) == (erase_sol ? 9.0 : 1.0)
        @test restarted(0.03; idxs = sys.adder.out, continuity = :right) == values[findlast(==(0.03), restarted.t)]
        @test isempty(fmu.components)
    end
end

@testset "Retain Model Exchange outputs when an unrelated host state is omitted" begin
    raw = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named adder = MTK.FMIComponent(Val(2); fmu = raw, type = :ME)
    @parameters p = 1.0
    @variables z(t) = 2.0 [irreducible = true]
    @mtkcompile sys = System([adder.a ~ p, adder.b ~ 0.0, D(z) ~ 0.0], t; systems = [adder])
    prob = ODEProblem(sys, [sys.adder.c => 0.0, sys.adder.value => 0.0], (0.0, 0.04))
    states = filter(!isequal(sys.z), unknowns(sys))
    clocks = filter(v -> !isnothing(MTKBase.timeseries_parameter_index(sys, v)), parameters(sys))
    for (saved, value) in ((states, 1.0), (reverse(states), 9.0))
        integ = init(prob, Tsit5(); dt = 0.01, adaptive = false, save_idxs = [saved; clocks])
        sol = solve!(integ)
        @test SciMLBase.successful_retcode(sol)
        n = length(sol.t)
        @test all(==(1.0), sol[sys.adder.out])
        @test isempty(raw.components)
        MTKBase.setp(sys, p)(integ, value)
        SciMLBase.reinit!(integ, copy(integ.u); t0 = 0.04, tf = 0.07, erase_sol = false)
        @test first(SciMLBase.savevalues!(integ, true))
        again = solve!(integ)
        @test SciMLBase.successful_retcode(again)
        @test length(again.t) > n
        @test all(==(1.0), again[sys.adder.out][1:n])
        @test all(==(value), again[sys.adder.out][(n + 1):end])
        @test last(again[sys.adder.c]) ≈ 0.04 + 0.03 * value
        @test isempty(raw.components)
    end
end

@testset "Model Exchange coincident host affects inside one FMI epoch ($source)" for source in (:symbolic, :native)
    fmu, complete_hook = adder_with_completed_step_event()
    GC.@preserve complete_hook begin
        @named adder = MTK.FMIComponent(Val(2); fmu, type = :ME)
        @discretes host_a(t) = 1.0
        @variables host_state(t) = 1.0 [irreducible = true]
        native = source === :native
        first_host = MTKBase.SymbolicDiscreteCallback(
            [0.02],
            MTKBase.ImperativeAffect(
                (m, o, ctx, integ) -> (; host_a = 3.0, host_state = 3.0);
                modified = (; host_a, host_state)
            );
            reinitializealg = SciMLBase.NoInit()
        )
        second_host = MTKBase.SymbolicDiscreteCallback(
            [0.02],
            MTKBase.ImperativeAffect(
                (m, o, ctx, integ) -> (; host_a = 5.0, host_state = 5.0);
                modified = (; host_a, host_state)
            );
            reinitializealg = SciMLBase.NoInit()
        )
        host_events = native ? MTKBase.SymbolicDiscreteCallback[] : [first_host, second_host]
        @mtkcompile sys = System(
            [adder.a ~ (native ? host_state : host_a), adder.b ~ 0.0, D(host_state) ~ 0.0], t;
            systems = [adder], discrete_events = host_events
        )
        callback = if native
            set_host! = MTKBase.setu(sys, sys.host_state)
            CallbackSet(
                DiscreteCallback((u, t, integ) -> t == 0.02, integ -> set_host!(integ, 3.0); save_positions = (true, true)),
                DiscreteCallback((u, t, integ) -> t == 0.02, integ -> set_host!(integ, 5.0); save_positions = (true, true))
            )
        end
        prob = ODEProblem(sys, [sys.adder.c => 0.0, sys.adder.value => 0.0], (0.0, 0.04); callback)
        sol = solve(prob, Tsit5(); dt = 0.01, adaptive = false, tstops = [0.02], saveat = [0.015, 0.025])
        @test SciMLBase.successful_retcode(sol)
        event_indices = findall(==(0.02), sol.t)
        @test length(event_indices) >= 4
        if native
            @test sol[sys.host_state][event_indices] == [1.0, 3.0, 3.0, 5.0]
        end
        @test sol[sys.adder.out] == sol[sys.host_state]
        @test sol[sys.adder.out][event_indices] == sol[sys.host_state][event_indices]
        @test unique(sol[sys.adder.out][event_indices]) == [1.0, 3.0, 5.0]
        @test sol(0.02; idxs = sys.adder.out, continuity = :left) == 1.0
        @test sol(0.02; idxs = sys.adder.out, continuity = :right) == 5.0
        @test sol(0.015; idxs = sys.adder.out) == 1.0
        @test sol(0.025; idxs = sys.adder.out) == 5.0
        @test_throws r"FMI.*snapshot.*0\.035" sol(0.035; idxs = sys.adder.out)
    end
end

@testset "Model Exchange supplied parameter-only affects ($source, registered clock: $registered, FMI event: $eventful)" for source in (:problem, :solve), registered in (false, true), eventful in (false, true)
    fmu, complete_hook = if eventful
        adder_with_completed_step_event()
    else
        loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME), nothing
    end
    GC.@preserve complete_hook begin
        @named adder = MTK.FMIComponent(Val(2); fmu, type = :ME)
        p = registered ? only(@discretes p(t) = 1.0) : only(@parameters p = 1.0)
        @variables x(t) = 1.0 [irreducible = true]
        events = registered ? [
                MTKBase.SymbolicDiscreteCallback(
                    [0.05], MTKBase.ImperativeAffect((m, o, ctx, integ) -> (; p = m.p); modified = (; p))
                ),
            ] : []
        @mtkcompile sys = System(
            [adder.a ~ p * x, adder.b ~ 0.0, D(x) ~ 0.0], t; systems = [adder], discrete_events = events
        )
        set_p! = MTKBase.setp(sys, p)
        get_live = MTKBase.getu(sys, (p, sys.adder.a, sys.adder.out))
        live = NTuple{3, Float64}[]
        condition(u, t, integ) = t == 0.02
        partitions = registered ? (MTKBase.timeseries_parameter_index(sys, p).timeseries_idx,) : ()
        callbacks = map((3.0, 5.0)) do value
            function affect!(integ)
                set_p!(integ, value)
                push!(live, Tuple(get_live(integ)))
                return nothing
            end
            return DiscreteCallback(
                condition, affect!; save_positions = (true, true), saved_clock_partitions = partitions
            )
        end
        callback = CallbackSet(callbacks...)
        prob = ODEProblem(
            sys, [sys.adder.c => 0.0, sys.adder.value => 0.0], (0.0, 0.04);
            callback = source === :problem ? callback : nothing
        )
        options = source === :solve ? (; callback) : (;)
        sol = solve(
            prob, Tsit5(); dt = 0.01, adaptive = false, tstops = [0.02], saveat = [0.015, 0.025], options...
        )
        @test SciMLBase.successful_retcode(sol)
        @test live == [(3, 3, 3), (5, 5, 5)]
        @test all(==(1.0), sol[sys.x])
        indices = findall(==(0.02), sol.t)
        @test sol[sys.adder.out][indices] == [1.0, 3.0, 3.0, 5.0]
        @test sol(0.02; idxs = sys.adder.out, continuity = :left) == 1.0
        @test sol(0.02; idxs = sys.adder.out, continuity = :right) == 5.0
        @test sol(0.015; idxs = sys.adder.out) == 1.0
        @test sol(0.025; idxs = sys.adder.out) == 5.0
        @test_throws r"FMI.*snapshot.*0\.035" sol(0.035; idxs = sys.adder.out)
    end
end

@testset "Model Exchange native input changes alongside a registered clock at $clock_time" for clock_time in (0.03, 0.02)
    fmu = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named adder = MTK.FMIComponent(Val(2); fmu, type = :ME)
    @parameters p = 1.0
    @discretes q(t) = 10.0
    @variables x(t) = 1.0 [irreducible = true]
    clock = MTKBase.SymbolicDiscreteCallback(
        [clock_time], MTKBase.ImperativeAffect((m, o, ctx, integ) -> (; q = 20.0); modified = (; q));
        reinitializealg = SciMLBase.NoInit()
    )
    @mtkcompile sys = System(
        [adder.a ~ p * x, adder.b ~ q, D(x) ~ 0.0], t; systems = [adder], discrete_events = [clock]
    )
    set_p! = MTKBase.setp(sys, p)
    read_live = MTKBase.getu(sys, (p, q, sys.adder.out))
    live = NTuple{3, Float64}[]
    change = DiscreteCallback(
        (u, t, integ) -> t == 0.02, integ -> set_p!(integ, 3.0); save_positions = (true, true)
    )
    readback = DiscreteCallback(
        (u, t, integ) -> t == 0.04, integ -> push!(live, Tuple(read_live(integ)));
        save_positions = (false, false)
    )
    prob = ODEProblem(
        sys, [sys.adder.c => 0.0, sys.adder.value => 0.0], (0.0, 0.05);
        callback = CallbackSet(change, readback)
    )
    sol = solve(prob, Tsit5(); dt = 0.01, adaptive = false, tstops = [0.02, 0.04], saveat = [0.015, 0.025, 0.035])
    @test SciMLBase.successful_retcode(sol)
    indices = findall(==(0.02), sol.t)
    @test sol[sys.adder.out][first(indices)] == 11.0
    @test sol(0.02; idxs = sys.adder.out, continuity = :left) == 11.0
    @test sol(0.015; idxs = sys.adder.out) == 11.0
    if clock_time == 0.02
        @test unique(sol[sys.adder.out][indices]) == [11.0, 13.0, 23.0]
        @test sol(0.02; idxs = sys.adder.out, continuity = :right) == 23.0
        @test sol(0.025; idxs = sys.adder.out) == 23.0
    else
        @test sol[sys.adder.out][last(indices)] == 13.0
        @test sol(0.02; idxs = sys.adder.out, continuity = :right) == 13.0
        @test sol(0.025; idxs = sys.adder.out) == 13.0
    end
    @test sol(0.035; idxs = sys.adder.out) == 23.0
    @test live == [(3.0, 20.0, 23.0)]
end

@testset "Model Exchange state-only output without an event" begin
    fmu = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    sys = adder_system(fmu, :ME)
    prob = ODEProblem(sys, [sys.adder.c => 0.0], (0.0, 0.04))
    sol = solve(prob, Tsit5(); dt = 0.01, adaptive = false, save_idxs = [sys.adder.c])
    @test SciMLBase.successful_retcode(sol)
    @test only(sol.u[end]) ≈ 0.16
end

@testset "An initial discrete output sees the supplied state" begin
    fmu = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    output = only(filter(v -> v.name == "out", fmu.modelDescription.modelVariables))
    output.variability = FMI.fmi2VariabilityDiscrete
    output_ref = output.valueReference
    original_update = fmu.cNewDiscreteStates
    original_states = fmu.cGetContinuousStates
    original_get = fmu.cGetReal
    latched = Ref(NaN)
    function update(instance, info)
        status = ccall(original_update, Cuint, (Ptr{Cvoid}, Ptr{Cvoid}), instance, info)
        state = Ref(0.0)
        ccall(original_states, Cuint, (Ptr{Cvoid}, Ref{Cdouble}, Csize_t), instance, state, 1)
        latched[] = Float64(state[] > 0)
        return status
    end
    function get_real(instance, refs, n, values)
        status = ccall(original_get, Cuint, (Ptr{Cvoid}, Ptr{UInt32}, Csize_t, Ptr{Cdouble}), instance, refs, n, values)
        for i in 1:Int(n)
            unsafe_load(refs, i) == output_ref && unsafe_store!(values, latched[], i)
        end
        return status
    end
    update_hook = @cfunction($update, Cuint, (Ptr{Cvoid}, Ptr{Cvoid}))
    get_hook = @cfunction($get_real, Cuint, (Ptr{Cvoid}, Ptr{UInt32}, Csize_t, Ptr{Cdouble}))
    fmu.cNewDiscreteStates = Base.unsafe_convert(Ptr{Cvoid}, update_hook)
    fmu.cGetReal = Base.unsafe_convert(Ptr{Cvoid}, get_hook)
    GC.@preserve update_hook get_hook begin
        @named adder = MTK.FMIComponent(Val(2); fmu, type = :ME)
        @mtkcompile sys = System([adder.a ~ 1.0, adder.b ~ 2.0], t; systems = [adder])
        for start in (-2.0, 3.0)
            prob = ODEProblem(sys, [sys.adder.c => start], (0.0, 0.02))
            sol = solve(prob, Tsit5(); dt = 0.01, adaptive = false)
            @test SciMLBase.successful_retcode(sol)
            @test sol[sys.adder.c][1] == start
            @test sol[sys.adder.out][1] == Float64(start > 0)
        end
    end
end

@testset "Dense output at an input change (terminate = $terminate)" for terminate in (true, false)
    mktempdir() do unpackPath
        fmu = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME, unpackPath)
        path = joinpath(fmu.path, "modelDescription.xml")
        write(path, replace(read(path, String), "completedIntegratorStepNotNeeded=\"false\"" => "completedIntegratorStepNotNeeded=\"true\""))
        @named adder = MTK.FMIComponent(Val(2); fmu, type = :ME)
        @parameters p = 1.0
        @variables x(t) = 1.0 [irreducible = true]
        @mtkcompile sys = System([adder.a ~ p * x, adder.b ~ 0.0, D(x) ~ 0.0], t; systems = [adder])
        set_p! = MTKBase.setp(sys, p)
        function change(integ)
            set_p!(integ, 5.0)
            terminate && SciMLBase.terminate!(integ)
            return nothing
        end
        callback = DiscreteCallback((u, t, integ) -> t == 0.02, change; save_positions = (true, true))
        prob = ODEProblem(sys, [sys.adder.c => 0.0, sys.adder.value => 0.0], (0.0, 0.04); callback)
        sol = solve(prob, Tsit5(); dt = 0.01, adaptive = false, tstops = [0.02])
        if terminate
            @test sol.retcode == SciMLBase.ReturnCode.Terminated
            @test sol.t[end] == 0.02
        else
            @test SciMLBase.successful_retcode(sol)
            @test sol(0.03; idxs = sys.adder.out, continuity = :left) == 5.0
            @test sol(0.03; idxs = sys.adder.out, continuity = :right) == 5.0
        end
        @test sol[sys.adder.out][end] == 5.0
        @test sol(0.02; idxs = sys.adder.out, continuity = :left) == 1.0
        @test sol(0.02; idxs = sys.adder.out, continuity = :right) == 5.0
    end
end

@testset "Symbolic event at an initial or final time ($case)" for case in (:initial, :terminate)
    mktempdir() do unpackPath
        fmu = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME, unpackPath)
        if case === :terminate
            path = joinpath(fmu.path, "modelDescription.xml")
            write(path, replace(read(path, String), "completedIntegratorStepNotNeeded=\"false\"" => "completedIntegratorStepNotNeeded=\"true\""))
        end
        only(filter(v -> v.name == "a", fmu.modelDescription.modelVariables)).variability = FMI.fmi2VariabilityDiscrete
        @named adder = MTK.FMIComponent(Val(2); fmu, type = :ME)
        @discretes host_a(t) = 1.0
        change(m, o, ctx, integ) = (; host_a = integ.t < 0.02 ? 5.0 : 7.0)
        function stop(m, o, ctx, integ)
            SciMLBase.terminate!(integ)
            return (;)
        end
        events = MTKBase.SymbolicDiscreteCallback[
            MTKBase.SymbolicDiscreteCallback(
                case === :initial ? [0.0, 0.02] : [0.01], MTKBase.ImperativeAffect(change; modified = (; host_a));
                reinitializealg = SciMLBase.NoInit()
            ),
        ]
        if case === :terminate
            push!(
                events, MTKBase.SymbolicDiscreteCallback(
                    [0.03], MTKBase.ImperativeAffect(stop);
                    reinitializealg = SciMLBase.NoInit()
                )
            )
        end
        @mtkcompile sys = System(
            [adder.a ~ host_a, adder.b ~ 0.0], t; systems = [adder], discrete_events = events
        )
        prob = ODEProblem(sys, [sys.adder.c => 0.0, sys.adder.value => 0.0], (0.0, 0.04))
        sol = solve(prob, Tsit5(); dt = 0.01, adaptive = false)
        if case === :initial
            @test SciMLBase.successful_retcode(sol)
            indices = findall(iszero, sol.t)
            @test length(indices) >= 2
            @test sol[sys.adder.out][[first(indices), last(indices)]] == [1, 5]
            @test sol[sys.adder.out][end] == 7
        else
            @test sol.retcode == SciMLBase.ReturnCode.Terminated
            @test sol.t[end] == 0.03
            @test sol[sys.adder.out][end] == 5
            @test sol(0.03; idxs = sys.adder.out, continuity = :right) == 5
        end
    end
end

@testset "PresetTimeCallback at startup ($source)" for source in (:problem, :solve)
    fmu = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named adder = MTK.FMIComponent(Val(2); fmu, type = :ME)
    @parameters p = 1.0
    @variables x(t) = 1.0 [irreducible = true]
    @mtkcompile sys = System([adder.a ~ p * x, adder.b ~ 0.0, D(x) ~ 0.0], t; systems = [adder])
    set_p! = MTKBase.setp(sys, p)
    callback = PresetTimeCallback([0.0], integ -> set_p!(integ, 5.0))
    prob = ODEProblem(
        sys, [sys.adder.c => 0.0, sys.adder.value => 0.0], (0.0, 0.04);
        callback = source === :problem ? callback : nothing
    )
    options = source === :solve ? (; callback) : (;)
    sol = solve(prob, Tsit5(); dt = 0.01, adaptive = false, options...)
    @test SciMLBase.successful_retcode(sol)
    @test sol[sys.adder.c][end] ≈ 0.2
    indices = findall(iszero, sol.t)
    @test length(indices) >= 2
    @test sol[sys.adder.out][[first(indices), last(indices)]] == [1, 5]
    @test sol(0.0; idxs = sys.adder.out, continuity = :left) == 1
    @test sol(0.0; idxs = sys.adder.out, continuity = :right) == 5
    @test sol[sys.adder.out][end] == 5
end

@testset "A failed reinit unwinds both Model Exchange instances ($failure)" for failure in (:event, :instantiate)
    first_fmu = loadFMU("Stair", "ModelicaReferenceFMUs", "0.0.39", "2.0"; type = :ME)
    second_fmu = loadFMU("Stair", "ModelicaReferenceFMUs", "0.0.39", "3.0"; type = :ME)
    @named a = MTK.FMIComponent(Val(2); fmu = first_fmu, type = :ME)
    @named b = MTK.FMIComponent(Val(3); fmu = second_fmu, type = :ME)
    @variables z(t) = 0.0
    @mtkcompile sys = System([D(z) ~ 1.0], t; systems = [a, b])
    integ = init(ODEProblem(sys, [], (0.0, 1.5)), Tsit5(); dt = 0.4, adaptive = false)
    @test (length(first_fmu.components), length(second_fmu.instances)) == (1, 1)
    function track_frees(fmu)
        original_free = fmu.cFreeInstance
        freed = Ref(0)
        function free_instance(instance)
            freed[] += 1
            return ccall(original_free, Cvoid, (Ptr{Cvoid},), instance)
        end
        hook = @cfunction($free_instance, Cvoid, (Ptr{Cvoid},))
        fmu.cFreeInstance = Base.unsafe_convert(Ptr{Cvoid}, hook)
        return hook, freed
    end
    first_hook, first_freed = track_frees(first_fmu)
    second_hook, second_freed = track_frees(second_fmu)
    original_update = second_fmu.cUpdateDiscreteStates
    function update(instance, needed, stop, nominals, values, defined, next_time)
        status = ccall(
            original_update, Cuint, (Ptr{Cvoid}, Ptr{UInt8}, Ptr{UInt8}, Ptr{UInt8}, Ptr{UInt8}, Ptr{UInt8}, Ptr{Cdouble}),
            instance, needed, stop, nominals, values, defined, next_time
        )
        unsafe_store!(stop, UInt8(1))
        return status
    end
    attempts = Ref(0)
    function no_instance(name, token, resources, visible, logging, environment, logger)
        attempts[] += 1
        return Ptr{Cvoid}(C_NULL)
    end
    hook = if failure === :event
        update_hook = @cfunction($update, Cuint, (Ptr{Cvoid}, Ptr{UInt8}, Ptr{UInt8}, Ptr{UInt8}, Ptr{UInt8}, Ptr{UInt8}, Ptr{Cdouble}))
        second_fmu.cUpdateDiscreteStates = Base.unsafe_convert(Ptr{Cvoid}, update_hook)
        update_hook
    else
        creation_hook = @cfunction($no_instance, Ptr{Cvoid}, (Cstring, Cstring, Cstring, UInt8, UInt8, Ptr{Cvoid}, Ptr{Cvoid}))
        second_fmu.cInstantiateModelExchange = Base.unsafe_convert(Ptr{Cvoid}, creation_hook)
        creation_hook
    end
    GC.@preserve hook first_hook second_hook begin
        if failure === :event
            @test_throws r"terminate during initialization" SciMLBase.reinit!(integ)
            @test second_freed[] == 2
        else
            @test_throws TypeError SciMLBase.reinit!(integ)
            @test attempts[] == 1
            @test second_freed[] == 1
        end
        @test first_freed[] == 2
        @test isempty(first_fmu.components)
        @test isempty(second_fmu.instances)
    end
end

@testset "Model Exchange callback termination and remake" begin
    fmu = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    sys = adder_system(fmu, :ME)
    stop = Ref(true)
    callback = DiscreteCallback(
        (u, t, integ) -> t == 0.02 && stop[], integ -> SciMLBase.terminate!(integ);
        save_positions = (true, true)
    )
    prob = ODEProblem(sys, [sys.adder.c => 0.0], (0.0, 0.04); callback)
    early = solve(prob, Tsit5(); dt = 0.01, adaptive = false, tstops = [0.02])
    @test early.retcode == SciMLBase.ReturnCode.Terminated
    @test early.t[end] == 0.02
    stop[] = false
    later = solve(remake(prob; p = [sys.adder.value => 5.0]), Tsit5(); dt = 0.01, adaptive = false)
    @test SciMLBase.successful_retcode(later)
    @test later[sys.adder.out2][end] ≈ 0.64
    @test early[sys.adder.out2][end] ≈ 0.16
end

@testset "Model Exchange dense output with unchanged inputs" begin
    fmu = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    sys = adder_system(fmu, :ME)
    prob = ODEProblem(sys, [sys.adder.c => 0.0, sys.adder.value => 0.0], (0.0, 0.04))
    sol = solve(prob, Tsit5(); dt = 0.01, adaptive = false)
    @test SciMLBase.successful_retcode(sol)
    @test 0.025 ∉ sol.t
    @test sol(0.025; idxs = sys.adder.out) == 3.0

    # Non-mutating diagnostic callback preserves dense output
    seen = Float64[]
    diag_cb = DiscreteCallback(
        (u, t, integ) -> t == 0.02,
        integ -> (push!(seen, integ.t); SciMLBase.derivative_discontinuity!(integ, false); nothing)
    )
    sol_diag = solve(prob, Tsit5(); dt = 0.01, adaptive = false, tstops = [0.02], callback = diag_cb)
    @test SciMLBase.successful_retcode(sol_diag)
    @test seen == [0.02]
    @test 0.025 ∉ sol_diag.t
    @test sol_diag(0.025; idxs = sys.adder.out) == 3.0
end

@testset "Model Exchange tunable parameter writes with set_p_every_step" begin
    for flag in (false, true)
        fmu = loadFMU(joinpath(FIXTURE_FMUS, "StateSpace.fmu"); type = :ME)
        fmu.executionConfig = deepcopy(fmu.executionConfig)
        fmu.executionConfig.set_p_every_step = flag
        @named ss = MTK.FMIComponent(Val(3); fmu, type = :ME)
        @mtkcompile sys = System([ss.u ~ 0.125], t; systems = [ss])
        set_A! = MTKBase.setp(sys, sys.ss.A)
        cb = DiscreteCallback(
            (u, t, integ) -> t == 0.02, integ -> set_A!(integ, 2.0); save_positions = (true, true)
        )
        prob = ODEProblem(sys, [sys.ss.x => 1.0, sys.ss.B => 0.0], (0.0, 0.04); callback = cb)
        sol = solve(prob, Tsit5(); tstops = [0.02], abstol = 1.0e-10, reltol = 1.0e-10)
        @test SciMLBase.successful_retcode(sol)
        expected = flag ? exp(0.06) : exp(0.04)
        @test sol[sys.ss.x][end] ≈ expected rtol = 1.0e-6
    end
end

@testset "Model Exchange step polling preserves save schedule" begin
    fmu = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    sys = adder_system(fmu, :ME)
    prob = ODEProblem(sys, [sys.adder.c => 0.0, sys.adder.value => 0.0], (0.0, 0.04))

    sol_end = solve(prob, Tsit5(); dt = 1.0e-5, adaptive = false, save_everystep = false)
    @test SciMLBase.successful_retcode(sol_end)
    @test sol_end.t == [0.0, 0.04]
    @test sol_end[sys.adder.c][end] ≈ 0.12

    sol_all = solve(prob, Tsit5(); dt = 1.0e-5, adaptive = false, save_everystep = true)
    @test SciMLBase.successful_retcode(sol_all)
    @test length(sol_all.t) == 4001

    sol_grid = solve(prob, Tsit5(); dt = 0.01, adaptive = false, saveat = 0.0:0.02:0.04)
    @test SciMLBase.successful_retcode(sol_grid)
    @test sol_grid.t == [0.0, 0.02, 0.04]
    @test sol_grid[sys.adder.out] == [3.0, 3.0, 3.0]

    # Actual completedIntegratorStep event still saves both pre-event and post-event sides
    fmu_evt, evt_hook = adder_with_completed_step_event()
    GC.@preserve evt_hook begin
        sys_evt = adder_system(fmu_evt, :ME)
        prob_evt = ODEProblem(sys_evt, [sys_evt.adder.c => 0.0, sys_evt.adder.value => 0.0], (0.0, 0.04))
        sol_evt = solve(prob_evt, Tsit5(); dt = 0.01, adaptive = false, save_everystep = false)
        @test SciMLBase.successful_retcode(sol_evt)
        @test length(findall(==(0.01), sol_evt.t)) == 2
    end
end

@testset "Model Exchange CVODE_BDF support" begin
    fmu = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    sys = adder_system(fmu, :ME)
    prob = ODEProblem(sys, [sys.adder.c => 0.0, sys.adder.value => 0.0], (0.0, 0.04))
    sol = solve(prob, CVODE_BDF())
    @test SciMLBase.successful_retcode(sol)
    @test sol[sys.adder.c][end] ≈ 0.12 atol = 1.0e-7
end

@testset "Model Exchange parameter change coincident with zero input" begin
    fmu = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named adder = MTK.FMIComponent(Val(2); fmu, type = :ME)
    @parameters p = 1.0
    @mtkcompile sys = System([adder.a ~ p * (t - 0.02), adder.b ~ 0.0], t; systems = [adder])
    set_p! = MTKBase.setp(sys, p)
    cb = DiscreteCallback((u, t, integ) -> t == 0.02, integ -> set_p!(integ, 5.0); save_positions = (true, true))
    prob = ODEProblem(sys, [sys.adder.c => 0.0, sys.adder.value => 0.0], (0.0, 0.04); callback = cb)
    sol = solve(prob, Tsit5(); dt = 0.01, adaptive = false, tstops = [0.02])
    @test SciMLBase.successful_retcode(sol)
    @test sol(0.01; idxs = sys.adder.out) ≈ -0.01
    @test sol(0.03; idxs = sys.adder.out) ≈ 0.05
    @test_throws r"FMI.*snapshot.*0\.015" sol(0.015; idxs = sys.adder.out)
    @test_throws r"FMI.*snapshot.*0\.025" sol(0.025; idxs = sys.adder.out)
end

@testset "Model Exchange out-of-place ODEProblem and smooth projections" begin
    fmu = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named adder = MTK.FMIComponent(Val(2); fmu, type = :ME)
    @variables x(t) = 1.0 z(t) = 2.0 [irreducible = true]
    @mtkcompile sys = System([adder.a ~ x, adder.b ~ 0.0, D(x) ~ 1.0, D(z) ~ 0.0], t; systems = [adder])
    u0_map = [sys.adder.c => 0.0, sys.adder.value => 0.0]

    prob_iip = ODEProblem{true}(sys, u0_map, (0.0, 0.04))
    prob_oop = ODEProblem{false}(sys, u0_map, (0.0, 0.04))
    sol_iip = solve(prob_iip, Tsit5(); dt = 0.01, adaptive = false)
    sol_oop = solve(prob_oop, Tsit5(); dt = 0.01, adaptive = false)
    @test SciMLBase.successful_retcode(sol_oop)
    @test sol_oop.t == [0.0, 0.01, 0.02, 0.03, 0.04]
    @test sol_oop(0.025; idxs = sys.adder.out) ≈ 1.025
    @test sol_oop[sys.adder.out] ≈ [1.0, 1.01, 1.02, 1.03, 1.04]
    @test sol_oop[sys.adder.out] ≈ sol_iip[sys.adder.out]
    @test sol_oop[sys.adder.c] ≈ sol_iip[sys.adder.c]

    # Diagnostic read-only callback with smooth time-varying input
    hits = Ref(0)
    diag = DiscreteCallback(
        (u, t, integ) -> t == 0.02,
        integ -> (hits[] += 1; SciMLBase.derivative_discontinuity!(integ, false); nothing)
    )
    sol_diag = solve(prob_iip, Tsit5(); dt = 0.01, adaptive = false, tstops = [0.02], callback = diag)
    @test hits[] == 1
    @test 0.025 ∉ sol_diag.t
    @test sol_diag(0.025; idxs = sys.adder.out) ≈ 1.025

    # save_discretes = false
    sol_nodisc = solve(prob_iip, Tsit5(); dt = 0.01, adaptive = false, save_discretes = false)
    @test SciMLBase.successful_retcode(sol_nodisc)
    @test sol_nodisc[sys.adder.out] ≈ [1.0, 1.01, 1.02, 1.03, 1.04]
    @test sol_nodisc(0.025; idxs = sys.adder.out) ≈ 1.025

    # Backward integration
    prob_back = ODEProblem(sys, u0_map, (0.04, 0.0))
    sol_back = solve(prob_back, Tsit5(); dt = 0.01, adaptive = false)
    @test SciMLBase.successful_retcode(sol_back)
    @test sol_back[sys.adder.out] ≈ [1.0, 0.99, 0.98, 0.97, 0.96]
    @test sol_back(0.025; idxs = sys.adder.out) ≈ 0.985

    # Ordered, reordered, physical-only, and numeric partial projections omitting sys.z
    sym_idxs = filter(!isequal(sys.z), unknowns(sys))
    num_idxs = findall(!isequal(sys.z), unknowns(sys))
    for (label, idxs) in (
            ("ordered symbolic", sym_idxs),
            ("reordered symbolic", reverse(sym_idxs)),
            ("physical-only", [sys.adder.c, sys.x]),
            ("numeric", num_idxs),
        )
        @testset "Partial projection: $label" begin
            sol_proj = solve(prob_iip, Tsit5(); dt = 0.01, adaptive = false, save_idxs = idxs)
            @test SciMLBase.successful_retcode(sol_proj)
            @test sol_proj[sys.adder.out] ≈ [1.0, 1.01, 1.02, 1.03, 1.04]
            @test sol_proj(0.025; idxs = sys.adder.out) ≈ 1.025
        end
    end

    # OOP physical-only projection and dense query
    sol_oop_proj = solve(
        prob_oop, Tsit5(); dt = 0.01, adaptive = false, save_idxs = [sys.adder.c, sys.x]
    )
    @test SciMLBase.successful_retcode(sol_oop_proj)
    @test sol_oop_proj[sys.adder.out] ≈ [1.0, 1.01, 1.02, 1.03, 1.04]
    @test sol_oop_proj(0.025; idxs = sys.adder.out) ≈ 1.025

    # OOP partial projection retaining tracking states (immutable SVector set_saved_slot!)
    sol_oop_track = solve(
        prob_oop, Tsit5(); dt = 0.01, adaptive = false, save_idxs = sym_idxs
    )
    @test SciMLBase.successful_retcode(sol_oop_track)
    @test sol_oop_track[sys.adder.out] ≈ [1.0, 1.01, 1.02, 1.03, 1.04]
    @test sol_oop_track(0.025; idxs = sys.adder.out) ≈ 1.025

    # Querying an old smooth solution while a live integrator with a different FMU parameter
    # shares the wrapper must not corrupt the live instance or return its parameter value.
    fmu_live = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named adder_live = MTK.FMIComponent(Val(2); fmu = fmu_live, type = :ME)
    @variables x_live(t) = 1.0
    @mtkcompile sys_live = System(
        [adder_live.a ~ x_live, adder_live.b ~ 0.0, D(x_live) ~ 1.0], t; systems = [adder_live]
    )
    prob_old = ODEProblem(
        sys_live, [sys_live.adder_live.c => 0.0, sys_live.adder_live.value => 1.0], (0.0, 0.04)
    )
    sol_old = solve(prob_old, Tsit5(); dt = 0.01, adaptive = false)
    old_out2 = sol_old(0.025; idxs = sys_live.adder_live.out2)
    prob_live = remake(prob_old; p = [sys_live.adder_live.value => 5.0])
    integ_live = init(prob_live, Tsit5(); dt = 0.01, adaptive = false)
    SciMLBase.step!(integ_live, 0.02, true)
    @test sol_old(0.025; idxs = sys_live.adder_live.out2) ≈ old_out2
    sol_live = solve!(integ_live)
    @test SciMLBase.successful_retcode(sol_live)
    fmu_ref = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named adder_ref = MTK.FMIComponent(Val(2); fmu = fmu_ref, type = :ME)
    @variables x_ref(t) = 1.0
    @mtkcompile sys_ref = System(
        [adder_ref.a ~ x_ref, adder_ref.b ~ 0.0, D(x_ref) ~ 1.0], t; systems = [adder_ref]
    )
    sol_ref = solve(
        ODEProblem(sys_ref, [sys_ref.adder_ref.c => 0.0, sys_ref.adder_ref.value => 5.0], (0.0, 0.04)),
        Tsit5(); dt = 0.01, adaptive = false
    )
    @test sol_live[sys_live.adder_live.out2][end] ≈ sol_ref[sys_ref.adder_ref.out2][end]
    @test isempty(fmu_live.components)
    @test isempty(fmu_ref.components)

    # Missing required physical state or explicit internal tracking query still throws
    sol_phys_missing = solve(
        prob_iip, Tsit5(); dt = 0.01, adaptive = false, save_idxs = [sys.adder.c]
    )
    @test_throws r"was not saved" sol_phys_missing[sys.adder.out]
    sol_phys_only = solve(
        prob_iip, Tsit5(); dt = 0.01, adaptive = false, save_idxs = [sys.adder.c, sys.x]
    )
    @test_throws r"was not saved" sol_phys_only[sys.adder.out + sys.z]
    @test_throws r"was not saved" sol_phys_only[sys.adder.__mtk_internal_run]
    @test_throws r"was not saved" sol_phys_only[sys.adder.__mtk_internal_run + 1.0]

    # Partial tracking projection (run saved, epoch/phase omitted) stays valid when smooth
    sol_partial_track = solve(
        prob_iip, Tsit5(); dt = 0.01, adaptive = false,
        save_idxs = [sys.adder.c, sys.x, sys.adder.__mtk_internal_run]
    )
    @test SciMLBase.successful_retcode(sol_partial_track)
    @test sol_partial_track[sys.adder.out] ≈ [1.0, 1.01, 1.02, 1.03, 1.04]

    # Full eventful solve keeps its snapshots isolated from a smooth physical-only solve
    fmu_iso = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named adder_iso = MTK.FMIComponent(Val(2); fmu = fmu_iso, type = :ME)
    @parameters p_iso = 1.0
    @variables x_iso(t) = 1.0 z_iso(t) = 2.0 [irreducible = true]
    @mtkcompile sys_iso = System(
        [adder_iso.a ~ p_iso * x_iso, adder_iso.b ~ 0.0, D(x_iso) ~ 1.0, D(z_iso) ~ 0.0],
        t; systems = [adder_iso]
    )
    prob_iso = ODEProblem(
        sys_iso, [sys_iso.adder_iso.c => 0.0, sys_iso.adder_iso.value => 0.0], (0.0, 0.04)
    )
    set_p_iso! = MTKBase.setp(sys_iso, p_iso)
    cb_iso = DiscreteCallback(
        (u, t, integ) -> t == 0.02, integ -> set_p_iso!(integ, 3.0); save_positions = (true, true)
    )
    sol_full_evt = solve(
        prob_iso, Tsit5(); dt = 0.01, adaptive = false, tstops = [0.02], callback = cb_iso
    )
    sol_smooth_phys = solve(
        prob_iso, Tsit5(); dt = 0.01, adaptive = false,
        save_idxs = [sys_iso.adder_iso.c, sys_iso.x_iso]
    )
    @test sol_smooth_phys[sys_iso.adder_iso.out] ≈ [1.0, 1.01, 1.02, 1.03, 1.04]
    @test sol_full_evt(0.02; idxs = sys_iso.adder_iso.out, continuity = :left) ≈ 1.02
    @test sol_full_evt(0.02; idxs = sys_iso.adder_iso.out, continuity = :right) ≈ 3.06

    # Eventful solve without full internal tracking states rejects output replay
    fmu_evt = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named adder_evt = MTK.FMIComponent(Val(2); fmu = fmu_evt, type = :ME)
    @parameters p_evt = 1.0
    @variables x_evt(t) = 1.0
    @mtkcompile sys_evt = System(
        [adder_evt.a ~ p_evt * x_evt, adder_evt.b ~ 0.0, D(x_evt) ~ 1.0],
        t; systems = [adder_evt]
    )
    prob_evt = ODEProblem(
        sys_evt, [sys_evt.adder_evt.c => 0.0, sys_evt.adder_evt.value => 0.0], (0.0, 0.04)
    )
    set_p_evt! = MTKBase.setp(sys_evt, p_evt)
    cb_evt = DiscreteCallback(
        (u, t, integ) -> t == 0.02, integ -> set_p_evt!(integ, 3.0); save_positions = (true, true)
    )
    sol_evt_proj = solve(
        prob_evt, Tsit5(); dt = 0.01, adaptive = false, tstops = [0.02], callback = cb_evt,
        save_idxs = [sys_evt.adder_evt.c, sys_evt.x_evt]
    )
    @test SciMLBase.successful_retcode(sol_evt_proj)
    @test_throws r"tracking states" sol_evt_proj[sys_evt.adder_evt.out]

    sol_evt_partial = solve(
        prob_evt, Tsit5(); dt = 0.01, adaptive = false, tstops = [0.02], callback = cb_evt,
        save_idxs = [sys_evt.adder_evt.c, sys_evt.x_evt, sys_evt.adder_evt.__mtk_internal_run]
    )
    @test SciMLBase.successful_retcode(sol_evt_partial)
    @test_throws r"tracking states" sol_evt_partial[sys_evt.adder_evt.out]

    # Repeated solves on the same problem keep archives isolated
    @test sol_iip(0.025; idxs = sys.adder.out) ≈ 1.025
    @test sol_nodisc(0.025; idxs = sys.adder.out) ≈ 1.025
end

@testset "VanDerPol finite-difference Jacobian" begin
    fmu = loadFMU("VanDerPol", "ModelicaReferenceFMUs", "0.0.39", "3.0"; type = :ME)
    @mtkcompile sys = MTK.FMIComponent(Val(3); fmu, type = :ME)
    order = Int[findfirst(isequal(var), unknowns(sys)) for var in (sys.x0, sys.x1)]
    for start in (0.0, 1.0e8)
        prob = ODEProblem(sys, [sys.x0 => 1.0, sys.x1 => 2.0], (start, start + 1))
        rhs(u) = (du = similar(u); prob.f(du, u, prob.p, start); du)
        jac = FiniteDiff.finite_difference_jacobian(rhs, prob.u0)
        @test jac[order, order] ≈ [0.0 1.0; -5.0 0.0] atol = 1.0e-6
    end
end

@testset "Model Exchange run identity does not alias event epoch" begin
    fmu = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    events = Ref(0)
    original_complete = fmu.cCompletedIntegratorStep
    function complete_step(instance, no_reset, event, terminate)
        events[] += 1
        status = ccall(
            original_complete, Cuint,
            (Ptr{Cvoid}, Cint, Ptr{Cint}, Ptr{Cint}), instance, no_reset, event, terminate
        )
        unsafe_store!(event, Cint(events[] <= 4))
        return status
    end
    complete_hook = @cfunction($complete_step, Cuint, (Ptr{Cvoid}, Cint, Ptr{Cint}, Ptr{Cint}))
    fmu.cCompletedIntegratorStep = Base.unsafe_convert(Ptr{Cvoid}, complete_hook)
    GC.@preserve complete_hook begin
        @named adder = MTK.FMIComponent(Val(2); fmu, type = :ME)
        @variables x(t) = 1.0 [irreducible = true]
        @mtkcompile sys = System([adder.a ~ x, adder.b ~ 0.0, D(x) ~ 0.0], t; systems = [adder])
        prob = ODEProblem(sys, [sys.adder.c => 0.0, sys.adder.value => 0.0], (0.0, 1.0625))

        set_epoch! = MTKBase.setu(sys, sys.adder.__mtk_internal_epoch)
        bump_cb = DiscreteCallback(
            (u, ti, integ) -> ti == 0.125,
            integ -> set_epoch!(integ, Float64(1 << 21));
            save_positions = (false, false)
        )
        s1 = solve(
            prob, Tsit5(); dt = 0.0625, adaptive = false, dense = false, save_everystep = false,
            tstops = [0.125], callback = bump_cb
        )
        @test SciMLBase.successful_retcode(s1)
        @test s1[sys.adder.__mtk_internal_epoch][end] > Float64(1 << 21)
        @test s1(1.0625; idxs = sys.adder.out, continuity = :right) == 1.0

        # Force the second live solve onto the exact same (epoch, time, phase) with x = 9.0
        target_epoch = Float64(s1[sys.adder.__mtk_internal_epoch][end])
        match_cb = DiscreteCallback(
            (u, ti, integ) -> ti == 0.5,
            integ -> set_epoch!(integ, target_epoch);
            save_positions = (false, false)
        )
        integ2 = init(prob, Tsit5(); dt = 0.5, adaptive = false, tstops = [0.5], callback = match_cb)
        MTKBase.setu(sys, sys.x)(integ2, 9.0)
        SciMLBase.derivative_discontinuity!(integ2, true)
        s2 = solve!(integ2)
        @test SciMLBase.successful_retcode(s2)
        @test s2[sys.adder.__mtk_internal_epoch][end] == target_epoch
        @test s2(1.0625; idxs = sys.adder.out, continuity = :right) == 9.0
        @test s1(1.0625; idxs = sys.adder.out, continuity = :right) == 1.0
        @test s1[sys.x][end] == 1.0
    end
end

_shared_dag_combine(a, b) = (a + b) * 0.5
MTK.@register_symbolic _shared_dag_combine(a, b)

@testset "Model Exchange dependency search visits shared expressions once" begin
    fmu = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named adder = MTK.FMIComponent(Val(2); fmu, type = :ME)
    @parameters p = 1.0
    @variables z(t) = 0.1 [irreducible = true]
    @variables x(t) = 1.0 [irreducible = true]
    y_state = z
    y_input = p * x
    for _ in 1:22
        y_state = _shared_dag_combine(y_state, y_state)
        y_input = _shared_dag_combine(y_input, y_input)
    end
    @mtkcompile sys = System(
        [D(z) ~ -y_state, D(x) ~ 0.0, adder.a ~ y_input, adder.b ~ 0.0],
        t; systems = [adder]
    )

    FMIExt = Base.get_extension(ModelingToolkit, :MTKFMIExt)
    cb_noop = DiscreteCallback(
        (u, ti, integ) -> ti == 0.02, integ -> nothing;
        initialize = (c, u, ti, integ) -> nothing
    )
    prob = ODEProblem(sys, [sys.adder.c => 0.0, sys.adder.value => 0.0], (0.0, 0.04))
    integ = init(prob, Tsit5(); dt = 0.01, adaptive = false, tstops = [0.02], callback = cb_noop)
    hook = only(filter(c -> c.affect! isa FMIExt.MENativeAffect, integ.opts.callback.discrete_callbacks))
    @test hook.initialize isa FMIExt.MEInitHook
    @test hook.affect!.observed_at === hook.initialize.observed_at
    @test hook.affect!.observed_at.deps_reader === hook.initialize.observed_at.deps_reader
    @test isconcretetype(typeof(hook.affect!.observed_at.deps_reader))
    # Depth-22 shared DAG collapses to the bounded leaf dependencies of the prepared reader.
    @test length(hook.affect!.observed_at.deps_reader.getters) <= 8
    dep_states, dep_parts = MTKBase.collect_observation_dependencies(sys, [sys.adder.a])
    @test isempty(dep_parts)
    @test MTKBase.variable_index(sys, sys.x) in dep_states
    @test length(dep_states) == 1

    # Warmed solve preserves analytic state and smooth FMU dense output across a no-op callback.
    sol_cold = solve!(integ)
    @test SciMLBase.successful_retcode(sol_cold)
    sol = solve(prob, Tsit5(); dt = 0.01, adaptive = false, tstops = [0.02], callback = cb_noop)
    @test SciMLBase.successful_retcode(sol)
    @test sol[sys.z][end] ≈ 0.1 * exp(-0.04) rtol = 1.0e-6
    @test sol(0.025; idxs = sys.adder.out) == 1.0

    # Real mutating callbacks changing either parameter or state input through the shared DAG
    # are detected by the prepared deps_reader and block interpolation across the discontinuity.
    set_p! = MTKBase.setp(sys, sys.p)
    cb_mut_p = DiscreteCallback(
        (u, ti, integ) -> ti == 0.02, integ -> set_p!(integ, 3.0); save_positions = (true, true)
    )
    sol_mut_p = solve(prob, Tsit5(); dt = 0.01, adaptive = false, tstops = [0.02], callback = cb_mut_p)
    @test SciMLBase.successful_retcode(sol_mut_p)
    @test sol_mut_p[sys.adder.out][end] == 3.0
    @test_throws r"FMI.*snapshot.*0\.025" sol_mut_p(0.025; idxs = sys.adder.out)

    set_x! = MTKBase.setu(sys, sys.x)
    cb_mut_x = DiscreteCallback(
        (u, ti, integ) -> ti == 0.02, integ -> set_x!(integ, 5.0); save_positions = (true, true)
    )
    sol_mut_x = solve(prob, Tsit5(); dt = 0.01, adaptive = false, tstops = [0.02], callback = cb_mut_x)
    @test SciMLBase.successful_retcode(sol_mut_x)
    @test sol_mut_x[sys.adder.out][end] == 5.0
    @test sol_mut_x(0.015; idxs = sys.adder.out) == 1.0
    @test sol_mut_x(0.02; idxs = sys.adder.out, continuity = :left) == 1.0
    @test sol_mut_x(0.02; idxs = sys.adder.out, continuity = :right) == 5.0
    @test sol_mut_x(0.025; idxs = sys.adder.out) == 5.0
end

@testset "Model Exchange erased reinit! discards prior histories and seals retained smooth segments" begin
    fmu = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named adder = MTK.FMIComponent(Val(2); fmu, type = :ME)
    @parameters p = 1.0
    @variables x(t) = 1.0 [irreducible = true]
    @mtkcompile sys = System([adder.a ~ p * x, adder.b ~ 0.0, D(x) ~ 0.0], t; systems = [adder])
    prob = ODEProblem(sys, [sys.adder.c => 0.0, sys.adder.value => 0.0], (0.0, 0.04))

    # Repeated erase_sol=true restarts reusing sol.t with save_discretes=false keep bounded histories
    w = MTK.getp(sys, sys.adder.wrapper)(prob)
    function _run_erased_reinit(p_ref, sys_ref, wrapper)
        integ = init(p_ref, Tsit5(); dt = 1.0e-4, adaptive = false, save_discretes = false)
        sol_t_ref = WeakRef(SciMLBase.get_sol(integ).t)
        for k in 1:16
            k > 1 && SciMLBase.reinit!(integ; erase_sol = true)
            sol = solve!(integ)
            @test SciMLBase.successful_retcode(sol)
            @test sol[sys_ref.adder.c][end] ≈ 0.04
        end
        @test sol_t_ref.value === SciMLBase.get_sol(integ).t
        @test length(wrapper.archive.histories) == 1
        @test length(wrapper.archive.owners) == 1
        @test length(only(wrapper.archive.owners).histories) == 1
        @test sum(h -> h.samples === nothing ? 0 : length(h.samples), values(wrapper.archive.histories); init = 0) <= 401
        return nothing
    end
    _run_erased_reinit(prob, sys, w)

    # Single-slot erasure (save_discretes=false, save_everystep=false, save_end=false) retires
    # prior histories even when OrdinaryDiffEqCore reuses sol.u[1] in place, while keeping
    # genuine one-point erase_sol=false continuations.
    function _run_single_slot_erased()
        fmu_s = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
        @named adder_s = MTK.FMIComponent(Val(2); fmu = fmu_s, type = :ME)
        @mtkcompile sys_s = System([adder_s.a ~ p * x, adder_s.b ~ 0.0, D(x) ~ 0.0], t; systems = [adder_s])
        prob_s = ODEProblem(sys_s, [sys_s.adder_s.c => 0.0, sys_s.adder_s.value => 0.0], (0.0, 0.04))
        ws = MTK.getp(sys_s, sys_s.adder_s.wrapper)(prob_s)
        integ = init(
            prob_s, Tsit5(); dt = 0.01, adaptive = false,
            save_discretes = false, save_everystep = false, save_end = false
        )
        for k in 1:10
            k > 1 && SciMLBase.reinit!(integ; erase_sol = true)
            sol = solve!(integ)
            @test SciMLBase.successful_retcode(sol)
            @test length(sol.t) == 1
            @test sol[sys_s.adder_s.out] == [1.0]
        end
        @test length(ws.archive.histories) == 1
        @test length(ws.archive.owners) == 1
        @test length(only(ws.archive.owners).histories) == 1
        @test sum(h -> h.samples === nothing ? 0 : length(h.samples), values(ws.archive.histories); init = 0) <= 2
        return nothing
    end
    _run_single_slot_erased()

    # Single-slot erase_sol=true with copy(integ.u) (stale run_id in u0) must not mark retained.
    # Uses save_discretes = true because OrdinaryDiffEqCore skips record_discrete_state!
    # when save_discretes = false (and non-OrdinaryDiffEqCore solvers like CVODE_BDF do not call it).
    # Pass reinit_dae = false to reuse sol.t in place, and also check default staged restart.
    function _run_single_slot_copy_erased()
        @discretes d_sc(t) = 0.0
        fmu_sc = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
        @named adder_sc = MTK.FMIComponent(Val(2); fmu = fmu_sc, type = :ME)
        @mtkcompile sys_sc = System(
            [adder_sc.a ~ p * x + d_sc, adder_sc.b ~ 0.0, D(x) ~ 0.0], t;
            systems = [adder_sc],
            discrete_events = [
                [0.1] => MTKBase.ImperativeAffect((m, o, ctx, integ) -> (; d_sc = 1.0); modified = (; d_sc)),
            ]
        )
        prob_sc = ODEProblem(sys_sc, [sys_sc.adder_sc.c => 0.0, sys_sc.adder_sc.value => 0.0], (0.0, 0.04))
        wsc = MTK.getp(sys_sc, sys_sc.adder_sc.wrapper)(prob_sc)
        it_sc = init(
            prob_sc, Tsit5(); dt = 0.01, adaptive = false,
            save_discretes = true, save_everystep = false, save_end = false
        )
        solve!(it_sc)
        old_sol_t = it_sc.sol.t
        SciMLBase.reinit!(it_sc, copy(it_sc.u); erase_sol = true, reinit_dae = false)
        sol_sc = solve!(it_sc)
        @test SciMLBase.successful_retcode(sol_sc)
        @test sol_sc.t === old_sol_t
        @test length(wsc.archive.histories) == 1
        @test !only(values(wsc.archive.histories)).eventful

        fmu_sc2 = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
        @named adder_sc2 = MTK.FMIComponent(Val(2); fmu = fmu_sc2, type = :ME)
        @mtkcompile sys_sc2 = System(
            [adder_sc2.a ~ p * x + d_sc, adder_sc2.b ~ 0.0, D(x) ~ 0.0], t;
            systems = [adder_sc2],
            discrete_events = [
                [0.1] => MTKBase.ImperativeAffect((m, o, ctx, integ) -> (; d_sc = 1.0); modified = (; d_sc)),
            ]
        )
        prob_sc2 = ODEProblem(sys_sc2, [sys_sc2.adder_sc2.c => 0.0, sys_sc2.adder_sc2.value => 0.0], (0.0, 0.04))
        wsc2 = MTK.getp(sys_sc2, sys_sc2.adder_sc2.wrapper)(prob_sc2)
        it_sc2 = init(
            prob_sc2, Tsit5(); dt = 0.01, adaptive = false,
            save_discretes = true, save_everystep = false, save_end = false
        )
        solve!(it_sc2)
        SciMLBase.reinit!(it_sc2, copy(it_sc2.u); erase_sol = true)
        sol_sc2 = solve!(it_sc2)
        @test SciMLBase.successful_retcode(sol_sc2)
        @test sol_sc2[sys_sc2.adder_sc2.out] == [1.0]
        h_new = Base.get_extension(MTK, :MTKFMIExt).find_sol_history(wsc2, sol_sc2.t)
        @test h_new !== nothing && !h_new.eventful
        return nothing
    end
    _run_single_slot_copy_erased()

    function _run_one_point_continuation(p_ref, sys_ref, param)
        it_one = init(
            p_ref, Tsit5(); dt = 0.01, adaptive = false,
            save_discretes = false, save_everystep = false, save_end = false
        )
        solve!(it_one)
        MTKBase.setp(sys_ref, param)(it_one, 9.0)
        SciMLBase.reinit!(it_one, copy(it_one.u); t0 = 0.04, tf = 0.08, erase_sol = false)
        @test first(SciMLBase.savevalues!(it_one, true))
        sol_one = solve!(it_one)
        @test SciMLBase.successful_retcode(sol_one)
        @test sol_one[sys_ref.adder.out] == [1.0, 9.0]
        return nothing
    end
    _run_one_point_continuation(prob, sys, p)

    # CVODE_BDF repeated erase_sol=true with saveat
    fmu_c = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named adder_c = MTK.FMIComponent(Val(2); fmu = fmu_c, type = :ME)
    @mtkcompile sys_c = System([adder_c.a ~ p * x, adder_c.b ~ 0.0, D(x) ~ 0.0], t; systems = [adder_c])
    prob_c = ODEProblem(sys_c, [sys_c.adder_c.c => 0.0, sys_c.adder_c.value => 0.0], (0.0, 0.04))
    integ_c = init(prob_c, CVODE_BDF(); saveat = 0.001)
    wc = MTK.getp(sys_c, sys_c.adder_c.wrapper)(integ_c)
    for k in 1:8
        k > 1 && SciMLBase.reinit!(integ_c; erase_sol = true)
        sol_c = solve!(integ_c)
        @test SciMLBase.successful_retcode(sol_c)
    end
    @test length(wc.archive.histories) == 1
    @test length(wc.archive.owners) == 1

    # Distinct live solutions and GC cleanup (varying time vectors, reinit!, abandoned step!)
    function _run_discarded(p_ref, wrapper)
        discarded = Tuple{WeakRef, Int}[]
        for k in 1:4
            s = solve(p_ref, Tsit5(); dt = 0.01 / k, adaptive = false)
            push!(discarded, (WeakRef(s.t), wrapper.archive.next_run_id))
        end
        it_re = init(p_ref, Tsit5(); dt = 0.01, adaptive = false)
        solve!(it_re)
        push!(discarded, (WeakRef(SciMLBase.get_sol(it_re).t), wrapper.archive.next_run_id))
        SciMLBase.reinit!(it_re; erase_sol = true)
        solve!(it_re)
        push!(discarded, (WeakRef(SciMLBase.get_sol(it_re).t), wrapper.archive.next_run_id))
        it_abandoned = init(p_ref, Tsit5(); dt = 0.01, adaptive = false)
        SciMLBase.step!(it_abandoned)
        push!(discarded, (WeakRef(SciMLBase.get_sol(it_abandoned).t), wrapper.archive.next_run_id))
        return discarded
    end

    GC.gc(true); GC.gc(true)
    live = solve(prob, Tsit5(); dt = 0.01, adaptive = false)
    live_id = w.archive.next_run_id
    GC.@preserve live begin
        discarded = _run_discarded(prob, w)
        GC.gc(true); GC.gc(true)
        sol_after_gc = solve(prob, Tsit5(); dt = 0.005, adaptive = false)
        @test SciMLBase.successful_retcode(sol_after_gc)
        @test all(entry -> entry[1].value === nothing, discarded)
        @test all(entry -> !haskey(w.archive.histories, entry[2]), discarded)
        @test haskey(w.archive.histories, live_id)
        @test length(w.archive.owners) == 2
        @test length(w.archive.histories) == 2
        @test live(0.025; idxs = sys.adder.out) == 1.0
    end

    # Smooth finished segment followed by parameter mutation and erase_sol=false restart
    it_fin = init(prob, Tsit5(); dt = 0.01, adaptive = false)
    solve!(it_fin)
    MTKBase.setp(sys, p)(it_fin, 9.0)
    SciMLBase.reinit!(it_fin, copy(it_fin.u); t0 = 0.04, tf = 0.08, erase_sol = false)
    @test first(SciMLBase.savevalues!(it_fin, true))
    again_fin = solve!(it_fin)
    @test SciMLBase.successful_retcode(again_fin)
    @test again_fin(0.01; idxs = sys.adder.out) == 1.0
    @test_throws r"FMI.*snapshot.*0\.015" again_fin(0.015; idxs = sys.adder.out)
    @test again_fin(0.05; idxs = sys.adder.out) == 9.0

    # Unfinished stepped smooth segment followed by parameter mutation and erase_sol=false restart
    it_step = init(prob, Tsit5(); dt = 0.01, adaptive = false)
    SciMLBase.step!(it_step)
    SciMLBase.step!(it_step)
    MTKBase.setp(sys, p)(it_step, 9.0)
    SciMLBase.reinit!(it_step, copy(it_step.u); t0 = 0.02, tf = 0.06, erase_sol = false)
    @test first(SciMLBase.savevalues!(it_step, true))
    again_step = solve!(it_step)
    @test SciMLBase.successful_retcode(again_step)
    @test again_step(0.0; idxs = sys.adder.out) == 1.0
    @test again_step(0.01; idxs = sys.adder.out) == 1.0
    @test again_step(0.02; idxs = sys.adder.out, continuity = :left) == 1.0
    @test again_step(0.02; idxs = sys.adder.out, continuity = :right) == 9.0
    @test_throws r"FMI.*snapshot.*0\.015" again_step(0.015; idxs = sys.adder.out)
    @test again_step(0.03; idxs = sys.adder.out) == 9.0
    @test again_step(0.05; idxs = sys.adder.out) == 9.0

    # Stepped restart without an explicit boundary save still retains prior discrete points
    MTKBase.setp(sys, p)(prob, 1.0)
    it_step_ns = init(prob, Tsit5(); dt = 0.01, adaptive = false)
    SciMLBase.step!(it_step_ns)
    SciMLBase.step!(it_step_ns)
    MTKBase.setp(sys, p)(it_step_ns, 9.0)
    SciMLBase.reinit!(it_step_ns, copy(it_step_ns.u); t0 = 0.02, tf = 0.06, erase_sol = false)
    again_step_ns = solve!(it_step_ns)
    @test SciMLBase.successful_retcode(again_step_ns)
    @test again_step_ns[sys.adder.out] == [1.0, 1.0, 1.0, 9.0, 9.0, 9.0, 9.0]
    @test_throws r"FMI.*snapshot.*0\.015" again_step_ns(0.015; idxs = sys.adder.out)
    @test again_step_ns(0.05; idxs = sys.adder.out) == 9.0

    # Manual save after step! before erase_sol=false restart preserves per-slot inputs/states
    @testset "Retained manual save preserves post-step host state ($label)" for (label, alg, extra_kwargs) in (
            ("default", Tsit5(), (; dt = 0.01, adaptive = false)),
            ("save_discretes=false", Tsit5(), (; dt = 0.01, adaptive = false, save_discretes = false)),
            ("save_everystep=false", Tsit5(), (; dt = 0.01, adaptive = false, save_everystep = false)),
            ("CVODE_BDF", CVODE_BDF(), (;)),
        )
        fmu_m = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
        @named adder_m = MTK.FMIComponent(Val(2); fmu = fmu_m, type = :ME)
        @variables xm(t) = 1.0 [irreducible = true]
        @mtkcompile sys_m = System([adder_m.a ~ xm, adder_m.b ~ 0.0, D(xm) ~ 0.0], t; systems = [adder_m])
        prob_m = ODEProblem(sys_m, [sys_m.adder_m.c => 0.0, sys_m.adder_m.value => 0.0], (0.0, 0.04))
        it_m = init(prob_m, alg; extra_kwargs...)
        SciMLBase.step!(it_m)
        SciMLBase.step!(it_m)
        MTKBase.setu(sys_m, sys_m.xm)(it_m, 9.0)
        SciMLBase.derivative_discontinuity!(it_m, true)
        @test first(SciMLBase.savevalues!(it_m, true))
        step_t = it_m.t
        SciMLBase.reinit!(it_m, copy(it_m.u); t0 = step_t, tf = 0.06, erase_sol = false)
        sol_m = solve!(it_m)
        @test SciMLBase.successful_retcode(sol_m)
        @test sol_m[sys_m.adder_m.out] ≈ sol_m[sys_m.xm] atol = 1.0e-10
        if alg isa Tsit5
            @test sol_m(0.02; idxs = sys_m.adder_m.out, continuity = :right) == 9.0
            if get(extra_kwargs, :save_everystep, true)
                @test sol_m(0.02; idxs = sys_m.adder_m.out, continuity = :left) == 1.0
            end
        end
    end

    # Active inputs across manual save + retained restart
    fmu_act = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named adder_act = MTK.FMIComponent(Val(2); fmu = fmu_act, type = :ME)
    @variables xa(t) = 1.0 [irreducible = true]
    @mtkcompile sys_act = System([adder_act.a ~ xa, adder_act.b ~ t, D(xa) ~ 0.0], t; systems = [adder_act])
    prob_act = ODEProblem(sys_act, [sys_act.adder_act.c => 0.0, sys_act.adder_act.value => 0.0], (0.0, 0.04))
    it_act = init(prob_act, Tsit5(); dt = 0.01, adaptive = false)
    SciMLBase.step!(it_act)
    SciMLBase.step!(it_act)
    MTKBase.setu(sys_act, sys_act.xa)(it_act, 9.0)
    SciMLBase.derivative_discontinuity!(it_act, true)
    @test first(SciMLBase.savevalues!(it_act, true))
    SciMLBase.reinit!(it_act, copy(it_act.u); t0 = 0.02, tf = 0.04, erase_sol = false)
    sol_act = solve!(it_act)
    @test SciMLBase.successful_retcode(sol_act)
    @test sol_act[sys_act.adder_act.out] ≈ sol_act[sys_act.xa] .+ sol_act.t atol = 1.0e-10
    @test sol_act(0.02; idxs = sys_act.adder_act.out, continuity = :left) ≈ 1.02
    @test sol_act(0.02; idxs = sys_act.adder_act.out, continuity = :right) ≈ 9.02

    # Interior saveat grid preserves pending ordinary parameters across parameter change + restart
    fmu_g = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named adder_g = MTK.FMIComponent(Val(2); fmu = fmu_g, type = :ME)
    @variables xg(t) = 1.0
    @parameters pg = 1.0
    @mtkcompile sys_g = System([adder_g.a ~ pg * xg, adder_g.b ~ 0.0, D(xg) ~ 1.0], t; systems = [adder_g])
    prob_g = ODEProblem(sys_g, [sys_g.adder_g.c => 0.0, sys_g.adder_g.value => 0.0], (0.0, 0.04))
    it_g = init(prob_g, Tsit5(); dt = 0.01, adaptive = false, saveat = 0.0025)
    SciMLBase.step!(it_g)
    SciMLBase.step!(it_g)
    MTKBase.setp(sys_g, pg)(it_g, 9.0)
    SciMLBase.reinit!(it_g, copy(it_g.u); t0 = 0.02, tf = 0.04, erase_sol = false)
    sol_g = solve!(it_g)
    @test SciMLBase.successful_retcode(sol_g)
    for (idx, ti) in enumerate(sol_g.t)
        expected = (ti < 0.02 || (ti == 0.02 && idx == 9)) ? (1.0 + ti) : 9.0 * (1.0 + ti)
        @test sol_g[sys_g.adder_g.out][idx] ≈ expected atol = 1.0e-10
    end

    # Parameter mutation between step! calls flushes prior pending segment cleanly
    it_mid = init(prob_g, Tsit5(); dt = 0.01, adaptive = false, saveat = 0.0025)
    SciMLBase.step!(it_mid)
    MTKBase.setp(sys_g, pg)(it_mid, 5.0)
    SciMLBase.step!(it_mid)
    MTKBase.setp(sys_g, pg)(it_mid, 9.0)
    SciMLBase.reinit!(it_mid, copy(it_mid.u); t0 = 0.02, tf = 0.04, erase_sol = false)
    sol_mid = solve!(it_mid)
    @test SciMLBase.successful_retcode(sol_mid)
    @test sol_mid(0.005; idxs = sys_g.adder_g.out) ≈ 1.005 atol = 1.0e-10
    @test sol_mid(0.015; idxs = sys_g.adder_g.out) ≈ 5.0 * 1.015 atol = 1.0e-10

    # Docstring attachment sanity
    FMIExt = Base.get_extension(ModelingToolkit, :MTKFMIExt)
    @test occursin(r"retained\s+restart", string(Docs.doc(FMIExt.seal_retained_history!)))
    @test occursin(r"Model\s+Exchange", string(Docs.doc(FMIExt.fmiMEInitialize!)))
end

@testset "Model Exchange prepared callback shares one typed dependency reader" begin
    fmu = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named adder = MTK.FMIComponent(Val(2); fmu, type = :ME)
    @parameters p = 1.0
    @mtkcompile sys = System([adder.a ~ p * (t - 0.02), adder.b ~ 0.0], t; systems = [adder])
    FMIExt = Base.get_extension(ModelingToolkit, :MTKFMIExt)
    cb = DiscreteCallback(
        (u, ti, integ) -> ti == 0.02, integ -> nothing;
        initialize = (c, u, ti, integ) -> nothing
    )
    prob = ODEProblem(sys, [sys.adder.c => 0.0, sys.adder.value => 0.0], (0.0, 0.04); callback = cb)
    integ = init(prob, Tsit5(); dt = 0.01, adaptive = false, tstops = [0.02])
    cbs = integ.opts.callback.discrete_callbacks
    hook = only(filter(c -> c.affect! isa FMIExt.MENativeAffect, cbs))
    @test hook.initialize isa FMIExt.MEInitHook
    @test hook.affect!.observed_at === hook.initialize.observed_at
    @test hook.affect!.observed_at.deps_reader === hook.initialize.observed_at.deps_reader
    @test isconcretetype(typeof(hook.affect!))
    @test isconcretetype(typeof(hook.initialize))
    @test isconcretetype(typeof(hook.affect!.observed_at.deps_reader))
    uw_p_default = SciMLBase.unwrap_parameters(integ.p)
    read_obs_deps(o, u, p, ti) = MTKBase.observation_dependencies(o, u, p, ti)
    deps_default = @inferred(read_obs_deps(hook.affect!.observed_at, integ.u, uw_p_default, integ.t))
    @test all(v -> v isa Float64, deps_default)
    @test 0.0 in deps_default && 1.0 in deps_default
    ps_default = MTKBase.SymbolicIndexingInterface.ProblemState(;
        u = integ.u, p = uw_p_default, t = integ.t
    )
    alloc_reader(r, st) = (r(st); @allocated r(st))
    @test alloc_reader(hook.affect!.observed_at.deps_reader, ps_default) == 0
    prob_spec = ODEProblem{true, SciMLBase.FullSpecialize}(
        sys, [sys.adder.c => 0.0, sys.adder.value => 0.0], (0.0, 0.04); callback = cb
    )
    integ_spec = init(prob_spec, Tsit5(); dt = 0.01, adaptive = false, tstops = [0.02])
    hook_spec = only(filter(c -> c.affect! isa FMIExt.MENativeAffect, integ_spec.opts.callback.discrete_callbacks))
    uw_p_spec = SciMLBase.unwrap_parameters(integ_spec.p)
    deps_vals = @inferred(read_obs_deps(hook_spec.affect!.observed_at, integ_spec.u, uw_p_spec, integ_spec.t))
    @test length(hook_spec.affect!.observed_at.deps_reader.getters) == length(deps_vals)
    @test all(v -> v isa Float64, deps_vals)
    @test 0.0 in deps_vals && 1.0 in deps_vals
    sol = solve!(integ)
    @test SciMLBase.successful_retcode(sol)
    @test sol(0.025; idxs = sys.adder.out) ≈ 0.005
end

@testset "Model Exchange preserves dense continuous outputs across state-reset callbacks" begin
    fmu = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named adder = MTK.FMIComponent(Val(2); fmu, type = :ME)
    @variables x(t) = 1.0 [irreducible = true]
    @parameters p = 1.0
    @mtkcompile sys = System([adder.a ~ p * x, adder.b ~ 0.0, D(x) ~ 1.0], t; systems = [adder])
    set_x! = MTKBase.setu(sys, sys.x)
    cb = PresetTimeCallback([0.015], integ -> set_x!(integ, 4.0))
    prob = ODEProblem(sys, [sys.adder.c => 0.0, sys.adder.value => 0.0], (0.0, 0.04); callback = cb)
    sol = solve(prob, Tsit5())
    @test SciMLBase.successful_retcode(sol)
    @test sol(0.0125; idxs = sys.adder.out) ≈ 1.0125
    @test sol(0.0325; idxs = sys.adder.out) ≈ 4.0175
    @test sol(0.015; idxs = sys.adder.out, continuity = :left) ≈ 1.015
    @test sol(0.015; idxs = sys.adder.out, continuity = :right) ≈ 4.0
    @test sol[sys.adder.out] ≈ sol[sys.x]

    # Repeated solves keep consistent dense output and saved indices
    sol2 = solve(prob, Tsit5())
    @test sol2(0.0125; idxs = sys.adder.out) ≈ 1.0125
    @test sol2(0.0325; idxs = sys.adder.out) ≈ 4.0175

    # Unrecoverable parameter callback still switches to saved-sample replay and throws off-grid
    set_p! = MTKBase.setp(sys, sys.p)
    cb_p = PresetTimeCallback([0.015], integ -> set_p!(integ, 4.0))
    prob_p = ODEProblem(sys, [sys.adder.c => 0.0, sys.adder.value => 0.0], (0.0, 0.04); callback = cb_p)
    sol_p = solve(prob_p, Tsit5(); saveat = [0.015, 0.04])
    @test SciMLBase.successful_retcode(sol_p)
    @test_throws r"FMI.*snapshot.*0\.0125" sol_p(0.0125; idxs = sys.adder.out)
    @test sol_p(0.015; idxs = sys.adder.out, continuity = :left) ≈ 1.015
    @test sol_p(0.015; idxs = sys.adder.out, continuity = :right) ≈ 4.06
end

@testset "Event-free Model Exchange avoids extra continuous roots and sample flushing" begin
    fmu = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    original_get_real = fmu.cGetReal
    get_real_calls = Ref(0)
    function counted_get_real(instance, vrs, nvr, values)
        get_real_calls[] += 1
        return ccall(
            original_get_real, Cuint, (Ptr{Cvoid}, Ptr{Cuint}, Csize_t, Ptr{Cdouble}),
            instance, vrs, nvr, values
        )
    end
    hook = @cfunction($counted_get_real, Cuint, (Ptr{Cvoid}, Ptr{Cuint}, Csize_t, Ptr{Cdouble}))
    fmu.cGetReal = Base.unsafe_convert(Ptr{Cvoid}, hook)
    GC.@preserve hook begin
        @named adder = MTK.FMIComponent(Val(2); fmu, type = :ME)
        @mtkcompile sys = System([adder.a ~ t, adder.b ~ 0.0], t; systems = [adder])
        prob = ODEProblem(sys, [sys.adder.c => 0.0, sys.adder.value => 0.0], (0.0, 0.04))
        integ = init(prob, Tsit5(); dt = 1.0e-4, adaptive = false, saveat = 1.0e-4)
        @test isempty(integ.opts.callback.continuous_callbacks)
        w = MTK.getp(sys, sys.adder.wrapper)(prob)
        h = only(values(w.archive.histories))
        @test h.samples !== nothing && length(h.samples) <= 1
        get_real_calls[] = 0
        for _ in 1:399
            SciMLBase.step!(integ)
        end
        # Only 6 RK stages per step during smooth stepping: zero continuous-callback polls and zero per-step flushes.
        @test length(h.samples) <= 1
        @test get_real_calls[] == 6 * 399
        sol = solve!(integ)
        @test SciMLBase.successful_retcode(sol)
        @test sol[sys.adder.c][end] ≈ 0.0008 atol = 1.0e-10
        @test isempty(fmu.components)

        # Dense saveat on a smooth solve keeps fmi2GetReal proportional to solver steps, not saved points.
        prob_dense = ODEProblem(sys, [sys.adder.c => 0.0, sys.adder.value => 0.0], (0.0, 1.0))
        integ_dense = init(prob_dense, Tsit5(); dt = 0.01, adaptive = false, saveat = 0.0:1.0e-4:1.0)
        w_dense = MTK.getp(sys, sys.adder.wrapper)(integ_dense)
        h_dense = w_dense.archive.histories[w_dense.archive.active_run_id]
        get_real_calls[] = 0
        sol_dense = solve!(integ_dense)
        @test SciMLBase.successful_retcode(sol_dense)
        @test length(sol_dense.t) == 10001
        @test get_real_calls[] == 6 * 100
        @test length(h_dense.samples) <= 1
        @test isempty(fmu.components)
        @test sol_dense[sys.adder.c][end] ≈ 0.5 atol = 1.0e-10
        @test sol_dense[sys.adder.out, 5001] ≈ 0.5 atol = 1.0e-10
        @test isempty(fmu.components)
        @test sol_dense(0.5; idxs = sys.adder.out) ≈ 0.5 atol = 1.0e-10
        @test isempty(fmu.components)
        @test sol_dense[sys.adder.out][5001] ≈ 0.5 atol = 1.0e-10
        @test isempty(fmu.components)

        # Read-only callbacks at midpoint and endpoint keep fmi2GetReal proportional to solver steps.
        for cb_t in (0.5, 1.0)
            hits = Ref(0)
            cb_ro = PresetTimeCallback(
                [cb_t],
                integ -> begin
                    hits[] += 1
                    SciMLBase.derivative_discontinuity!(integ, false)
                    return nothing
                end;
                save_positions = (false, false)
            )
            integ_cb = init(
                prob_dense, Tsit5(); dt = 0.01, adaptive = false,
                saveat = 0.0:1.0e-4:1.0, callback = cb_ro
            )
            w_cb = MTK.getp(sys, sys.adder.wrapper)(integ_cb)
            h_cb = w_cb.archive.histories[w_cb.archive.active_run_id]
            get_real_calls[] = 0
            sol_cb = solve!(integ_cb)
            @test SciMLBase.successful_retcode(sol_cb)
            @test hits[] == 1
            @test length(sol_cb.t) == 10001
            @test get_real_calls[] == 6 * 100
            @test length(h_cb.samples) <= 1
            @test isempty(fmu.components)
            @test sol_cb[sys.adder.c][end] ≈ 0.5 atol = 1.0e-10
            @test sol_cb[sys.adder.out, 5001] ≈ 0.5 atol = 1.0e-10
            @test isempty(fmu.components)
        end
    end
end

@testset "Model Exchange CVODE_BDF preserves initial snapshot after callback (FMI $version)" for version in (2, 3)
    fmu = version == 2 ?
        loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME) :
        loadFMU("Feedthrough", "ModelicaReferenceFMUs", "0.0.39", "3.0"; type = :ME)
    @named comp = MTK.FMIComponent(Val(version); fmu, type = :ME)
    @variables x(t) = 4.0 [irreducible = true]
    eqs = if version == 2
        [comp.a ~ x, comp.b ~ 0.0, D(x) ~ 0.0]
    else
        inputs = [MTK.getname(v) for v in unknowns(comp) if MTK.isinput(v)]
        [
            [getproperty(comp, n) ~ (n === :Float64_continuous_input ? x : n === :Enumeration_input ? 1.0 : 0.0) for n in inputs];
            D(x) ~ 0.0
        ]
    end
    @mtkcompile sys = System(eqs, t; systems = [comp])
    set_x! = MTKBase.setu(sys, sys.x)
    cb = DiscreteCallback(
        (u, ti, integ) -> ti == 0.02, integ -> set_x!(integ, 8.0); save_positions = (true, true)
    )
    u0 = version == 2 ? [sys.comp.c => 0.0, sys.comp.value => 0.0] : Pair[]
    prob = ODEProblem(sys, u0, (0.0, 0.04); callback = cb)
    out = version == 2 ? sys.comp.out : sys.comp.Float64_continuous_output
    for (alg, kwargs) in ((Tsit5(), (; dt = 0.01, adaptive = false)), (CVODE_BDF(), (;)))
        sol = solve(prob, alg; tstops = [0.02], kwargs...)
        @test SciMLBase.successful_retcode(sol)
        @test sol(0.0; idxs = out) == 4.0
        @test sol[out][1] == 4.0
        @test sol(0.02; idxs = out, continuity = :left) == 4.0
        @test sol(0.02; idxs = out, continuity = :right) == 8.0
    end
end

@testset "Model Exchange preserves original callback for SavingCallback and identity hooks ($source)" for source in
    (:problem, :solve)
    fmu = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named adder = MTK.FMIComponent(Val(2); fmu, type = :ME)
    @parameters p = 1.0
    @variables x(t) = 1.0 [irreducible = true]
    @mtkcompile sys = System([adder.a ~ p * x, adder.b ~ 0.0, D(x) ~ 0.0], t; systems = [adder])

    saved = SavedValues(Float64, Float64)
    saving_cb = SavingCallback((u, ti, integ) -> ti, saved; saveat = [0.01, 0.03])

    hook_events = Symbol[]
    set_x! = MTKBase.setu(sys, sys.x)
    raw_affect!(integ) = set_x!(integ, 3.0)
    local id_cb
    id_cb = DiscreteCallback(
        (u, ti, integ) -> ti == 0.02, raw_affect!;
        initialize = (c, u, ti, integ) -> begin
            @test c === id_cb
            @test c.affect! === raw_affect!
            push!(hook_events, :init)
            set_x!(integ, 2.0)
        end,
        finalize = (c, u, ti, integ) -> begin
            @test c === id_cb
            @test c.affect! === raw_affect!
            push!(hook_events, :finalize)
        end,
        save_positions = (true, true)
    )
    cbs = CallbackSet(saving_cb, id_cb)
    prob = ODEProblem(
        sys, [sys.adder.c => 0.0, sys.adder.value => 0.0], (0.0, 0.04);
        callback = source === :problem ? cbs : nothing
    )
    sol = source === :solve ?
        solve(prob, Tsit5(); dt = 0.01, adaptive = false, tstops = [0.02], callback = cbs) :
        solve(prob, Tsit5(); dt = 0.01, adaptive = false, tstops = [0.02])
    @test SciMLBase.successful_retcode(sol)
    @test saved.t == [0.01, 0.03]
    @test saved.saveval == [0.01, 0.03]
    @test hook_events == [:init, :finalize]
    @test sol(0.0; idxs = sys.adder.out, continuity = :left) == 1.0
    @test sol(0.0; idxs = sys.adder.out, continuity = :right) == 2.0
    @test sol(0.02; idxs = sys.adder.out, continuity = :left) == 2.0
    @test sol(0.02; idxs = sys.adder.out, continuity = :right) == 3.0
end

@testset "Model Exchange multiple FMUs and solves isolate pending inputs and parameter buffers" begin
    fmu1 = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    fmu2 = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named adder1 = MTK.FMIComponent(Val(2); fmu = fmu1, type = :ME)
    @named adder2 = MTK.FMIComponent(Val(2); fmu = fmu2, type = :ME)
    @parameters p1 = 1.0 p2 = 3.0
    @variables z(t) = 0.0
    @mtkcompile multi = System(
        [adder1.a ~ p1, adder1.b ~ 2 * t, adder2.a ~ p2, adder2.b ~ 0.0, D(z) ~ 1.0],
        t; systems = [adder1, adder2]
    )
    integ_m = init(
        ODEProblem(
            multi, [multi.adder1.c => 0.0, multi.adder1.value => 0.0, multi.adder2.c => 0.0, multi.adder2.value => 0.0],
            (0.0, 0.04)
        ),
        Tsit5(); dt = 0.01, adaptive = false
    )
    step!(integ_m, 0.015, true)
    MTKBase.setp(multi, p1)(integ_m, 5.0)
    MTKBase.setp(multi, p2)(integ_m, 7.0)
    SciMLBase.reinit!(integ_m, integ_m.u; t0 = integ_m.t, erase_sol = false)
    sol_m = solve!(integ_m)
    @test SciMLBase.successful_retcode(sol_m)
    # First segment had p1 = 1.0 and p2 = 3.0; restarted segment has p1 = 5.0 and p2 = 7.0.
    i0 = findfirst(==(0.0), sol_m.t)
    i1 = findfirst(==(0.015), sol_m.t)
    i2 = findfirst(==(0.025), sol_m.t)
    @test sol_m[multi.adder1.out][i0] ≈ 1.0
    @test sol_m[multi.adder2.out][i0] ≈ 3.0
    @test sol_m[multi.adder1.out][i1] ≈ 1.0 + 2 * 0.015
    @test sol_m[multi.adder2.out][i1] ≈ 3.0
    @test sol_m[multi.adder1.out][i2] ≈ 5.0 + 2 * 0.025
    @test sol_m[multi.adder2.out][i2] ≈ 7.0
    @test sol_m[multi.adder1.out][end] ≈ 5.0 + 2 * 0.04
    @test sol_m[multi.adder2.out][end] ≈ 7.0

    # Two smooth solutions sharing a problem and an active live integrator never cross-overwrite
    fmu_s = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named adder_s = MTK.FMIComponent(Val(2); fmu = fmu_s, type = :ME)
    @parameters p = 1.0
    @mtkcompile sys_s = System([adder_s.a ~ p * t, adder_s.b ~ 1.0], t; systems = [adder_s])
    prob_s = ODEProblem(sys_s, [sys_s.adder_s.c => 0.0, sys_s.adder_s.value => 0.0], (0.0, 0.04))
    sol1 = solve(prob_s, Tsit5(); dt = 0.01, adaptive = false)
    sol2 = solve(remake(prob_s; p = [p => 9.0]), Tsit5(); dt = 0.01, adaptive = false)
    integ_live = init(remake(prob_s; p = [p => 5.0]), Tsit5(); dt = 0.01, adaptive = false)
    step!(integ_live, 0.015, true)
    # Reading old smooth solutions while integ_live is active must not mutate integ_live.p.
    @test sol1(0.025; idxs = sys_s.adder_s.out) ≈ 1.0 + 0.025
    @test sol1[sys_s.adder_s.out] ≈ [1.0 + ti for ti in sol1.t]
    @test sol2(0.025; idxs = sys_s.adder_s.out) ≈ 1.0 + 9.0 * 0.025
    @test MTK.getp(sys_s, p)(integ_live) == 5.0
    sol_live = solve!(integ_live)
    @test SciMLBase.successful_retcode(sol_live)
    @test sol_live(0.025; idxs = sys_s.adder_s.out) ≈ 1.0 + 5.0 * 0.025
    @test sol1(0.025; idxs = sys_s.adder_s.out) ≈ 1.0 + 0.025
    @test sol2(0.025; idxs = sys_s.adder_s.out) ≈ 1.0 + 9.0 * 0.025
end

@testset "Model Exchange mid-solve queries, bound/array params, and mixed VectorContinuousCallback" begin
    # mid-solve integ.sol[out] and off-grid queries must not rewind or corrupt the live solve
    fmu_mid = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named adder_mid = MTK.FMIComponent(Val(2); fmu = fmu_mid, type = :ME)
    @variables x_mid(t) = 1.0
    @mtkcompile sys_mid = System(
        [adder_mid.a ~ x_mid, adder_mid.b ~ 0.0, D(x_mid) ~ 1.0], t; systems = [adder_mid]
    )
    prob_mid = ODEProblem(sys_mid, [sys_mid.adder_mid.c => 0.0, sys_mid.adder_mid.value => 0.0], (0.0, 0.04))
    it_mid = init(prob_mid, Tsit5(); dt = 0.01, adaptive = false)
    step!(it_mid, 0.02, true)
    @test it_mid.sol[sys_mid.adder_mid.out][1] ≈ 1.0
    @test it_mid.sol(0.015; idxs = sys_mid.adder_mid.out) ≈ 1.015
    sol_mid = solve!(it_mid)
    @test SciMLBase.successful_retcode(sol_mid)
    @test sol_mid[sys_mid.adder_mid.out][end] ≈ 1.04
    @test isempty(fmu_mid.components)

    # bound parameter driving an FMU input is tracked across step! mutations
    fmu_bp = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named adder_bp = MTK.FMIComponent(Val(2); fmu = fmu_bp, type = :ME)
    @parameters p_base = 1.0 p_bound = 2.0 * p_base
    @mtkcompile sys_bp = System(
        [adder_bp.a ~ p_bound, adder_bp.b ~ 0.0], t; systems = [adder_bp]
    )
    prob_bp = ODEProblem(sys_bp, [sys_bp.adder_bp.c => 0.0, sys_bp.adder_bp.value => 0.0], (0.0, 0.04))
    it_bp = init(prob_bp, Tsit5(); dt = 0.01, adaptive = false)
    step!(it_bp, 0.02, true)
    MTKBase.setp(sys_bp, p_base)(it_bp, 3.0)
    sol_bp = solve!(it_bp)
    @test SciMLBase.successful_retcode(sol_bp)
    @test sol_bp[sys_bp.adder_bp.out][1:3] ≈ [2.0, 2.0, 2.0]
    @test sol_bp[sys_bp.adder_bp.out][4:5] ≈ [6.0, 6.0]
    @test isempty(fmu_bp.components)

    # in-place array parameter mutation between step! calls does not alias pending_params
    fmu_ap = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named adder_ap = MTK.FMIComponent(Val(2); fmu = fmu_ap, type = :ME)
    @parameters k_arr[1:2] = [1.0, 2.0]
    @mtkcompile sys_ap = System(
        [adder_ap.a ~ k_arr[1] + k_arr[2], adder_ap.b ~ 0.0], t; systems = [adder_ap]
    )
    prob_ap = ODEProblem(sys_ap, [sys_ap.adder_ap.c => 0.0, sys_ap.adder_ap.value => 0.0], (0.0, 0.04))
    it_ap = init(prob_ap, Tsit5(); dt = 0.01, adaptive = false)
    step!(it_ap, 0.02, true)
    get_k = MTK.getp(sys_ap, k_arr)
    get_k(it_ap)[1] = 5.0
    sol_ap = solve!(it_ap)
    @test SciMLBase.successful_retcode(sol_ap)
    @test sol_ap[sys_ap.adder_ap.out][1:3] ≈ [3.0, 3.0, 3.0]
    @test sol_ap[sys_ap.adder_ap.out][4:5] ≈ [7.0, 7.0]
    @test isempty(fmu_ap.components)

    # FMU continuous event paired with a non-state-output ME FMU (so adapters is non-empty)
    # and a user RightRootFind continuous event compiles to VectorContinuousCallback;
    # the FMU affect must NOT be wrapped in MENativeAffect while the user affect IS wrapped.
    fmu_vec = loadFMU("BouncingBall", "ModelicaReferenceFMUs", "0.0.39", "2.0"; type = :ME)
    fmu_vec_add = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named ball_vec = MTK.FMIComponent(Val(2); fmu = fmu_vec, type = :ME, fmu_initial_states = true)
    @named add_vec = MTK.FMIComponent(Val(2); fmu = fmu_vec_add, type = :ME)
    @parameters gain_vec = 1.0
    @variables u_vec(t) = 1.0
    @mtkcompile sys_vec = System(
        [D(u_vec) ~ -1.0, add_vec.a ~ gain_vec * ball_vec.h, add_vec.b ~ 0.0], t;
        systems = [ball_vec, add_vec],
        continuous_events = [
            MTKBase.SymbolicContinuousCallback(
                [u_vec ~ 0.6],
                MTKBase.ImperativeAffect(; modified = (; gain_vec), observed = (; gain_vec)) do m, o, ctx, integ
                    return (; gain_vec = 2.0)
                end;
                rootfind = SciMLBase.RightRootFind
            ),
        ]
    )
    prob_vec = ODEProblem(sys_vec, [sys_vec.add_vec.c => 0.0, sys_vec.add_vec.value => 0.0], (0.0, 1.5))
    ext = Base.get_extension(MTK, :MTKFMIExt)
    cbs_vec = prob_vec.kwargs[:callback]
    cbs_vec_set = cbs_vec isa MTKBase.PreparedCallbacks ? cbs_vec.callbacks : cbs_vec
    vec_cbs = filter(c -> c isa SciMLBase.VectorContinuousCallback, cbs_vec_set.continuous_callbacks)
    @test length(vec_cbs) == 1
    va = only(vec_cbs).affect!
    @test count(f -> f isa ext.MENativeAffect, va.affects) == 1
    @test count(f -> !(f isa ext.MENativeAffect), va.affects) == 1
    sol_vec = solve(prob_vec, Tsit5())
    @test SciMLBase.successful_retcode(sol_vec)
    @test MTK.getp(sys_vec, sys_vec.gain_vec)(sol_vec) == 2.0
    @test all(isfinite, sol_vec[sys_vec.ball_vec.h])
    @test minimum(sol_vec[sys_vec.ball_vec.h]) >= -1.0e-3
    @test isempty(fmu_vec.components)
    @test isempty(fmu_vec_add.components)

    # host ODE reading an ME continuous output works with events and AutoFiniteDiff Jacobians
    fmu_rhs = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named adder_rhs = MTK.FMIComponent(Val(2); fmu = fmu_rhs, type = :ME)
    @parameters p_rhs = 1.0
    @variables y_rhs(t) = 0.0
    @mtkcompile sys_rhs = System(
        [adder_rhs.a ~ p_rhs * t, adder_rhs.b ~ 1.0, D(y_rhs) ~ adder_rhs.out], t;
        systems = [adder_rhs],
        discrete_events = [
            [0.2] => MTKBase.ImperativeAffect((m, o, ctx, integ) -> (; p_rhs = 3.0); modified = (; p_rhs)),
        ]
    )
    prob_rhs = ODEProblem(sys_rhs, [sys_rhs.adder_rhs.c => 0.0, sys_rhs.adder_rhs.value => 0.0], (0.0, 0.4))
    sol_rhs = solve(prob_rhs, Tsit5(); dt = 0.05, adaptive = false)
    @test SciMLBase.successful_retcode(sol_rhs)
    @test sol_rhs[y_rhs][end] ≈ 0.22 + 0.38 atol = 1.0e-3
    sol_rhs_fd = solve(prob_rhs, Rodas5P(autodiff = AutoFiniteDiff()); abstol = 1.0e-8, reltol = 1.0e-8)
    @test SciMLBase.successful_retcode(sol_rhs_fd)
    @test sol_rhs_fd[y_rhs][end] ≈ 0.22 + 0.38 atol = 1.0e-3
    sol_rhs_cfd = solve(
        prob_rhs, Rodas5P(autodiff = AutoFiniteDiff(; fdtype = Val(:central)));
        abstol = 1.0e-8, reltol = 1.0e-8
    )
    @test SciMLBase.successful_retcode(sol_rhs_cfd)
    @test sol_rhs_cfd[y_rhs][end] ≈ 0.22 + 0.38 atol = 1.0e-3
    @test isempty(fmu_rhs.components)
    J_rhs = FiniteDiff.finite_difference_jacobian(u -> prob_rhs.f(u, prob_rhs.p, 0.0), prob_rhs.u0)
    @test all(isfinite, J_rhs)
    w_rhs = MTK.getp(sys_rhs, sys_rhs.adder_rhs.wrapper)(prob_rhs)
    ext_rhs = Base.get_extension(MTK, :MTKFMIExt)
    ext_rhs.reset_instance!(w_rhs)

    # ordinary parameter mutation right before finalize on an already-eventful solve
    fmu_fin = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named adder_fin = MTK.FMIComponent(Val(2); fmu = fmu_fin, type = :ME)
    @parameters p_fin = 1.0
    @mtkcompile sys_fin = System(
        [adder_fin.a ~ p_fin, adder_fin.b ~ 0.0], t;
        systems = [adder_fin],
        discrete_events = [
            [0.01] => MTKBase.ImperativeAffect((m, o, ctx, integ) -> (; p_fin = 2.0); modified = (; p_fin)),
        ]
    )
    prob_fin = ODEProblem(sys_fin, [sys_fin.adder_fin.c => 0.0, sys_fin.adder_fin.value => 0.0], (0.0, 0.04))
    it_fin = init(prob_fin, Tsit5(); dt = 0.01, adaptive = false)
    step!(it_fin, 0.04, true)
    MTKBase.setp(sys_fin, p_fin)(it_fin, 9.0)
    sol_fin = solve!(it_fin)
    @test SciMLBase.successful_retcode(sol_fin)
    @test sol_fin[sys_fin.adder_fin.out][1] ≈ 1.0
    @test sol_fin[sys_fin.adder_fin.out][3:end] ≈ fill(2.0, length(sol_fin.t) - 2)
    @test isempty(fmu_fin.components)

    # coupled ME FMUs in BOTH subsystem orders (Stair discrete output driving SimpleAdder)
    for reversed in (false, true)
        fmu_st = loadFMU("Stair", "ModelicaReferenceFMUs", "0.0.39", "2.0"; type = :ME)
        fmu_cp = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
        @named st_cp = MTK.FMIComponent(Val(2); fmu = fmu_st, type = :ME)
        @named add_cp = MTK.FMIComponent(Val(2); fmu = fmu_cp, type = :ME)
        sub_sys = reversed ? [add_cp, st_cp] : [st_cp, add_cp]
        @mtkcompile sys_cp = System(
            [add_cp.a ~ st_cp.counter, add_cp.b ~ 0.0], t; systems = sub_sys
        )
        prob_cp = ODEProblem(sys_cp, [sys_cp.add_cp.c => 0.0, sys_cp.add_cp.value => 0.0], (0.0, 2.5))
        sol_cp = solve(prob_cp, Tsit5(); saveat = [0.5, 1.5, 2.5])
        @test SciMLBase.successful_retcode(sol_cp)
        @test [sol_cp[sys_cp.add_cp.out][findfirst(==(ti), sol_cp.t)] for ti in (0.5, 1.5, 2.5)] ≈ [1.0, 2.0, 3.0]
        if reversed
            sol_ev = solve(prob_cp, Tsit5())
            @test SciMLBase.successful_retcode(sol_ev)
            @test sol_ev(1.0; idxs = sys_cp.add_cp.out, continuity = :left) ≈ 1.0
            @test sol_ev(1.0; idxs = sys_cp.add_cp.out, continuity = :right) ≈ 2.0
        end
        @test isempty(fmu_st.components)
        @test isempty(fmu_cp.components)
    end

    # dependent parameter bound to a timeseries parameter + ordinary parameter
    fmu_dp = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named add_dp = MTK.FMIComponent(Val(2); fmu = fmu_dp, type = :ME)
    @discretes q_dp(t) = 1.0
    @parameters p_ord_dp = 1.0 p_dep_dp = 2.0 * q_dp + p_ord_dp
    @mtkcompile sys_dp = System(
        [add_dp.a ~ p_dep_dp, add_dp.b ~ 0.0], t;
        systems = [add_dp],
        discrete_events = [
            [0.02] => MTKBase.ImperativeAffect((m, o, ctx, integ) -> (; q_dp = 3.0); modified = (; q_dp)),
        ]
    )
    prob_dp = ODEProblem(sys_dp, [sys_dp.add_dp.c => 0.0, sys_dp.add_dp.value => 0.0], (0.0, 0.04))
    it_dp = init(prob_dp, Tsit5(); dt = 0.01, adaptive = false)
    step!(it_dp, 0.02, true)
    MTKBase.setp(sys_dp, p_ord_dp)(it_dp, 5.0)
    sol_dp = solve!(it_dp)
    @test SciMLBase.successful_retcode(sol_dp)
    @test sol_dp[sys_dp.add_dp.out][1:2] ≈ [3.0, 3.0]
    @test sol_dp(0.02; idxs = sys_dp.add_dp.out, continuity = :right) ≈ 7.0
    @test sol_dp[sys_dp.add_dp.out][end] ≈ 11.0
    @test isempty(fmu_dp.components)

    # coupled [add_cp, st_cp] stepped past t=1.0 then retained reinit!(; t0 = 0.0)
    fmu_st_r = loadFMU("Stair", "ModelicaReferenceFMUs", "0.0.39", "2.0"; type = :ME)
    fmu_cp_r = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named st_r = MTK.FMIComponent(Val(2); fmu = fmu_st_r, type = :ME)
    @named add_r = MTK.FMIComponent(Val(2); fmu = fmu_cp_r, type = :ME)
    @mtkcompile sys_r = System([add_r.a ~ st_r.counter, add_r.b ~ 0.0], t; systems = [add_r, st_r])
    prob_r = ODEProblem(sys_r, [sys_r.add_r.c => 0.0, sys_r.add_r.value => 0.0], (0.0, 2.5))
    it_r = init(prob_r, Tsit5(); dt = 0.25, adaptive = false)
    step!(it_r, 1.5, true)
    n_pre = length(it_r.sol.t)
    SciMLBase.reinit!(it_r, copy(it_r.u); t0 = 0.0, tf = 2.5, erase_sol = false)
    sol_r = solve!(it_r)
    @test SciMLBase.successful_retcode(sol_r)
    post_idxs = (n_pre + 1):length(sol_r.t)
    early_post = filter(i -> 0.0 <= sol_r.t[i] < 1.0, post_idxs)
    @test !isempty(early_post)
    @test all(i -> isapprox(sol_r[sys_r.add_r.out][i], 1.0), early_post)
    @test sol_r[sys_r.add_r.out][end] ≈ 3.0
    @test isempty(fmu_st_r.components)
    @test isempty(fmu_cp_r.components)

    # large-t0 mid-solve past query (t0 = 1e8) must still replay and not rewind live FMU
    fmu_lt = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named add_lt = MTK.FMIComponent(Val(2); fmu = fmu_lt, type = :ME)
    @parameters p_lt = 1.0
    @mtkcompile sys_lt = System([add_lt.a ~ p_lt, add_lt.b ~ 0.0], t; systems = [add_lt])
    prob_lt = ODEProblem(sys_lt, [sys_lt.add_lt.c => 0.0, sys_lt.add_lt.value => 0.0], (1.0e8, 1.0e8 + 0.04))
    it_lt = init(prob_lt, Tsit5(); dt = 0.01, adaptive = false)
    step!(it_lt, 0.02, true)
    MTKBase.setp(sys_lt, p_lt)(it_lt, 9.0)
    @test it_lt.sol[sys_lt.add_lt.out][1] ≈ 1.0
    @test it_lt.sol[sys_lt.add_lt.out][end] ≈ 1.0
    @test_throws r"FMI.*snapshot" it_lt.sol(1.0e8 + 0.015; idxs = sys_lt.add_lt.out)
    sol_lt = solve!(it_lt)
    @test SciMLBase.successful_retcode(sol_lt)
    @test sol_lt[sys_lt.add_lt.out][1] ≈ 1.0
    @test sol_lt[sys_lt.add_lt.out][end] ≈ 9.0
    @test isempty(fmu_lt.components)

    # save_discretes = false with saved tracking states still marks eventful on param mutation
    fmu_sd = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named add_sd = MTK.FMIComponent(Val(2); fmu = fmu_sd, type = :ME)
    @discretes q_sd(t) = 0.0
    @parameters p_sd = 1.0
    @mtkcompile sys_sd = System(
        [add_sd.a ~ p_sd + q_sd, add_sd.b ~ 0.0], t; systems = [add_sd],
        discrete_events = [
            [0.05] => MTKBase.ImperativeAffect((m, o, ctx, integ) -> (; q_sd = 1.0); modified = (; q_sd)),
        ]
    )
    prob_sd = ODEProblem(sys_sd, [sys_sd.add_sd.c => 0.0, sys_sd.add_sd.value => 0.0], (0.0, 0.04))
    it_sd = init(prob_sd, Tsit5(); dt = 0.01, adaptive = false, save_discretes = false)
    step!(it_sd, 0.02, true)
    MTKBase.setp(sys_sd, p_sd)(it_sd, 9.0)
    sol_sd = solve!(it_sd)
    @test SciMLBase.successful_retcode(sol_sd)
    w_sd = MTK.getp(sys_sd, sys_sd.add_sd.wrapper)(prob_sd)
    h_sd = Base.get_extension(MTK, :MTKFMIExt).find_sol_history(w_sd, sol_sd.t)
    @test h_sd !== nothing && h_sd.eventful
    @test_throws ArgumentError sol_sd[sys_sd.add_sd.out][1]
    @test isempty(fmu_sd.components)

    # unrelated sibling ME FMU alongside Stair keeps dense output
    fmu_st_ind = loadFMU("Stair", "ModelicaReferenceFMUs", "0.0.39", "2.0"; type = :ME)
    fmu_add_ind = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named st_ind = MTK.FMIComponent(Val(2); fmu = fmu_st_ind, type = :ME)
    @named add_ind = MTK.FMIComponent(Val(2); fmu = fmu_add_ind, type = :ME)
    @variables x_ind(t) = 1.0
    @mtkcompile sys_ind = System(
        [add_ind.a ~ x_ind, add_ind.b ~ 0.0, D(x_ind) ~ 1.0], t; systems = [add_ind, st_ind]
    )
    prob_ind = ODEProblem(sys_ind, [sys_ind.add_ind.c => 0.0, sys_ind.add_ind.value => 0.0], (0.0, 2.2))
    sol_ind = solve(prob_ind, Tsit5(); dt = 0.2, adaptive = false)
    @test SciMLBase.successful_retcode(sol_ind)
    @test sol_ind(0.5; idxs = sys_ind.add_ind.out) ≈ 1.5
    @test sol_ind(1.5; idxs = sys_ind.add_ind.out) ≈ 2.5
    @test isempty(fmu_st_ind.components)

    # post-solve smooth queries on a CONTINUOUS output driven by a discrete input
    fmu_di = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    only(filter(v -> v.name == "a", fmu_di.modelDescription.modelVariables)).variability = FMI.fmi2VariabilityDiscrete
    @named add_di = MTK.FMIComponent(Val(2); fmu = fmu_di, type = :ME)
    @parameters d_in = 1.0
    @mtkcompile sys_di = System([add_di.a ~ d_in, add_di.b ~ 0.0], t; systems = [add_di])
    prob_di1 = ODEProblem(sys_di, [sys_di.add_di.c => 0.0, sys_di.add_di.value => 0.0, d_in => 1.0], (0.0, 0.04))
    prob_di2 = remake(prob_di1; p = [d_in => 5.0])
    sol_di1 = solve(prob_di1, Tsit5(); dt = 0.01, adaptive = false)
    sol_di2 = solve(prob_di2, Tsit5(); dt = 0.01, adaptive = false)
    @test sol_di1(0.025; idxs = sys_di.add_di.out) ≈ 1.0
    @test sol_di2(0.025; idxs = sys_di.add_di.out) ≈ 5.0
    @test sol_di1(0.025; idxs = sys_di.add_di.out) ≈ 1.0

    # reversed coupled [add, stair] with step! to t=1.0 then setp(p_ord) before solve!
    fmu_st_e = loadFMU("Stair", "ModelicaReferenceFMUs", "0.0.39", "2.0"; type = :ME)
    fmu_ad_e = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named st_e = MTK.FMIComponent(Val(2); fmu = fmu_st_e, type = :ME)
    @named add_e = MTK.FMIComponent(Val(2); fmu = fmu_ad_e, type = :ME)
    @parameters p_ord_e = 1.0
    @mtkcompile sys_e = System([add_e.a ~ st_e.counter + p_ord_e, add_e.b ~ 0.0], t; systems = [add_e, st_e])
    prob_e = ODEProblem(sys_e, [sys_e.add_e.c => 0.0, sys_e.add_e.value => 0.0], (0.0, 2.5))
    it_e = init(prob_e, Tsit5(); dt = 0.25, adaptive = false)
    step!(it_e, 1.0, true)
    MTKBase.setp(sys_e, p_ord_e)(it_e, 9.0)
    sol_e = solve!(it_e)
    @test SciMLBase.successful_retcode(sol_e)
    @test sol_e(1.0; idxs = sys_e.add_e.out, continuity = :left) ≈ 2.0
    @test sol_e(1.0; idxs = sys_e.add_e.out, continuity = :right) ≈ 3.0
    @test sol_e[sys_e.add_e.out][end] ≈ 12.0
    @test isempty(fmu_st_e.components)
    @test isempty(fmu_ad_e.components)

    # reversed coupled [add, stair] with DISCRETE FMU input on retained reinit!(; t0 = 0.0)
    fmu_st_di = loadFMU("Stair", "ModelicaReferenceFMUs", "0.0.39", "2.0"; type = :ME)
    fmu_ad_di = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    only(filter(v -> v.name == "a", fmu_ad_di.modelDescription.modelVariables)).variability = FMI.fmi2VariabilityDiscrete
    @named st_di = MTK.FMIComponent(Val(2); fmu = fmu_st_di, type = :ME)
    @named add_di_r = MTK.FMIComponent(Val(2); fmu = fmu_ad_di, type = :ME)
    @mtkcompile sys_di_r = System([add_di_r.a ~ st_di.counter, add_di_r.b ~ 0.0], t; systems = [add_di_r, st_di])
    prob_di_r = ODEProblem(sys_di_r, [sys_di_r.add_di_r.c => 0.0, sys_di_r.add_di_r.value => 0.0], (0.0, 2.5))
    it_di_r = init(prob_di_r, Tsit5(); dt = 0.25, adaptive = false)
    step!(it_di_r, 1.5, true)
    n_pre_di = length(it_di_r.sol.t)
    SciMLBase.reinit!(it_di_r, copy(it_di_r.u); t0 = 0.0, tf = 2.5, erase_sol = false)
    sol_di_r = solve!(it_di_r)
    @test SciMLBase.successful_retcode(sol_di_r)
    early_di = filter(i -> 0.0 <= sol_di_r.t[i] < 1.0, (n_pre_di + 1):length(sol_di_r.t))
    @test !isempty(early_di)
    @test all(i -> isapprox(sol_di_r[sys_di_r.add_di_r.out][i], 1.0), early_di)
    @test isempty(fmu_st_di.components)
    @test isempty(fmu_ad_di.components)

    # FMI 2 & FMI 3 Co-Simulation with time-varying discrete input must reuse one instance
    for ver in (2, 3)
        fmu_cs = loadFMU("Feedthrough", "ModelicaReferenceFMUs", "0.0.39", "$ver.0"; type = :CS)
        @named ft_cs = MTK.FMIComponent(Val(ver); fmu = fmu_cs, type = :CS, communication_step_size = 0.01)
        @discretes b_cs(t) = 0.0
        eqs_cs = [
            getproperty(ft_cs, name) ~ (name === :Boolean_input ? b_cs : name === :Enumeration_input ? 1.0 : 0.0)
                for name in (MTK.getname(v) for v in unknowns(ft_cs) if MTK.isinput(v))
        ]
        @mtkcompile sys_cs = System(
            eqs_cs, t; systems = [ft_cs],
            discrete_events = [
                [0.02] => MTKBase.ImperativeAffect((m, o, ctx, integ) -> (; b_cs = 1.0); modified = (; b_cs)),
            ]
        )
        prob_cs = ODEProblem(sys_cs, [], (0.0, 0.05))
        inst_before = Ref{Any}(nothing)
        inst_after = Ref{Any}(nothing)
        active_list() = ver == 2 ? fmu_cs.components : fmu_cs.instances
        cb_before = PresetTimeCallback([0.01], _ -> (inst_before[] = only(active_list())))
        cb_after = PresetTimeCallback([0.04], _ -> (inst_after[] = only(active_list())))
        sol_cs = solve(
            prob_cs, Tsit5(); dt = 0.01, adaptive = false,
            callback = SciMLBase.CallbackSet(cb_before, cb_after)
        )
        @test SciMLBase.successful_retcode(sol_cs)
        @test inst_before[] !== nothing
        @test inst_before[] === inst_after[]
        @test sol_cs[sys_cs.ft_cs.Boolean_output][1] == 0.0
        @test sol_cs[sys_cs.ft_cs.Boolean_output][end] == 1.0
        @test isempty(active_list())
    end

    # save_everystep = false + setp right after init still marks history eventful
    fmu_se = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named add_se = MTK.FMIComponent(Val(2); fmu = fmu_se, type = :ME)
    @parameters p_se = 1.0
    @mtkcompile sys_se = System([add_se.a ~ p_se, add_se.b ~ 0.0], t; systems = [add_se])
    prob_se = ODEProblem(sys_se, [sys_se.add_se.c => 0.0, sys_se.add_se.value => 0.0], (0.0, 0.04))
    it_se = init(prob_se, Tsit5(); dt = 0.01, adaptive = false, save_everystep = false)
    MTKBase.setp(sys_se, p_se)(it_se, 9.0)
    sol_se = solve!(it_se)
    @test SciMLBase.successful_retcode(sol_se)
    @test sol_se[sys_se.add_se.out][1] ≈ 1.0
    @test sol_se[sys_se.add_se.out][end] ≈ 9.0
    @test_throws r"FMI.*snapshot" sol_se(0.015; idxs = sys_se.add_se.out)
    @test isempty(fmu_se.components)

    # sparse saveat + setp right after init updates pending_params before saveat slot
    fmu_sa = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named add_sa = MTK.FMIComponent(Val(2); fmu = fmu_sa, type = :ME)
    @parameters p_sa = 1.0
    @mtkcompile sys_sa = System([add_sa.a ~ p_sa, add_sa.b ~ 0.0], t; systems = [add_sa])
    prob_sa = ODEProblem(sys_sa, [sys_sa.add_sa.c => 0.0, sys_sa.add_sa.value => 0.0], (0.0, 0.04))
    it_sa = init(prob_sa, Tsit5(); dt = 0.01, adaptive = false, saveat = [0.02, 0.04])
    MTKBase.setp(sys_sa, p_sa)(it_sa, 9.0)
    sol_sa = solve!(it_sa)
    @test SciMLBase.successful_retcode(sol_sa)
    @test sol_sa(0.02; idxs = sys_sa.add_sa.out) ≈ 9.0
    @test sol_sa(0.04; idxs = sys_sa.add_sa.out) ≈ 9.0
    @test_throws r"FMI.*snapshot" sol_sa(0.03; idxs = sys_sa.add_sa.out)
    @test isempty(fmu_sa.components)

    # NaN observed parameter on a smooth solve stays smooth (isequal comparison)
    fmu_nan = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named add_nan = MTK.FMIComponent(Val(2); fmu = fmu_nan, type = :ME)
    @parameters p_nan = NaN
    @mtkcompile sys_nan = System(
        [add_nan.a ~ _nan_to_one(p_nan), add_nan.b ~ 0.0], t; systems = [add_nan]
    )
    prob_nan = ODEProblem(sys_nan, [sys_nan.add_nan.c => 0.0, sys_nan.add_nan.value => 0.0], (0.0, 0.04))
    sol_nan = solve(prob_nan, Tsit5(); dt = 0.01, adaptive = false)
    @test SciMLBase.successful_retcode(sol_nan)
    @test isempty(fmu_nan.components)
    @test sol_nan(0.015; idxs = sys_nan.add_nan.out) ≈ 1.0

    # retained Stair restart at t0 = 1.5 != last(disc[idx].t) saves discrete output
    fmu_st_15 = loadFMU("Stair", "ModelicaReferenceFMUs", "0.0.39", "2.0"; type = :ME)
    @named st_15 = MTK.FMIComponent(Val(2); fmu = fmu_st_15, type = :ME)
    @mtkcompile sys_st_15 = System(Equation[], t; systems = [st_15])
    prob_st_15 = ODEProblem(sys_st_15, [], (0.0, 2.5))
    it_st_15 = init(prob_st_15, Tsit5(); dt = 0.25, adaptive = false)
    step!(it_st_15, 1.5, true)
    SciMLBase.reinit!(it_st_15, copy(it_st_15.u); t0 = 1.5, tf = 2.5, erase_sol = false)
    sol_st_15 = solve!(it_st_15)
    @test SciMLBase.successful_retcode(sol_st_15)
    @test sol_st_15(1.75; idxs = sys_st_15.st_15.counter) == 1.0
    @test isempty(fmu_st_15.components)

    # CSFunctor InitializationProblem solves algebraic init eq and remake sees new state
    fmu_csi = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :CS)
    @named add_csi = MTK.FMIComponent(Val(2); fmu = fmu_csi, type = :CS, communication_step_size = 0.05)
    @mtkcompile sys_csi = System([add_csi.a ~ 0.0, add_csi.b ~ 0.0], t; systems = [add_csi])
    prob_csi = ODEProblem(
        sys_csi, [sys_csi.add_csi.value => 0.0], (0.0, 0.1);
        guesses = [sys_csi.add_csi.c => 1.0],
        initialization_eqs = [sys_csi.add_csi.out2 ~ 10.0],
        fully_determined = true
    )
    sol_csi = solve(
        prob_csi, Tsit5();
        initializealg = SciMLBase.OverrideInit(nlsolve = FastShortcutNLLSPolyalg(autodiff = AutoFiniteDiff()))
    )
    @test SciMLBase.successful_retcode(sol_csi)
    @test sol_csi[sys_csi.add_csi.out2][1] ≈ 10.0
    @test isempty(fmu_csi.components)

    fmu_csr = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :CS)
    @named add_csr = MTK.FMIComponent(Val(2); fmu = fmu_csr, type = :CS, communication_step_size = 0.05)
    @mtkcompile sys_csr = System([add_csr.a ~ 0.0, add_csr.b ~ 0.0], t; systems = [add_csr])
    prob_csr = ODEProblem(sys_csr, [sys_csr.add_csr.c => 1.0, sys_csr.add_csr.value => 0.0], (0.0, 0.1))
    sol_csr1 = solve(prob_csr, Tsit5())
    sol_csr5 = solve(remake(prob_csr; u0 = [sys_csr.add_csr.c => 5.0]), Tsit5())
    @test SciMLBase.successful_retcode(sol_csr1) && SciMLBase.successful_retcode(sol_csr5)
    @test sol_csr5[sys_csr.add_csr.out2][1] ≈ 5.0 * sol_csr1[sys_csr.add_csr.out2][1]
    @test isempty(fmu_csr.components)

    # pre-t0 query during an eventful live solve throws without rewinding live FMU
    fmu_pre = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named add_pre = MTK.FMIComponent(Val(2); fmu = fmu_pre, type = :ME)
    @parameters p_pre = 1.0
    @mtkcompile sys_pre = System([add_pre.a ~ p_pre, add_pre.b ~ 0.0], t; systems = [add_pre])
    prob_pre = ODEProblem(sys_pre, [sys_pre.add_pre.c => 0.0, sys_pre.add_pre.value => 0.0], (1.0, 2.0))
    it_pre = init(prob_pre, Tsit5(); dt = 0.25, adaptive = false)
    step!(it_pre, 0.5, true)
    MTKBase.setp(sys_pre, p_pre)(it_pre, 4.0)
    @test_throws r"FMI.*snapshot" it_pre.sol(0.5; idxs = sys_pre.add_pre.out)
    sol_pre = solve!(it_pre)
    @test SciMLBase.successful_retcode(sol_pre)
    @test sol_pre[sys_pre.add_pre.out][end] ≈ 4.0
    @test isempty(fmu_pre.components)

    # large-dt stiff Rodas5P central FD tgrad on an eventful ME solve
    fmu_stiff = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named add_stiff = MTK.FMIComponent(Val(2); fmu = fmu_stiff, type = :ME)
    @variables y_stiff(t) = 0.0
    @discretes p_stiff(t) = 1.0
    @mtkcompile sys_stiff = System(
        [add_stiff.a ~ p_stiff, add_stiff.b ~ 0.0, D(y_stiff) ~ add_stiff.out - y_stiff], t;
        systems = [add_stiff],
        discrete_events = [
            [1.0] => MTKBase.ImperativeAffect((m, o, ctx, integ) -> (; p_stiff = 3.0); modified = (; p_stiff)),
        ]
    )
    prob_stiff = ODEProblem(sys_stiff, [sys_stiff.add_stiff.c => 0.0, sys_stiff.add_stiff.value => 0.0], (0.0, 10.0))
    sol_stiff = solve(
        prob_stiff, Rodas5P(autodiff = AutoFiniteDiff(; fdtype = Val(:central)));
        dt = 5.0, abstol = 1.0e-6, reltol = 1.0e-6
    )
    @test SciMLBase.successful_retcode(sol_stiff)
    @test sol_stiff[sys_stiff.add_stiff.out][end] ≈ 3.0
    @test isempty(fmu_stiff.components)

    # backward tspan error in fmiCSInitialize! clears in_solve and cleans up siblings
    fmu_cs_err = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :CS)
    fmu_sib = loadFMU("Stair", "ModelicaReferenceFMUs", "0.0.39", "2.0"; type = :ME)
    @named add_cs_err = MTK.FMIComponent(Val(2); fmu = fmu_cs_err, type = :CS, communication_step_size = 0.01)
    @named st_sib = MTK.FMIComponent(Val(2); fmu = fmu_sib, type = :ME)
    @mtkcompile sys_cs_err = System([add_cs_err.a ~ 1.0, add_cs_err.b ~ 0.0], t; systems = [st_sib, add_cs_err])
    prob_bad = ODEProblem(sys_cs_err, [sys_cs_err.add_cs_err.c => 0.0, sys_cs_err.add_cs_err.value => 0.0], (1.0, 0.0))
    @test_throws r"solve endpoint must be at or after the start time" solve(prob_bad, Tsit5())
    @test !MTK.getp(sys_cs_err, sys_cs_err.add_cs_err.wrapper)(prob_bad).in_solve
    @test isempty(fmu_cs_err.components)
    @test isempty(fmu_sib.components)
    sol_ok = solve(remake(prob_bad; tspan = (0.0, 0.05)), Tsit5())
    @test SciMLBase.successful_retcode(sol_ok)
    @test isempty(fmu_cs_err.components)
    @test isempty(fmu_sib.components)

    # sibling discrete_outputs resync exercised via retained restart (with and without continuous outputs) on FMI 3
    fmu_st3 = loadFMU("Stair", "ModelicaReferenceFMUs", "0.0.39", "3.0"; type = :ME)
    fmu_ft3 = loadFMU("Feedthrough", "ModelicaReferenceFMUs", "0.0.39", "3.0"; type = :ME)
    @named st3 = MTK.FMIComponent(Val(3); fmu = fmu_st3, type = :ME)
    @named ft3 = MTK.FMIComponent(Val(3); fmu = fmu_ft3, type = :ME)
    eqs_ft3 = [
        getproperty(ft3, name) ~ (name === :Int32_input ? st3.counter : name === :Enumeration_input ? 1 : 0)
            for name in (MTK.getname(v) for v in unknowns(ft3) if MTK.isinput(v))
    ]
    @mtkcompile sys_ft3 = System(eqs_ft3, t; systems = [ft3, st3])
    it_ft3 = init(ODEProblem(sys_ft3, [], (0.0, 1.5)), Tsit5(); dt = 0.25, adaptive = false)
    step!(it_ft3, 1.5, true)
    SciMLBase.reinit!(it_ft3, copy(it_ft3.u); t0 = 0.0, tf = 1.5, erase_sol = false)
    @test it_ft3[sys_ft3.ft3.Int32_output] == 1.0
    sol_ft3 = solve!(it_ft3)
    @test SciMLBase.successful_retcode(sol_ft3)
    @test sol_ft3(0.5; idxs = sys_ft3.ft3.Int32_output) == 1.0
    it_ft3_m = init(ODEProblem(sys_ft3, [], (0.0, 1.5)), Tsit5(); dt = 0.25, adaptive = false)
    step!(it_ft3_m, 1.5, true)
    SciMLBase.reinit!(it_ft3_m, copy(it_ft3_m.u); t0 = 1.5, tf = 3.0, erase_sol = false)
    @test it_ft3_m[sys_ft3.ft3.Int32_output] == 1.0
    sol_ft3_m = solve!(it_ft3_m)
    @test SciMLBase.successful_retcode(sol_ft3_m)
    @test sol_ft3_m(1.6; idxs = sys_ft3.ft3.Int32_output) == 1.0
    @test isempty(fmu_st3.instances)
    @test isempty(fmu_ft3.instances)

    fmu_st3_nc = loadFMU("Stair", "ModelicaReferenceFMUs", "0.0.39", "3.0"; type = :ME)
    fmu_ft3_nc = loadFMU("Feedthrough", "ModelicaReferenceFMUs", "0.0.39", "3.0"; type = :ME)
    filter!(
        v -> !(v.causality == FMI.fmi3CausalityOutput && startswith(v.name, "Float64")),
        fmu_ft3_nc.modelDescription.modelVariables
    )
    @named st3_nc = MTK.FMIComponent(Val(3); fmu = fmu_st3_nc, type = :ME)
    @named ft3_nc = MTK.FMIComponent(Val(3); fmu = fmu_ft3_nc, type = :ME)
    eqs_ft3_nc = [
        getproperty(ft3_nc, name) ~ (name === :Int32_input ? st3_nc.counter : name === :Enumeration_input ? 1 : 0)
            for name in (MTK.getname(v) for v in unknowns(ft3_nc) if MTK.isinput(v))
    ]
    @mtkcompile sys_ft3_nc = System(eqs_ft3_nc, t; systems = [ft3_nc, st3_nc])
    it_ft3_nc = init(ODEProblem(sys_ft3_nc, [], (0.0, 1.5)), Tsit5(); dt = 0.25, adaptive = false)
    step!(it_ft3_nc, 1.5, true)
    SciMLBase.reinit!(it_ft3_nc, copy(it_ft3_nc.u); t0 = 0.0, tf = 1.5, erase_sol = false)
    @test it_ft3_nc[sys_ft3_nc.ft3_nc.Int32_output] == 1.0
    sol_ft3_nc = solve!(it_ft3_nc)
    @test SciMLBase.successful_retcode(sol_ft3_nc)
    @test sol_ft3_nc(0.5; idxs = sys_ft3_nc.ft3_nc.Int32_output) == 1.0
    @test isempty(fmu_st3_nc.instances)
    @test isempty(fmu_ft3_nc.instances)

    # continuous-input coupled sibling re-enters Initialization Mode under NoInit()
    fmu_st_ci = loadFMU("Stair", "ModelicaReferenceFMUs", "0.0.39", "2.0"; type = :ME)
    fmu_ad_ci = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    init_exits = Ref(0)
    orig_exit_ci = fmu_ad_ci.cExitInitializationMode
    function exit_fn_ci(comp::Ptr{Cvoid})
        init_exits[] += 1
        return ccall(orig_exit_ci, Cint, (Ptr{Cvoid},), comp)
    end
    exit_hook_ci = @cfunction($exit_fn_ci, Cint, (Ptr{Cvoid},))
    fmu_ad_ci.cExitInitializationMode = Base.unsafe_convert(Ptr{Cvoid}, exit_hook_ci)
    sol_ci = try
        GC.@preserve exit_fn_ci exit_hook_ci begin
            @named st_ci = MTK.FMIComponent(Val(2); fmu = fmu_st_ci, type = :ME)
            @named add_ci = MTK.FMIComponent(Val(2); fmu = fmu_ad_ci, type = :ME)
            @mtkcompile sys_ci = System([add_ci.a ~ st_ci.counter, add_ci.b ~ 0.0], t; systems = [add_ci, st_ci])
            prob_ci = ODEProblem(
                sys_ci, [sys_ci.add_ci.c => 0.0, sys_ci.add_ci.value => 0.0, sys_ci.st_ci.counter => 0.0], (0.0, 1.5)
            )
            sol = solve(prob_ci, Tsit5(); dt = 0.25, adaptive = false, initializealg = SciMLBase.NoInit())
            @test sol[sys_ci.add_ci.out][1] ≈ 1.0
            sol
        end
    finally
        fmu_ad_ci.cExitInitializationMode = orig_exit_ci
    end
    @test SciMLBase.successful_retcode(sol_ci)
    @test init_exits[] >= 2
    @test isempty(fmu_st_ci.components)
    @test isempty(fmu_ad_ci.components)

    # mid-solve it.sol[out] after eventful DiscreteCallback and after retained restart
    fmu_mf = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named add_mf = MTK.FMIComponent(Val(2); fmu = fmu_mf, type = :ME)
    @discretes d_mf(t) = 1.0
    @mtkcompile sys_mf = System(
        [add_mf.a ~ d_mf, add_mf.b ~ 0.0], t; systems = [add_mf],
        discrete_events = [
            [0.02] => MTKBase.ImperativeAffect((m, o, ctx, integ) -> (; d_mf = 5.0); modified = (; d_mf)),
        ]
    )
    prob_mf = ODEProblem(sys_mf, [sys_mf.add_mf.c => 0.0, sys_mf.add_mf.value => 0.0], (0.0, 0.05))
    it_mf = init(prob_mf, Tsit5(); dt = 0.01, adaptive = false)
    step!(it_mf, 0.03, true)
    mid_vals = it_mf.sol[sys_mf.add_mf.out]
    @test mid_vals ≈ [1.0, 1.0, 1.0, 5.0, 5.0]
    @test it_mf.sol(0.02; idxs = sys_mf.add_mf.out, continuity = :left) ≈ 1.0
    @test it_mf.sol(0.02; idxs = sys_mf.add_mf.out, continuity = :right) ≈ 5.0
    sol_mf = solve!(it_mf)
    @test SciMLBase.successful_retcode(sol_mf)
    @test isempty(fmu_mf.components)

    # Direct post-event slot & right-limit query before any full-vector read
    it_mf2 = init(prob_mf, Tsit5(); dt = 0.01, adaptive = false)
    step!(it_mf2, 0.03, true)
    @test it_mf2.sol[sys_mf.add_mf.out, 4] ≈ 5.0
    @test it_mf2.sol(0.02; idxs = sys_mf.add_mf.out, continuity = :right) ≈ 5.0
    sol_mf2 = solve!(it_mf2)
    @test SciMLBase.successful_retcode(sol_mf2)
    @test isempty(fmu_mf.components)

    fmu_mr = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named add_mr = MTK.FMIComponent(Val(2); fmu = fmu_mr, type = :ME)
    @parameters p_mr = 1.0
    @mtkcompile sys_mr = System([add_mr.a ~ p_mr, add_mr.b ~ 0.0], t; systems = [add_mr])
    prob_mr = ODEProblem(sys_mr, [sys_mr.add_mr.c => 0.0, sys_mr.add_mr.value => 0.0], (0.0, 0.05))
    it_mr = init(prob_mr, Tsit5(); dt = 0.01, adaptive = false)
    step!(it_mr, 0.02, true)
    MTKBase.setp(sys_mr, p_mr)(it_mr, 5.0)
    SciMLBase.reinit!(it_mr, copy(it_mr.u); t0 = 0.02, tf = 0.05, erase_sol = false)
    SciMLBase.savevalues!(it_mr, true)
    step!(it_mr, 0.01, true)
    @test it_mr.sol[sys_mr.add_mr.out] ≈ [1.0, 1.0, 1.0, 5.0, 5.0]
    sol_mr = solve!(it_mr)
    @test SciMLBase.successful_retcode(sol_mr)
    @test isempty(fmu_mr.components)

    # Direct slot-4 read after savevalues! + step! + setp
    it_mr2 = init(prob_mr, Tsit5(); dt = 0.01, adaptive = false)
    step!(it_mr2, 0.02, true)
    MTKBase.setp(sys_mr, p_mr)(it_mr2, 5.0)
    SciMLBase.reinit!(it_mr2, copy(it_mr2.u); t0 = 0.02, tf = 0.05, erase_sol = false)
    SciMLBase.savevalues!(it_mr2, true)
    step!(it_mr2, 0.01, true)
    MTKBase.setp(sys_mr, p_mr)(it_mr2, 9.0)
    @test it_mr2.sol[sys_mr.add_mr.out, 4] ≈ 5.0
    sol_mr2 = solve!(it_mr2)
    @test SciMLBase.successful_retcode(sol_mr2)
    @test sol_mr2[sys_mr.add_mr.out][end] ≈ 9.0
    @test isempty(fmu_mr.components)

    # single-sided callback (save_positions = (true, false)) preserves left-limit replay
    fmu_ss = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named add_ss = MTK.FMIComponent(Val(2); fmu = fmu_ss, type = :ME)
    @parameters p_ss = 1.0
    @mtkcompile sys_ss = System([add_ss.a ~ p_ss, add_ss.b ~ 0.0], t; systems = [add_ss])
    prob_ss = ODEProblem(sys_ss, [sys_ss.add_ss.c => 0.0, sys_ss.add_ss.value => 0.0], (0.0, 0.04))
    set_p_ss! = MTKBase.setp(sys_ss, p_ss)
    cb_ss = PresetTimeCallback([0.02], integ -> set_p_ss!(integ, 7.0); save_positions = (true, false))
    sol_ss = solve(prob_ss, Tsit5(); dt = 0.01, adaptive = false, callback = cb_ss)
    @test SciMLBase.successful_retcode(sol_ss)
    @test sol_ss(0.02; idxs = sys_ss.add_ss.out, continuity = :left) ≈ 1.0
    @test sol_ss[sys_ss.add_ss.out][end] ≈ 7.0
    @test isempty(fmu_ss.components)

    # two callbacks separated by a normal step preserve left/right limits at both events
    fmu_2c = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named add_2c = MTK.FMIComponent(Val(2); fmu = fmu_2c, type = :ME)
    @parameters p_2c = 1.0
    @mtkcompile sys_2c = System([add_2c.a ~ p_2c, add_2c.b ~ 0.0], t; systems = [add_2c])
    prob_2c = ODEProblem(sys_2c, [sys_2c.add_2c.c => 0.0, sys_2c.add_2c.value => 0.0], (0.0, 0.05))
    set_p_2c! = MTKBase.setp(sys_2c, p_2c)
    cb_2c = PresetTimeCallback([0.02, 0.04], integ -> set_p_2c!(integ, integ.t < 0.03 ? 5.0 : 9.0))
    sol_2c = solve(prob_2c, Tsit5(); dt = 0.01, adaptive = false, callback = cb_2c)
    @test SciMLBase.successful_retcode(sol_2c)
    @test sol_2c(0.02; idxs = sys_2c.add_2c.out, continuity = :left) ≈ 1.0
    @test sol_2c(0.02; idxs = sys_2c.add_2c.out, continuity = :right) ≈ 5.0
    @test sol_2c(0.04; idxs = sys_2c.add_2c.out, continuity = :left) ≈ 5.0
    @test sol_2c(0.04; idxs = sys_2c.add_2c.out, continuity = :right) ≈ 9.0
    @test isempty(fmu_2c.components)

    # user-supplied VectorContinuousCallback wraps affect! on ME problems
    fmu_vc = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named add_vc = MTK.FMIComponent(Val(2); fmu = fmu_vc, type = :ME)
    @variables y_vc(t) = 0.0
    @parameters p_vc = 1.0
    @mtkcompile sys_vc = System(
        [add_vc.a ~ p_vc, add_vc.b ~ 0.0, D(y_vc) ~ 1.0], t; systems = [add_vc]
    )
    prob_vc = ODEProblem(sys_vc, [sys_vc.add_vc.c => 0.0, sys_vc.add_vc.value => 0.0], (0.0, 1.4))
    set_p_vc! = MTKBase.setp(sys_vc, p_vc)
    up_only = Ref(0)
    up_cnt = Ref(0)
    dn_cnt = Ref(0)
    vcond1(out, u, tv, integ) = (out[1] = sin(2π * (tv - 0.1)); nothing)
    vcond2(out, u, tv, integ) = (out[1] = sin(2π * (tv - 0.25)); nothing)
    vcb_one = SciMLBase.VectorContinuousCallback(
        vcond1, (integ, evts) -> (evts[1] == 1 && (up_only[] += 1)), 1;
        rootfind = SciMLBase.RightRootFind
    )
    vcb_two = SciMLBase.VectorContinuousCallback(
        vcond2,
        (integ, evts) -> begin
            if evts[1] == 1
                up_cnt[] += 1
            elseif evts[1] == -1
                dn_cnt[] += 1
                set_p_vc!(integ, 4.0)
            end
        end,
        1;
        rootfind = SciMLBase.RightRootFind
    )
    sol_vc = solve(
        prob_vc, Tsit5(); dt = 0.05, adaptive = false,
        callback = SciMLBase.CallbackSet(vcb_one, vcb_two)
    )
    @test SciMLBase.successful_retcode(sol_vc)
    @test up_only[] == 2
    @test up_cnt[] == 2
    @test dn_cnt[] == 1
    @test sol_vc[sys_vc.add_vc.out][1] ≈ 1.0
    @test sol_vc[sys_vc.add_vc.out][end] ≈ 4.0
    @test_throws r"FMI.*snapshot" sol_vc(0.32; idxs = sys_vc.add_vc.out)
    @test isempty(fmu_vc.components)

    # central FD Jacobian works on eventful ME solve when active_run_id >= 166
    fmu_hi = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named add_hi = MTK.FMIComponent(Val(2); fmu = fmu_hi, type = :ME)
    @variables y_hi(t) = 0.0
    @discretes p_hi(t) = 1.0
    @mtkcompile sys_hi = System(
        [add_hi.a ~ p_hi, add_hi.b ~ 0.0, D(y_hi) ~ add_hi.out - y_hi], t;
        systems = [add_hi],
        discrete_events = [
            [0.5] => MTKBase.ImperativeAffect((m, o, ctx, integ) -> (; p_hi = 3.0); modified = (; p_hi)),
        ]
    )
    prob_hi = ODEProblem(sys_hi, [sys_hi.add_hi.c => 0.0, sys_hi.add_hi.value => 0.0], (0.0, 1.0))
    MTK.getp(sys_hi, sys_hi.add_hi.wrapper)(prob_hi).archive.next_run_id = 200
    sol_hi = solve(
        prob_hi, Rodas5P(autodiff = AutoFiniteDiff(; fdtype = Val(:central)));
        abstol = 1.0e-6, reltol = 1.0e-6
    )
    @test SciMLBase.successful_retcode(sol_hi)
    @test sol_hi[sys_hi.add_hi.out][end] ≈ 3.0
    @test isempty(fmu_hi.components)

    # time-0 user callback alongside [adder, stair] does not overwrite slot-1 snapshot
    fmu_st_t0 = loadFMU("Stair", "ModelicaReferenceFMUs", "0.0.39", "2.0"; type = :ME)
    fmu_ad_t0 = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named st_t0 = MTK.FMIComponent(Val(2); fmu = fmu_st_t0, type = :ME)
    @named add_t0 = MTK.FMIComponent(Val(2); fmu = fmu_ad_t0, type = :ME)
    @parameters p_t0 = 1.0
    @mtkcompile sys_t0 = System([add_t0.a ~ st_t0.counter + p_t0, add_t0.b ~ 0.0], t; systems = [add_t0, st_t0])
    set_p_t0! = MTKBase.setp(sys_t0, p_t0)
    cb_t0 = PresetTimeCallback([0.0], integ -> set_p_t0!(integ, 5.0))
    prob_t0 = ODEProblem(sys_t0, [sys_t0.add_t0.c => 0.0, sys_t0.add_t0.value => 0.0], (0.0, 1.5))
    sol_t0 = solve(prob_t0, Tsit5(); dt = 0.25, adaptive = false, callback = cb_t0)
    @test SciMLBase.successful_retcode(sol_t0)
    @test sol_t0[sys_t0.add_t0.out][1] ≈ 2.0
    @test sol_t0[sys_t0.add_t0.out][end] ≈ 7.0
    @test isempty(fmu_st_t0.components)
    @test isempty(fmu_ad_t0.components)

    # Ordinary-parameter callback: mid-solve left-limit read before any full-vector read is idempotent
    fmu_ol = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named add_ol = MTK.FMIComponent(Val(2); fmu = fmu_ol, type = :ME)
    @parameters p_ol = 1.0
    @mtkcompile sys_ol = System([add_ol.a ~ p_ol, add_ol.b ~ 0.0], t; systems = [add_ol])
    prob_ol = ODEProblem(sys_ol, [sys_ol.add_ol.c => 0.0, sys_ol.add_ol.value => 0.0], (0.0, 0.05))
    set_p_ol! = MTKBase.setp(sys_ol, p_ol)
    cb_ol = PresetTimeCallback([0.02], integ -> set_p_ol!(integ, 5.0))
    it_ol = init(prob_ol, Tsit5(); dt = 0.01, adaptive = false, callback = cb_ol)
    step!(it_ol, 0.03, true)
    @test it_ol.sol(0.02; idxs = sys_ol.add_ol.out, continuity = :left) ≈ 1.0
    @test it_ol.sol(0.02; idxs = sys_ol.add_ol.out, continuity = :left) ≈ 1.0
    @test it_ol.sol(0.02; idxs = sys_ol.add_ol.out, continuity = :right) ≈ 5.0
    @test SciMLBase.successful_retcode(solve!(it_ol))
    @test isempty(fmu_ol.components)

    # Non-terminating clocked manual save inside a callback preserves per-slot mid-solve reads
    fmu_cm = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named add_cm = MTK.FMIComponent(Val(2); fmu = fmu_cm, type = :ME)
    @discretes d_cm(t) = 1.0
    @mtkcompile sys_cm = System(
        [add_cm.a ~ d_cm, add_cm.b ~ 0.0], t; systems = [add_cm],
        discrete_events = [
            MTKBase.SymbolicDiscreteCallback(
                [0.01], MTKBase.ImperativeAffect((m, o, ctx, integ) -> (; d_cm = m.d_cm); modified = (; d_cm));
                reinitializealg = SciMLBase.NoInit()
            ),
        ]
    )
    part_cm = MTKBase.timeseries_parameter_index(sys_cm, d_cm).timeseries_idx
    set_d_cm! = MTKBase.setp(sys_cm, d_cm)
    saved_cm = Ref(0)
    function manual_cb_cm!(integ)
        set_d_cm!(integ, 3.0)
        @test first(SciMLBase.savevalues!(integ, true))
        saved_cm[] = length(SciMLBase.get_sol(integ).t)
        set_d_cm!(integ, 5.0)
        return nothing
    end
    cb_cm = DiscreteCallback(
        (u, tv, integ) -> tv == 0.03, manual_cb_cm!;
        save_positions = (true, true), saved_clock_partitions = (part_cm,),
        initializealg = SciMLBase.NoInit()
    )
    prob_cm = ODEProblem(sys_cm, [sys_cm.add_cm.c => 0.0, sys_cm.add_cm.value => 0.0], (0.0, 0.05))
    it_cm = init(prob_cm, Tsit5(); dt = 0.01, adaptive = false, tstops = [0.03], callback = cb_cm)
    step!(it_cm, 0.04, true)
    @test it_cm.sol[sys_cm.add_cm.out, saved_cm[]] ≈ 3.0
    @test it_cm.sol[sys_cm.add_cm.out, saved_cm[] + 1] ≈ 5.0
    @test it_cm.sol(0.03; idxs = sys_cm.add_cm.out, continuity = :left) ≈ 1.0
    @test SciMLBase.successful_retcode(solve!(it_cm))
    @test isempty(fmu_cm.components)

    # ContinuousCallback rootfinding reading an ME FMU continuous output after an earlier event
    fmu_rf = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named add_rf = MTK.FMIComponent(Val(2); fmu = fmu_rf, type = :ME)
    @discretes d_rf(t) = 1.0
    @variables z_rf(t) = 0.0
    rf_hits = Ref(0)
    rf_time = Ref(NaN)
    @mtkcompile sys_rf = System(
        [add_rf.a ~ d_rf + z_rf, add_rf.b ~ 0.0, D(z_rf) ~ 1.0], t; systems = [add_rf],
        discrete_events = [
            [0.2] => MTKBase.ImperativeAffect((m, o, ctx, integ) -> (; d_rf = 2.0); modified = (; d_rf)),
        ],
        continuous_events = [
            [add_rf.out ~ 2.5] => MTKBase.ImperativeAffect(
                (m, o, ctx, integ) -> (rf_hits[] += 1; rf_time[] = integ.t; (;))
            ),
        ]
    )
    prob_rf = ODEProblem(sys_rf, [sys_rf.add_rf.c => 0.0, sys_rf.add_rf.value => 0.0], (0.0, 1.0))
    sol_rf = solve(prob_rf, Tsit5(); dt = 0.1, adaptive = false)
    @test SciMLBase.successful_retcode(sol_rf)
    @test rf_hits[] == 1
    @test rf_time[] ≈ 0.5 atol = 1.0e-6
    @test isempty(fmu_rf.components)

    # Missed-root direction: threshold lies between pre-event (3.2) and post-event (2.2), crossed at t = 0.25
    fmu_rfm = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named add_rfm = MTK.FMIComponent(Val(2); fmu = fmu_rfm, type = :ME)
    @discretes d_rfm(t) = 3.0
    @variables z_rfm(t) = 0.0
    rfm_hits = Ref(0)
    rfm_time = Ref(NaN)
    @mtkcompile sys_rfm = System(
        [add_rfm.a ~ d_rfm + z_rfm, add_rfm.b ~ 0.0, D(z_rfm) ~ 1.0], t; systems = [add_rfm],
        discrete_events = [
            [0.2] => MTKBase.ImperativeAffect((m, o, ctx, integ) -> (; d_rfm = 2.0); modified = (; d_rfm)),
        ],
        continuous_events = [
            [add_rfm.out ~ 2.25] => MTKBase.ImperativeAffect(
                (m, o, ctx, integ) -> (rfm_hits[] += 1; rfm_time[] = integ.t; (;))
            ),
        ]
    )
    prob_rfm = ODEProblem(sys_rfm, [sys_rfm.add_rfm.c => 0.0, sys_rfm.add_rfm.value => 0.0], (0.0, 1.0))
    sol_rfm = solve(prob_rfm, Tsit5(); dt = 0.1, adaptive = false)
    @test SciMLBase.successful_retcode(sol_rfm)
    @test rfm_hits[] == 1
    @test rfm_time[] ≈ 0.25 atol = 1.0e-6
    @test isempty(fmu_rfm.components)

    # Spurious-root direction: threshold lies between pre-event (1.2) and post-event (2.2), never crossed continuously
    fmu_rfs = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named add_rfs = MTK.FMIComponent(Val(2); fmu = fmu_rfs, type = :ME)
    @discretes d_rfs(t) = 1.0
    @variables z_rfs(t) = 0.0
    rfs_hits = Ref(0)
    @mtkcompile sys_rfs = System(
        [add_rfs.a ~ d_rfs + z_rfs, add_rfs.b ~ 0.0, D(z_rfs) ~ 1.0], t; systems = [add_rfs],
        discrete_events = [
            [0.2] => MTKBase.ImperativeAffect((m, o, ctx, integ) -> (; d_rfs = 2.0); modified = (; d_rfs)),
        ],
        continuous_events = [
            [add_rfs.out ~ 1.5] => MTKBase.ImperativeAffect(
                (m, o, ctx, integ) -> (rfs_hits[] += 1; (;))
            ),
        ]
    )
    prob_rfs = ODEProblem(sys_rfs, [sys_rfs.add_rfs.c => 0.0, sys_rfs.add_rfs.value => 0.0], (0.0, 1.0))
    sol_rfs = solve(prob_rfs, Tsit5(); dt = 0.1, adaptive = false)
    @test SciMLBase.successful_retcode(sol_rfs)
    @test rfs_hits[] == 0
    @test isempty(fmu_rfs.components)

    # save_everystep = false + save_start = false with off-grid continuous root (at t = 0.35)
    fmu_rfe = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named add_rfe = MTK.FMIComponent(Val(2); fmu = fmu_rfe, type = :ME)
    @discretes d_rfe(t) = 1.0
    @variables z_rfe(t) = 0.0
    rfe_hits = Ref(0)
    rfe_time = Ref(NaN)
    @mtkcompile sys_rfe = System(
        [add_rfe.a ~ d_rfe + z_rfe, add_rfe.b ~ 0.0, D(z_rfe) ~ 1.0], t; systems = [add_rfe],
        discrete_events = [
            [0.2] => MTKBase.ImperativeAffect((m, o, ctx, integ) -> (; d_rfe = 2.0); modified = (; d_rfe)),
        ],
        continuous_events = [
            [add_rfe.out ~ 2.35] => MTKBase.ImperativeAffect(
                (m, o, ctx, integ) -> (rfe_hits[] += 1; rfe_time[] = integ.t; (;))
            ),
        ]
    )
    prob_rfe = ODEProblem(sys_rfe, [sys_rfe.add_rfe.c => 0.0, sys_rfe.add_rfe.value => 0.0], (0.0, 1.0))
    sol_rfe = solve(prob_rfe, Tsit5(); dt = 0.1, adaptive = false, save_everystep = false, save_start = false)
    @test SciMLBase.successful_retcode(sol_rfe)
    @test rfe_hits[] == 1
    @test rfe_time[] ≈ 0.35 atol = 1.0e-6
    @test isempty(fmu_rfe.components)

    # Mid-solve reads with save_discretes = false (parameter mutation without clocked discretes)
    fmu_nd = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named add_nd = MTK.FMIComponent(Val(2); fmu = fmu_nd, type = :ME)
    @parameters p_nd = 1.0
    @mtkcompile sys_nd = System([add_nd.a ~ p_nd, add_nd.b ~ 0.0], t; systems = [add_nd])
    set_p_nd! = MTKBase.setp(sys_nd, p_nd)
    cb_nd = PresetTimeCallback([0.02], integ -> set_p_nd!(integ, 5.0))
    prob_nd = ODEProblem(
        sys_nd, [sys_nd.add_nd.c => 0.0, sys_nd.add_nd.value => 0.0], (0.0, 0.05);
        callback = cb_nd
    )
    it_nd = init(prob_nd, Tsit5(); dt = 0.01, adaptive = false, save_discretes = false)
    step!(it_nd, 0.03, true)
    i_post_nd = findlast(==(0.02), it_nd.sol.t)
    @test i_post_nd !== nothing
    @test it_nd.sol[sys_nd.add_nd.out, i_post_nd] ≈ 5.0
    @test it_nd.sol(0.02; idxs = sys_nd.add_nd.out, continuity = :left) ≈ 1.0
    @test it_nd.sol(0.02; idxs = sys_nd.add_nd.out, continuity = :right) ≈ 5.0
    @test SciMLBase.successful_retcode(solve!(it_nd))
    @test isempty(fmu_nd.components)

    # Reading clocked discrete output under save_discretes = false raises ArgumentError
    it_mf_nd = init(prob_mf, Tsit5(); dt = 0.01, adaptive = false, save_discretes = false)
    step!(it_mf_nd, 0.03, true)
    @test_throws ArgumentError it_mf_nd.sol[sys_mf.add_mf.out, 4]
    @test_throws r"none of its values were saved" it_mf_nd.sol(0.02; idxs = sys_mf.add_mf.out, continuity = :left)
    @test SciMLBase.successful_retcode(solve!(it_mf_nd))
    @test isempty(fmu_mf.components)

    # Mid-solve reads with CVODE_BDF
    it_mf_cv = init(prob_mf, CVODE_BDF())
    step!(it_mf_cv, 0.03, true)
    i_pre_cv = findfirst(==(0.02), it_mf_cv.sol.t)
    i_post_cv = findlast(==(0.02), it_mf_cv.sol.t)
    @test i_pre_cv !== nothing && i_post_cv !== nothing && i_pre_cv < i_post_cv
    @test it_mf_cv.sol[sys_mf.add_mf.out, i_post_cv] ≈ 5.0
    @test it_mf_cv.sol(0.02; idxs = sys_mf.add_mf.out, continuity = :left) ≈ 1.0
    @test it_mf_cv.sol(0.02; idxs = sys_mf.add_mf.out, continuity = :right) ≈ 5.0
    @test SciMLBase.successful_retcode(solve!(it_mf_cv))
    @test isempty(fmu_mf.components)

    # Mid-solve retained-restart slot-4 read with save_discretes = false and CVODE_BDF
    for (alg_mr, kw_mr) in ((Tsit5(), (; dt = 0.01, adaptive = false, save_discretes = false)), (CVODE_BDF(), (;)))
        it_mr_alt = init(prob_mr, alg_mr; kw_mr...)
        step!(it_mr_alt, 0.02, true)
        MTKBase.setp(sys_mr, p_mr)(it_mr_alt, 5.0)
        SciMLBase.reinit!(it_mr_alt, copy(it_mr_alt.u); t0 = 0.02, tf = 0.05, erase_sol = false)
        SciMLBase.savevalues!(it_mr_alt, true)
        i_restart = length(it_mr_alt.sol.t)
        step!(it_mr_alt, 0.01, true)
        MTKBase.setp(sys_mr, p_mr)(it_mr_alt, 9.0)
        @test it_mr_alt.sol[sys_mr.add_mr.out, i_restart] ≈ 5.0
        sol_mr_alt = solve!(it_mr_alt)
        @test SciMLBase.successful_retcode(sol_mr_alt)
        @test sol_mr_alt[sys_mr.add_mr.out][end] ≈ 9.0
        @test isempty(fmu_mr.components)
    end

    # Eventful state-only callback preserves mid-solve out2 reads on default Tsit5
    fmu_so = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named add_so = MTK.FMIComponent(Val(2); fmu = fmu_so, type = :ME)
    @discretes d_so(t) = 1.0
    @mtkcompile sys_so = System(
        [add_so.a ~ d_so, add_so.b ~ 0.0], t; systems = [add_so],
        discrete_events = [
            [0.01] => MTKBase.ImperativeAffect((m, o, ctx, integ) -> (; d_so = 2.0); modified = (; d_so)),
        ]
    )
    prob_so = ODEProblem(sys_so, [sys_so.add_so.c => 0.0, sys_so.add_so.value => 0.0], (0.0, 0.05))
    set_c_so! = MTKBase.setu(sys_so, sys_so.add_so.c)
    cb_so = PresetTimeCallback([0.02], integ -> set_c_so!(integ, 5.0))
    flushed_before_step_due = Ref(false)
    cb_check_so = DiscreteCallback(
        (u, tv, integ) -> begin
            if tv == 0.02
                i_pre = findfirst(==(0.02), integ.sol.t)
                i_post = findlast(==(0.02), integ.sol.t)
                w = MTK.getp(sys_so, sys_so.add_so.wrapper)(integ)
                h = w.archive.histories[w.archive.active_run_id]
                flushed_before_step_due[] = i_pre !== nothing && i_post !== nothing &&
                    i_pre < i_post && h.next_saved > i_post
            end
            false
        end,
        integ -> nothing
    )
    it_so = init(
        prob_so, Tsit5(); dt = 0.01, adaptive = false,
        callback = SciMLBase.CallbackSet(cb_so, cb_check_so)
    )
    step!(it_so, 0.03, true)
    @test flushed_before_step_due[]
    i_pre_so = findfirst(==(0.02), it_so.sol.t)
    i_post_so = findlast(==(0.02), it_so.sol.t)
    @test i_pre_so !== nothing && i_post_so !== nothing && i_pre_so < i_post_so
    pre_out2_so = it_so.sol[sys_so.add_so.out2, i_pre_so]
    @test pre_out2_so < 1.0
    @test it_so.sol[sys_so.add_so.out2, i_post_so] ≈ 10.0
    @test it_so.sol(0.02; idxs = sys_so.add_so.out2, continuity = :left) ≈ pre_out2_so
    @test it_so.sol(0.02; idxs = sys_so.add_so.out2, continuity = :right) ≈ 10.0
    @test SciMLBase.successful_retcode(solve!(it_so))
    @test isempty(fmu_so.components)

    # Coupled sibling ME FMUs preserve mid-solve downstream reads after upstream event
    fmu_st_ms = loadFMU("Stair", "ModelicaReferenceFMUs", "0.0.39", "2.0"; type = :ME)
    fmu_ad_ms = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named st_ms = MTK.FMIComponent(Val(2); fmu = fmu_st_ms, type = :ME)
    @named add_ms = MTK.FMIComponent(Val(2); fmu = fmu_ad_ms, type = :ME)
    @mtkcompile sys_ms = System([add_ms.a ~ st_ms.counter, add_ms.b ~ 0.0], t; systems = [add_ms, st_ms])
    prob_ms = ODEProblem(sys_ms, [sys_ms.add_ms.c => 0.0, sys_ms.add_ms.value => 0.0], (0.0, 1.5))
    it_ms = init(prob_ms, Tsit5(); dt = 0.25, adaptive = false)
    step!(it_ms, 1.0, true)
    i_pre_ms = findfirst(==(1.0), it_ms.sol.t)
    i_post_ms = findlast(==(1.0), it_ms.sol.t)
    @test i_pre_ms !== nothing && i_post_ms !== nothing && i_pre_ms < i_post_ms
    w_ms = MTK.getp(sys_ms, sys_ms.add_ms.wrapper)(it_ms)
    h_ms = w_ms.archive.histories[w_ms.archive.active_run_id]
    @test h_ms.next_saved > i_post_ms
    @test it_ms.sol[sys_ms.add_ms.out, i_pre_ms] ≈ 1.0
    @test it_ms.sol[sys_ms.add_ms.out, i_post_ms] ≈ 2.0
    @test it_ms.sol(1.0; idxs = sys_ms.add_ms.out, continuity = :left) ≈ 1.0
    @test it_ms.sol(1.0; idxs = sys_ms.add_ms.out, continuity = :right) ≈ 2.0
    step!(it_ms, 0.25, true)
    @test SciMLBase.successful_retcode(solve!(it_ms))
    @test isempty(fmu_st_ms.components)
    @test isempty(fmu_ad_ms.components)

    # Post-step mid-solve read under save_everystep = false / sparse saveat uses cached snapshot without rewinding
    fmu_ns = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    orig_set_time_ns = fmu_ns.cSetTime
    spy_ns = Ref(false)
    spy_inst_ns = Ref(Ptr{Cvoid}(C_NULL))
    rewound_ns = Ref(false)
    function spy_set_time_ns(instance, tv)
        if spy_ns[] && instance == spy_inst_ns[] && tv == 0.0
            rewound_ns[] = true
        end
        return ccall(orig_set_time_ns, Cuint, (Ptr{Cvoid}, Cdouble), instance, tv)
    end
    spy_hook_ns = @cfunction($spy_set_time_ns, Cuint, (Ptr{Cvoid}, Cdouble))
    fmu_ns.cSetTime = Base.unsafe_convert(Ptr{Cvoid}, spy_hook_ns)
    GC.@preserve spy_hook_ns begin
        try
            @named add_ns = MTK.FMIComponent(Val(2); fmu = fmu_ns, type = :ME)
            @parameters p_ns = 1.0
            @mtkcompile sys_ns = System([add_ns.a ~ p_ns, add_ns.b ~ 0.0], t; systems = [add_ns])
            prob_ns = ODEProblem(sys_ns, [sys_ns.add_ns.c => 0.0, sys_ns.add_ns.value => 0.0], (0.0, 0.04))
            it_ns1 = init(prob_ns, Tsit5(); dt = 0.01, adaptive = false, save_everystep = false)
            step!(it_ns1)
            spy_inst_ns[] = MTK.getp(sys_ns, sys_ns.add_ns.wrapper)(it_ns1).instance.addr
            spy_ns[] = true
            @test it_ns1.sol[sys_ns.add_ns.out, 1] ≈ 1.0
            spy_ns[] = false
            @test !rewound_ns[]
            @test SciMLBase.successful_retcode(solve!(it_ns1))
            @test isempty(fmu_ns.components)

            it_ns2 = init(prob_ns, Tsit5(); dt = 0.01, adaptive = false, save_everystep = false)
            step!(it_ns2)
            MTKBase.setp(sys_ns, p_ns)(it_ns2, 9.0)
            @test it_ns2.sol[sys_ns.add_ns.out, 1] ≈ 1.0
            sol_ns2 = solve!(it_ns2)
            @test SciMLBase.successful_retcode(sol_ns2)
            @test sol_ns2[sys_ns.add_ns.out, 1] ≈ 1.0
            @test sol_ns2[sys_ns.add_ns.out, end] ≈ 9.0
            @test isempty(fmu_ns.components)

            it_ns3 = init(prob_ns, Tsit5(); dt = 0.01, adaptive = false, saveat = [0.0, 0.01, 0.03])
            step!(it_ns3, 0.02, true)
            MTKBase.setp(sys_ns, p_ns)(it_ns3, 9.0)
            @test it_ns3.sol[sys_ns.add_ns.out, 2] ≈ 1.0
            sol_ns3 = solve!(it_ns3)
            @test SciMLBase.successful_retcode(sol_ns3)
            @test sol_ns3[sys_ns.add_ns.out, 2] ≈ 1.0
            @test sol_ns3[sys_ns.add_ns.out, end] ≈ 9.0
            @test isempty(fmu_ns.components)
        finally
            fmu_ns.cSetTime = orig_set_time_ns
        end
    end

    # Startup initialize parameter mutation with saveat excluding t0 / save_start = false and alias_p = false
    fmu_pi = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named add_pi = MTK.FMIComponent(Val(2); fmu = fmu_pi, type = :ME)
    @parameters p_pi = 1.0
    @mtkcompile sys_pi = System([add_pi.a ~ p_pi, add_pi.b ~ 0.0], t; systems = [add_pi])
    set_p_pi! = MTKBase.setp(sys_pi, p_pi)
    cb_pi = PresetTimeCallback([0.0], integ -> set_p_pi!(integ, 5.0))
    prob_pi = ODEProblem(sys_pi, [sys_pi.add_pi.c => 0.0, sys_pi.add_pi.value => 0.0], (0.0, 0.04))
    sol_pi = solve(
        prob_pi, Tsit5(); dt = 0.01, adaptive = false, callback = cb_pi,
        saveat = [0.02, 0.04], alias = SciMLBase.ODEAliasSpecifier(; alias_p = false)
    )
    @test SciMLBase.successful_retcode(sol_pi)
    @test sol_pi(0.02; idxs = sys_pi.add_pi.out) ≈ 5.0
    @test sol_pi(0.04; idxs = sys_pi.add_pi.out) ≈ 5.0
    @test_throws r"FMI.*snapshot" sol_pi(0.03; idxs = sys_pi.add_pi.out)
    @test isempty(fmu_pi.components)

    sol_pi2 = solve(
        prob_pi, Tsit5(); dt = 0.01, adaptive = false, callback = cb_pi,
        save_start = false, save_everystep = false,
        alias = SciMLBase.ODEAliasSpecifier(; alias_p = false)
    )
    @test SciMLBase.successful_retcode(sol_pi2)
    @test sol_pi2[sys_pi.add_pi.out][end] ≈ 5.0
    @test_throws r"FMI.*snapshot" sol_pi2(0.02; idxs = sys_pi.add_pi.out)
    @test isempty(fmu_pi.components)

    # Mid-solve pre-event snapshot replay at it.t == t_event for FMI step event with internal output offset
    fmu_eo = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    completed_eo = Ref(0)
    orig_get_eo = fmu_eo.cGetReal
    orig_enter_eo = fmu_eo.cEnterEventMode
    output_ref_eo = fmu_eo.modelDescription.stringValueReferences["out2"]
    offsets_eo = Dict{Ptr{Cvoid}, Float64}()
    function complete_eo(instance, no_reset, event, terminate)
        completed_eo[] += 1
        unsafe_store!(event, Cint(completed_eo[] == 1))
        unsafe_store!(terminate, Cint(0))
        return zero(Cuint)
    end
    function enter_eo(instance)
        offsets_eo[instance] = 100.0
        return ccall(orig_enter_eo, Cuint, (Ptr{Cvoid},), instance)
    end
    function get_real_eo(instance, refs, n, values)
        status = ccall(orig_get_eo, Cuint, (Ptr{Cvoid}, Ptr{UInt32}, Csize_t, Ptr{Cdouble}), instance, refs, n, values)
        for i in 1:Int(n)
            if unsafe_load(refs, i) == output_ref_eo
                unsafe_store!(values, unsafe_load(values, i) + get(offsets_eo, instance, 0.0), i)
            end
        end
        return status
    end
    complete_hook_eo = @cfunction($complete_eo, Cuint, (Ptr{Cvoid}, Cint, Ptr{Cint}, Ptr{Cint}))
    enter_hook_eo = @cfunction($enter_eo, Cuint, (Ptr{Cvoid},))
    get_hook_eo = @cfunction($get_real_eo, Cuint, (Ptr{Cvoid}, Ptr{UInt32}, Csize_t, Ptr{Cdouble}))
    orig_comp_eo = fmu_eo.cCompletedIntegratorStep
    fmu_eo.cCompletedIntegratorStep = Base.unsafe_convert(Ptr{Cvoid}, complete_hook_eo)
    fmu_eo.cEnterEventMode = Base.unsafe_convert(Ptr{Cvoid}, enter_hook_eo)
    fmu_eo.cGetReal = Base.unsafe_convert(Ptr{Cvoid}, get_hook_eo)
    GC.@preserve complete_hook_eo enter_hook_eo get_hook_eo begin
        try
            sys_eo = adder_system(fmu_eo, :ME)
            prob_eo = ODEProblem(sys_eo, [sys_eo.adder.c => 0.0], (0.0, 0.05))
            it_eo = init(prob_eo, Tsit5(); dt = 0.01, adaptive = false)
            step!(it_eo, 0.01, true)
            i_pre_eo = findfirst(==(0.01), it_eo.sol.t)
            i_post_eo = findlast(==(0.01), it_eo.sol.t)
            @test i_pre_eo !== nothing && i_post_eo !== nothing && i_pre_eo < i_post_eo
            @test it_eo.sol[sys_eo.adder.out2, i_pre_eo] ≈ 0.08
            @test it_eo.sol(0.01; idxs = sys_eo.adder.out2, continuity = :left) ≈ 0.08
            @test it_eo.sol[sys_eo.adder.out2, i_post_eo] ≈ 100.08
            @test it_eo.sol(0.01; idxs = sys_eo.adder.out2, continuity = :right) ≈ 100.08
            @test SciMLBase.successful_retcode(solve!(it_eo))
            @test isempty(fmu_eo.components)
        finally
            fmu_eo.cCompletedIntegratorStep = orig_comp_eo
            fmu_eo.cEnterEventMode = orig_enter_eo
            fmu_eo.cGetReal = orig_get_eo
        end
    end

    # Coupled sibling ME FMUs: clocked-discrete-dependent output read at it.t == 1.0 under save_discretes = false throws
    it_ms_nd = init(prob_ms, Tsit5(); dt = 0.25, adaptive = false, save_discretes = false)
    step!(it_ms_nd, 1.0, true)
    i_pre_mnd = findfirst(==(1.0), it_ms_nd.sol.t)
    i_post_mnd = findlast(==(1.0), it_ms_nd.sol.t)
    @test i_pre_mnd !== nothing && i_post_mnd !== nothing && i_pre_mnd < i_post_mnd
    @test_throws ArgumentError it_ms_nd.sol[sys_ms.add_ms.out, i_pre_mnd]
    @test_throws r"none of its values were saved" it_ms_nd.sol(1.0; idxs = sys_ms.add_ms.out, continuity = :left)
    @test SciMLBase.successful_retcode(solve!(it_ms_nd))
    @test isempty(fmu_st_ms.components)
    @test isempty(fmu_ad_ms.components)

    fmu_st_msp = loadFMU("Stair", "ModelicaReferenceFMUs", "0.0.39", "2.0"; type = :ME)
    fmu_ad_msp = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named st_msp = MTK.FMIComponent(Val(2); fmu = fmu_st_msp, type = :ME)
    @named add_msp = MTK.FMIComponent(Val(2); fmu = fmu_ad_msp, type = :ME)
    @parameters p_msp = 1.0
    @mtkcompile sys_msp = System([add_msp.a ~ st_msp.counter + p_msp, add_msp.b ~ 0.0], t; systems = [add_msp, st_msp])
    prob_msp = ODEProblem(sys_msp, [sys_msp.add_msp.c => 0.0, sys_msp.add_msp.value => 0.0], (0.0, 1.5))
    it_msp = init(prob_msp, Tsit5(); dt = 0.25, adaptive = false)
    step!(it_msp, 1.0, true)
    i_pre_msp = findfirst(==(1.0), it_msp.sol.t)
    i_post_msp = findlast(==(1.0), it_msp.sol.t)
    @test i_pre_msp !== nothing && i_post_msp !== nothing && i_pre_msp < i_post_msp
    MTKBase.setp(sys_msp, p_msp)(it_msp, 9.0)
    @test it_msp.sol[sys_msp.add_msp.out, i_pre_msp] ≈ 2.0
    @test it_msp.sol(1.0; idxs = sys_msp.add_msp.out, continuity = :left) ≈ 2.0
    @test it_msp.sol[sys_msp.add_msp.out, i_post_msp] ≈ 3.0
    @test SciMLBase.successful_retcode(solve!(it_msp))
    @test isempty(fmu_st_msp.components)
    @test isempty(fmu_ad_msp.components)

    # Throwing second callback initialize hook clears pending_preinit so the next smooth solve stays clean
    fmu_ih = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named add_ih = MTK.FMIComponent(Val(2); fmu = fmu_ih, type = :ME)
    @parameters p_ih = 1.0
    @mtkcompile sys_ih = System([add_ih.a ~ p_ih, add_ih.b ~ 0.0], t; systems = [add_ih])
    set_p_ih! = MTKBase.setp(sys_ih, p_ih)
    cb1_ih = DiscreteCallback(
        (u, tv, integ) -> false, integ -> nothing;
        initialize = (cb, u, tv, integ) -> set_p_ih!(integ, 5.0)
    )
    cb2_ih = DiscreteCallback(
        (u, tv, integ) -> false, integ -> nothing;
        initialize = (cb, u, tv, integ) -> error("boom init")
    )
    prob_ih = ODEProblem(sys_ih, [sys_ih.add_ih.c => 0.0, sys_ih.add_ih.value => 0.0], (0.0, 0.04))
    @test_throws ErrorException("boom init") solve(
        prob_ih, Tsit5(); dt = 0.01, adaptive = false,
        callback = SciMLBase.CallbackSet(cb1_ih, cb2_ih),
        alias = SciMLBase.ODEAliasSpecifier(; alias_p = false)
    )
    @test MTK.getp(sys_ih, sys_ih.add_ih.wrapper)(prob_ih).pending_preinit === nothing
    @test isempty(fmu_ih.components)
    sol_ih = solve(prob_ih, Tsit5(); dt = 0.01, adaptive = false)
    @test SciMLBase.successful_retcode(sol_ih)
    @test sol_ih[sys_ih.add_ih.out][1] ≈ 1.0
    @test isempty(fmu_ih.components)
    @test sol_ih(0.015; idxs = sys_ih.add_ih.out) ≈ 1.0
    @test isempty(fmu_ih.components)

    # Finalized single-slot save_discretes = true solve restarted at same t0 with erase_sol = false
    fmu_rs = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named add_rs = MTK.FMIComponent(Val(2); fmu = fmu_rs, type = :ME)
    @parameters p_rs = 1.0
    @mtkcompile sys_rs = System([add_rs.a ~ p_rs, add_rs.b ~ 0.0], t; systems = [add_rs])
    prob_rs = ODEProblem(sys_rs, [sys_rs.add_rs.c => 0.0, sys_rs.add_rs.value => 0.0], (0.0, 0.04))
    it_rs = init(
        prob_rs, Tsit5(); dt = 0.01, adaptive = false,
        save_everystep = false, save_end = false, save_discretes = true
    )
    sol_rs1 = solve!(it_rs)
    @test SciMLBase.successful_retcode(sol_rs1)
    @test length(sol_rs1.t) == 1
    MTKBase.setp(sys_rs, p_rs)(it_rs, 5.0)
    SciMLBase.reinit!(it_rs, copy(it_rs.u); t0 = 0.0, tf = 0.04, erase_sol = false)
    SciMLBase.savevalues!(it_rs, true)
    sol_rs2 = solve!(it_rs)
    @test SciMLBase.successful_retcode(sol_rs2)
    @test length(sol_rs2.t) == 2
    @test sol_rs2[sys_rs.add_rs.out, 1] ≈ 1.0
    @test sol_rs2[sys_rs.add_rs.out, 2] ≈ 5.0
    @test isempty(fmu_rs.components)

    # Multi-FMU sibling init failure after mutating startup callback clears uninitialized sibling pending_preinit
    fmu_s1 = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    fmu_s2 = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    orig_enter_init_s1 = fmu_s1.cEnterInitializationMode
    function fail_enter_init_s1(instance)
        return Cuint(FMI.fmi2StatusError)
    end
    fail_hook_s1 = @cfunction($fail_enter_init_s1, Cuint, (Ptr{Cvoid},))
    fmu_s1.cEnterInitializationMode = Base.unsafe_convert(Ptr{Cvoid}, fail_hook_s1)
    @named add_s1 = MTK.FMIComponent(Val(2); fmu = fmu_s1, type = :ME)
    @named add_s2 = MTK.FMIComponent(Val(2); fmu = fmu_s2, type = :ME)
    @parameters p_s = 1.0
    @mtkcompile sys_s = System([add_s1.a ~ p_s, add_s1.b ~ 0.0, add_s2.a ~ p_s, add_s2.b ~ 0.0], t; systems = [add_s1, add_s2])
    set_p_s! = MTKBase.setp(sys_s, p_s)
    cb_s = DiscreteCallback(
        (u, tv, integ) -> false, integ -> nothing;
        initialize = (cb, u, tv, integ) -> set_p_s!(integ, 5.0)
    )
    prob_s = ODEProblem(
        sys_s,
        [sys_s.add_s1.c => 0.0, sys_s.add_s1.value => 0.0, sys_s.add_s2.c => 0.0, sys_s.add_s2.value => 0.0],
        (0.0, 0.04)
    )
    GC.@preserve fail_hook_s1 begin
        try
            @test_throws r"FMU Error in fmi2EnterInitializationMode" solve(
                prob_s, Tsit5(); dt = 0.01, adaptive = false,
                callback = cb_s, alias = SciMLBase.ODEAliasSpecifier(; alias_p = false)
            )
            @test MTK.getp(sys_s, sys_s.add_s2.wrapper)(prob_s).pending_preinit === nothing
            @test isempty(fmu_s1.components)
            @test isempty(fmu_s2.components)
        finally
            fmu_s1.cEnterInitializationMode = orig_enter_init_s1
        end
    end
    sol_s_ok = solve(prob_s, Tsit5(); dt = 0.01, adaptive = false)
    @test SciMLBase.successful_retcode(sol_s_ok)
    @test sol_s_ok[sys_s.add_s2.out][1] ≈ 1.0
    @test isempty(fmu_s1.components)
    @test isempty(fmu_s2.components)
    @test sol_s_ok(0.015; idxs = sys_s.add_s2.out) ≈ 1.0
    @test isempty(fmu_s1.components)
    @test isempty(fmu_s2.components)

    # Eventful FMU termination on the second step preserves saved state-dependent output snapshots
    fmu_t2 = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    completed_t2 = Ref(0)
    orig_comp_t2 = fmu_t2.cCompletedIntegratorStep
    function complete_t2(instance, no_reset, event, terminate)
        completed_t2[] += 1
        unsafe_store!(event, Cint(0))
        unsafe_store!(terminate, Cint(completed_t2[] == 2))
        return zero(Cuint)
    end
    comp_hook_t2 = @cfunction($complete_t2, Cuint, (Ptr{Cvoid}, Cint, Ptr{Cint}, Ptr{Cint}))
    fmu_t2.cCompletedIntegratorStep = Base.unsafe_convert(Ptr{Cvoid}, comp_hook_t2)
    GC.@preserve comp_hook_t2 begin
        try
            @named add_t2 = MTK.FMIComponent(Val(2); fmu = fmu_t2, type = :ME)
            @discretes d_t2(t) = 1.0
            @mtkcompile sys_t2 = System(
                [add_t2.a ~ d_t2, add_t2.b ~ 0.0], t; systems = [add_t2],
                discrete_events = [
                    [0.01] => MTKBase.ImperativeAffect((m, o, ctx, integ) -> (; d_t2 = 2.0); modified = (; d_t2)),
                ]
            )
            prob_t2 = ODEProblem(sys_t2, [sys_t2.add_t2.c => 0.0, sys_t2.add_t2.value => 0.0], (0.0, 0.05))
            sol_t2 = solve(prob_t2, Tsit5(); dt = 0.01, adaptive = false)
            @test sol_t2.retcode == SciMLBase.ReturnCode.Terminated
            @test sol_t2.t[end] ≈ 0.02
            @test sol_t2(0.01; idxs = sys_t2.add_t2.out2, continuity = :left) ≈ 0.02
            @test sol_t2(0.02; idxs = sys_t2.add_t2.out2) ≈ 0.06
            @test sol_t2[sys_t2.add_t2.out2][end] ≈ 0.06
            @test_throws r"FMI.*snapshot" sol_t2(0.015; idxs = sys_t2.add_t2.out2)
            @test isempty(fmu_t2.components)
        finally
            fmu_t2.cCompletedIntegratorStep = orig_comp_t2
        end
    end

    # Manual savevalues! after out-of-callback setp splits pre/post slots (smooth and eventful)
    fmu_msv = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named add_msv = MTK.FMIComponent(Val(2); fmu = fmu_msv, type = :ME)
    @parameters p_msv = 1.0
    @discretes d_msv(t) = 0.0
    @mtkcompile sys_msv = System(
        [add_msv.a ~ p_msv + d_msv, add_msv.b ~ 0.0], t; systems = [add_msv],
        discrete_events = [
            [0.1] => MTKBase.ImperativeAffect((m, o, ctx, integ) -> (; d_msv = 1.0); modified = (; d_msv)),
        ]
    )
    prob_msv = ODEProblem(sys_msv, [sys_msv.add_msv.c => 0.0, sys_msv.add_msv.value => 0.0], (0.0, 0.05))
    it_msv = init(prob_msv, Tsit5(); dt = 0.01, adaptive = false)
    step!(it_msv, 0.02, true)
    MTKBase.setp(sys_msv, p_msv)(it_msv, 5.0)
    SciMLBase.savevalues!(it_msv, true)
    sol_msv = solve!(it_msv)
    @test SciMLBase.successful_retcode(sol_msv)
    @test sol_msv[sys_msv.add_msv.out, 1] ≈ 1.0
    @test sol_msv[sys_msv.add_msv.out, 2] ≈ 1.0
    @test sol_msv[sys_msv.add_msv.out, 3] ≈ 1.0
    @test sol_msv[sys_msv.add_msv.out, 4] ≈ 5.0
    @test sol_msv(0.02; idxs = sys_msv.add_msv.out, continuity = :left) ≈ 1.0
    @test sol_msv(0.02; idxs = sys_msv.add_msv.out, continuity = :right) ≈ 5.0
    @test sol_msv[sys_msv.add_msv.out][end] ≈ 5.0
    @test isempty(fmu_msv.components)

    fmu_msve = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named add_msve = MTK.FMIComponent(Val(2); fmu = fmu_msve, type = :ME)
    @parameters p_msve = 1.0
    @discretes d_msve(t) = 0.0
    @mtkcompile sys_msve = System(
        [add_msve.a ~ p_msve + d_msve, add_msve.b ~ 0.0], t; systems = [add_msve],
        discrete_events = [
            [0.01] => MTKBase.ImperativeAffect((m, o, ctx, integ) -> (; d_msve = 1.0); modified = (; d_msve)),
        ]
    )
    prob_msve = ODEProblem(sys_msve, [sys_msve.add_msve.c => 0.0, sys_msve.add_msve.value => 0.0], (0.0, 0.05))
    it_msve = init(prob_msve, Tsit5(); dt = 0.01, adaptive = false)
    step!(it_msve, 0.03, true)
    MTKBase.setp(sys_msve, p_msve)(it_msve, 5.0)
    SciMLBase.savevalues!(it_msve, true)
    i_02_mid = findfirst(==(0.02), it_msve.sol.t)
    i_pre_mid = findfirst(==(0.03), it_msve.sol.t)
    i_post_mid = findlast(==(0.03), it_msve.sol.t)
    @test i_02_mid !== nothing && i_pre_mid !== nothing && i_post_mid !== nothing && i_pre_mid < i_post_mid
    @test it_msve.sol[sys_msve.add_msve.out, i_02_mid] ≈ 2.0
    @test it_msve.sol[sys_msve.add_msve.out, i_pre_mid] ≈ 2.0
    @test it_msve.sol[sys_msve.add_msve.out, i_post_mid] ≈ 6.0
    @test it_msve.sol(0.03; idxs = sys_msve.add_msve.out, continuity = :left) ≈ 2.0
    @test it_msve.sol(0.03; idxs = sys_msve.add_msve.out, continuity = :right) ≈ 6.0
    sol_msve = solve!(it_msve)
    @test SciMLBase.successful_retcode(sol_msve)
    i_02_end = findfirst(==(0.02), sol_msve.t)
    i_pre_end = findfirst(==(0.03), sol_msve.t)
    i_post_end = findlast(==(0.03), sol_msve.t)
    @test sol_msve[sys_msve.add_msve.out, i_02_end] ≈ 2.0
    @test sol_msve[sys_msve.add_msve.out, i_pre_end] ≈ 2.0
    @test sol_msve[sys_msve.add_msve.out, i_post_end] ≈ 6.0
    @test sol_msve(0.03; idxs = sys_msve.add_msve.out, continuity = :left) ≈ 2.0
    @test sol_msve(0.03; idxs = sys_msve.add_msve.out, continuity = :right) ≈ 6.0
    @test isempty(fmu_msve.components)

    # Manual savevalues! under save_everystep = false disambiguates slot before a subsequent setp
    fmu_msv2 = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named add_msv2 = MTK.FMIComponent(Val(2); fmu = fmu_msv2, type = :ME)
    @parameters p_msv2 = 1.0
    @discretes d_msv2(t) = 0.0
    @mtkcompile sys_msv2 = System(
        [add_msv2.a ~ p_msv2 + d_msv2, add_msv2.b ~ 0.0], t; systems = [add_msv2],
        discrete_events = [
            [0.1] => MTKBase.ImperativeAffect((m, o, ctx, integ) -> (; d_msv2 = 1.0); modified = (; d_msv2)),
        ]
    )
    prob_msv2 = ODEProblem(sys_msv2, [sys_msv2.add_msv2.c => 0.0, sys_msv2.add_msv2.value => 0.0], (0.0, 0.05))
    it_msv2 = init(prob_msv2, Tsit5(); dt = 0.01, adaptive = false, save_everystep = false)
    step!(it_msv2, 0.02, true)
    MTKBase.setp(sys_msv2, p_msv2)(it_msv2, 5.0)
    SciMLBase.savevalues!(it_msv2, true)
    MTKBase.setp(sys_msv2, p_msv2)(it_msv2, 9.0)
    @test it_msv2.sol[sys_msv2.add_msv2.out, 2] ≈ 5.0
    @test it_msv2.sol(0.02; idxs = sys_msv2.add_msv2.out, continuity = :left) ≈ 5.0
    sol_msv2 = solve!(it_msv2)
    @test SciMLBase.successful_retcode(sol_msv2)
    @test sol_msv2[sys_msv2.add_msv2.out, 1] ≈ 1.0
    @test sol_msv2[sys_msv2.add_msv2.out, 2] ≈ 5.0
    @test sol_msv2[sys_msv2.add_msv2.out][end] ≈ 9.0
    @test isempty(fmu_msv2.components)

    # Failed reinit!(; erase_sol = false) clears retained_restart before reinit!(; erase_sol = true)
    fmu_rf1 = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named add_rf1 = MTK.FMIComponent(Val(2); fmu = fmu_rf1, type = :ME)
    @parameters p_rf1 = 1.0
    @mtkcompile sys_rf1 = System([add_rf1.a ~ p_rf1, add_rf1.b ~ 0.0], t; systems = [add_rf1])
    fail_reinit_rf1 = Ref(false)
    cb_rf1 = DiscreteCallback(
        (u, tv, integ) -> false, integ -> nothing;
        initialize = (cb, u, tv, integ) -> (fail_reinit_rf1[] && error("boom reinit"); nothing)
    )
    prob_rf1 = ODEProblem(sys_rf1, [sys_rf1.add_rf1.c => 0.0, sys_rf1.add_rf1.value => 0.0], (0.0, 0.04))
    it_rf1 = init(prob_rf1, Tsit5(); dt = 0.01, adaptive = false, callback = cb_rf1)
    @test SciMLBase.successful_retcode(solve!(it_rf1))
    fail_reinit_rf1[] = true
    @test_throws ErrorException("boom reinit") SciMLBase.reinit!(
        it_rf1, copy(it_rf1.u); t0 = 0.0, tf = 0.04, erase_sol = false
    )
    fail_reinit_rf1[] = false
    MTKBase.setp(sys_rf1, p_rf1)(it_rf1, 5.0)
    SciMLBase.reinit!(it_rf1, copy(it_rf1.u); t0 = 0.0, tf = 0.04, erase_sol = true)
    sol_rf1 = solve!(it_rf1)
    @test SciMLBase.successful_retcode(sol_rf1)
    @test sol_rf1[sys_rf1.add_rf1.out][1] ≈ 5.0
    @test isempty(fmu_rf1.components)
    @test sol_rf1(0.015; idxs = sys_rf1.add_rf1.out) ≈ 5.0

    fmu_r1 = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    fmu_r2 = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named add_r1 = MTK.FMIComponent(Val(2); fmu = fmu_r1, type = :ME)
    @named add_r2 = MTK.FMIComponent(Val(2); fmu = fmu_r2, type = :ME)
    @parameters p_r = 1.0
    @mtkcompile sys_r = System([add_r1.a ~ p_r, add_r1.b ~ 0.0, add_r2.a ~ p_r, add_r2.b ~ 0.0], t; systems = [add_r1, add_r2])
    prob_r = ODEProblem(
        sys_r,
        [sys_r.add_r1.c => 0.0, sys_r.add_r1.value => 0.0, sys_r.add_r2.c => 0.0, sys_r.add_r2.value => 0.0],
        (0.0, 0.04)
    )
    it_r = init(prob_r, Tsit5(); dt = 0.01, adaptive = false)
    @test SciMLBase.successful_retcode(solve!(it_r))
    orig_enter_init_r1 = fmu_r1.cEnterInitializationMode
    function fail_enter_init_r1(instance)
        return Cuint(FMI.fmi2StatusError)
    end
    fail_hook_r1 = @cfunction($fail_enter_init_r1, Cuint, (Ptr{Cvoid},))
    fmu_r1.cEnterInitializationMode = Base.unsafe_convert(Ptr{Cvoid}, fail_hook_r1)
    GC.@preserve fail_hook_r1 begin
        try
            @test_throws r"FMU Error in fmi2EnterInitializationMode" SciMLBase.reinit!(
                it_r, copy(it_r.u); t0 = 0.0, tf = 0.04, erase_sol = false
            )
        finally
            fmu_r1.cEnterInitializationMode = orig_enter_init_r1
        end
    end
    MTKBase.setp(sys_r, p_r)(it_r, 5.0)
    SciMLBase.reinit!(it_r, copy(it_r.u); t0 = 0.0, tf = 0.04, erase_sol = true)
    sol_r2 = solve!(it_r)
    @test SciMLBase.successful_retcode(sol_r2)
    @test sol_r2[sys_r.add_r2.out][1] ≈ 5.0
    @test isempty(fmu_r1.components)
    @test isempty(fmu_r2.components)
    @test sol_r2(0.015; idxs = sys_r.add_r2.out) ≈ 5.0

    # FMI 2 fmi2StatusError outside Initialization Mode skips fmi2Terminate and frees the instance
    fmu_e2 = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    failed_e2 = Ref{Ptr{Cvoid}}(C_NULL)
    orig_comp_e2 = fmu_e2.cCompletedIntegratorStep
    orig_term_e2 = fmu_e2.cTerminate
    orig_free_e2 = fmu_e2.cFreeInstance
    freed_e2 = Ref(0)
    terminated_e2 = Ref(0)
    function completed_e2(instance, no_reset, event, terminate)
        failed_e2[] = instance
        return Cuint(FMI.fmi2StatusError)
    end
    function terminate_e2(instance)
        instance == failed_e2[] && (terminated_e2[] += 1)
        return ccall(orig_term_e2, Cuint, (Ptr{Cvoid},), instance)
    end
    function free_e2(instance)
        instance == failed_e2[] && (freed_e2[] += 1)
        return ccall(orig_free_e2, Cvoid, (Ptr{Cvoid},), instance)
    end
    comp_hook_e2 = @cfunction($completed_e2, Cuint, (Ptr{Cvoid}, Cint, Ptr{Cint}, Ptr{Cint}))
    term_hook_e2 = @cfunction($terminate_e2, Cuint, (Ptr{Cvoid},))
    free_hook_e2 = @cfunction($free_e2, Cvoid, (Ptr{Cvoid},))
    fmu_e2.cCompletedIntegratorStep = Base.unsafe_convert(Ptr{Cvoid}, comp_hook_e2)
    fmu_e2.cTerminate = Base.unsafe_convert(Ptr{Cvoid}, term_hook_e2)
    fmu_e2.cFreeInstance = Base.unsafe_convert(Ptr{Cvoid}, free_hook_e2)
    GC.@preserve comp_hook_e2 term_hook_e2 free_hook_e2 begin
        try
            sys_e2 = adder_system(fmu_e2, :ME)
            prob_e2 = ODEProblem(sys_e2, [sys_e2.adder.c => 0.0], (0.0, 0.02))
            @test_throws r"FMU Error in fmi2CompletedIntegratorStep: status 3" solve(prob_e2, Tsit5(); dt = 0.01, adaptive = false)
            @test failed_e2[] != C_NULL
            @test terminated_e2[] == 0
            @test freed_e2[] == 1
            @test isempty(fmu_e2.components)
        finally
            fmu_e2.cCompletedIntegratorStep = orig_comp_e2
            fmu_e2.cTerminate = orig_term_e2
            fmu_e2.cFreeInstance = orig_free_e2
        end
    end

    # Mixed CS + ME: throwing callback initialize hook releases already-initialized CS sibling
    fmu_cs_ih = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :CS)
    fmu_me_ih = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named cs_ih = MTK.FMIComponent(Val(2); fmu = fmu_cs_ih, type = :CS, communication_step_size = 0.01)
    @named me_ih = MTK.FMIComponent(Val(2); fmu = fmu_me_ih, type = :ME)
    @mtkcompile sys_mix_ih = System(
        [cs_ih.a ~ 1.0, cs_ih.b ~ 0.0, me_ih.a ~ 1.0, me_ih.b ~ 0.0], t;
        systems = [cs_ih, me_ih]
    )
    prob_mix_ih = ODEProblem(
        sys_mix_ih,
        [sys_mix_ih.cs_ih.c => 0.0, sys_mix_ih.cs_ih.value => 0.0, sys_mix_ih.me_ih.c => 0.0, sys_mix_ih.me_ih.value => 0.0],
        (0.0, 0.04)
    )
    cs_was_live = Ref(false)
    cb_mix_ih = DiscreteCallback(
        (u, tv, integ) -> false, integ -> nothing;
        initialize = (cb, u, tv, integ) -> begin
            cs_was_live[] = !isempty(fmu_cs_ih.components)
            error("boom mixed init")
        end
    )
    @test_throws ErrorException("boom mixed init") solve(
        prob_mix_ih, Tsit5(); dt = 0.01, adaptive = false, callback = cb_mix_ih
    )
    @test cs_was_live[]
    @test isempty(fmu_cs_ih.components)
    @test isempty(fmu_me_ih.components)

    # Stepped single-ME-FMU integrator throwing during reinit! releases instance and clears in_solve
    fmu_sr = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named add_sr = MTK.FMIComponent(Val(2); fmu = fmu_sr, type = :ME)
    @parameters p_sr = 1.0
    @mtkcompile sys_sr = System([add_sr.a ~ p_sr, add_sr.b ~ 0.0], t; systems = [add_sr])
    fail_sr = Ref(false)
    cb_sr = DiscreteCallback(
        (u, tv, integ) -> false, integ -> nothing;
        initialize = (cb, u, tv, integ) -> (fail_sr[] && error("boom stepped reinit"); nothing)
    )
    prob_sr = ODEProblem(sys_sr, [sys_sr.add_sr.c => 0.0, sys_sr.add_sr.value => 0.0], (0.0, 0.04))
    it_sr = init(prob_sr, Tsit5(); dt = 0.01, adaptive = false, callback = cb_sr)
    step!(it_sr, 0.01, true)
    @test !isempty(fmu_sr.components)
    fail_sr[] = true
    @test_throws ErrorException("boom stepped reinit") SciMLBase.reinit!(
        it_sr, copy(it_sr.u); t0 = 0.0, tf = 0.04, erase_sol = true
    )
    @test isempty(fmu_sr.components)
    @test !MTK.getp(sys_sr, sys_sr.add_sr.wrapper)(it_sr).in_solve

    # Coincident host callback + completed_step! termination at t = 0.02 preserves left/right/end values
    for save_discretes in (true, false)
        fmu_tc = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
        completed_tc = Ref(0)
        orig_comp_tc = fmu_tc.cCompletedIntegratorStep
        function complete_tc(instance, no_reset, event, terminate)
            completed_tc[] += 1
            unsafe_store!(event, Cint(0))
            unsafe_store!(terminate, Cint(completed_tc[] == 2))
            return zero(Cuint)
        end
        comp_hook_tc = @cfunction($complete_tc, Cuint, (Ptr{Cvoid}, Cint, Ptr{Cint}, Ptr{Cint}))
        fmu_tc.cCompletedIntegratorStep = Base.unsafe_convert(Ptr{Cvoid}, comp_hook_tc)
        GC.@preserve comp_hook_tc begin
            try
                @named add_tc = MTK.FMIComponent(Val(2); fmu = fmu_tc, type = :ME)
                @discretes d_tc(t) = 1.0
                @mtkcompile sys_tc = System(
                    [add_tc.a ~ d_tc, add_tc.b ~ 0.0], t; systems = [add_tc],
                    discrete_events = [
                        [0.02] => MTKBase.ImperativeAffect((m, o, ctx, integ) -> (; d_tc = 5.0); modified = (; d_tc)),
                    ]
                )
                prob_tc = ODEProblem(sys_tc, [sys_tc.add_tc.c => 0.0, sys_tc.add_tc.value => 0.0], (0.0, 0.05))
                sol_tc = solve(prob_tc, Tsit5(); dt = 0.01, adaptive = false, save_discretes)
                @test sol_tc.retcode == SciMLBase.ReturnCode.Terminated
                if save_discretes
                    @test sol_tc(0.02; idxs = sys_tc.add_tc.out, continuity = :left) ≈ 1.0
                    @test sol_tc(0.02; idxs = sys_tc.add_tc.out, continuity = :right) ≈ 5.0
                    @test sol_tc[sys_tc.add_tc.out][end] ≈ 5.0
                else
                    @test_throws r"none of its values were saved" sol_tc(0.02; idxs = sys_tc.add_tc.out, continuity = :left)
                    @test_throws ArgumentError sol_tc[sys_tc.add_tc.out][end]
                end
                @test isempty(fmu_tc.components)
            finally
                fmu_tc.cCompletedIntegratorStep = orig_comp_tc
            end
        end
    end

    # Coincident host parameter callback + completed_step! termination under save_discretes = false
    fmu_tcp = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    completed_tcp = Ref(0)
    orig_comp_tcp = fmu_tcp.cCompletedIntegratorStep
    function complete_tcp(instance, no_reset, event, terminate)
        completed_tcp[] += 1
        unsafe_store!(event, Cint(0))
        unsafe_store!(terminate, Cint(completed_tcp[] == 2))
        return zero(Cuint)
    end
    comp_hook_tcp = @cfunction($complete_tcp, Cuint, (Ptr{Cvoid}, Cint, Ptr{Cint}, Ptr{Cint}))
    fmu_tcp.cCompletedIntegratorStep = Base.unsafe_convert(Ptr{Cvoid}, comp_hook_tcp)
    GC.@preserve comp_hook_tcp begin
        try
            @named add_tcp = MTK.FMIComponent(Val(2); fmu = fmu_tcp, type = :ME)
            @parameters p_tcp = 1.0
            @mtkcompile sys_tcp = System([add_tcp.a ~ p_tcp, add_tcp.b ~ 0.0], t; systems = [add_tcp])
            set_p_tcp! = MTKBase.setp(sys_tcp, p_tcp)
            cb_tcp = PresetTimeCallback([0.02], integ -> set_p_tcp!(integ, 5.0))
            prob_tcp = ODEProblem(
                sys_tcp, [sys_tcp.add_tcp.c => 0.0, sys_tcp.add_tcp.value => 0.0], (0.0, 0.05);
                callback = cb_tcp
            )
            sol_tcp = solve(prob_tcp, Tsit5(); dt = 0.01, adaptive = false, save_discretes = false)
            @test sol_tcp.retcode == SciMLBase.ReturnCode.Terminated
            @test sol_tcp(0.02; idxs = sys_tcp.add_tcp.out, continuity = :left) ≈ 1.0
            @test sol_tcp(0.02; idxs = sys_tcp.add_tcp.out, continuity = :right) ≈ 5.0
            @test sol_tcp[sys_tcp.add_tcp.out][end] ≈ 5.0
            @test isempty(fmu_tcp.components)
        finally
            fmu_tcp.cCompletedIntegratorStep = orig_comp_tcp
        end
    end

    # Coincident host callback + leave_event_mode! termination at t = 0.02 preserves left/right/end values
    fmu_te = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    completed_te = Ref(0)
    term_pending_te = Ref(false)
    orig_comp_te = fmu_te.cCompletedIntegratorStep
    orig_update_te = fmu_te.cNewDiscreteStates
    function complete_te(instance, no_reset, event, terminate)
        completed_te[] += 1
        should_enter = completed_te[] == 2
        should_enter && (term_pending_te[] = true)
        unsafe_store!(event, Cint(should_enter))
        unsafe_store!(terminate, Cint(0))
        return zero(Cuint)
    end
    function update_te(instance, info)
        status = ccall(orig_update_te, Cuint, (Ptr{Cvoid}, Ptr{Cvoid}), instance, info)
        if term_pending_te[]
            # terminateSimulation is the second fmi2Boolean in fmi2EventInfo.
            unsafe_store!(Ptr{Cint}(info), 1, 2)
            term_pending_te[] = false
        end
        return status
    end
    comp_hook_te = @cfunction($complete_te, Cuint, (Ptr{Cvoid}, Cint, Ptr{Cint}, Ptr{Cint}))
    update_hook_te = @cfunction($update_te, Cuint, (Ptr{Cvoid}, Ptr{Cvoid}))
    fmu_te.cCompletedIntegratorStep = Base.unsafe_convert(Ptr{Cvoid}, comp_hook_te)
    fmu_te.cNewDiscreteStates = Base.unsafe_convert(Ptr{Cvoid}, update_hook_te)
    GC.@preserve comp_hook_te update_hook_te begin
        try
            @named add_te = MTK.FMIComponent(Val(2); fmu = fmu_te, type = :ME)
            @discretes d_te(t) = 1.0
            @mtkcompile sys_te = System(
                [add_te.a ~ d_te, add_te.b ~ 0.0], t; systems = [add_te],
                discrete_events = [
                    [0.02] => MTKBase.ImperativeAffect((m, o, ctx, integ) -> (; d_te = 5.0); modified = (; d_te)),
                ]
            )
            prob_te = ODEProblem(sys_te, [sys_te.add_te.c => 0.0, sys_te.add_te.value => 0.0], (0.0, 0.05))
            sol_te = solve(prob_te, Tsit5(); dt = 0.01, adaptive = false)
            @test sol_te.retcode == SciMLBase.ReturnCode.Terminated
            @test sol_te(0.02; idxs = sys_te.add_te.out, continuity = :left) ≈ 1.0
            @test sol_te(0.02; idxs = sys_te.add_te.out, continuity = :right) ≈ 5.0
            @test sol_te[sys_te.add_te.out][end] ≈ 5.0
            @test isempty(fmu_te.components)
        finally
            fmu_te.cCompletedIntegratorStep = orig_comp_te
            fmu_te.cNewDiscreteStates = orig_update_te
        end
    end

    # Multistep FBDF with callback clearing derivative_discontinuity! after parameter mutation
    fmu_fb = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named add_fb = MTK.FMIComponent(Val(2); fmu = fmu_fb, type = :ME)
    @parameters p_fb = 1.0
    @variables y_fb(t) = 0.0
    @mtkcompile sys_fb = System(
        [add_fb.a ~ p_fb, add_fb.b ~ 0.0, D(y_fb) ~ add_fb.out], t; systems = [add_fb]
    )
    prob_fb = ODEProblem(
        sys_fb, [sys_fb.add_fb.c => 0.0, sys_fb.add_fb.value => 0.0], (0.0, 0.05)
    )
    cb_fb = DiscreteCallback(
        (u, tv, integ) -> tv == 0.02,
        integ -> begin
            integ.ps[sys_fb.p_fb] = 5.0
            SciMLBase.derivative_discontinuity!(integ, false)
        end
    )
    sol_fb = solve(
        prob_fb, FBDF(autodiff = AutoFiniteDiff()); callback = cb_fb, tstops = [0.02]
    )
    @test SciMLBase.successful_retcode(sol_fb)
    @test sol_fb[sys_fb.add_fb.out][1] ≈ 1.0
    @test sol_fb(0.02; idxs = sys_fb.add_fb.out, continuity = :left) ≈ 1.0
    @test sol_fb(0.02; idxs = sys_fb.add_fb.out, continuity = :right) ≈ 5.0
    @test sol_fb[sys_fb.add_fb.out][end] ≈ 5.0
    @test sol_fb[sys_fb.y_fb][end] ≈ 0.17 atol = 1.0e-4
    @test isempty(fmu_fb.components)

    # Single-ME-FMU throwing cb.initialize cleans up its own unowned out-of-solve instance
    fmu_pi2 = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named add_pi2 = MTK.FMIComponent(Val(2); fmu = fmu_pi2, type = :ME)
    @mtkcompile sys_pi2 = System([add_pi2.a ~ 1.0, add_pi2.b ~ 0.0], t; systems = [add_pi2])
    prob_pi2 = ODEProblem(
        sys_pi2, [sys_pi2.add_pi2.c => 0.0, sys_pi2.add_pi2.value => 0.0], (0.0, 0.04)
    )
    sol_pi2 = solve(prob_pi2, Tsit5(); dt = 0.01, adaptive = false)
    @test SciMLBase.successful_retcode(sol_pi2)
    @test sol_pi2(0.015; idxs = sys_pi2.add_pi2.out) ≈ 1.0
    @test isempty(fmu_pi2.components)
    SciMLBase.isinplace(prob_pi2) ?
        prob_pi2.f(similar(prob_pi2.u0), prob_pi2.u0, prob_pi2.p, 0.0) :
        prob_pi2.f(prob_pi2.u0, prob_pi2.p, 0.0)
    @test !isempty(fmu_pi2.components)
    pi2_was_live = Ref(false)
    cb_pi2 = DiscreteCallback(
        (u, tv, integ) -> false, integ -> nothing;
        initialize = (cb, u, tv, integ) -> begin
            pi2_was_live[] = !isempty(fmu_pi2.components)
            error("boom pre-init")
        end
    )
    @test_throws ErrorException("boom pre-init") solve(
        prob_pi2, Tsit5(); dt = 0.01, adaptive = false, callback = cb_pi2
    )
    @test pi2_was_live[]
    @test isempty(fmu_pi2.components)

    # Coupled sibling ME FMUs stepped to t == 1.0 under CVODE_BDF
    fmu_st_mscv = loadFMU("Stair", "ModelicaReferenceFMUs", "0.0.39", "2.0"; type = :ME)
    fmu_ad_mscv = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named st_mscv = MTK.FMIComponent(Val(2); fmu = fmu_st_mscv, type = :ME)
    @named add_mscv = MTK.FMIComponent(Val(2); fmu = fmu_ad_mscv, type = :ME)
    @mtkcompile sys_mscv = System(
        [add_mscv.a ~ st_mscv.counter, add_mscv.b ~ 0.0], t; systems = [add_mscv, st_mscv]
    )
    prob_mscv = ODEProblem(
        sys_mscv, [sys_mscv.add_mscv.c => 0.0, sys_mscv.add_mscv.value => 0.0], (0.0, 1.5)
    )
    it_mscv = init(prob_mscv, CVODE_BDF())
    step!(it_mscv, 1.0, true)
    i_pre_mscv = findfirst(==(1.0), it_mscv.sol.t)
    i_post_mscv = findlast(==(1.0), it_mscv.sol.t)
    @test i_pre_mscv !== nothing && i_post_mscv !== nothing && i_pre_mscv < i_post_mscv
    @test it_mscv.sol(1.0; idxs = sys_mscv.add_mscv.out, continuity = :left) ≈ 1.0
    @test it_mscv.sol(1.0; idxs = sys_mscv.add_mscv.out, continuity = :right) ≈ 2.0
    @test SciMLBase.successful_retcode(solve!(it_mscv))
    @test isempty(fmu_st_mscv.components)
    @test isempty(fmu_ad_mscv.components)

    # Signed-zero token canonicalization and repeated manual saves at one event time
    FMIExt_snap = Base.get_extension(ModelingToolkit, :MTKFMIExt)
    @test isequal(FMIExt_snap._snap_token(-0.0), 0.0)
    @test !signbit(FMIExt_snap._snap_token(-0.0))

    fmu_mm = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named add_mm = MTK.FMIComponent(Val(2); fmu = fmu_mm, type = :ME)
    @parameters p_mm = 1.0
    @discretes d_mm(t) = 0.0
    @mtkcompile sys_mm = System(
        [add_mm.a ~ p_mm + d_mm, add_mm.b ~ 0.0], t; systems = [add_mm],
        discrete_events = [
            [0.1] => MTKBase.ImperativeAffect((m, o, ctx, integ) -> (; d_mm = 1.0); modified = (; d_mm)),
        ]
    )
    prob_mm = ODEProblem(
        sys_mm, [sys_mm.add_mm.c => 0.0, sys_mm.add_mm.value => 0.0], (0.0, 0.05)
    )
    it_mm = init(prob_mm, Tsit5(); dt = 0.01, adaptive = false)
    step!(it_mm, 0.02, true)
    MTKBase.setp(sys_mm, p_mm)(it_mm, 3.0)
    SciMLBase.savevalues!(it_mm, true)
    MTKBase.setp(sys_mm, p_mm)(it_mm, 5.0)
    SciMLBase.savevalues!(it_mm, true)
    MTKBase.setp(sys_mm, p_mm)(it_mm, 7.0)
    sol_mm = solve!(it_mm)
    @test SciMLBase.successful_retcode(sol_mm)
    mm_idxs = findall(==(0.02), sol_mm.t)
    @test length(mm_idxs) == 3
    @test sol_mm[sys_mm.add_mm.out, mm_idxs] ≈ [1.0, 3.0, 5.0]
    @test sol_mm(0.02; idxs = sys_mm.add_mm.out, continuity = :left) ≈ 1.0
    @test sol_mm(0.02; idxs = sys_mm.add_mm.out, continuity = :right) ≈ 5.0
    @test sol_mm[sys_mm.add_mm.out][end] ≈ 7.0
    @test isempty(fmu_mm.components)

    # Signed-zero start time maps -0.0 and 0.0 to the same snapshot key
    fmu_sz = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named add_sz = MTK.FMIComponent(Val(2); fmu = fmu_sz, type = :ME)
    @discretes d_sz(t) = 1.0
    @mtkcompile sys_sz = System(
        [add_sz.a ~ d_sz, add_sz.b ~ 0.0], t; systems = [add_sz],
        discrete_events = [
            [0.015] => MTKBase.ImperativeAffect((m, o, ctx, integ) -> (; d_sz = 4.0); modified = (; d_sz)),
        ]
    )
    prob_sz = ODEProblem(
        sys_sz, [sys_sz.add_sz.c => 0.0, sys_sz.add_sz.value => 0.0], (-0.0, 0.04)
    )
    sol_sz = solve(prob_sz, Tsit5(); saveat = [0.015, 0.04], save_start = true)
    @test SciMLBase.successful_retcode(sol_sz)
    @test sol_sz[sys_sz.add_sz.out, 1] ≈ 1.0
    @test sol_sz(-0.0; idxs = sys_sz.add_sz.out) ≈ 1.0
    @test sol_sz(0.0; idxs = sys_sz.add_sz.out) ≈ 1.0
    @test sol_sz(0.015; idxs = sys_sz.add_sz.out, continuity = :left) ≈ 1.0
    @test sol_sz(0.015; idxs = sys_sz.add_sz.out, continuity = :right) ≈ 4.0
    prob_sz_pos = ODEProblem(
        sys_sz, [sys_sz.add_sz.c => 0.0, sys_sz.add_sz.value => 0.0], (0.0, 0.04)
    )
    sol_sz_pos = solve(prob_sz_pos, Tsit5(); saveat = [0.015, 0.04], save_start = true)
    @test SciMLBase.successful_retcode(sol_sz_pos)
    @test sol_sz_pos(0.0; idxs = sys_sz.add_sz.out) ≈ 1.0

    # Smooth lazy query followed by parameter mutation and retained restart seals old segment cleanly
    fmu_lr = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named add_lr = MTK.FMIComponent(Val(2); fmu = fmu_lr, type = :ME)
    @parameters p_lr = 1.0
    @mtkcompile sys_lr = System([add_lr.a ~ p_lr, add_lr.b ~ 0.0], t; systems = [add_lr])
    prob_lr = ODEProblem(
        sys_lr, [sys_lr.add_lr.c => 0.0, sys_lr.add_lr.value => 0.0], (0.0, 0.04)
    )
    it_lr = init(prob_lr, Tsit5(); dt = 0.01, adaptive = false)
    sol_lr1 = solve!(it_lr)
    @test SciMLBase.successful_retcode(sol_lr1)
    @test isempty(fmu_lr.components)
    @test sol_lr1(0.015; idxs = sys_lr.add_lr.out) ≈ 1.0
    @test isempty(fmu_lr.components)
    MTKBase.setp(sys_lr, p_lr)(it_lr, 9.0)
    SciMLBase.reinit!(it_lr, copy(it_lr.u); t0 = 0.04, tf = 0.08, erase_sol = false)
    @test first(SciMLBase.savevalues!(it_lr, true))
    sol_lr2 = solve!(it_lr)
    @test SciMLBase.successful_retcode(sol_lr2)
    @test sol_lr2(0.01; idxs = sys_lr.add_lr.out) ≈ 1.0
    t_lr_near_06 = sol_lr2.t[8]
    @test t_lr_near_06 ≈ 0.06 atol = 1.0e-12
    @test t_lr_near_06 != 0.06
    @test sol_lr2(t_lr_near_06; idxs = sys_lr.add_lr.out) ≈ 9.0
    @test_throws r"FMI.*snapshot.*0\.06" sol_lr2(0.06; idxs = sys_lr.add_lr.out)
    @test sol_lr2(0.07; idxs = sys_lr.add_lr.out) ≈ 9.0
    @test sol_lr2[sys_lr.add_lr.out, 8] ≈ 9.0
    @test_throws r"FMI.*snapshot.*0\.015" sol_lr2(0.015; idxs = sys_lr.add_lr.out)
    @test isempty(fmu_lr.components)

    # Mutating p before reading a smooth solution must not poison lazy_samples used when sealing
    fmu_lm = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named add_lm = MTK.FMIComponent(Val(2); fmu = fmu_lm, type = :ME)
    @parameters p_lm = 1.0
    @mtkcompile sys_lm = System([add_lm.a ~ p_lm, add_lm.b ~ 0.0], t; systems = [add_lm])
    prob_lm = ODEProblem(
        sys_lm, [sys_lm.add_lm.c => 0.0, sys_lm.add_lm.value => 0.0], (0.0, 0.04)
    )
    it_lm = init(prob_lm, Tsit5(); dt = 0.01, adaptive = false)
    sol_lm1 = solve!(it_lm)
    @test SciMLBase.successful_retcode(sol_lm1)
    MTKBase.setp(sys_lm, p_lm)(it_lm, 7.0)
    @test sol_lm1[sys_lm.add_lm.out][2] ≈ 7.0
    @test isempty(fmu_lm.components)
    SciMLBase.reinit!(it_lm, copy(it_lm.u); t0 = 0.04, tf = 0.08, erase_sol = false)
    @test first(SciMLBase.savevalues!(it_lm, true))
    sol_lm2 = solve!(it_lm)
    @test SciMLBase.successful_retcode(sol_lm2)
    @test sol_lm2(0.02; idxs = sys_lm.add_lm.out) ≈ 1.0
    @test sol_lm2(0.07; idxs = sys_lm.add_lm.out) ≈ 7.0
    @test isempty(fmu_lm.components)
end

@testset "Completed-history Model Exchange queries release native instances (FMI $version)" for version in (2, 3)
    fmu = version == 2 ?
        loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME) :
        loadFMU("Feedthrough", "ModelicaReferenceFMUs", "0.0.39", "3.0"; type = :ME)
    freed = Ref(0)
    orig_free = fmu.cFreeInstance
    function counted_free(instance)
        freed[] += 1
        ccall(orig_free, Cvoid, (Ptr{Cvoid},), instance)
        return nothing
    end
    free_hook = @cfunction($counted_free, Cvoid, (Ptr{Cvoid},))
    fmu.cFreeInstance = Base.unsafe_convert(Ptr{Cvoid}, free_hook)
    live_instances = version == 2 ? fmu.components : fmu.instances
    GC.@preserve free_hook begin
        try
            @named comp = MTK.FMIComponent(Val(version); fmu, type = :ME)
            eqs = if version == 2
                [comp.a ~ t, comp.b ~ 0.0]
            else
                inputs = [MTK.getname(v) for v in unknowns(comp) if MTK.isinput(v)]
                [getproperty(comp, n) ~ (n === :Float64_continuous_input ? t : n === :Enumeration_input ? 1.0 : 0.0) for n in inputs]
            end
            @mtkcompile sys = System(eqs, t; systems = [comp])
            u0 = version == 2 ? [sys.comp.c => 0.0, sys.comp.value => 0.0] : Pair[]
            prob = ODEProblem(sys, u0, (0.0, 1.0))
            out = version == 2 ? sys.comp.out : sys.comp.Float64_continuous_output
            sol = solve(prob, Tsit5(); dt = 0.01, adaptive = false, saveat = 0.0:0.01:1.0)
            @test SciMLBase.successful_retcode(sol)
            @test isempty(live_instances)

            idx_half = findfirst(==(0.5), sol.t)
            @test idx_half !== nothing
            idx_quarter = findfirst(==(0.25), sol.t)
            @test idx_quarter !== nothing
            freed[] = 0
            @test sol[out, idx_quarter] ≈ 0.25 atol = 1.0e-10
            @test freed[] == 1
            @test isempty(live_instances)

            freed[] = 0
            vals = sol[out]
            @test length(vals) == length(sol.t)
            @test vals[idx_half] ≈ 0.5 atol = 1.0e-10
            @test freed[] == 1
            @test isempty(live_instances)

            freed[] = 0
            vals_cached = sol[out]
            @test vals_cached == vals
            @test freed[] == 0
            @test isempty(live_instances)

            freed[] = 0
            @test sol[out, idx_half] ≈ 0.5 atol = 1.0e-10
            @test freed[] == 0
            @test isempty(live_instances)
            @test sol(0.5; idxs = out) ≈ 0.5 atol = 1.0e-10
            @test freed[] == 0
            @test isempty(live_instances)
            freed[] = 0
            iv = sol([0.255, 0.505, 0.755]; idxs = out)
            @test collect(iv) ≈ [0.255, 0.505, 0.755] atol = 1.0e-10
            @test freed[] == 1
            @test isempty(live_instances)
            freed[] = 0
            @test sol(0.505; idxs = out) ≈ 0.505 atol = 1.0e-10
            @test freed[] == 1
            @test isempty(live_instances)

            # Fresh uncached range, vector, repeated/arbitrary, and boolean mask batches
            # reuse one native setup/free per batch across both specialization modes.
            if version == 2
                setups = Ref(0)
                orig_setup = fmu.cSetupExperiment
                function counted_setup(inst, tol_def, tol, t0, stop_def, stop)
                    setups[] += 1
                    return ccall(
                        orig_setup, Cuint,
                        (Ptr{Cvoid}, Cint, Cdouble, Cdouble, Cint, Cdouble),
                        inst, tol_def, tol, t0, stop_def, stop
                    )
                end
                setup_hook = @cfunction(
                    $counted_setup, Cuint,
                    (Ptr{Cvoid}, Cint, Cdouble, Cdouble, Cint, Cdouble)
                )
                fmu.cSetupExperiment = Base.unsafe_convert(Ptr{Cvoid}, setup_hook)
                GC.@preserve setup_hook begin
                    try
                        for spec in (SciMLBase.AutoDespecialize, SciMLBase.FullSpecialize)
                            prob_s = ODEProblem{true, spec}(sys, u0, (0.0, 1.0))
                            ids_rng = 3:2:length(sol.t)
                            sol_rng = solve(prob_s, Tsit5(); dt = 0.01, adaptive = false, saveat = 0.0:0.01:1.0)
                            setups[] = 0; freed[] = 0
                            @test sol_rng[out, ids_rng] ≈ sol_rng.t[ids_rng] atol = 1.0e-10
                            @test setups[] == 1 && freed[] == 1 && isempty(live_instances)

                            ids_vec = collect(3:2:length(sol.t))
                            sol_vec = solve(prob_s, Tsit5(); dt = 0.01, adaptive = false, saveat = 0.0:0.01:1.0)
                            setups[] = 0; freed[] = 0
                            @test sol_vec[out, ids_vec] ≈ sol_vec.t[ids_vec] atol = 1.0e-10
                            @test setups[] == 1 && freed[] == 1 && isempty(live_instances)

                            ids_arb = [71, 3, 71, 95, 11, 3]
                            sol_arb = solve(prob_s, Tsit5(); dt = 0.01, adaptive = false, saveat = 0.0:0.01:1.0)
                            setups[] = 0; freed[] = 0
                            @test sol_arb[out, ids_arb] ≈ sol_arb.t[ids_arb] atol = 1.0e-10
                            @test setups[] == 1 && freed[] == 1 && isempty(live_instances)

                            ids_rev = collect(length(sol.t):-2:3)
                            sol_rev = solve(prob_s, Tsit5(); dt = 0.01, adaptive = false, saveat = 0.0:0.01:1.0)
                            setups[] = 0; freed[] = 0
                            @test sol_rev[out, ids_rev] ≈ sol_rev.t[ids_rev] atol = 1.0e-10
                            @test setups[] == 1 && freed[] == 1 && isempty(live_instances)

                            mask = iseven.(eachindex(sol.t))
                            sol_msk = solve(prob_s, Tsit5(); dt = 0.01, adaptive = false, saveat = 0.0:0.01:1.0)
                            setups[] = 0; freed[] = 0
                            @test sol_msk[out, mask] ≈ sol_msk.t[mask] atol = 1.0e-10
                            @test setups[] == 1 && freed[] == 1 && isempty(live_instances)

                            sol_og = solve(prob_s, Tsit5(); dt = 0.01, adaptive = false, saveat = 0.0:0.01:1.0)
                            ts_og = [0.155, 0.455, 0.855]
                            setups[] = 0; freed[] = 0
                            @test collect(sol_og(ts_og; idxs = out)) ≈ ts_og atol = 1.0e-10
                            @test setups[] == 1 && freed[] == 1 && isempty(live_instances)
                        end

                        # Cleanup after injected getter error on range, reversed vector, and mask
                        orig_get_real = fmu.cGetReal
                        function fail_batch_get_real(instance, vrs, nvr, values)
                            return Cuint(FMI.fmi2StatusError)
                        end
                        get_real_hook = @cfunction(
                            $fail_batch_get_real, Cuint,
                            (Ptr{Cvoid}, Ptr{Cuint}, Csize_t, Ptr{Cdouble})
                        )
                        ids_rng_err = 3:2:length(sol.t)
                        ids_rev_err = collect(length(sol.t):-2:3)
                        mask_err = iseven.(eachindex(sol.t))
                        sol_rng_err = solve(prob, Tsit5(); dt = 0.01, adaptive = false, saveat = 0.0:0.01:1.0)
                        sol_rev_err = solve(prob, Tsit5(); dt = 0.01, adaptive = false, saveat = 0.0:0.01:1.0)
                        sol_msk_err = solve(prob, Tsit5(); dt = 0.01, adaptive = false, saveat = 0.0:0.01:1.0)
                        fmu.cGetReal = Base.unsafe_convert(Ptr{Cvoid}, get_real_hook)
                        GC.@preserve get_real_hook begin
                            try
                                setups[] = 0; freed[] = 0
                                @test_throws r"FMU Error in fmi2GetReal" sol_rng_err[out, ids_rng_err]
                                @test setups[] == 1 && freed[] == 1 && isempty(live_instances)

                                setups[] = 0; freed[] = 0
                                @test_throws r"FMU Error in fmi2GetReal" sol_rev_err[out, ids_rev_err]
                                @test setups[] == 1 && freed[] == 1 && isempty(live_instances)

                                setups[] = 0; freed[] = 0
                                @test_throws r"FMU Error in fmi2GetReal" sol_msk_err[out, mask_err]
                                @test setups[] == 1 && freed[] == 1 && isempty(live_instances)
                            finally
                                fmu.cGetReal = orig_get_real
                            end
                        end
                    finally
                        fmu.cSetupExperiment = orig_setup
                    end
                end
            end
        finally
            fmu.cFreeInstance = orig_free
        end
    end
end

struct _HostStyleFMI <: Base.Broadcast.AbstractArrayStyle{1} end

struct _HostVecFMI{T} <: AbstractVector{T}
    data::Vector{T}
    hits::Base.RefValue{Int}
end

Base.size(v::_HostVecFMI) = size(v.data)
Base.getindex(v::_HostVecFMI, i::Int) = v.data[i]
Base.setindex!(v::_HostVecFMI, x, i::Int) = (v.data[i] = x)
Base.BroadcastStyle(::Type{<:_HostVecFMI}) = _HostStyleFMI()
function Base.Broadcast.materialize!(
        ::_HostStyleFMI, dest::_HostVecFMI, bc::Base.Broadcast.Broadcasted
    )
    dest.hits[] += 1
    return copyto!(dest.data, bc)
end

struct _ExternalDenseFMI{T} <: DenseVector{T}
    data::Vector{T}
    hits::Base.RefValue{Int}
end

Base.size(v::_ExternalDenseFMI) = size(v.data)
Base.getindex(v::_ExternalDenseFMI, i::Int) = v.data[i]
Base.setindex!(v::_ExternalDenseFMI, x, i::Int) = (v.data[i] = x)
function Base.copyto!(
        dest::SubArray{T, 1, <:_ExternalDenseFMI{T}, Tuple{Vector{Int}}, false},
        bc::Base.Broadcast.Broadcasted{Nothing}
    ) where {T}
    parent(dest).hits[] += 1
    bc_inst = Base.Broadcast.instantiate(bc)
    for (i, I) in enumerate(eachindex(bc_inst))
        dest[i] = bc_inst[I]
    end
    return dest
end

struct _NamedStyleFMI{S <: Base.Broadcast.BroadcastStyle} <: Base.Broadcast.AbstractArrayStyle{1} end

struct _NamedVecFMI{T, L} <: AbstractVector{T}
    data::Vector{T}
    label::L
end

Base.size(v::_NamedVecFMI) = size(v.data)
Base.axes(v::_NamedVecFMI) = axes(v.data)
Base.getindex(v::_NamedVecFMI, i::Int) = v.data[i]
Base.BroadcastStyle(::Type{<:_NamedVecFMI}) =
    _NamedStyleFMI{Base.Broadcast.DefaultArrayStyle{1}}()
Base.BroadcastStyle(::_NamedStyleFMI{A}, ::_NamedStyleFMI{B}) where {A, B} =
    _NamedStyleFMI{typeof(Base.Broadcast.result_style(A(), B()))}()
Base.BroadcastStyle(a::_NamedStyleFMI, ::Base.Broadcast.DefaultArrayStyle) = a
Base.BroadcastStyle(::Base.Broadcast.DefaultArrayStyle, b::_NamedStyleFMI) = b
Base.BroadcastStyle(a::_NamedStyleFMI, ::Base.Broadcast.AbstractArrayStyle) = a
Base.BroadcastStyle(::Base.Broadcast.AbstractArrayStyle, b::_NamedStyleFMI) = b
Base.BroadcastStyle(a::_NamedStyleFMI, ::Base.Broadcast.BroadcastStyle) = a
Base.BroadcastStyle(::Base.Broadcast.BroadcastStyle, b::_NamedStyleFMI) = b

_unwrap_named_fmi(v::_NamedVecFMI) = v.data
_unwrap_named_fmi(bc::Base.Broadcast.Broadcasted) =
    Base.Broadcast.Broadcasted(bc.f, map(_unwrap_named_fmi, bc.args), bc.axes)
_unwrap_named_fmi(x) = x

function _find_label_fmi(x::_NamedVecFMI, rest...)
    return x.label
end
function _find_label_fmi(bc::Base.Broadcast.Broadcasted, rest...)
    lbl = _find_label_fmi(bc.args...)
    return lbl === nothing ? _find_label_fmi(rest...) : lbl
end
_find_label_fmi(_, rest...) = _find_label_fmi(rest...)
_find_label_fmi() = nothing

function Base.copy(bc::Base.Broadcast.Broadcasted{<:_NamedStyleFMI})
    lbl = _find_label_fmi(bc.args...)
    raw = Base.copy(
        Base.Broadcast.Broadcasted{Base.Broadcast.DefaultArrayStyle{1}}(
            bc.f, map(_unwrap_named_fmi, bc.args), bc.axes
        )
    )
    return _NamedVecFMI(raw, lbl)
end

struct _TaggedVecFMI <: AbstractVector{Float64}
    data::Vector{Float64}
end

Base.size(v::_TaggedVecFMI) = size(v.data)
Base.axes(v::_TaggedVecFMI) = axes(v.data)
Base.getindex(v::_TaggedVecFMI, i::Int) = v.data[i]
Base.BroadcastStyle(::Type{_TaggedVecFMI}) = Base.Broadcast.Style{_TaggedVecFMI}()
Base.BroadcastStyle(
    ::Base.Broadcast.Style{_TaggedVecFMI}, ::Base.Broadcast.DefaultArrayStyle{0}
) = Base.Broadcast.Style{_TaggedVecFMI}()
Base.BroadcastStyle(
    ::Base.Broadcast.Style{_TaggedVecFMI}, ::Base.Broadcast.DefaultArrayStyle{1}
) = Base.Broadcast.Style{_TaggedVecFMI}()

_unwrap_tagged_fmi(v::_TaggedVecFMI) = v.data
_unwrap_tagged_fmi(bc::Base.Broadcast.Broadcasted) =
    Base.Broadcast.Broadcasted(bc.f, map(_unwrap_tagged_fmi, bc.args), bc.axes)
_unwrap_tagged_fmi(x) = x

function Base.copy(bc::Base.Broadcast.Broadcasted{Base.Broadcast.Style{_TaggedVecFMI}})
    raw = Base.copy(
        Base.Broadcast.Broadcasted{Base.Broadcast.DefaultArrayStyle{1}}(
            bc.f, map(_unwrap_tagged_fmi, bc.args), bc.axes
        )
    )
    return _TaggedVecFMI(raw)
end

@testset "Completed-history query cleanup on error and instance preservation" begin
    fmu = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
    @named adder = MTK.FMIComponent(Val(2); fmu, type = :ME)
    @mtkcompile sys = System([adder.a ~ t, adder.b ~ 0.0], t; systems = [adder])
    prob = ODEProblem(sys, [sys.adder.c => 0.0, sys.adder.value => 0.0], (0.0, 0.04))
    sol = solve(prob, Tsit5(); dt = 0.01, adaptive = false)
    @test SciMLBase.successful_retcode(sol)
    @test isempty(fmu.components)
    obsfn = MTKBase.SymbolicIndexingInterface.observed(sys, sys.adder.out)
    dest = zeros(length(sol.t))

    # Error status from cGetReal releases temp instance across indexed and interpolated queries
    orig_get_real = fmu.cGetReal
    function fail_get_real(instance, vrs, nvr, values)
        return Cuint(FMI.fmi2StatusError)
    end
    get_real_hook = @cfunction($fail_get_real, Cuint, (Ptr{Cvoid}, Ptr{Cuint}, Csize_t, Ptr{Cdouble}))
    fmu.cGetReal = Base.unsafe_convert(Ptr{Cvoid}, get_real_hook)
    GC.@preserve get_real_hook begin
        try
            @test_throws r"FMU Error in fmi2GetReal" sol[sys.adder.out]
            @test isempty(fmu.components)
            @test_throws r"FMU Error in fmi2GetReal" sol[sys.adder.out, 3]
            @test isempty(fmu.components)
            @test_throws r"FMU Error in fmi2GetReal" sol(0.015; idxs = sys.adder.out)
            @test isempty(fmu.components)
            @test_throws r"FMU Error in fmi2GetReal" (dest .= obsfn.(sol.u, (sol.prob.p,), sol.t))
            @test isempty(fmu.components)
        finally
            fmu.cGetReal = orig_get_real
        end
    end

    # Julia exception thrown from cSetTime releases temp instance across indexed and interpolated queries
    orig_set_time = fmu.cSetTime
    function throw_set_time(instance, time)
        error("boom set time")
    end
    set_time_hook = @cfunction($throw_set_time, Cuint, (Ptr{Cvoid}, Cdouble))
    fmu.cSetTime = Base.unsafe_convert(Ptr{Cvoid}, set_time_hook)
    GC.@preserve set_time_hook begin
        try
            @test_throws ErrorException("boom set time") sol[sys.adder.out]
            @test isempty(fmu.components)
            @test_throws ErrorException("boom set time") sol[sys.adder.out, 3]
            @test isempty(fmu.components)
            @test_throws ErrorException("boom set time") sol(0.015; idxs = sys.adder.out)
            @test isempty(fmu.components)
        finally
            fmu.cSetTime = orig_set_time
        end
    end

    # Pre-existing legitimate out-of-solve instance is preserved across completed-history queries
    FMIExt = Base.get_extension(MTK, :MTKFMIExt)
    w = MTK.getp(sys, sys.adder.wrapper)(prob)
    try
        @test MTKBase.SymbolicIndexingInterface.observed(sys, sys.adder.out)(prob.u0, prob.p, 0.0) ≈ 0.0
        SciMLBase.isinplace(prob) ?
            prob.f(similar(prob.u0), prob.u0, prob.p, 0.0) :
            prob.f(prob.u0, prob.p, 0.0)
        @test length(fmu.components) == 1
        inst0 = only(fmu.components)
        @test sol[sys.adder.out][3] ≈ 0.02 atol = 1.0e-10
        @test length(fmu.components) == 1 && only(fmu.components) === inst0
        @test sol(0.015; idxs = sys.adder.out) ≈ 0.015 atol = 1.0e-10
        @test length(fmu.components) == 1 && only(fmu.components) === inst0
    finally
        FMIExt.reset_instance!(w)
    end
    @test isempty(fmu.components)

    # Active integrator instance is preserved across mid-solve queries
    it = init(prob, Tsit5(); dt = 0.01, adaptive = false)
    step!(it, 0.02, true)
    @test length(fmu.components) == 1
    live_inst = only(fmu.components)
    @test it.sol[sys.adder.out][1] ≈ 0.0 atol = 1.0e-10
    @test length(fmu.components) == 1 && only(fmu.components) === live_inst
    @test it.sol(0.015; idxs = sys.adder.out) ≈ 0.015 atol = 1.0e-10
    @test length(fmu.components) == 1 && only(fmu.components) === live_inst
    @test SciMLBase.successful_retcode(solve!(it))
    @test isempty(fmu.components)

    # Direct broadcasts reuse one scoped replay instance without extending Base.Broadcast.materialize!
    setups = Ref(0)
    frees = Ref(0)
    orig_setup = fmu.cSetupExperiment
    orig_free = fmu.cFreeInstance
    function count_setup(inst, tol_def, tol, t0, stop_def, stop)
        setups[] += 1
        return ccall(
            orig_setup, Cuint, (Ptr{Cvoid}, Cint, Cdouble, Cdouble, Cint, Cdouble),
            inst, tol_def, tol, t0, stop_def, stop
        )
    end
    function count_free(inst)
        frees[] += 1
        ccall(orig_free, Cvoid, (Ptr{Cvoid},), inst)
        return nothing
    end
    setup_hook = @cfunction(
        $count_setup, Cuint, (Ptr{Cvoid}, Cint, Cdouble, Cdouble, Cint, Cdouble)
    )
    free_hook = @cfunction($count_free, Cvoid, (Ptr{Cvoid},))
    fmu.cSetupExperiment = Base.unsafe_convert(Ptr{Cvoid}, setup_hook)
    fmu.cFreeInstance = Base.unsafe_convert(Ptr{Cvoid}, free_hook)
    GC.@preserve setup_hook free_hook begin
        try
            # In-place Vector
            sol_ip = solve(prob, Tsit5(); dt = 0.01, adaptive = false)
            dest_ip = zeros(length(sol_ip.t))
            setups[] = 0
            frees[] = 0
            dest_ip .= obsfn.(sol_ip.u, (sol_ip.prob.p,), sol_ip.t)
            @test setups[] == 1
            @test frees[] == 1
            @test isempty(fmu.components)
            @test dest_ip ≈ sol_ip.t atol = 1.0e-10

            # Out-of-place
            sol_oop = solve(prob, Tsit5(); dt = 0.01, adaptive = false)
            setups[] = 0
            frees[] = 0
            res_oop = obsfn.(sol_oop.u, Ref(sol_oop.prob.p), sol_oop.t)
            @test setups[] == 1
            @test frees[] == 1
            @test isempty(fmu.components)
            @test res_oop ≈ sol_oop.t atol = 1.0e-10

            # In-place SubArray view (StridedArray)
            sol_v = solve(prob, Tsit5(); dt = 0.01, adaptive = false)
            buf_v = zeros(length(sol_v.t) + 2)
            dest_view = view(buf_v, 2:(length(sol_v.t) + 1))
            setups[] = 0
            frees[] = 0
            dest_view .= obsfn.(sol_v.u, Ref(sol_v.prob.p), sol_v.t)
            @test setups[] == 1
            @test frees[] == 1
            @test isempty(fmu.components)
            @test dest_view ≈ sol_v.t atol = 1.0e-10

            # In-place non-strided index-vector SubArray view
            sol_iv = solve(prob, Tsit5(); dt = 0.01, adaptive = false)
            buf_iv = zeros(length(sol_iv.t) + 3)
            idx_iv = [7, 2, 5, 1, 4]
            dest_iv = view(buf_iv, idx_iv)
            setups[] = 0
            frees[] = 0
            dest_iv .= obsfn.(sol_iv.u, Ref(sol_iv.prob.p), sol_iv.t)
            @test setups[] == 1
            @test frees[] == 1
            @test isempty(fmu.components)
            @test dest_iv ≈ sol_iv.t atol = 1.0e-10
            @test buf_iv[idx_iv] ≈ sol_iv.t atol = 1.0e-10
            @test buf_iv[[3, 6, 8]] == zeros(3)

            # FullSpecialize in-place and out-of-place
            prob_fs = ODEProblem{true, SciMLBase.FullSpecialize}(
                sys, [sys.adder.c => 0.0, sys.adder.value => 0.0], (0.0, 0.04)
            )
            sol_fs_ip = solve(prob_fs, Tsit5(); dt = 0.01, adaptive = false)
            dest_fs = zeros(length(sol_fs_ip.t))
            setups[] = 0
            frees[] = 0
            dest_fs .= obsfn.(sol_fs_ip.u, Ref(sol_fs_ip.prob.p), sol_fs_ip.t)
            @test setups[] == 1
            @test frees[] == 1
            @test isempty(fmu.components)
            @test dest_fs ≈ sol_fs_ip.t atol = 1.0e-10

            sol_fs_oop = solve(prob_fs, Tsit5(); dt = 0.01, adaptive = false)
            setups[] = 0
            frees[] = 0
            res_fs_oop = obsfn.(sol_fs_oop.u, Ref(sol_fs_oop.prob.p), sol_fs_oop.t)
            @test setups[] == 1
            @test frees[] == 1
            @test isempty(fmu.components)
            @test res_fs_oop ≈ sol_fs_oop.t atol = 1.0e-10

            sol_fs_iv = solve(prob_fs, Tsit5(); dt = 0.01, adaptive = false)
            buf_fs_iv = zeros(length(sol_fs_iv.t) + 3)
            dest_fs_iv = view(buf_fs_iv, idx_iv)
            setups[] = 0
            frees[] = 0
            dest_fs_iv .= obsfn.(sol_fs_iv.u, Ref(sol_fs_iv.prob.p), sol_fs_iv.t)
            @test setups[] == 1
            @test frees[] == 1
            @test isempty(fmu.components)
            @test dest_fs_iv ≈ sol_fs_iv.t atol = 1.0e-10
            @test buf_fs_iv[idx_iv] ≈ sol_fs_iv.t atol = 1.0e-10
            @test buf_fs_iv[[3, 6, 8]] == zeros(3)

            # Custom BroadcastStyle destination with its own materialize! stays unambiguous
            sol_h = solve(prob, Tsit5(); dt = 0.01, adaptive = false)
            host_hits = Ref(0)
            host_dest = _HostVecFMI(zeros(length(sol_h.t)), host_hits)
            setups[] = 0
            frees[] = 0
            host_dest .= obsfn.(sol_h.u, Ref(sol_h.prob.p), sol_h.t)
            @test host_hits[] == 1
            @test setups[] == 1
            @test frees[] == 1
            @test isempty(fmu.components)
            @test host_dest.data ≈ sol_h.t atol = 1.0e-10

            # External DenseVector index-vector view keeps its destination-specific copyto!
            sol_ed = solve(prob, Tsit5(); dt = 0.01, adaptive = false)
            ed_plain_hits = Ref(0)
            ed_plain = _ExternalDenseFMI(fill(-1.0, 3), ed_plain_hits)
            view(ed_plain, [3, 1]) .= identity.(sol_ed.t[2:3])
            @test ed_plain_hits[] == 1
            @test ed_plain.data ≈ [0.02, -1.0, 0.01] atol = 1.0e-10

            sol_ed_dir = solve(prob, Tsit5(); dt = 0.01, adaptive = false)
            ed_dir_hits = Ref(0)
            ed_dir = _ExternalDenseFMI(fill(-1.0, 3), ed_dir_hits)
            setups[] = 0
            frees[] = 0
            view(ed_dir, [3, 1]) .= obsfn.(sol_ed_dir.u[2:3], Ref(sol_ed_dir.prob.p), sol_ed_dir.t[2:3])
            @test ed_dir_hits[] == 1
            @test setups[] == 1
            @test frees[] == 1
            @test isempty(fmu.components)
            @test ed_dir.data ≈ [0.02, -1.0, 0.01] atol = 1.0e-10

            sol_ed_fus = solve(prob, Tsit5(); dt = 0.01, adaptive = false)
            ed_fus_hits = Ref(0)
            ed_fus = _ExternalDenseFMI(fill(-1.0, 3), ed_fus_hits)
            setups[] = 0
            frees[] = 0
            view(ed_fus, [3, 1]) .=
                2.0 .* obsfn.(sol_ed_fus.u[2:3], Ref(sol_ed_fus.prob.p), sol_ed_fus.t[2:3]) .+ 1.0
            @test ed_fus_hits[] == 1
            @test setups[] == 1
            @test frees[] == 1
            @test isempty(fmu.components)
            @test ed_fus.data ≈ [1.04, -1.0, 1.02] atol = 1.0e-10

            sol_fs_ed = solve(prob_fs, Tsit5(); dt = 0.01, adaptive = false)
            ed_fs_hits = Ref(0)
            ed_fs = _ExternalDenseFMI(fill(-1.0, 3), ed_fs_hits)
            setups[] = 0
            frees[] = 0
            view(ed_fs, [3, 1]) .= obsfn.(sol_fs_ed.u[2:3], Ref(sol_fs_ed.prob.p), sol_fs_ed.t[2:3])
            @test ed_fs_hits[] == 1
            @test setups[] == 1
            @test frees[] == 1
            @test isempty(fmu.components)
            @test ed_fs.data ≈ [0.02, -1.0, 0.01] atol = 1.0e-10

            sol_fs_edf = solve(prob_fs, Tsit5(); dt = 0.01, adaptive = false)
            ed_fsf_hits = Ref(0)
            ed_fsf = _ExternalDenseFMI(fill(-1.0, 3), ed_fsf_hits)
            setups[] = 0
            frees[] = 0
            view(ed_fsf, [3, 1]) .=
                2.0 .* obsfn.(sol_fs_edf.u[2:3], Ref(sol_fs_edf.prob.p), sol_fs_edf.t[2:3]) .+ 1.0
            @test ed_fsf_hits[] == 1
            @test setups[] == 1
            @test frees[] == 1
            @test isempty(fmu.components)
            @test ed_fsf.data ≈ [1.04, -1.0, 1.02] atol = 1.0e-10

            # Tuple + vector fused broadcasts preserve Vector result and single replay scope
            sol_tp1 = solve(prob, Tsit5(); dt = 0.01, adaptive = false)
            setups[] = 0
            frees[] = 0
            res_tp1 = obsfn.(sol_tp1.u, Ref(sol_tp1.prob.p), sol_tp1.t) .+ (1.0,)
            @test res_tp1 isa Vector{Float64}
            @test res_tp1 ≈ sol_tp1.t .+ 1.0 atol = 1.0e-10
            @test setups[] == 1
            @test frees[] == 1
            @test isempty(fmu.components)

            sol_tp2 = solve(prob, Tsit5(); dt = 0.01, adaptive = false)
            setups[] = 0
            frees[] = 0
            res_tp2 = (1.0,) .+ obsfn.(sol_tp2.u, Ref(sol_tp2.prob.p), sol_tp2.t)
            @test res_tp2 isa Vector{Float64}
            @test res_tp2 ≈ sol_tp2.t .+ 1.0 atol = 1.0e-10
            @test setups[] == 1
            @test frees[] == 1
            @test isempty(fmu.components)

            # Fused broadcast preserves semantics and reuses one scoped temp instance
            sol_f = solve(prob, Tsit5(); dt = 0.01, adaptive = false)
            dest_fused = zeros(length(sol_f.t))
            setups[] = 0
            frees[] = 0
            dest_fused .= 2.0 .* obsfn.(sol_f.u, Ref(sol_f.prob.p), sol_f.t) .+ 1.0
            @test setups[] == 1
            @test frees[] == 1
            @test dest_fused ≈ 2.0 .* sol_f.t .+ 1.0 atol = 1.0e-10
            @test isempty(fmu.components)

            # Fused out-of-place broadcast
            sol_foop = solve(prob, Tsit5(); dt = 0.01, adaptive = false)
            setups[] = 0
            frees[] = 0
            res_foop = 2.0 .* obsfn.(sol_foop.u, Ref(sol_foop.prob.p), sol_foop.t) .+ 1.0
            @test setups[] == 1
            @test frees[] == 1
            @test res_foop ≈ 2.0 .* sol_foop.t .+ 1.0 atol = 1.0e-10
            @test isempty(fmu.components)

            # Multi-outer-op fused broadcast
            sol_fmulti = solve(prob, Tsit5(); dt = 0.01, adaptive = false)
            setups[] = 0
            frees[] = 0
            res_fmulti = sin.(obsfn.(sol_fmulti.u, Ref(sol_fmulti.prob.p), sol_fmulti.t)) .+
                cos.(obsfn.(sol_fmulti.u, Ref(sol_fmulti.prob.p), sol_fmulti.t))
            @test setups[] == 1
            @test frees[] == 1
            @test res_fmulti ≈ sin.(sol_fmulti.t) .+ cos.(sol_fmulti.t) atol = 1.0e-10
            @test isempty(fmu.components)

            # Fused broadcast into non-strided index-vector SubArray view
            sol_iv_f = solve(prob, Tsit5(); dt = 0.01, adaptive = false)
            buf_iv_f = zeros(length(sol_iv_f.t) + 3)
            dest_iv_f = view(buf_iv_f, idx_iv)
            setups[] = 0
            frees[] = 0
            dest_iv_f .= 2.0 .* obsfn.(sol_iv_f.u, Ref(sol_iv_f.prob.p), sol_iv_f.t) .+ 1.0
            @test setups[] == 1
            @test frees[] == 1
            @test isempty(fmu.components)
            @test dest_iv_f ≈ 2.0 .* sol_iv_f.t .+ 1.0 atol = 1.0e-10
            @test buf_iv_f[idx_iv] ≈ 2.0 .* sol_iv_f.t .+ 1.0 atol = 1.0e-10
            @test buf_iv_f[[3, 6, 8]] == zeros(3)

            # Compound .+= broadcast assignment
            sol_fadd = solve(prob, Tsit5(); dt = 0.01, adaptive = false)
            dest_add = ones(length(sol_fadd.t))
            setups[] = 0
            frees[] = 0
            dest_add .+= obsfn.(sol_fadd.u, Ref(sol_fadd.prob.p), sol_fadd.t)
            @test setups[] == 1
            @test frees[] == 1
            @test dest_add ≈ sol_fadd.t .+ 1.0 atol = 1.0e-10
            @test isempty(fmu.components)

            # FullSpecialize fused in-place and out-of-place
            sol_fs_fip = solve(prob_fs, Tsit5(); dt = 0.01, adaptive = false)
            dest_fs_fip = zeros(length(sol_fs_fip.t))
            setups[] = 0
            frees[] = 0
            dest_fs_fip .= 2.0 .* obsfn.(sol_fs_fip.u, Ref(sol_fs_fip.prob.p), sol_fs_fip.t) .+ 1.0
            @test setups[] == 1
            @test frees[] == 1
            @test dest_fs_fip ≈ 2.0 .* sol_fs_fip.t .+ 1.0 atol = 1.0e-10
            @test isempty(fmu.components)

            sol_fs_foop = solve(prob_fs, Tsit5(); dt = 0.01, adaptive = false)
            setups[] = 0
            frees[] = 0
            res_fs_foop = 2.0 .* obsfn.(sol_fs_foop.u, Ref(sol_fs_foop.prob.p), sol_fs_foop.t) .+ 1.0
            @test setups[] == 1
            @test frees[] == 1
            @test res_fs_foop ≈ 2.0 .* sol_fs_foop.t .+ 1.0 atol = 1.0e-10
            @test isempty(fmu.components)

            # Custom BroadcastStyle destination with fused broadcast
            sol_hf = solve(prob, Tsit5(); dt = 0.01, adaptive = false)
            host_hits_f = Ref(0)
            host_dest_f = _HostVecFMI(zeros(length(sol_hf.t)), host_hits_f)
            setups[] = 0
            frees[] = 0
            host_dest_f .= 2.0 .* obsfn.(sol_hf.u, Ref(sol_hf.prob.p), sol_hf.t) .+ 1.0
            @test host_hits_f[] == 1
            @test setups[] == 1
            @test frees[] == 1
            @test isempty(fmu.components)
            @test host_dest_f.data ≈ 2.0 .* sol_hf.t .+ 1.0 atol = 1.0e-10

            # Scalar broadcasts return Float64 and release temp instance
            sol_sc = solve(prob, Tsit5(); dt = 0.01, adaptive = false)
            sc_direct = obsfn.(Ref(sol_sc.u[3]), Ref(sol_sc.prob.p), sol_sc.t[3])
            @test sc_direct isa Float64
            @test sc_direct ≈ sol_sc.t[3] atol = 1.0e-10
            @test isempty(fmu.components)
            sc_fused = 2.0 .* obsfn.(Ref(sol_sc.u[3]), Ref(sol_sc.prob.p), sol_sc.t[3]) .+ 1.0
            @test sc_fused isa Float64
            @test sc_fused ≈ 2.0 * sol_sc.t[3] + 1.0 atol = 1.0e-10
            @test isempty(fmu.components)

            # Static and structured array broadcasts preserve container types and scope cleanup
            consume_svector(v::SVector{2, Float64}) = v
            typed_mul(a, b) = (a * b)::Float64

            sol_sv1 = solve(prob, Tsit5(); dt = 0.01, adaptive = false)
            setups[] = 0
            frees[] = 0
            res_sv1 = SVector(2.0, 3.0) .+ obsfn.(Ref(sol_sv1.u[3]), Ref(sol_sv1.prob.p), sol_sv1.t[3])
            @test consume_svector(res_sv1) isa SVector{2, Float64}
            @test res_sv1 ≈ SVector(2.02, 3.02) atol = 1.0e-10
            @test setups[] == 1
            @test frees[] == 1
            @test isempty(fmu.components)

            sol_sv2 = solve(prob, Tsit5(); dt = 0.01, adaptive = false)
            setups[] = 0
            frees[] = 0
            res_sv2 = obsfn.(Ref(sol_sv2.u[3]), Ref(sol_sv2.prob.p), sol_sv2.t[3]) .+ SVector(2.0, 3.0)
            @test consume_svector(res_sv2) isa SVector{2, Float64}
            @test res_sv2 ≈ SVector(2.02, 3.02) atol = 1.0e-10
            @test setups[] == 1
            @test frees[] == 1
            @test isempty(fmu.components)

            sol_svf1 = solve(prob, Tsit5(); dt = 0.01, adaptive = false)
            setups[] = 0
            frees[] = 0
            res_svf1 = SVector(2.0, 3.0) .+
                (2.0 .* obsfn.(Ref(sol_svf1.u[3]), Ref(sol_svf1.prob.p), sol_svf1.t[3]) .+ 1.0)
            @test consume_svector(res_svf1) isa SVector{2, Float64}
            @test res_svf1 ≈ SVector(3.04, 4.04) atol = 1.0e-10
            @test setups[] == 1
            @test frees[] == 1
            @test isempty(fmu.components)

            sol_svf2 = solve(prob, Tsit5(); dt = 0.01, adaptive = false)
            setups[] = 0
            frees[] = 0
            res_svf2 = (2.0 .* obsfn.(Ref(sol_svf2.u[3]), Ref(sol_svf2.prob.p), sol_svf2.t[3]) .+ 1.0) .+
                SVector(2.0, 3.0)
            @test consume_svector(res_svf2) isa SVector{2, Float64}
            @test res_svf2 ≈ SVector(3.04, 4.04) atol = 1.0e-10
            @test setups[] == 1
            @test frees[] == 1
            @test isempty(fmu.components)

            sol_d1 = solve(prob, Tsit5(); dt = 0.01, adaptive = false)
            setups[] = 0
            frees[] = 0
            res_d1 = typed_mul.(Diagonal(fill(2.0, 4)), obsfn.(Ref(sol_d1.u[3]), Ref(sol_d1.prob.p), sol_d1.t[3]))
            @test res_d1 isa Diagonal{Float64, Vector{Float64}}
            @test diag(res_d1) ≈ fill(0.04, 4) atol = 1.0e-10
            @test res_d1[1, 2] == 0.0
            @test setups[] == 1
            @test frees[] == 1
            @test isempty(fmu.components)

            sol_d2 = solve(prob, Tsit5(); dt = 0.01, adaptive = false)
            setups[] = 0
            frees[] = 0
            res_d2 = typed_mul.(obsfn.(Ref(sol_d2.u[3]), Ref(sol_d2.prob.p), sol_d2.t[3]), Diagonal(fill(2.0, 4)))
            @test res_d2 isa Diagonal{Float64, Vector{Float64}}
            @test diag(res_d2) ≈ fill(0.04, 4) atol = 1.0e-10
            @test res_d2[1, 2] == 0.0
            @test setups[] == 1
            @test frees[] == 1
            @test isempty(fmu.components)

            sol_svv1 = solve(prob, Tsit5(); dt = 0.01, adaptive = false)
            setups[] = 0
            frees[] = 0
            res_svv1 = SVector(1.0) .+ obsfn.(sol_svv1.u, Ref(sol_svv1.prob.p), sol_svv1.t)
            @test res_svv1 isa Vector{Float64}
            @test res_svv1 ≈ sol_svv1.t .+ 1.0 atol = 1.0e-10
            @test setups[] == 1
            @test frees[] == 1
            @test isempty(fmu.components)

            sol_svv2 = solve(prob, Tsit5(); dt = 0.01, adaptive = false)
            setups[] = 0
            frees[] = 0
            res_svv2 = SVector(2.0, 3.0) .+ obsfn.(sol_svv2.u[2:3], Ref(sol_svv2.prob.p), sol_svv2.t[2:3])
            @test res_svv2 ≈ [2.01, 3.02] atol = 1.0e-10
            @test setups[] == 1
            @test frees[] == 1
            @test isempty(fmu.components)

            sol_og = solve(prob, Tsit5(); dt = 0.01, adaptive = false)
            setups[] = 0
            frees[] = 0
            res_og = ones(5) .+ obsfn.(Ref(sol_og(0.025)), Ref(sol_og.prob.p), 0.025)
            @test res_og isa Vector{Float64}
            @test res_og ≈ fill(1.025, 5) atol = 1.0e-10
            @test setups[] == 1
            @test frees[] == 1
            @test isempty(fmu.components)

            # Peer-owned BroadcastStyle (matching NamedDims's signature shape) preserves
            # container type, axis metadata, label, and cleanup (scalar/fused reuse one
            # instance; vector forms unwrap to DefaultArrayStyle in the peer's copy and
            # still release every temporary instance).
            nv = _NamedVecFMI([2.0, 3.0], :sample)
            for (single_scope, fn, expected) in (
                    (true, s -> nv .+ obsfn.(Ref(s.u[3]), Ref(s.prob.p), s.t[3]), [2.02, 3.02]),
                    (true, s -> obsfn.(Ref(s.u[3]), Ref(s.prob.p), s.t[3]) .+ nv, [2.02, 3.02]),
                    (true, s -> nv .+ (2.0 .* obsfn.(Ref(s.u[3]), Ref(s.prob.p), s.t[3]) .+ 1.0), [3.04, 4.04]),
                    (true, s -> (2.0 .* obsfn.(Ref(s.u[3]), Ref(s.prob.p), s.t[3]) .+ 1.0) .+ nv, [3.04, 4.04]),
                    (false, s -> nv .+ obsfn.(s.u[2:3], Ref(s.prob.p), s.t[2:3]), [2.01, 3.02]),
                    (false, s -> obsfn.(s.u[2:3], Ref(s.prob.p), s.t[2:3]) .+ nv, [2.01, 3.02]),
                )
                s_nv = solve(prob, Tsit5(); dt = 0.01, adaptive = false)
                setups[] = 0
                frees[] = 0
                res_nv = fn(s_nv)
                @test res_nv isa _NamedVecFMI{Float64, Symbol}
                @test res_nv.label === :sample
                @test axes(res_nv) == (Base.OneTo(2),)
                @test res_nv.data ≈ expected atol = 1.0e-10
                if single_scope
                    @test setups[] == 1
                else
                    @test setups[] >= 1
                end
                @test frees[] == setups[]
                @test isempty(fmu.components)
            end

            # Custom Style{T} with rule against DefaultArrayStyle preserves container and cleanup
            tv = _TaggedVecFMI([2.0, 3.0])
            for (single_scope, fn, expected) in (
                    (true, s -> tv .+ obsfn.(Ref(s.u[3]), Ref(s.prob.p), s.t[3]), [2.02, 3.02]),
                    (true, s -> obsfn.(Ref(s.u[3]), Ref(s.prob.p), s.t[3]) .+ tv, [2.02, 3.02]),
                    (false, s -> tv .+ obsfn.(s.u[2:3], Ref(s.prob.p), s.t[2:3]), [2.01, 3.02]),
                    (false, s -> obsfn.(s.u[2:3], Ref(s.prob.p), s.t[2:3]) .+ tv, [2.01, 3.02]),
                )
                s_tv = solve(prob, Tsit5(); dt = 0.01, adaptive = false)
                setups[] = 0
                frees[] = 0
                res_tv = fn(s_tv)
                @test res_tv isa _TaggedVecFMI
                @test axes(res_tv) == (Base.OneTo(2),)
                @test res_tv.data ≈ expected atol = 1.0e-10
                if single_scope
                    @test setups[] == 1
                else
                    @test setups[] >= 1
                end
                @test frees[] == setups[]
                @test isempty(fmu.components)
            end

            # Exception during in-place and fused broadcasts releases the single scoped instance
            sol_err = solve(prob, Tsit5(); dt = 0.01, adaptive = false)
            dest_err = zeros(length(sol_err.t))
            sol_iv_err = solve(prob, Tsit5(); dt = 0.01, adaptive = false)
            buf_iv_err = zeros(length(sol_iv_err.t) + 3)
            dest_iv_err = view(buf_iv_err, idx_iv)
            sol_f_err = solve(prob, Tsit5(); dt = 0.01, adaptive = false)
            dest_f_err = zeros(length(sol_f_err.t))
            sol_foop_err = solve(prob, Tsit5(); dt = 0.01, adaptive = false)
            fmu.cGetReal = Base.unsafe_convert(Ptr{Cvoid}, get_real_hook)
            GC.@preserve get_real_hook begin
                try
                    setups[] = 0
                    frees[] = 0
                    @test_throws r"FMU Error in fmi2GetReal" (
                        dest_err .= obsfn.(sol_err.u, Ref(sol_err.prob.p), sol_err.t)
                    )
                    @test setups[] == 1
                    @test frees[] == 1
                    @test isempty(fmu.components)

                    setups[] = 0
                    frees[] = 0
                    @test_throws r"FMU Error in fmi2GetReal" (
                        dest_iv_err .= obsfn.(sol_iv_err.u, Ref(sol_iv_err.prob.p), sol_iv_err.t)
                    )
                    @test setups[] == 1
                    @test frees[] == 1
                    @test isempty(fmu.components)

                    setups[] = 0
                    frees[] = 0
                    @test_throws r"FMU Error in fmi2GetReal" (
                        dest_f_err .= 2.0 .* obsfn.(sol_f_err.u, Ref(sol_f_err.prob.p), sol_f_err.t) .+ 1.0
                    )
                    @test setups[] == 1
                    @test frees[] == 1
                    @test isempty(fmu.components)

                    setups[] = 0
                    frees[] = 0
                    @test_throws r"FMU Error in fmi2GetReal" (
                        2.0 .* obsfn.(sol_foop_err.u, Ref(sol_foop_err.prob.p), sol_foop_err.t) .+ 1.0
                    )
                    @test setups[] == 1
                    @test frees[] == 1
                    @test isempty(fmu.components)
                finally
                    fmu.cGetReal = orig_get_real
                end
            end
        finally
            fmu.cSetupExperiment = orig_setup
            fmu.cFreeInstance = orig_free
        end
    end
end

@testset "Lazy Model Exchange replay preserves original native experiment start" begin
    function make_clock_fmu(; auto_time_shift = false, absolute_clock = false)
        fmu = loadFMU(joinpath(FIXTURE_FMUS, "SimpleAdder.fmu"); type = :ME)
        fmu.executionConfig.autoTimeShift = auto_time_shift
        vr_out2 = only(
            mv.valueReference for mv in fmu.modelDescription.modelVariables if mv.name == "out2"
        )
        setup_starts = Dict{Ptr{Cvoid}, Float64}()
        cur_times = Dict{Ptr{Cvoid}, Float64}()
        orig_setup = fmu.cSetupExperiment
        orig_time = fmu.cSetTime
        orig_get = fmu.cGetReal
        function hk_setup(inst, tol_def, tol, t0, stop_def, stop)
            setup_starts[inst] = t0
            cur_times[inst] = t0
            return ccall(
                orig_setup, Cuint, (Ptr{Cvoid}, Cint, Cdouble, Cdouble, Cint, Cdouble),
                inst, tol_def, tol, t0, stop_def, stop
            )
        end
        function hk_time(inst, tm)
            cur_times[inst] = tm
            return ccall(orig_time, Cuint, (Ptr{Cvoid}, Cdouble), inst, tm)
        end
        function hk_get(inst, vrs, nvr, vals)
            st = ccall(
                orig_get, Cuint, (Ptr{Cvoid}, Ptr{Cuint}, Csize_t, Ptr{Cdouble}),
                inst, vrs, nvr, vals
            )
            for i in 1:nvr
                if unsafe_load(vrs, i) == vr_out2
                    val = absolute_clock ? cur_times[inst] : (cur_times[inst] - setup_starts[inst])
                    unsafe_store!(vals, val, i)
                end
            end
            return st
        end
        h1 = @cfunction($hk_setup, Cuint, (Ptr{Cvoid}, Cint, Cdouble, Cdouble, Cint, Cdouble))
        h2 = @cfunction($hk_time, Cuint, (Ptr{Cvoid}, Cdouble))
        h3 = @cfunction($hk_get, Cuint, (Ptr{Cvoid}, Ptr{Cuint}, Csize_t, Ptr{Cdouble}))
        fmu.cSetupExperiment = Base.unsafe_convert(Ptr{Cvoid}, h1)
        fmu.cSetTime = Base.unsafe_convert(Ptr{Cvoid}, h2)
        fmu.cGetReal = Base.unsafe_convert(Ptr{Cvoid}, h3)
        return fmu, (h1, h2, h3), (orig_setup, orig_time, orig_get)
    end

    expected = [0.0, 0.01, 0.02, 0.03, 0.04]
    for (auto_time_shift, absolute_clock, tspan) in (
            (false, false, (0.0, 0.04)),
            (true, true, (0.0, 0.04)),
            (true, true, (1.0, 1.04)),
        )
        fmu, hooks, origs = make_clock_fmu(; auto_time_shift, absolute_clock)
        GC.@preserve hooks begin
            try
                @named adder = MTK.FMIComponent(Val(2); fmu, type = :ME)
                @parameters p = 1.0
                @mtkcompile sys = System([adder.a ~ p * t, adder.b ~ 0.0], t; systems = [adder])
                prob = ODEProblem(sys, [sys.adder.c => 0.0, sys.adder.value => 0.0], tspan)

                sol = solve(prob, Tsit5(); dt = 0.01, adaptive = false)
                @test SciMLBase.successful_retcode(sol)
                @test isempty(fmu.components)
                @test sol[sys.adder.out2] ≈ expected atol = 1.0e-12
                @test isempty(fmu.components)
                @test sol(tspan[1] + 0.02; idxs = sys.adder.out2) ≈ 0.02 atol = 1.0e-12
                @test isempty(fmu.components)
                @test sol(tspan[1] + 0.025; idxs = sys.adder.out2) ≈ 0.025 atol = 1.0e-12
                @test isempty(fmu.components)

                sol_sf = solve(prob, Tsit5(); dt = 0.01, adaptive = false)
                @test SciMLBase.successful_retcode(sol_sf)
                @test sol_sf[sys.adder.out2, 3] ≈ 0.02 atol = 1.0e-12
                @test isempty(fmu.components)
                @test sol_sf[sys.adder.out2] ≈ expected atol = 1.0e-12
                @test isempty(fmu.components)
            finally
                fmu.cSetupExperiment, fmu.cSetTime, fmu.cGetReal = origs
            end
        end
    end

    # Retained restart and multi-run queries each replay from their own run's start time
    fmu_r, hooks_r, origs_r = make_clock_fmu()
    GC.@preserve hooks_r begin
        try
            @named adder_r = MTK.FMIComponent(Val(2); fmu = fmu_r, type = :ME)
            @parameters p_r = 1.0
            @mtkcompile sys_r = System([adder_r.a ~ p_r * t, adder_r.b ~ 0.0], t; systems = [adder_r])
            prob_r = ODEProblem(
                sys_r, [sys_r.adder_r.c => 0.0, sys_r.adder_r.value => 0.0], (0.0, 0.04)
            )
            it_r = init(prob_r, Tsit5(); dt = 0.01, adaptive = false)
            @test SciMLBase.successful_retcode(solve!(it_r))
            MTKBase.setp(sys_r, p_r)(it_r, 9.0)
            SciMLBase.reinit!(it_r, copy(it_r.u); t0 = 0.04, tf = 0.08, erase_sol = false)
            @test first(SciMLBase.savevalues!(it_r, true))
            sol_ret = solve!(it_r)
            @test SciMLBase.successful_retcode(sol_ret)
            @test sol_ret[sys_r.adder_r.out2][1:5] ≈ expected atol = 1.0e-12
            @test sol_ret[sys_r.adder_r.out2, 3] ≈ 0.02 atol = 1.0e-12
            @test sol_ret[sys_r.adder_r.out][1:5] ≈ expected atol = 1.0e-12
            @test sol_ret[sys_r.adder_r.out2][6:end] ≈ expected atol = 1.0e-12
            @test sol_ret[sys_r.adder_r.out][6:end] ≈ 9.0 .* sol_ret.t[6:end] atol = 1.0e-12
            @test isempty(fmu_r.components)

            sol_r1 = solve(prob_r, Tsit5(); dt = 0.01, adaptive = false)
            sol_r2 = solve(remake(prob_r; tspan = (0.5, 0.54)), Tsit5(); dt = 0.01, adaptive = false)
            @test sol_r1[sys_r.adder_r.out2] ≈ expected atol = 1.0e-12
            @test sol_r2[sys_r.adder_r.out2] ≈ expected atol = 1.0e-12
            @test isempty(fmu_r.components)

            # Physical-only save_idxs preserves original native experiment start for series,
            # saved indices, scalar-first off-grid, vector off-grid, interleaved overlapping
            # shifted runs, and NoInit + aliased parameters.
            sol_p = solve(
                prob_r, Tsit5(); dt = 0.01, adaptive = false,
                save_idxs = [sys_r.adder_r.c]
            )
            @test SciMLBase.successful_retcode(sol_p)
            @test sol_p[sys_r.adder_r.out2] ≈ expected atol = 1.0e-12
            @test sol_p[sys_r.adder_r.out2, 3] ≈ 0.02 atol = 1.0e-12
            @test isempty(fmu_r.components)

            sol_psf = solve(
                prob_r, Tsit5(); dt = 0.01, adaptive = false,
                save_idxs = [sys_r.adder_r.c]
            )
            @test sol_psf(0.025; idxs = sys_r.adder_r.out2) ≈ 0.025 atol = 1.0e-12
            @test collect(sol_psf([0.015, 0.025]; idxs = sys_r.adder_r.out2)) ≈ [0.015, 0.025] atol = 1.0e-12
            @test isempty(fmu_r.components)

            # Both-order saved-index and whole-series reads after scalar-first clock query
            sol_psf_is = solve(
                prob_r, Tsit5(); dt = 0.01, adaptive = false,
                save_idxs = [sys_r.adder_r.c]
            )
            @test sol_psf_is(0.025; idxs = sys_r.adder_r.out2) ≈ 0.025 atol = 1.0e-12
            @test sol_psf_is[sys_r.adder_r.out2, 3] ≈ 0.02 atol = 1.0e-12
            @test sol_psf_is[sys_r.adder_r.out2] ≈ expected atol = 1.0e-12
            @test isempty(fmu_r.components)

            sol_psf_si = solve(
                prob_r, Tsit5(); dt = 0.01, adaptive = false,
                save_idxs = [sys_r.adder_r.c]
            )
            @test sol_psf_si(0.025; idxs = sys_r.adder_r.out2) ≈ 0.025 atol = 1.0e-12
            @test sol_psf_si[sys_r.adder_r.out2] ≈ expected atol = 1.0e-12
            @test sol_psf_si[sys_r.adder_r.out2, 3] ≈ 0.02 atol = 1.0e-12
            @test isempty(fmu_r.components)

            # Interleaved overlapping shifted projected runs (including NoInit + alias_p)
            prob_ov1 = remake(prob_r; tspan = (0.0, 0.06))
            prob_ov2 = remake(prob_ov1; tspan = (0.02, 0.08))
            for init_kw in (NamedTuple(), (initializealg = SciMLBase.NoInit(), alias = ODEAliasSpecifier(alias_p = true)))
                sol_o1 = solve(prob_ov1, Tsit5(); dt = 0.01, adaptive = false, save_idxs = [sys_r.adder_r.c], init_kw...)
                sol_o2 = solve(prob_ov2, Tsit5(); dt = 0.01, adaptive = false, save_idxs = [sys_r.adder_r.c], init_kw...)
                @test sol_o1(0.035; idxs = sys_r.adder_r.out2) ≈ 0.035 atol = 1.0e-12
                @test sol_o2(0.035; idxs = sys_r.adder_r.out2) ≈ 0.015 atol = 1.0e-12
                @test sol_o1[sys_r.adder_r.out2][1:5] ≈ expected atol = 1.0e-12
                @test sol_o2[sys_r.adder_r.out2][1:5] ≈ expected atol = 1.0e-12
                @test isempty(fmu_r.components)
            end

            # Eventful physical-only projection still rejects replay
            set_pr! = MTKBase.setp(sys_r, p_r)
            cb_pe = DiscreteCallback(
                (u, tm, integ) -> tm == 0.02, integ -> set_pr!(integ, 3.0);
                save_positions = (true, true)
            )
            sol_pe = solve(
                prob_r, Tsit5(); dt = 0.01, adaptive = false, tstops = [0.02],
                callback = cb_pe, save_idxs = [sys_r.adder_r.c]
            )
            @test_throws r"tracking states" sol_pe[sys_r.adder_r.out2]
            @test isempty(fmu_r.components)
        finally
            fmu_r.cSetupExperiment, fmu_r.cSetTime, fmu_r.cGetReal = origs_r
        end
    end
end
