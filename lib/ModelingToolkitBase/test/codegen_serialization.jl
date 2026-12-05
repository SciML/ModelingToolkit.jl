using Distributed, ModelingToolkitBase, Symbolics, Test
using ModelingToolkitBase: t_nounits as t, D_nounits as D, eval_or_rgf
using SciMLBase: FullSpecialize

@testset "Generated function serialization" begin
    @variables x(t)
    sys = complete(System([D(x) ~ -2.0 * x], t; name = :generated_rhs))

    @testset "Separate disabled expressions" begin
        for iip_config in ((false, true), (true, false))
            disabled = findfirst(!, iip_config)
            first = generate_rhs(sys; iip_config)[disabled]
            original_head = first.head
            try
                first.head = :quote
                second = generate_rhs(sys; iip_config)[disabled]
                @test second !== first

                f = generate_rhs(sys; iip_config, expression = Val{false}, wrap_gfw = Val{true})
                u = [3.0]
                p = ModelingToolkitBase.MTKParameters(sys, [])
                args = disabled == 1 ? (u, p, 0.0) : (zeros(1), u, p, 0.0)
                @test_throws Symbolics.FunctionUnimplementedError f(args...)
            finally
                first.head = original_head
            end
        end
    end

    @testset "Function definition syntax" begin
        build_and_call(expr) = eval_or_rgf(expr; eval_expression = false)(3)
        @test build_and_call(:(mtk_codegen_short_form(x) = -2x)) == -6
        @test build_and_call(
            :(
                function mtk_codegen_long_form(x)
                    return -5x
                end
            )
        ) == -15
    end

    @testset "Execute on a fresh worker" begin
        project = dirname(Base.active_project())
        worker = only(addprocs(1; exeflags = `--project=$project --startup-file=no --threads=1`))
        try
            @everywhere [worker] using ModelingToolkitBase, Symbolics
            for iip in (false, true), from_expr in (false, true), coefficient in (2.0, 5.0)
                sys = complete(System([D(x) ~ -coefficient * x], t; name = :generated_rhs))
                iip_config = (!iip, iip)
                f = ODEFunction{iip, FullSpecialize}(
                    sys; iip_config, expression = from_expr ? Val{true} : Val{false}
                )
                if from_expr
                    f = Core.eval(@__MODULE__, f)
                end
                p = ModelingToolkitBase.MTKParameters(sys, [])
                value, disabled_error = remotecall_fetch(worker, f, p, iip, from_expr) do f, p, iip, from_expr
                    u = [3.0]
                    du = zeros(1)
                    # Evaluating a definition can introduce methods during deserialization.
                    call = from_expr ? Base.invokelatest : (f, args...) -> f(args...)
                    value = if iip
                        call(f.f, du, u, p, 0.0)
                        du
                    else
                        call(f.f, u, p, 0.0)
                    end
                    disabled_error = try
                        args = iip ? (u, p, 0.0) : (du, u, p, 0.0)
                        call(f.f, args...)
                        nothing
                    catch err
                        err
                    end
                    (value, disabled_error)
                end
                @test value == [-3.0 * coefficient]
                @test disabled_error isa Symbolics.FunctionUnimplementedError
            end
        finally
            rmprocs(worker)
        end
    end
end
