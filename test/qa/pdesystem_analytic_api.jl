using ModelingToolkit
using Test
import ModelingToolkitBase

@testset "Documented PDESystem analytic API" begin
    for name in (:get_analytic, :get_analytic_func, :has_analytic, :has_analytic_func)
        @test isdefined(ModelingToolkit, name) && isdefined(ModelingToolkitBase, name) &&
            getfield(ModelingToolkit, name) === getfield(ModelingToolkitBase, name)
        @static if VERSION >= v"1.11"
            @test Base.ispublic(ModelingToolkit, name)
        end
    end

    @variables t x u(..)
    field = u(t, x)
    analytic = [field ~ x + t]
    @named pde = PDESystem(
        [Differential(t)(field) ~ 1], Equation[], [t ∈ (0.0, 1.0), x ∈ (0.0, 1.0)],
        [t, x], [u], []; analytic,
    )

    @test ModelingToolkit.has_analytic(pde)
    @test ModelingToolkit.has_analytic_func(pde)
    @test isequal(ModelingToolkit.get_analytic(pde), analytic)
    @test ModelingToolkit.get_analytic_func(pde)[field](Float64[], 0.25, 1.0) == 1.25
end
