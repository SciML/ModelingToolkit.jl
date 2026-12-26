using ModelingToolkit, OrdinaryDiffEq, Random, Test
using ModelingToolkit: D_nounits as D, IfLifting, SciMLBase, t_nounits as t
import ModelingToolkitBase as MTKBase
using ModelingToolkitBase: Pre, SymbolicDiscreteCallback
import Symbolics

@testset "Stable condition names and parameter buffer slots" begin
    @testset "IfLifting allocates an unoccupied name" begin
        @variables x(t)
        @discretes ifelse_cond_1(t)::Bool = false __mtk_ifelse_cond_1(t)::Bool = false
        eqs = [
            D(x) ~ ifelse(t < 1, 1, 2) + ifelse(ifelse_cond_1, 10, 0) +
                ifelse(__mtk_ifelse_cond_1, 20, 0),
        ]
        sys = System(eqs, t, [x], [ifelse_cond_1, __mtk_ifelse_cond_1]; name = :collision)
        lifted = mtkcompile(sys; additional_passes = [IfLifting])
        repeated = mtkcompile(sys; additional_passes = [IfLifting])
        @test count(isequal(ifelse_cond_1), parameters(lifted)) == 1
        @test count(isequal(__mtk_ifelse_cond_1), parameters(lifted)) == 1
        @test length(parameters(lifted)) == 3
        @test isequal(parameters(lifted), parameters(repeated))
        @test isequal(equations(lifted), equations(repeated))

        prob = ODEProblem(lifted, [x => 0.0], (0.0, 2.0))
        sol = solve(prob, Tsit5(); abstol = 1.0e-10, reltol = 1.0e-10)
        @test SciMLBase.successful_retcode(sol)
        @test sol.prob.ps[ifelse_cond_1] === false
        @test sol.prob.ps[__mtk_ifelse_cond_1] === false
        @test count(isapprox(1.0), sol.t) == 2
        @test sol(0.5; idxs = x) ≈ 0.5
        @test sol[end][1] ≈ 3.0
    end

    @testset "Symbolic sort keys retain the full index" begin
        @variables a[1:129] z
        getkey = MTKBase.canonical_sort_key ∘ Symbolics.unwrap
        expected = [a[128], a[129]]
        @test getkey(a[128]) != getkey(a[129])
        @test isequal(sort(reverse(expected); by = getkey), expected)
        @test getkey(z^2) != getkey(z^3)
    end

    @testset "Seeded permutations preserve internal parameter buffer slots" begin
        @variables x(t)
        @parameters k = 1.0
        eqs = [D(x) ~ -k * x]
        for seed in 1:12
            params = map(1:4) do i
                name = gensym(:BufferParameter)
                T = @eval begin
                    struct $name end
                    $name
                end
                p = ModelingToolkit.toparam(Symbolics.unwrap(Symbolics.variable(Symbol(:buffer_, i); T)))
                return ModelingToolkit.setdefault(p, T.instance)
            end
            declarations = shuffle(MersenneTwister(seed), [k; params])
            sys = mtkcompile(System(eqs, t, [x], declarations; name = :layout))
            @test isequal(equations(sys), eqs)
            @test isequal(unknowns(sys), [x])
            slots = map(p -> ModelingToolkit.parameter_index(sys, p).idx, params)
            @test slots == [(1, 1), (2, 1), (3, 1), (4, 1)]
        end
    end

    @testset "IfLifting accepts an unflattened completed system" begin
        @variables x(t)
        @discretes __mtk_ifelse_cond_1(t)::Bool = false
        eqs = [D(x) ~ ifelse(t < 1, 1, 2) + ifelse(__mtk_ifelse_cond_1, 10, 0)]
        sys = System(eqs, t, [x], [__mtk_ifelse_cond_1]; name = :unflattened)
        completed = complete(sys; flatten = false)
        @test MTKBase.get_parameter_bindings_graph(completed) === nothing

        lifted = IfLifting(completed)
        @test count(isequal(__mtk_ifelse_cond_1), parameters(lifted)) == 1
        @test length(parameters(lifted)) == 2
    end

    @testset "Discrete clock partitions preserve symbol histories" begin
        @variables x(t)
        @discretes shared(t) = 1.0 once(t) = 2.0
        tick = SymbolicDiscreteCallback(
            [1.0], [shared ~ Pre(shared) + 10, once ~ Pre(once) + 100];
            discrete_parameters = [shared, once], initialize_save_discretes = false
        )
        tock = SymbolicDiscreteCallback(
            [2.0], [shared ~ Pre(shared) + 20];
            discrete_parameters = [shared], initialize_save_discretes = false
        )

        for declarations in ([shared, once], [once, shared])
            sys = mtkcompile(
                System(
                    [D(x) ~ shared + once], t, [x], declarations; name = :clocks,
                    discrete_events = [tick, tock]
                )
            )
            sol = solve(ODEProblem(sys, [x => 0.0], (0.0, 3.0)), Tsit5())
            @test SciMLBase.successful_retcode(sol)
            shared_idx = MTKBase.timeseries_parameter_index(sys, shared).timeseries_idx
            once_idx = MTKBase.timeseries_parameter_index(sys, once).timeseries_idx
            @test (once_idx, shared_idx) == (1, 2)
            @test sol.discretes[shared_idx].t == [1.0, 2.0]
            @test sol.discretes[once_idx].t == [1.0]
            @test sol[shared] == [11.0, 31.0]
            @test sol[once] == [102.0]
            @test sol[end][1] ≈ 249.0
        end
    end
end
