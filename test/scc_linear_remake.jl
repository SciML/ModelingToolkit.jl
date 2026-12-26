using ForwardDiff
using ADTypes: AutoFiniteDiff

function scc_positive_coefficient(x)
    x > 0 || throw(DomainError(x, "coefficient requires a positive upstream solution"))
    return sqrt(x)
end
@register_symbolic scc_positive_coefficient(x)

@testset "SCC linear remake with dependency caches" begin
    @variables x y z
    @parameters a
    @mtkcompile sys = System(
        [x^2 ~ a, scc_positive_coefficient(x) * y + z ~ 4, y - z ~ 0],
        [x, y, z], [a]; guesses = [x => 1.0, y => 1.0, z => 1.0]
    )
    for static in (false, true)
        prob = if static
            SCCNonlinearProblem{false}(sys, SA[x => 1.0, y => 1.0, z => 1.0, a => 4.0]; combine_sccs = false)
        else
            SCCNonlinearProblem(sys, [a => 4.0]; combine_sccs = false)
        end
        for (block, explicit!) in zip(prob.probs, prob.explicitfuns!)
            block isa LinearProblem || continue
            @test block.f.metadata.scc_dependency_caches == !(explicit! isa Returns{Nothing})
        end
        for value in (4.0, big"4.0", ForwardDiff.Dual{ForwardDiff.Tag{typeof(sin), Float64}}(4.0, 1.0)),
                mode in (:solve, :solve!, :step!)
            for cache in prob.p.caches
                fill!(cache, NaN)
            end
            remade = remake(prob; p = [a => value])
            block = only(filter(b -> b isa LinearProblem, remade.probs))
            @test block.f.metadata.scc_dependency_caches
            @test eltype(block.A) == eltype(block.b) == typeof(value)
            @test (block.A isa StaticArray) == static
            sol = if mode === :solve
                solve(remade, NewtonRaphson(; autodiff = AutoFiniteDiff()); abstol = 1.0e-10)
            else
                cache = init(remade, NewtonRaphson(; autodiff = AutoFiniteDiff()); abstol = 1.0e-10)
                mode === :step! && SciMLBase.step!(cache)
                solve!(cache)
            end
            @test SciMLBase.successful_retcode(sol)
            @test sol[x] ≈ sqrt(value) atol = 1.0e-7
            @test sol[y] ≈ 4 / (sqrt(sqrt(value)) + 1) atol = 1.0e-7
            @test sol[z] ≈ sol[y] atol = 1.0e-7
            if value isa ForwardDiff.Dual
                @test ForwardDiff.partials(sol[x])[1] ≈ 1 / 4 atol = 1.0e-7
            end
        end
    end
end

@testset "Independent SCC linear blocks remake eagerly" begin
    @variables x [irreducible = true] y [irreducible = true]
    @parameters a
    @mtkcompile sys = System([a * x + y ~ 4, x - y ~ 0], [x, y], [a])
    for static in (false, true)
        prob = static ? SCCNonlinearProblem{false}(sys, SA[a => 1.0]) :
            SCCNonlinearProblem(sys, [a => 1.0])
        block = only(prob.probs)
        @test block.f.metadata === nothing
        remade = remake(prob; p = [a => 3.0])
        @test only(remade.probs).A != block.A
        @test solve(only(remade.probs)).u ≈ [1, 1]
    end
end
