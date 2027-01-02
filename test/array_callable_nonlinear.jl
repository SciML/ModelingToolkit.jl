using ModelingToolkit, Test
using ModelingToolkit: t_nounits as t

struct ArrayCallable5378 end
(::ArrayCallable5378)(x) = [x, 2x, 3x]
struct ScalarCallable5378 end
(::ScalarCallable5378)(x, i) = i * x

@testset "Callable parameter projection regression" begin
    @testset "Array-valued callable parameters in nonlinear problems" begin
        @variables y(t) r(t)[1:3]
        @parameters (f::ArrayCallable5378)(..)[1:3]::Real = ArrayCallable5378()
        @named sys = System([0 ~ y + sin(y) - 5.0, r ~ f(y)], t, [y, r], [f])
        csys = mtkcompile(sys; fully_determined = true)
        prob = NonlinearProblem(csys, [y => 0.0])
        @test length(unknowns(csys)) == length(equations(csys)) == 1
        residual = [NaN]
        prob.f(residual, prob.u0, prob.p)
        @test abs(only(residual)) == 5.0
        @test length(parameters(csys)) == 1
        @test [prob.f.observed(r[i], [-2.0], prob.p) for i in 1:3] == [-2.0, -4.0, -6.0]
        @test [prob.f.observed(r[i], [4.0], prob.p) for i in 1:3] == [4.0, 8.0, 12.0]
    end

    @testset "Scalar callable parameter control" begin
        @variables y(t) r(t)[1:3]
        @parameters (g::ScalarCallable5378)(..) = ScalarCallable5378()
        @named scalar = System(
            [0 ~ y + sin(y) - 5.0; [r[i] ~ g(y, i) for i in 1:3]], t, [y, r], [g]
        )
        compiled_scalar = mtkcompile(scalar; fully_determined = true)
        scalar_prob = NonlinearProblem(compiled_scalar, [y => 0.0])
        @test length(unknowns(compiled_scalar)) == length(equations(compiled_scalar)) == 1
        residual = [NaN]
        scalar_prob.f(residual, scalar_prob.u0, scalar_prob.p)
        @test abs(only(residual)) == 5.0
        @test length(parameters(compiled_scalar)) == 1
        @test [scalar_prob.f.observed(r[i], [-2.0], scalar_prob.p) for i in 1:3] == [-2.0, -4.0, -6.0]
        @test [scalar_prob.f.observed(r[i], [4.0], scalar_prob.p) for i in 1:3] == [4.0, 8.0, 12.0]
    end

    @testset "Genuine name collisions are still rejected" begin
        @variables duplicate_name(t)
        variable = duplicate_name
        @parameters duplicate_name
        parameter = duplicate_name
        @test_throws ArgumentError System([0 ~ variable - parameter], t, [variable], [parameter]; name = :conflict)
    end
end
