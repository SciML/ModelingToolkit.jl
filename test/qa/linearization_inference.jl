using ModelingToolkit
using ModelingToolkit: t_nounits as t, D_nounits as D
using JET
using Test

@variables x(t) w(t) z(t) u(t) y(t)
@named sys = System([D(x) ~ -2x + z + u, D(w) ~ x - w * z, 0 ~ z^3 + z - x, y ~ z + 3w], t)
# consistent, so that no nonlinear solver is needed
const OP = Dict{ModelingToolkit.SymbolicT, ModelingToolkit.SymbolicT}(
    Symbolics.unwrap(k) => v for (k, v) in [x => 2.0, w => 0.5, z => 1.0, u => 0.2]
)

function linearize_points(ssys, lin_fun, ops, ts)
    return ModelingToolkit.__linearize_multiple_op_barrier(
        ssys, lin_fun; ops, ts, allow_input_derivatives = false
    )
end
# dispatches at run time if the types of the results are not inferred
function sum_A(ssys, lin_fun, ops, ts)
    matrices, points = linearize_points(ssys, lin_fun, ops, ts)
    return sum(matrices[1].A) + points[1].t
end
staged(ssys, lin_fun) = linearize(ssys, lin_fun; op = OP)

# With `initialize = true` the initialization returns `u` and `p` as `Any`, so this also covers
# the type assertion in the loop over the operating points. Inference is static, so nothing
# is initialized here.
@testset "Inference of linearization (descriptor = $descriptor, initialize = $initialize)" for descriptor in (false, true),
        initialize in (false, true)

    lin_fun, ssys = linearization_function(sys, [u], [y]; op = OP, initialize, descriptor)
    ops, ts = [OP, OP], [0.0, 1.0]
    argtypes = typeof.((ssys, lin_fun, ops, ts))

    matrices_type, points_type = only(Base.return_types(linearize_points, argtypes)).parameters
    @test isconcretetype(eltype(matrices_type)) && isconcretetype(eltype(points_type))
    JET.@test_opt target_modules = (@__MODULE__,) sum_A(ssys, lin_fun, ops, ts)

    # the names of the matrices of a single operating point are known
    names = descriptor ? (:E, :A, :B, :C, :D, :g, :h) : (:A, :B, :C, :D)
    rt = only(Base.return_types(staged, typeof.((ssys, lin_fun))))
    @test rt <: Tuple{NamedTuple{names}, NamedTuple{(:x, :p, :t)}}

    if !initialize
        matrices, points = @inferred linearize_points(ssys, lin_fun, ops, ts)
        @test length(matrices) == length(points) == 2 && keys(matrices[1]) == names
        JET.@test_call target_modules = (ModelingToolkit,) linearize_points(ssys, lin_fun, ops, ts)
    end
end
