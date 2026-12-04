using ModelingToolkitBase, Test, SparseArrays
using ModelingToolkitBase: t_nounits as t, D_nounits as D
using RuntimeGeneratedFunctions: RuntimeGeneratedFunction
import ModelingToolkitBase as MTKB

# A ring of coupled equations: neighbouring outputs share a little work, distant ones none.
function ring_system(n; name = :ring, split = true)
    @variables x(t)[1:n]
    @parameters k
    eqs = [
        D(x[i]) ~ k * (x[mod1(i + 1, n)] - 2x[i] + x[mod1(i - 1, n)])^2 / (1 + x[i]^2)
            for i in 1:n
    ]
    return mtkcompile(System(eqs, t; name); split)
end

function ring_jacobian(state, k)
    n = length(state)
    rows = collect(1:n)
    prev = mod1.(rows .- 1, n)
    next = mod1.(rows .+ 1, n)
    delta = state[prev] .- 2 .* state .+ state[next]
    denom = 1 .+ state .^ 2
    neighbor = 2k .* delta ./ denom
    diagonal = -2 .* neighbor .- 2k .* state .* delta .^ 2 ./ denom .^ 2
    return sparse([rows; rows; rows], [prev; rows; next], [neighbor; diagonal; neighbor])
end

function build_rhs(sys, rhss; kwargs...)
    p = MTKB.reorder_parameters(sys)
    args = collect(Any, (MTKB.flat_unknowns(sys), p..., t))
    opts = MTKB.BuildFunctionWrapperOptions(;
        p_start = 2, u_arg = 1, n_param_buffers = length(p), kwargs...
    )
    return MTKB.build_function_wrapper(sys, rhss, args, opts)
end

run_expr(ex, args...) = Base.invokelatest(eval(ex), args...)

wrapped_sparse_jacobian_expr(sys; kwargs...) = MTKB.generate_jacobian(
    sys; sparse = true, wrap_gfw = Val{true}, kwargs...
)

# The helper calls of a combined function: the statements of an in-place one, the arguments of
# the `vcat` of an out-of-place one.
is_helper_call(a) = Meta.isexpr(a, :call) && Meta.isexpr(a.args[1], :function)
function count_helpers(ex)
    calls = filter(a -> a isa Expr, ex.args[2].args)
    vcats = filter(a -> Meta.isexpr(a, :call) && a.args[1] === :vcat, calls)
    return count(is_helper_call, calls) + sum(c -> count(is_helper_call, c.args), vcats; init = 0)
end
expect_chunked(ex) = count_helpers(ex) > 1

# The helper calls anywhere in `ex`.
count_helpers_nested(ex) = ex isa Expr ? count(is_helper_call, ex.args) + sum(count_helpers_nested, ex.args; init = 0) : 0

n = 200
sys = ring_system(n)
rhss = [eq.rhs for eq in equations(sys)]
p = MTKB.MTKParameters(sys, [only(parameters(sys)) => 0.7])
u = rand(n)
reference = zeros(n)
run_expr(build_rhs(sys, rhss; chunk_size = 0)[2], reference, u, p, 0.0)

@testset "explicit chunk_size splits the in-place function and matches" begin
    oop, iip = build_rhs(sys, rhss; chunk_size = 300)
    @test expect_chunked(iip)
    @test count_helpers(oop) == 0
    du = zeros(n)
    run_expr(iip, du, u, p, 0.0)
    @test du == reference
    @test run_expr(oop, u, p, 0.0) == reference
end

@testset "automatic mode leaves small functions alone" begin
    oop, iip = build_rhs(sys, rhss; chunk_size = -1)
    @test count_helpers(iip) == 0
    @test oop == build_rhs(sys, rhss; chunk_size = 0)[1]
    @test count_helpers(oop) == 0
end

@testset "chunking is off by default and with chunk_size = 0" begin
    @test MTKB.BuildFunctionWrapperOptions().chunk_size == 0
    @test count_helpers(build_rhs(sys, rhss)[2]) == 0
    @test count_helpers(build_rhs(sys, rhss; chunk_size = 0)[2]) == 0
    @test count_helpers(build_rhs(sys, rhss; chunk_size = 1)[2]) > 0
end

@testset "functions that cannot be split independently are left whole" begin
    @test count_helpers(build_rhs(sys, rhss; chunk_size = 300, create_bindings = true)[2]) == 0
    @test count_helpers(build_rhs(sys, rhss; chunk_size = 300, extra_assignments = [MTKB.Assignment(:unused, 1)])[2]) == 0
    @test count_helpers(build_rhs(sys, rhss; chunk_size = 300, output_type = Tuple)[2]) == 0
    # scalar (non-vector) results
    @test count_helpers(build_rhs(sys, first(rhss); chunk_size = 1)[2]) == 0
end

@testset "automatic mode declines when helpers would recompute shared work" begin
    # every output reads the same large subexpression, so the helpers would each redo it
    @variables y(t)[1:20]
    @parameters kk
    shared = sum(y[i]^2 * sin(y[i] + kk) for i in 1:20)
    eqs = [D(y[i]) ~ shared * y[i] for i in 1:20]
    sys2 = mtkcompile(System(eqs, t; name = :shared))
    rhss2 = [eq.rhs for eq in equations(sys2)]
    @test expect_chunked(build_rhs(sys2, rhss2; chunk_size = 20)[2])
    ir = MTKB.SU.subset_ir(MTKB.get_irstructure(sys2), rhss2)
    @test MTKB._chunk_ranges(ir, rhss2, -1) === nothing
end

@testset "automatic mode splits a large ODE right-hand side" begin
    nbig = 3000
    bigsys = ring_system(nbig; name = :bigring)
    ubig = rand(nbig)
    pbig = MTKB.MTKParameters(bigsys, [only(parameters(bigsys)) => 0.7])
    ir = MTKB.SU.subset_ir(MTKB.get_irstructure(bigsys), [eq.rhs for eq in equations(bigsys)])
    @test length(ir) > MTKB.DEFAULT_CHUNK_THRESHOLD
    big_rhss = [eq.rhs for eq in equations(bigsys)]
    # generic build_function_wrapper callers are not chunked by default
    @test count_helpers(build_rhs(bigsys, big_rhss)[2]) == 0
    expr_oop, expr_iip = MTKB.generate_rhs(bigsys, MTKB.GeneratedFunctionOptions(; expression = Val{true}))
    @test expect_chunked(expr_iip)
    expected = zeros(nbig)
    run_expr(build_rhs(bigsys, big_rhss)[2], expected, ubig, pbig, 0.0)
    du = zeros(nbig)
    run_expr(expr_iip, du, ubig, pbig, 0.0)
    @test du == expected
    analytical = [
        0.7 * (ubig[mod1(i + 1, nbig)] - 2ubig[i] + ubig[mod1(i - 1, nbig)])^2 / (1 + ubig[i]^2)
            for i in 1:nbig
    ]
    @test du ≈ analytical
    prob = ODEProblem(bigsys, [bigsys.x => ubig, only(parameters(bigsys)) => 0.7], (0.0, 1.0))
    du_prob = zeros(nbig)
    prob.f(du_prob, ubig, prob.p, 0.0)
    @test du_prob == expected

    @testset "in-place-only RHS" begin
        _, only_iip = MTKB.generate_rhs(bigsys; expression = Val{true}, iip_config = (false, true))
        @test count_helpers(only_iip) == 0
        oop, iip = MTKB.generate_rhs(bigsys; expression = Val{false}, iip_config = (false, true))
        fill!(du, NaN)
        @test iip(du, ubig, pbig, 0.0) === du
        @test du == expected
        @test du ≈ analytical
        shared = copy(ubig)
        @test iip(shared, shared, pbig, 0.0) === shared
        @test shared ≈ analytical
        @test_throws MTKB.Symbolics.FunctionUnimplementedError oop(ubig, pbig, 0.0)
    end

    @testset "repeated sparse ODE Jacobian" begin
        state = sin.(1:nbig)
        @test count_helpers_nested(wrapped_sparse_jacobian_expr(bigsys)) > 1

        op = [bigsys.x => state, only(parameters(bigsys)) => 0.7]
        first_prob = ODEProblem(bigsys, op, (0.0, 1.0); jac = true, sparse = true)
        second_prob = ODEProblem(bigsys, op, (0.0, 1.0); jac = true, sparse = true)
        first_writer = first_prob.f.jac
        second_writer = second_prob.f.jac
        @test typeof(first_writer.f_iip) === typeof(second_writer.f_iip)

        J = copy(first_prob.f.jac_prototype)
        expected = ring_jacobian(state, 0.7)
        time_write(writer, params) = @timed Base.invokelatest(writer, J, state, params, 0.0)
        fill!(nonzeros(J), NaN)
        @test time_write(first_writer, first_prob.p).value === J
        @test J ≈ expected
        fill!(nonzeros(J), NaN)
        @test time_write(second_writer, second_prob.p).bytes < 4096
        @test J ≈ expected

        overlapping = view(nonzeros(J), 1:nbig)
        overlapping .= state
        @test second_writer(J, overlapping, second_prob.p, 0.0) === J
        @test J ≈ expected
    end

    @testset "unwrapped sparse Jacobian expression" begin
        state = sin.(1:nbig)
        expected = ring_jacobian(state, 0.7)
        J = similar(MTKB.W_sparsity(bigsys), Float64)
        _, expr = MTKB.generate_jacobian(bigsys; sparse = true)
        writer = RuntimeGeneratedFunction(ModelingToolkitBase, ModelingToolkitBase, expr)

        fill!(nonzeros(J), NaN)
        @test writer(J, state, pbig, 0.0) === J
        @test J ≈ expected

        overlapping = view(nonzeros(J), 1:nbig)
        overlapping .= state
        @test writer(J, overlapping, pbig, 0.0) === J
        @test J ≈ expected
    end
end

@testset "aliased output still works without chunking; chunked with separate buffers is bitwise equal" begin
    @variables y(t)[1:4]
    ring = mtkcompile(System([D(y[i]) ~ y[mod1(i + 1, 4)]^2 for i in 1:4], t; name = :small))
    ring_rhss = [eq.rhs for eq in equations(ring)]
    ring_p = MTKB.MTKParameters(ring, [])
    for kwargs in ((;), (; chunk_size = 0))
        iip = build_rhs(ring, ring_rhss; kwargs...)[2]
        buffer = [1.0, 2.0, 3.0, 4.0]
        @test run_expr(iip, buffer, buffer, ring_p, 0.0) === buffer
        @test buffer == [4.0, 9.0, 16.0, 1.0]
    end
    chunked = build_rhs(ring, ring_rhss; chunk_size = 1)[2]
    @test expect_chunked(chunked)
    out = zeros(4)
    @test run_expr(chunked, out, [1.0, 2.0, 3.0, 4.0], ring_p, 0.0) === out
    @test out == [4.0, 9.0, 16.0, 1.0]
end

@testset "chunk sizes are the statements reachable from each slice" begin
    full_ir = MTKB.get_irstructure(sys)
    reachable(r) = length(MTKB.SU.subset_ir(full_ir, rhss[r]))
    total = reachable(1:n)
    for target in (150, 300, 1000)
        ranges = MTKB._chunk_ranges(full_ir, rhss, target)
        @test ranges !== nothing
        @test reduce(vcat, collect.(ranges)) == 1:n
        # a slice is closed as soon as it reaches the target, and not before
        @test all(r -> reachable(r) >= target, ranges[1:(end - 1)])
        @test all(r -> reachable(first(r):(last(r) - 1)) < target, ranges[1:(end - 1)])
    end
    # the unrelated statements of a shared IR do not affect the sizes
    subset_ir = MTKB.SU.subset_ir(full_ir, rhss)
    @test MTKB._chunk_ranges(subset_ir, rhss, 300) == MTKB._chunk_ranges(full_ir, rhss, 300)
    @test MTKB._chunk_ranges(full_ir, rhss, total) === nothing
    @test MTKB._chunk_ranges(full_ir, rhss, 0) === nothing
end

@testset "non-Array output types are not chunked" begin
    # a minimal labelled-vector type whose `vcat` would not reproduce the requested output
    struct LabelledVec <: AbstractVector{Float64}
        data::Vector{Float64}
        labels::Vector{Symbol}
    end
    Base.size(v::LabelledVec) = size(v.data)
    Base.getindex(v::LabelledVec, i::Int) = v.data[i]
    Base.setindex!(v::LabelledVec, x, i::Int) = (v.data[i] = x)
    Base.similar(v::LabelledVec, ::Type{Float64}, dims::Dims{1}) =
        LabelledVec(zeros(dims), v.labels[1:min(end, dims[1])])
    for output_type in (LabelledVec, Vector{Float64}, Array)
        kwargs = (; chunk_size = 1, output_type)
        expected = output_type === LabelledVec ? 0 : 1
        @test (count_helpers(build_rhs(sys, rhss; kwargs...)[2]) > 0) == (expected > 0)
    end
    @test build_rhs(sys, rhss; chunk_size = 1, output_type = LabelledVec) ==
        build_rhs(sys, rhss; chunk_size = 0, output_type = LabelledVec)
end

@testset "unspecified output type keeps the runtime container of the out-of-place function" begin
    # `similar` keeps the wrapper, `vcat` of wrappers does not
    struct LabelledU <: AbstractVector{Float64}
        data::Vector{Float64}
    end
    Base.size(v::LabelledU) = size(v.data)
    Base.getindex(v::LabelledU, i::Int) = v.data[i]
    Base.setindex!(v::LabelledU, x, i::Int) = (v.data[i] = x)
    Base.similar(::LabelledU, ::Type{Float64}, dims::Dims{1}) = LabelledU(zeros(dims))
    MTKB.SU.Code.create_array(::Type{LabelledU}, ::Nothing, ::Val{1}, ::Val, vals...) =
        LabelledU(collect(Float64, vals))
    Base.vcat(a::LabelledU, rest::LabelledU...) = vcat(a.data, (r.data for r in rest)...)

    oop, iip = build_rhs(sys, rhss; chunk_size = 1)
    oop0, iip0 = build_rhs(sys, rhss; chunk_size = 0)
    @test count_helpers(iip) > 1
    @test count_helpers(oop) == 0
    @test oop == oop0
    lu = LabelledU(u)
    result = run_expr(oop, lu, p, 0.0)
    @test result isa LabelledU
    @test typeof(result) === typeof(run_expr(oop0, lu, p, 0.0))
    @test result == reference
    du = zeros(n)
    run_expr(iip, du, lu, p, 0.0)
    @test du == reference
    # an explicit plain Array type is still `vcat`ed
    @test count_helpers(build_rhs(sys, rhss; chunk_size = 1, output_type = Array)[1]) > 1
end

@testset "sparse Jacobian" begin
    jac_exprs(; kwargs...) = MTKB.generate_jacobian(sys; sparse = true, expression = Val{true}, kwargs...)
    wrapped_jac_expr(; kwargs...) = wrapped_sparse_jacobian_expr(sys; kwargs...)
    _, iip_ref = jac_exprs(; chunk_size = 0)
    @test count_helpers_nested(iip_ref) == 0
    pattern = similar(MTKB.W_sparsity(sys), Float64)
    Jref = copy(pattern)
    fill!(nonzeros(Jref), NaN)
    @test run_expr(iip_ref, Jref, u, p, 0.0) === Jref
    @test !any(isnan, nonzeros(Jref))

    oop, _ = jac_exprs(; chunk_size = 300)
    wrapped = wrapped_jac_expr(; chunk_size = 300)
    @test count_helpers_nested(wrapped) > 1
    J = copy(pattern)
    fill!(nonzeros(J), NaN)
    @test run_expr(wrapped, J, u, p, 0.0) === J
    @test J == Jref
    @test rowvals(J) == rowvals(Jref) && J.colptr == Jref.colptr
    @test count_helpers_nested(oop) == 0
    J_oop = run_expr(oop, u, p, 0.0)
    @test J_oop == Jref
    @test rowvals(J_oop) == rowvals(Jref) && J_oop.colptr == Jref.colptr

    @testset "one-sided callbacks with a forced split" begin
        for config in ((true, false), (false, true))
            expr = wrapped_jac_expr(; chunk_size = 300, iip_config = config)
            @test (count_helpers_nested(expr) > 1) == config[2]
            if config[1]
                @test run_expr(expr, u, p, 0.0) == Jref
                @test_throws MTKB.Symbolics.FunctionUnimplementedError run_expr(expr, copy(pattern), u, p, 0.0)
            else
                @test_throws MTKB.Symbolics.FunctionUnimplementedError run_expr(expr, u, p, 0.0)
                @test run_expr(expr, copy(pattern), u, p, 0.0) == Jref
            end
        end
    end

    @testset "concurrent first calls to the overlapping-buffer fallback" begin
        calls = Ref(0)
        ready = Base.Event()
        eval_module = Module(:LazyJacobianEvalProbe, true, false)
        function evaluate(expr)
            calls[] += 1
            wait(ready)
            return Core.eval(@__MODULE__, expr)
        end
        Core.eval(eval_module, :(const eval = $evaluate))
        expr = wrapped_jac_expr(; chunk_size = 300, eval_expression = true, eval_module)
        writer = eval(expr)
        function write_overlapping()
            J = copy(pattern)
            state = view(nonzeros(J), 1:n)
            state .= u
            return Base.invokelatest(writer, J, state, p, 0.0)
        end

        first_call = @async write_overlapping()
        yield()
        @test calls[] == 1
        second_call = @async write_overlapping()
        yield()
        notify(ready)
        @test fetch(first_call) == Jref
        @test fetch(second_call) == Jref
        @test write_overlapping() == Jref
        @test calls[] == 1
    end

    @testset "shifted Vector alias" begin
        J = copy(pattern)
        values = nonzeros(J)
        GC.@preserve values begin
            state = unsafe_wrap(Vector{Float64}, pointer(values, 2), n)
            state .= u
            @test run_expr(wrapped, J, state, p, 0.0) == Jref
        end
    end

    # A Jacobian of this size is not split automatically.
    @test jac_exprs()[2] == iip_ref

    # The check of the sparsity pattern of the output stays outside of the helpers.
    checked = wrapped_jac_expr(; chunk_size = 300, checkbounds = true)
    @test count_helpers_nested(checked) > 1
    J = copy(pattern)
    @test run_expr(checked, J, u, p, 0.0) == Jref
    @test_throws AssertionError run_expr(checked, sparse(ones(n, n)), u, p, 0.0)
    @test_throws AssertionError run_expr(jac_exprs(; chunk_size = 300, checkbounds = true)[2], sparse(ones(n, n)), u, p, 0.0)
    @test_throws AssertionError run_expr(jac_exprs(; chunk_size = 0, checkbounds = true)[2], sparse(ones(n, n)), u, p, 0.0)

    # Optimization rules of the caller are given the sparse matrix, so nothing is split.
    @test count_helpers_nested(wrapped_jac_expr(; chunk_size = 300, optimize = Any[])) == 0

    # A system without an independent variable.
    @variables y[1:n]
    @parameters c
    nlsys = mtkcompile(System([0 ~ c * y[i]^2 + y[mod1(i + 1, n)] - y[mod1(i + 7, n)] * y[i] for i in 1:n]; name = :nl))
    nlp = MTKB.MTKParameters(nlsys, [c => 0.3])
    nlref = MTKB.generate_jacobian(nlsys; sparse = true, expression = Val{true}, chunk_size = 0)
    nlchunked = wrapped_sparse_jacobian_expr(nlsys; chunk_size = 300)
    @test count_helpers_nested(nlchunked) > 1 && count_helpers_nested(nlref[2]) == 0
    Jnl = run_expr(nlref[1], u, nlp)
    Jnl2 = copy(Jnl)
    fill!(nonzeros(Jnl2), NaN)
    @test run_expr(nlchunked, Jnl2, u, nlp) === Jnl2
    @test Jnl2 == Jnl

    # Asked for the in-place function only, a chunked build does not generate the other one.
    only_iip = build_rhs(
        sys, rhss; chunk_size = 300, require_chunking = true,
        codegen_function_options = MTKB.GeneratedFunctionOptions(; expression = Val{true}).codegen |>
            c -> MTKB.setproperties(c, (; iip_config = (false, true)))
    )
    @test only_iip[1] === nothing && expect_chunked(only_iip[2])
    out = zeros(n)
    run_expr(only_iip[2], out, u, p, 0.0)
    @test out == reference

    # A dense Jacobian is generated as before.
    dense(; kwargs...) = MTKB.generate_jacobian(sys; expression = Val{true}, kwargs...)
    @test dense(; chunk_size = 300) == dense(; chunk_size = 0)
end

@testset "lazy generated function compilation context" begin
    expr = :(x -> x + 1)
    default = MTKB.LazyGeneratedFunction(expr, MTKB.GeneratedFunctionOptions())
    equivalent = MTKB.LazyGeneratedFunction(copy(expr), MTKB.GeneratedFunctionOptions())
    @test default == equivalent
    @test hash(default) == hash(equivalent)
    for opts in (
            MTKB.GeneratedFunctionOptions(; eval_expression = true),
            MTKB.GeneratedFunctionOptions(; eval_module = @__MODULE__),
            MTKB.GeneratedFunctionOptions(; compiler_options = MTKB.CompilerOptions(; optlevel = 1)),
        )
        @test default != MTKB.LazyGeneratedFunction(expr, opts)
    end
end

@testset "forced sparse Jacobian with overlapping parameters" begin
    state = sin.(1:n)
    k = 0.7
    expected = ring_jacobian(state, k)
    for split in (false, true)
        ring = split ? sys : ring_system(n; split)
        expr = wrapped_sparse_jacobian_expr(ring; chunk_size = 300)
        @test count_helpers_nested(expr) > 1
        gen_writer() = MTKB.generate_jacobian(
            ring; sparse = true, chunk_size = 300, expression = Val{false}, wrap_gfw = Val{true}
        )
        first_writer, writer = gen_writer(), gen_writer()
        @test typeof(first_writer.f_iip) === typeof(writer.f_iip)
        @test only(MTKB.SciMLBase.numargs(writer.f_iip)) == 4

        params = split ? p : [k]
        J = similar(MTKB.W_sparsity(ring), Float64)
        @test writer(J, state, params, 0.0) === J
        @test J ≈ expected

        overlapping = view(nonzeros(J), 1:1)
        parameter_inputs = if split
            (overlapping, MTKB.MTKParameters(overlapping, p.initials, p.discrete, p.constant, p.nonnumeric, p.caches))
        else
            (overlapping,)
        end
        for params in parameter_inputs
            overlapping[1] = k
            @test writer(J, state, params, 0.0) === J
            @test J ≈ expected
        end
    end
end
