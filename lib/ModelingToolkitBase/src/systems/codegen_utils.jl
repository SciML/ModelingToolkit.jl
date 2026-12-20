const _COMPILE_OPTIONS = Dict{Symbol, Int}(
    :off => 0,
    :on => 1,
    :all => 2,
    :min => 3,
)

"""
    CompilerOptions(; optlevel = -1, compile = :default, infer = :default)

Options controlling the Julia compiler for generated functions.

Note that this feature is considered experimental.

# Keywords

- `optlevel::Int = -1`: LLVM optimization level (0-3), or -1 to inherit from the module.
- `compile::Union{Int, Symbol} = :default`: Compilation mode as an integer (0=off, 1=on,
  2=all, 3=min), or -1 to inherit. It also accepts `:off`, `:on`, `:all`, `:min`, and
  `:default`.
- `infer::Union{Int, Bool, Symbol} = :default`: Type inference mode as 0 (off), 1 (on), or
  -1 (inherit). It also accepts `Bool` and `:default`.

# Returns

- `CompilerOptions`: Compiler options suitable for a generated-function constructor.

# Examples

```julia
using ModelingToolkitBase

CompilerOptions(optlevel = 3, compile = :all, infer = true)
```
"""
struct CompilerOptions
    optlevel::Int
    compile::Int
    infer::Int
end

function CompilerOptions(;
        optlevel::Int = -1, compile::Union{Int, Symbol} = :default,
        infer::Union{Int, Bool, Symbol} = :default
    )
    _compile = if compile isa Symbol
        compile === :default ? -1 : get(_COMPILE_OPTIONS, compile) do
                throw(ArgumentError("Invalid compile option: $compile. Valid options: :default, :off, :on, :all, :min"))
        end
    else
        compile
    end
    _infer = if infer isa Symbol
        infer === :default ? -1 :
            throw(ArgumentError("Invalid infer option: $infer. Valid options: :default, true, false"))
    elseif infer isa Bool
        Int(infer)
    else
        infer
    end
    return CompilerOptions(optlevel, _compile, _infer)
end

_has_options(co::CompilerOptions) = co.optlevel != -1 || co.compile != -1 || co.infer != -1

# Normalize an `expression`/`wrap_gfw`-style option (`Val{true}`/`Val{false}` as a type or
# instance, or a `Bool`) to a `Bool`.
_gfo_bool(::Type{Val{B}}) where {B} = B::Bool
_gfo_bool(::Val{B}) where {B} = B::Bool
_gfo_bool(b::Bool) = b

"""
    GeneratedFunctionOptions{expression, wrap_gfw}(; kwargs...)

Options for the code-generation entry points (`generate_rhs`, `generate_jacobian`, ...):
the "output/compile" layer sitting one level above `BuildFunctionWrapperOptions`.
It controls how the generated code is realized (returned as an `Expr` vs compiled to a
callable, and whether wrapped in a `GeneratedFunctionWrapper`) and holds a nested
`Symbolics.CodegenFunctionOptions` (`codegen`) with the low-level code-generation options
threaded down to `build_function_wrapper`.

`expression` and `wrap_gfw` are `Bool` type parameters (each accepts `Val{true}`/`Val{false}`
or a `Bool` in the keyword constructor). Both gate the return type of the generators —
`expression` selects `Expr` vs a compiled callable, `wrap_gfw` selects wrapping in a
`GeneratedFunctionWrapper` — so making them type parameters lets the generators branch on
them statically. All other options are fields, so for a fixed `(expression, wrap_gfw)` the
type is invariant to their values.

# Keyword arguments

- `expression`, `wrap_gfw`: as above (lifted into the type parameters).
- `eval_expression`: whether to `eval` the generated code (vs `RuntimeGeneratedFunctions`).
- `eval_module`: the module used to realize the generated code.
- `compiler_options`: a [`CompilerOptions`](@ref).
- `codegen_function_options`: a `Symbolics.CodegenFunctionOptions` with the code-generation
  options forwarded down to `build_function_wrapper`.
"""
struct GeneratedFunctionOptions{expression, wrap_gfw}
    eval_expression::Bool
    eval_module::Module
    compiler_options::CompilerOptions
    codegen::Symbolics.CodegenFunctionOptions
end

function GeneratedFunctionOptions(;
        expression = Val{true}, wrap_gfw = Val{false},
        eval_expression = false, eval_module = @__MODULE__,
        compiler_options::CompilerOptions = CompilerOptions(),
        codegen_function_options::Symbolics.CodegenFunctionOptions = Symbolics.CodegenFunctionOptions()
    )
    return GeneratedFunctionOptions{_gfo_bool(expression), _gfo_bool(wrap_gfw)}(
        eval_expression, eval_module, compiler_options, codegen_function_options
    )
end

# Recover the `expression`/`wrap_gfw` switches as `Val` types for dispatch into
# `maybe_compile_function` / for branching in generator bodies.
expression_val(::GeneratedFunctionOptions{E}) where {E} = Val{E}
wrap_gfw_val(::GeneratedFunctionOptions{E, W}) where {E, W} = Val{W}

"""
    ObservedFunctionCache(sys, opts::GeneratedFunctionOptions; steady_state = false)

Build an `ObservedFunctionCache` for `sys`, taking `eval_expression`, `eval_module`,
`checkbounds`, and `optimize` from `opts` (its own `expression` type parameter decides
whether an `Expr` or a live `ObservedFunctionCache` is returned) rather than as separate
keywords. This is the form every `*Function` constructor should use, since they already
have a `GeneratedFunctionOptions` (`opts.codegen` off a `SciMLFunctionOptions`) on hand.
"""
function ObservedFunctionCache(
        sys, opts::GeneratedFunctionOptions{E}; steady_state::Bool = false
    ) where {E}
    (; eval_expression, eval_module) = opts
    checkbounds = opts.codegen.checkbounds
    optimize = opts.codegen.optimize
    return if E
        :(
            $ObservedFunctionCache(
                $sys, Dict(), $steady_state, $eval_expression,
                $eval_module, $checkbounds, $optimize
            )
        )
    else
        ObservedFunctionCache(
            sys, Dict(), steady_state, eval_expression, eval_module, checkbounds,
            optimize,
        )
    end
end

"""
    ObservedFunctionCache(sys; expression, steady_state, eval_expression, eval_module, checkbounds, optimize)

Backward-compatible keyword constructor, kept for callers that don't have a
`GeneratedFunctionOptions` on hand. Assembles one from the given keywords and forwards to
[`ObservedFunctionCache(sys, ::GeneratedFunctionOptions)`](@ref).
"""
function ObservedFunctionCache(
        sys; expression = Val{false}, steady_state::Bool = false, eval_expression = false,
        eval_module = @__MODULE__, checkbounds = true, optimize = nothing,
    )
    opts = GeneratedFunctionOptions(;
        expression, eval_expression, eval_module,
        codegen_function_options = Symbolics.CodegenFunctionOptions(; checkbounds, optimize)
    )
    return ObservedFunctionCache(sys, opts; steady_state)
end

"""
    SciMLFunctionOptions{expression}(; kwargs...)

Bundle of options shared by the `SciMLBase.*Function` constructors (`ODEFunction`,
`DAEFunction`, `SDEFunction`, `NonlinearFunction`, `OptimizationFunction`,
`DDEFunction`, `SDDEFunction`, `DiscreteFunction`, `ImplicitDiscreteFunction`,
`IntervalNonlinearFunction`, `SemilinearODEFunction`, `ODEInputFunction`). Holds a
nested [`GeneratedFunctionOptions`](@ref) (`codegen`) for the code-generation
options, plus the options specific to assembling a `*Function` (Jacobian/tgrad
requests, sparsity, initialization data, the `u0`/`p`/`t` specialization inputs).

`expression` is a `Bool` **type parameter** (not a field), matching
`GeneratedFunctionOptions`: `SciMLFunctionOptions{true}` requests code generation
that returns an `Expr`, `SciMLFunctionOptions{false}` requests a runtime-callable
function. Everything else is a field, so for a fixed `expression` the type is
invariant to the option *values* — constructors that thread this struct through
are not recompiled per keyword-set, but they *are* specialized (deliberately) on
`expression`. `wrap_gfw` is not exposed here: every `*Function` constructor
builds its `codegen` with `wrap_gfw = Val{true}`, so it is fixed rather than
threaded through as an option.

Not every field is consumed by every constructor (e.g. `OptimizationFunction`
does not consume `analytic`/`initialization_data`; `ODEInputFunction` does not
consume `expression`/`check_compatibility`) — these are documented no-ops on
constructors that don't have a use for them, rather than a reason to keep the
field out of the shared struct. `t` in particular is only relevant for
time-dependent functions; constructors for time-independent problems (e.g.
`NonlinearFunction`, `OptimizationFunction`, `IntervalNonlinearFunction`) simply
don't consume it.

# Keyword arguments

- `u0`, `p`, `t`: the operating point / independent variable inputs used for
  `iip`/`spec` specialization.
- `jac`, `tgrad`, `sparsity`: whether to generate a Jacobian / time-gradient, and
  whether to report Jacobian sparsity.
- `paramjac`: whether to generate the jacobian of the right-hand side with respect
  to the parameters.
- `sparse`: whether generated Jacobians/mass matrices should be sparse.
- `analytic`: an optional analytic solution function.
- `simplify`: whether to run `SymbolicUtils.simplify` on the symbolic
  derivative-related quantities (Jacobians, time-gradients, mass matrices, and,
  for `OptimizationFunction`, cost/constraint gradients and Hessians) after
  differentiation and before code generation. It never affects RHS codegen.
- `initialization_data`: optional `OverrideInitData` for problem initialization.
- `check_compatibility`: whether to validate the system against the target
  `*Function`/`*Problem` type before assembling it.
- `expression`, `eval_expression`, `eval_module`, `compiler_options`, and the
  `Symbolics.CodegenFunctionOptions` fields (`checkbounds`, `optimize`,
  `nanmath`, `wrap_code`, `iip_config`, `sort_addmul`, `similarto`,
  `outputidxs`, `skipzeros`): forwarded into the nested `codegen`.

Any other keyword is accepted and silently dropped (forwarded into, and
discarded by, `Symbolics.CodegenFunctionOptions`'s own trailing `kwargs...`).
This is the backward-compatibility escape hatch for the `kwargs...` wrappers
each `*Function` constructor keeps around this struct: unknown keywords —
whether genuinely irrelevant or leaked in from unrelated call sites (e.g.
MTKBase's initialization-problem plumbing, which forwards a problem's keywords
indiscriminately to every constructor it touches) — are ignored rather than
raising a `MethodError`.
"""
struct SciMLFunctionOptions{expression}
    codegen::GeneratedFunctionOptions{expression, true}
    u0::Any
    p::Any
    t::Any
    jac::Bool
    tgrad::Bool
    paramjac::Bool
    sparse::Bool
    sparsity::Bool
    analytic::Any
    simplify::Bool
    initialization_data::Any
    check_compatibility::Bool
end

function SciMLFunctionOptions(;
        u0 = nothing, p = nothing, t = nothing,
        jac::Bool = false, tgrad::Bool = false, paramjac::Bool = false,
        sparse::Bool = false,
        sparsity::Bool = false, analytic = nothing, simplify::Bool = false,
        initialization_data = nothing, expression = Val{false},
        check_compatibility::Bool = true,
        eval_expression::Bool = false, eval_module::Module = @__MODULE__,
        compiler_options::CompilerOptions = CompilerOptions(),
        checkbounds::Bool = false, optimize = nothing,
        nanmath::Bool = true, wrap_code::Tuple = (identity, identity),
        iip_config::NTuple{2, Bool} = (true, true), sort_addmul::Bool = false,
        similarto = nothing, outputidxs = nothing, skipzeros::Bool = false,
        kwargs...,
    )
    E = _gfo_bool(expression)
    # The leftover `kwargs...` here is the backward-compatibility escape hatch: callers of
    # the `*Function` constructors' `kwargs...` wrappers may pass keywords that belong to
    # neither `SciMLFunctionOptions` nor `Symbolics.CodegenFunctionOptions` (e.g. options
    # that only apply to a sibling constructor, or that leak in through MTKBase's
    # initialization-problem plumbing). `CodegenFunctionOptions` has its own trailing
    # `kwargs...` that silently discards anything it doesn't recognize, so nothing needs
    # to be named here for this to be safe — unknown keywords are dropped, not errored on.
    codegen = GeneratedFunctionOptions(;
        expression = Val{E}, wrap_gfw = Val{true}, eval_expression, eval_module,
        compiler_options,
        codegen_function_options = Symbolics.CodegenFunctionOptions(;
            nanmath, wrap_code, checkbounds, iip_config, sort_addmul, optimize,
            similarto, outputidxs, skipzeros, kwargs...,
        )
    )
    return SciMLFunctionOptions{E}(
        codegen, u0, p, t, jac, tgrad, paramjac, sparse, sparsity, analytic, simplify,
        initialization_data, check_compatibility,
    )
end

# Recover the `expression` switch as a `Val` type for dispatch/return in method bodies.
expression_val(::SciMLFunctionOptions{E}) where {E} = Val{E}

const _COMPILER_OPTIONS_SUPPORTED = isdefined(Base.Experimental, :set_compile!)

# Fallback modules with module-level compiler options for Julia versions
# that don't support per-method compiler options (Base.Experimental.set_compile!).
# We pre-create modules for the most common combinations:
#   - optimize=0
#   - optimize=1
#   - optimize=0, infer=false
# On Julia versions with per-method support, these modules are still defined
# but without any special compiler options (they are never used in that case).
module _EvalModuleOpt0
    @static if !isdefined(Base.Experimental, :set_compile!)
        Base.Experimental.@compiler_options optimize = 0
        import RuntimeGeneratedFunctions
        RuntimeGeneratedFunctions.init(@__MODULE__)
    end
end
module _EvalModuleOpt1
    @static if !isdefined(Base.Experimental, :set_compile!)
        Base.Experimental.@compiler_options optimize = 1
        import RuntimeGeneratedFunctions
        RuntimeGeneratedFunctions.init(@__MODULE__)
    end
end
module _EvalModuleOpt0NoInfer
    @static if !isdefined(Base.Experimental, :set_compile!)
        Base.Experimental.@compiler_options optimize = 0 infer = false
        import RuntimeGeneratedFunctions
        RuntimeGeneratedFunctions.init(@__MODULE__)
    end
end

"""
    _resolve_fallback_eval_module(co::CompilerOptions)

Return a pre-made module with the appropriate module-level compiler options for the
given `CompilerOptions`. This is used as a fallback on Julia versions that do not support
per-method compiler options. Only a limited set of option combinations is supported;
unsupported combinations will throw an error.
"""
function _resolve_fallback_eval_module(co::CompilerOptions)
    if co.compile != -1
        throw(
            ArgumentError(
                "Non-default `compile` compiler option is not supported on Julia $VERSION. " *
                    "Per-method compiler options require Julia with `Base.Experimental.set_compile!` support."
            )
        )
    end
    if co.optlevel == 0 && co.infer == -1
        return _EvalModuleOpt0
    elseif co.optlevel == 1 && co.infer == -1
        return _EvalModuleOpt1
    elseif co.optlevel == 0 && co.infer == 0
        return _EvalModuleOpt0NoInfer
    else
        throw(
            ArgumentError(
                "The compiler option combination (optlevel=$(co.optlevel), infer=$(co.infer)) " *
                    "is not supported on Julia $VERSION without per-method compiler options. " *
                    "Supported fallback combinations: (optlevel=0), (optlevel=1), (optlevel=0, infer=false)."
            )
        )
    end
end

"""
    $(TYPEDSIGNATURES)

Given a function expression `expr`, return a callable version of it.

# Keyword arguments
- `eval_expression`: Whether to use `eval` to make `expr` callable. If `false`, uses
  RuntimeGeneratedFunctions.jl.
- `eval_module`: The module to `eval` the expression `expr` in. If `!eval_expression`,
  this is the cache and context module for the `RuntimeGeneratedFunction`.
- `compiler_options`: A [`CompilerOptions`](@ref) controlling LLVM optimization level,
  compilation mode, and type inference for the generated function.
  Non-default options are unsupported for scratch constructors when `eval_expression = true`.

Without `eval_expression`, on Julia versions before 1.12, the helpers that chunked code
generation marks (`_mark_helper`), the helpers of a chunked function and the function that
fills the stored values of a chunked sparse Jacobian, are compiled as
`RuntimeGeneratedFunction`s of their own (see `_compile_closed_calls`). Any other code in
`expr`, such as the closures of a system's `preface`, is compiled as it is.
"""
function eval_or_rgf(
        expr::Expr; eval_expression = false, eval_module = @__MODULE__,
        compiler_options::CompilerOptions = CompilerOptions()
    )
    if _is_scratch_constructor(expr)
        if !eval_expression
            return _compile_scratch_constructor(expr; eval_module, compiler_options)
        elseif _has_options(compiler_options)
            throw(ArgumentError("non-default compiler_options are unsupported for scratch constructors with eval_expression = true"))
        end
    end
    if _has_options(compiler_options)
        if _COMPILER_OPTIONS_SUPPORTED
            expr = _inject_compiler_options_meta(expr, compiler_options)
        else
            if eval_module !== @__MODULE__
                throw(
                    ArgumentError(
                        "Cannot use both a non-default `eval_module` and non-default `compiler_options` " *
                            "on Julia $VERSION. Per-method compiler options require `Base.Experimental.set_compile!` support."
                    )
                )
            end
            eval_module = _resolve_fallback_eval_module(compiler_options)
        end
    end
    if eval_expression
        return eval_module.eval(expr)
    else
        return _compile_rgf(expr, eval_module, compiler_options)
    end
end

eval_or_rgf(::Nothing; kws...) = nothing

# Whether `eval_or_rgf` compiles marked helpers separately (see `_compile_closed_calls`).
const _SEPARATE_CLOSED_CALLS = VERSION < v"1.12"

# The `RuntimeGeneratedFunction` of the function expression `expr`, whose compiler options,
# if any, are already applied (as metadata, or by the choice of `eval_module`).
function _compile_rgf(expr::Expr, eval_module, compiler_options::CompilerOptions)
    if _SEPARATE_CLOSED_CALLS
        expr = _compile_closed_calls(expr, eval_module, compiler_options)
    end
    return drop_expr(RuntimeGeneratedFunction(eval_module, eval_module, expr))
end

"""
    _compile_closed_calls(expr, eval_module, compiler_options)

Return the function expression `expr` with each call of a marked helper, a function that
chunked code generation calls where it defines it, `(function (a, b, ...) ... end)(x, y, ...)`,
and marks with `_mark_helper`, replaced by a call of a `RuntimeGeneratedFunction` of its own.
These are the helpers of a chunked function (`_call_chunks`) and the function that fills the
stored values of a chunked sparse Jacobian (`chunked_sparse_jacobian`), whose bodies are
whole generated functions of their arguments that use no local variable of the code around
them. Other code, such as a closure in the `preface` of a system, which may read a local
variable in ways that no syntactic scan sees (for example through an interpolation in quoted
syntax), is left as it is, and an `expr` without a marked helper is returned itself.

`RuntimeGeneratedFunctions` makes each closure in its body an opaque closure. On Julia 1.10
and 1.11, an opaque closure that is not inlined is compiled for arguments of type `Any`, so
every call in a large helper would be dynamically dispatched and allocate. A helper of its
own is compiled for the types of its arguments, like any other function, so `eval_or_rgf`
does this on those versions (`_SEPARATE_CLOSED_CALLS`). A call from a
`RuntimeGeneratedFunction` into one compiled together with it may still box its arguments
that are not arrays (such as `MTKParameters` and the time): on Julia 1.10 always, on later
versions when the caller is itself called from a `RuntimeGeneratedFunction`, as the helpers
of a sparse Jacobian are. This allocates a few dozen bytes per helper call. From Julia
1.12, opaque closures are compiled for the types of their arguments and allocate nothing,
so the helpers are left as they are.
"""
function _compile_closed_calls(ex, eval_module, compiler_options::CompilerOptions)
    ex isa Expr || return ex
    ex.head === :quote && return ex
    if Meta.isexpr(ex, :call) && _is_marked_helper(ex.args[1])
        f = _unmark_helper(ex.args[1])
        if _has_options(compiler_options) && _COMPILER_OPTIONS_SUPPORTED
            f = _inject_compiler_options_meta(f, compiler_options)
        end
        callee = _compile_rgf(f, eval_module, compiler_options)
        args = Any[_compile_closed_calls(a, eval_module, compiler_options) for a in @view ex.args[2:end]]
        return Expr(:call, callee, args...)
    end
    args = Any[_compile_closed_calls(a, eval_module, compiler_options) for a in ex.args]
    # Code without a marked helper is kept as the very same expression.
    all(i -> args[i] === ex.args[i], eachindex(args)) && return ex
    return Expr(ex.head, args...)
end

# The metadata that marks a helper function of chunked code generation (`_mark_helper`). Julia
# ignores metadata it does not know, so the marked function behaves as the unmarked one.
const _HELPER_MARK = :__mtk_generated_helper

# Mark the anonymous function expression `f`, with plain argument names, which generated code
# calls where it defines it and whose body uses no local variable of the code around it, as a
# helper that `_compile_closed_calls` compiles separately.
function _mark_helper(f::Expr)
    @assert _is_plain_anonymous_function(f)
    body = f.args[2]
    stmts = Meta.isexpr(body, :block) ? body.args : Any[body]
    return Expr(:function, f.args[1], Expr(:block, Expr(:meta, _HELPER_MARK), stmts...))
end

function _is_marked_helper(f)
    _is_plain_anonymous_function(f) || return false
    body = f.args[2]
    Meta.isexpr(body, :block) && !isempty(body.args) || return false
    mark = body.args[1]
    return Meta.isexpr(mark, :meta, 1) && mark.args[1] === _HELPER_MARK
end

_unmark_helper(f::Expr) = Expr(:function, f.args[1], Expr(:block, f.args[2].args[2:end]...))

function _is_plain_anonymous_function(f)
    Meta.isexpr(f, :function, 2) || return false
    signature = f.args[1]
    return Meta.isexpr(signature, :tuple) && all(arg -> arg isa Symbol, signature.args)
end

# Add to `names` the symbols that occur in `ex` outside quoted syntax.
function _referenced_names!(names::Set{Symbol}, ex)
    if ex isa Symbol
        push!(names, ex)
    elseif ex isa Expr && ex.head !== :quote
        foreach(a -> _referenced_names!(names, a), ex.args)
    end
    return names
end

# Realize the generated constructor without eval: only function leaves become RGFs.
# All other fields are literal constructor data, so this also works in the caller's world.
function _compile_scratch_component(expr; eval_module, compiler_options)
    expr isa Expr || return expr
    if _is_scratch_constructor(expr)
        return _compile_scratch_constructor(expr; eval_module, compiler_options)
    elseif Meta.isexpr(expr, :tuple)
        return Tuple(map(x -> _compile_scratch_component(x; eval_module, compiler_options), expr.args))
    elseif Meta.isexpr(expr, :macrocall) && expr.args[1] == GlobalRef(Base, Symbol("@noinline"))
        helper = deepcopy(expr.args[end])
        insert!(helper.args[2].args, 1, Expr(:meta, :noinline))
        return eval_or_rgf(helper; eval_module, compiler_options)
    elseif Meta.isexpr(expr, :function) || Meta.isexpr(expr, :->)
        return eval_or_rgf(expr; eval_module, compiler_options)
    end
    throw(ArgumentError("unsupported scratch constructor component: $(expr.head)"))
end

function _compile_scratch_constructor(expr; eval_module, compiler_options)
    callee = expr.args[1]
    constructor = if Meta.isexpr(callee, :curly)
        Core.apply_type(_ScratchChunkedFunction, callee.args[2])
    else
        _ScratchJacobian
    end
    fields = map(x -> _compile_scratch_component(x; eval_module, compiler_options), expr.args[2:end])
    return constructor(fields...)
end

function _inject_compiler_options_meta(expr::Expr, co::CompilerOptions)
    if expr.head === :function || expr.head === :->
        body = expr.args[2]
        metas = Expr[]
        co.optlevel != -1 && push!(metas, Expr(:meta, Expr(:optlevel, co.optlevel)))
        co.compile != -1 && push!(metas, Expr(:meta, Expr(:compile, co.compile)))
        co.infer != -1 && push!(metas, Expr(:meta, Expr(:infer, co.infer)))
        if body isa Expr && body.head === :block
            new_body = Expr(:block, metas..., body.args...)
        else
            new_body = Expr(:block, metas..., body)
        end
        return Expr(expr.head, expr.args[1], new_body)
    end
    return expr
end

"""
    $(TYPEDSIGNATURES)

Return the name for the `i`th argument in a function generated by `build_function_wrapper`.
"""
function generated_argument_name(i::Int)
    return Symbol(:__mtk_arg_, i)
end

function compute_array_variable_buffer_idxs(@nospecialize(args); ignore_vars = Set{SymbolicT}(), ignore_arg_idxs = nothing)
    return _compute_array_variable_buffer_idxs(args isa Vector ? args : collect(args), ignore_vars, ignore_arg_idxs)
end

function _compute_array_variable_buffer_idxs(args::Vector, ignore_vars, ignore_arg_idxs = nothing)
    # map array symbolic to an identically sized array where each element is (buffer_idx, idx_in_buffer)
    var_to_arridxs = Dict{SymbolicT, Vector{Tuple{Int, Int}}}()
    for (i, arg) in enumerate(args)
        # filter out non-arrays
        # any element of args which is not an array is assumed to not contain a
        # scalarized array symbolic. This works because the only non-array element
        # is the independent variable
        arg isa AbstractVector{SymbolicT} || continue
        # entire arg-vectors whose decomposition is already accounted for (e.g. the
        # parameter slice, handled via the cached `param_var_to_arridxs`) are skipped
        # here so we never re-run `split_indexed_var`/`get_stable_index` on them.
        ignore_arg_idxs === nothing || i in ignore_arg_idxs && continue

        # go through symbolics
        for (j, var) in enumerate(arg)
            var = unwrap(var)
            # filter out non-array-symbolics
            arrvar, isarr = split_indexed_var(var)
            isarr || continue
            arrvar in ignore_vars && continue
            # get and/or construct the buffer storing indexes
            idxbuffer = get(var_to_arridxs, arrvar, nothing)
            if idxbuffer === nothing
                idxbuffer = map(Returns((0, 0)), SU.stable_eachindex(arrvar))
            end
            idxbuffer[SU.as_linear_idx(SU.shape(arrvar), get_stable_index(var))] = (i, j)
            var_to_arridxs[arrvar] = idxbuffer
        end
    end

    return var_to_arridxs
end

function array_variable_buffer_idxs_to_assignments(
        var_to_arridxs::Dict{SymbolicT, Vector{Tuple{Int, Int}}};
        argument_name = generated_argument_name, buffer_offset = 0,
        filter_vars = nothing,
    )
    assignments = Assignment[]
    for (arrvar, idxs) in var_to_arridxs
        filter_vars === nothing || arrvar in filter_vars || continue
        # all elements of the array need to be present in `args` to form the
        # reconstructing assignment
        any(iszero ∘ first, idxs) && continue

        var_size_expr = Expr(:tuple)
        sharrvar = SU.shape(arrvar)
        for ax in sharrvar
            push!(var_size_expr.args, length(ax))
        end

        # if they are all in the same buffer, we can take a shortcut and `view` into it
        if allequal(Iterators.map(first, idxs))
            buffer_idx = first(first(idxs)) + buffer_offset
            idxs = map(last, idxs)
            shape = SU.ShapeVecT((1:length(idxs),))
            # if all the elements are contiguous and ordered, turn the array of indexes into a range
            # to help reduce allocations
            if first(idxs) < last(idxs) && vec(idxs) == first(idxs):last(idxs)
                expr = Expr(:call, view, argument_name(buffer_idx), first(idxs):last(idxs))
            elseif vec(idxs) == first(idxs):-1:last(idxs)
                expr = Expr(:call, view, argument_name(buffer_idx), first(idxs):-1:last(idxs))
            elseif length(idxs) <= 16
                expr = Expr(:call, SVector)
                append!(expr.args, idxs)
                expr = Expr(:call, view, argument_name(buffer_idx), expr)
            else
                expr = Expr(:call, view, argument_name(buffer_idx), idxs)
            end
        else
            if length(idxs) <= 16
                expr = Expr(:call, SVector)
            else
                expr = Expr(:vect)
            end
            for idx in idxs
                i, j = idx
                push!(expr.args, Expr(:ref, argument_name(i), j))
            end
        end
        expr = Expr(:call, reshape, expr, var_size_expr)
        if any(!isone ∘ first, sharrvar)
            expr_origin = Expr(:call, Origin)
            for ax in sharrvar
                push!(expr_origin.args, first(ax))
            end
            expr = Expr(:call, expr_origin, expr)
        end
        push!(assignments, Assignment(arrvar, expr))
    end

    return assignments
end

"""
    $(TYPEDSIGNATURES)

Given the arguments to `build_function_wrapper`, return a list of assignments which
reconstruct array variables if they are present scalarized in `args`.

# Keyword Arguments

- `argument_name` a function of the form `(::Int) -> Symbol` which takes the index of
  an argument to the generated function and returns the name of the argument in the
  generated function.
"""
function array_variable_assignments(
        @nospecialize(args...); ignore_vars = Set{SymbolicT}(), filter_vars = nothing,
        argument_name = generated_argument_name, buffer_offset = 0, ignore_arg_idxs = nothing
    )
    var_to_arridxs = compute_array_variable_buffer_idxs(args; ignore_vars, ignore_arg_idxs)
    return array_variable_buffer_idxs_to_assignments(var_to_arridxs; argument_name, buffer_offset, filter_vars)
end

function find_recordvars_is_atomic(ex::SymbolicT)
    return SU.default_is_atomic(ex) && Symbolics.issymstruct(ex)
end

function find_recordvars_recurse(ex::SymbolicT)
    return iscall(ex) && !is_symstruct_field(ex) && find_arrvars_recurse(ex)
end

function search_record_arguments!(buffer, expr)
    SU.search_variables!(
        buffer, expr; is_atomic = find_recordvars_is_atomic, recurse = find_recordvars_recurse
    )
    return nothing
end

function substitute_record_arguments(ir, expr, rules)
    isempty(rules) && return expr
    return SU.IRSubstituter{false}(ir, rules; filterer = find_recordvars_recurse)(expr)
end

function expand_codegen_record!(rules, active, ir, record, supplied, obs_subber)
    root, _ = record_key_root(record)
    (haskey(rules, record) || record in supplied || root in supplied) && return
    record in active && throw(ArgumentError(lazy"Cyclic dependencies in the leaves of $record."))
    push!(active, record)

    value = obs_subber(record_as_literal(record))
    dependencies = Set{SymbolicT}()
    search_record_arguments!(SU.IRStructureSearchBuffer(ir, dependencies), value)
    for dependency in dependencies
        expand_codegen_record!(rules, active, ir, dependency, supplied, obs_subber)
    end
    rules[record] = substitute_record_arguments(ir, value, rules)
    delete!(active, record)
    return nothing
end

function lower_codegen_record_arguments(ir, expr, args::Vector{Any}, extra_assignments, pref, obs_subber)
    records = Set{SymbolicT}()
    search = SU.IRStructureSearchBuffer(ir, records)
    search_record_arguments!(search, expr)
    isempty(records) && return expr

    supplied = Set{SymbolicT}()
    for arg in args
        if arg isa SymbolicT
            push!(supplied, arg)
        elseif arg isa AbstractArray{SymbolicT}
            union!(supplied, arg)
        end
    end
    for assignment in Iterators.flatten((extra_assignments, something(pref, ())))
        assignment isa Assignment || continue
        lhs = assignment.lhs
        lhs isa SymbolicT && push!(supplied, lhs)
    end

    rules = Dict{SymbolicT, SymbolicT}()
    active = Set{SymbolicT}()
    for record in records
        expand_codegen_record!(rules, active, ir, record, supplied, obs_subber)
    end
    return substitute_record_arguments(ir, expr, rules)
end

"""
    $(TYPEDSIGNATURES)

Check if the variable `var` is a delayed variable, where `iv` is the independent
variable.
"""
function isdelay(var, iv)
    iv === nothing && return false
    if iscall(var) && ModelingToolkitBase.isoperator(var, Differential)
        return isdelay(arguments(var)[1], iv)
    end
    isvariable(var) || return false
    isparameter(var) && return false
    if iscall(var) && !ModelingToolkitBase.isoperator(var, SU.Operator)
        args = arguments(var)
        length(args) == 1 || return false
        arg = args[1]
        isequal(arg, iv) && return false
        iscall(arg) || return true
        issym(operation(arg)) && !iscalledparameter(arg) && return false
        return true
    end
    return false
end

"""
The argument of generated functions corresponding to the history function.
"""
const DDE_HISTORY_FUN = SSym(:___history___; type = SU.FnType{Tuple{Any, <:Real}, Vector{Real}, Nothing}, shape = SU.Unknown(1))
const BVP_SOLUTION = SSym(:__sol__; type = SU.FnType{Tuple{<:Real}, Vector{Real}, Nothing}, shape = SU.Unknown(1))
const DDE_AT_IDX_SYM = SSym(:__delayvar_idxₘₜₖ; type = Int, shape = UnitRange{Int}[])
const DDE_DELAY_SYM = SSym(:__delayxₘₜₖ; type = Real, shape = UnitRange{Int}[])

"""
    $(TYPEDSIGNATURES)

Turn delayed unknowns in `eqs` into calls to `DDE_HISTORY_FUNCTION`.

# Arguments

- `sys`: The system of DDEs.
- `eqs`: The equations to convert.

# Keyword Arguments

- `param_arg`: The name of the variable containing the parameter object.
- `histfn`: The history function to use for codegen, called as `histfn(p, t)`
"""
function delay_to_function(
        sys::AbstractSystem, eqs = full_equations(sys); param_arg = MTKPARAMETERS_ARG, histfn = DDE_HISTORY_FUN
    )
    return delay_to_function(
        eqs,
        get_iv(sys),
        Dict{Any, Int}(operation(s) => i for (i, s) in enumerate(unknowns(sys))),
        parameters(sys),
        histfn; param_arg
    )
end
function delay_to_function(eqs::Vector, iv, sts, ps, h; param_arg = MTKPARAMETERS_ARG)
    return delay_to_function.(eqs, (iv,), (sts,), (ps,), (h,); param_arg)
end
function delay_to_function(eq::Equation, iv, sts, ps, h; param_arg = MTKPARAMETERS_ARG)
    return delay_to_function(eq.lhs, iv, sts, ps, h; param_arg) ~ delay_to_function(
        eq.rhs, iv, sts, ps, h; param_arg
    )
end
function delay_to_function(expr, iv, sts, ps, h; param_arg = MTKPARAMETERS_ARG)
    if isdelay(expr, iv)
        v = operation(expr)
        time = arguments(expr)[1]
        idx = sts[v]
        return term(getindex, h(param_arg, time), idx, type = Real)
    elseif iscall(expr)
        return maketerm(
            typeof(expr),
            operation(expr),
            map(x -> delay_to_function(x, iv, sts, ps, h; param_arg), arguments(expr)),
            metadata(expr)
        )
    else
        return expr
    end
end

function __search_dervars_recurse(x::SymbolicT)
    return iscall(x) && Moshi.Match.@match x begin
        BSImpl.Term(; f) && if f isa Operator end => false
        _ => true
    end
end

struct ParameterArrayAssignments
    var_to_arridxs::Dict{SymbolicT, Vector{Tuple{Int, Int}}}
end

function should_invalidate_mutable_cache_entry(::Type{ParameterArrayAssignments}, patch::NamedTuple)
    return haskey(patch, :ps)
end

function find_arrvars_is_atomic(ex::SymbolicT)
    return SU.default_is_atomic(ex) && Symbolics.isarraysymbolic(ex)
end

# Chunking of very large in-place functions, see the `chunk_size` option of
# `BuildFunctionWrapperOptions`. Sizes are counted in reachable `IRStructure` statements.
const DEFAULT_CHUNK_THRESHOLD = 20000
const DEFAULT_CHUNK_SIZE = 500
# Automatic chunking is skipped if the helpers' sub-IRs together are larger than this multiple
# of the whole function's IR, i.e. if they would recompute too many shared subexpressions.
const DEFAULT_MAX_CHUNK_DUPLICATION = 1.25

# An atomic term can hold a non-constant index (`x[k]`, `Pre(x[k])`, `y(t - τ[k])`),
# and codegen needs the indexed array, so only elements with constant indices stop the search
function find_arrvars_recurse(ex::SymbolicT)
    return !SU.default_is_atomic(ex) || !has_const_int_indices(ex)
end

"""
    BuildFunctionWrapperOptions(; kwargs...)

Options for [`build_function_wrapper`](@ref). Bundles the wrapper-specific options
together with a nested `Symbolics.CodegenFunctionOptions` (the `codegen` field)
holding the code-generation options that are ultimately forwarded to
`codegen_function`.

Threading a single `BuildFunctionWrapperOptions` (one concrete type) instead of a
`kwargs...` bundle means the body of `build_function_wrapper` is compiled once
regardless of which options are set. Keeping the code-generation options in a
nested `CodegenFunctionOptions` means that if `codegen_function` gains new options
this struct does not need to change — they ride along inside `codegen`.

The keyword constructor mirrors the historical keyword arguments of
`build_function_wrapper`. The code-generation options (including `wrap_code` and
`optimize`) are collected into the nested `codegen`. `build_function_wrapper` reads
`wrap_code`/`optimize` from `codegen` and writes the transformed values back — the
composed `wrap_code`, the resolved `optimize`, and the `output_type`-derived
`similarto` — before calling `codegen_function`. Keywords not recognized by
`CodegenFunctionOptions` are ignored, matching the previous behaviour.

# Keyword Arguments

- `p_start`, `p_end`: Denotes the indexes in `args` where the buffers of the splatted
  `MTKParameters` object are present. These are collapsed into a single argument and
  destructured inside the function. `p_start` must also be provided for non-split systems
  since it is used by `wrap_delays`.
- `u_arg`: The index in `args` of the argument corresponding to `unknowns(sys)` (the `u`
  vector). If `-1` (the default), the u vector is not treated specially. Otherwise, the
  argument must be a `Vector` and is wrapped in a `DestructuredArgs` with the common
  identifier `MTKUNKNOWNS_ARG`, giving it the predictable name `___mtkunknowns___`.
- `compress_args`: A list of argument ranges that end before `p_start`.
  Each range will be compressed into a single argument to the function. For example,
  If there are 5 elements in `args` and `compress_args = [2:3]`, then the generated function
  will take 4 arguments, where the second should be an indexable collection of the second
  and third elements in `args`.
- `wrap_delays`: Whether to transform delayed unknowns of `sys` present in `expr` into
  calls to a history function. The history function is added to the list of arguments
  right before parameters, at the index `p_start`.
- `histfn`: The history function to use for transforming delayed terms. For any delayed
  term `x(expr)`, this is called as `histfn(p, expr)` where `p` is the parameter object.
- `histfn_symbolic`: The symbolic history function variable to add as an argument to the
  generated function.
- `create_bindings`: Whether to explicitly destructure arrays of symbolics present in
  `args` in the generated code. If `false`, all usages of the individual symbolics will
  instead call `getindex` on the relevant argument. This is useful if the generated
  function writes to one of its arguments and expects subsequent code to use the new
  values. Note that the collapsed `MTKParameters` argument will always be explicitly
  destructured regardless of this keyword argument.
- `output_type`: The type of the output buffer. If `mkarray` (see below) is `nothing`,
  this will be passed to the `similarto` argument of `build_function`. If `output_type`
  is `Tuple`, `expr` will be wrapped in `SymbolicUtils.Code.MakeTuple` (regardless of
  whether it is scalar or an array).
- `mkarray`: A function which accepts `expr` and `output_type` and returns a code
  generation object similar to `MakeArray` or `MakeTuple` to be used to generate
  code for `expr`.
- `wrap_mtkparameters`: Whether to collapse parameter buffers for a split system into a
  argument.
- `extra_assignments`: Extra `Assignment` statements to prefix to `expr`, after all other
  assignments.
- `chunk_size`: Off (`0`) by default. Very large generated functions take superlinear time to
  compile, so when the right-hand side is a vector whose reachable `IRStructure` statements
  number more than $DEFAULT_CHUNK_THRESHOLD, it is split into helper functions that each build a slice
  of the output, and the generated in-place function calls them in turn while the out-of-place
  function `vcat`s their results. `-1` does this automatically, into helpers reaching about
  $DEFAULT_CHUNK_SIZE statements each, unless the helpers would recompute too many shared
  subexpressions, or, with `require_chunking`, more than one of them would make the same call
  that is not a known scalar math function of Julia numbers (such as a call of a callable
  parameter, of a registered function, or of a method of a Julia function on a type of the
  user), whose cost is not known; `0` (the default) never splits; a positive value splits
  any function with more reachable statements than `chunk_size` into helpers of about
  `chunk_size` statements. The
  statements of each slice are counted by a traversal of the IR from its elements.
  Automatic chunking (`chunk_size = -1`) without `require_chunking` writes `out` directly
  and requires `out` to share no memory with the inputs.
  Explicitly requested (`chunk_size > 0`) and sparse chunked in-place functions give the
  same result as the unchunked one, which reads its
  inputs before it stores the results, for any arguments whose memory is reachable through
  their fields, including inputs that share memory with `out`. Its helpers write `out`
  directly only if the inputs provably share no memory with it (`_chunk_inputs_disjoint`):
  `out` is an `Array` or a `SubArray` of one, and walking the fields and array elements of
  every input finds no array whose bytes meet those of `out`. This holds without allocating
  for numbers, arrays, `MTKParameters` (including array-valued constants, interpolations and
  other callables held as nonnumeric parameters, and `DiffCache` caches), tuples and array
  wrappers. Otherwise the helpers write a copy of `out`, which is copied back once they have
  all run (undefined elements of `out` that they do not write stay undefined): for an input that aliases `out`, an array with `#undef` elements, an `@atomic`
  field that may hold a reference, or inputs too large to walk within a budget of about
  `length(out)` values (at least 256; a `Dict` with references costs its number of slots),
  which bounds the walk by the cost of the copy. An
  `out` of another type, such as a `ComponentArray`, always takes this copying path. Not
  covered: global state read by registered functions or held in modules, raw addresses held
  as integers or wrapped by `unsafe_wrap`, and separate `mmap` views of the same file.
  Automatic chunking (`chunk_size = -1`) without `require_chunking` writes `out` directly
  and requires `out` to share no memory with the inputs.
- `chunk_sharing`: `:recompute` (default) recomputes shared work in each helper.
  `:scratch` computes shared real scalar values once and passes them through scratch. It does
  not split a function with explicit `outputidxs`, since its helpers reorder the writes.
  Scratch sharing pays off when the argument number types are uniform. With mixed
  number types, union-typed helpers compile and run slower, so `:recompute` may be better.
  The in-place callable also accepts `(out, scratch, args...)` to reuse storage; use
  [`scratch_length`](@ref) for its required size. With `wrap_gfw = true`, call
  `f.f_iip(out, scratch, args...)` directly: the extra scratch argument is not accepted
  by `GeneratedFunctionWrapper` itself.
- `require_chunking`: Return `nothing` instead of the functions if `chunk_size` does not lead
  to a split. For callers that only want to generate `expr` in this form if it is chunked,
  and have a whole form to fall back on: automatic chunking (`chunk_size = -1`) then also
  declines to repeat a shared call of unknown cost in more than one helper, as described
  under `chunk_size`. A `SparseMatrixCSC` `expr` is then split by its stored values, after
  `optimize` has been applied to the whole matrix: the first argument of the in-place
  function is the stored-value vector (such as `J.nzval`), not the matrix, and the
  out-of-place function is an unimplemented stub.
- `codegen_function_options`: A [`Symbolics.CodegenFunctionOptions`](@ref) holding the
  code-generation options forwarded to `codegen_function`. `build_function_wrapper` reads
  `wrap_code` and `optimize` from it and writes the transformed values back (the composed
  `wrap_code`, the resolved `optimize`, and the `output_type`-derived `similarto`) before
  generating code. The backwards-compatible keyword form of `build_function_wrapper`
  assembles this from loose keyword arguments; direct callers of this constructor must pass
  a fully-formed `CodegenFunctionOptions` (the constructor accepts no other keywords).
"""
struct BuildFunctionWrapperOptions
    p_start::Int
    # `nothing` means "resolve from `sys`/`args` in the struct-based method"
    p_end::Union{Nothing, Int}
    compress_args::Vector{UnitRange{Int}}
    non_standard_param_layout::Bool
    u_arg::Int
    # `nothing` means "resolve to `is_dde(sys)` in the struct-based method"
    wrap_delays::Union{Nothing, Bool}
    histfn::Any
    histfn_symbolic::SymbolicT
    create_bindings::Bool
    output_type::Any
    mkarray::Any
    wrap_mtkparameters::Bool
    extra_assignments::Vector{Assignment}
    n_param_buffers::Union{Nothing, Int}
    chunk_size::Int
    chunk_sharing::Symbol
    require_chunking::Bool
    codegen::Symbolics.CodegenFunctionOptions
end

function _validate_chunk_sharing(chunk_sharing::Symbol)
    chunk_sharing in (:recompute, :scratch) || throw(ArgumentError("invalid chunk_sharing: $chunk_sharing"))
    return nothing
end

function BuildFunctionWrapperOptions(;
        p_start::Integer = 2, p_end = nothing, compress_args = UnitRange{Int}[],
        non_standard_param_layout = false, u_arg::Integer = -1, wrap_delays = nothing,
        histfn = DDE_HISTORY_FUN, histfn_symbolic = histfn,
        create_bindings = false, output_type = nothing, mkarray = nothing,
        wrap_mtkparameters = true, extra_assignments = Assignment[],
        n_param_buffers = nothing, chunk_size::Integer = 0, chunk_sharing::Symbol = :recompute, require_chunking::Bool = false,
        codegen_function_options::Symbolics.CodegenFunctionOptions = Symbolics.CodegenFunctionOptions()
    )
    # The constructor only accepts valid `build_function_wrapper` options; there is no
    # `kwargs...` sink. Code-generation options are supplied as a fully-formed
    # `CodegenFunctionOptions` via `codegen_function_options` (`build_function_wrapper` reads
    # `wrap_code`/`optimize` from it and writes the transformed values back before calling
    # `codegen_function`). The backwards-compatible keyword form of `build_function_wrapper`
    # is responsible for assembling that `CodegenFunctionOptions` from loose keywords.
    _validate_chunk_sharing(chunk_sharing)
    return BuildFunctionWrapperOptions(
        p_start, p_end, compress_args, non_standard_param_layout, u_arg, wrap_delays,
        histfn, histfn_symbolic, create_bindings, output_type, mkarray,
        wrap_mtkparameters, extra_assignments, n_param_buffers, chunk_size, chunk_sharing,
        require_chunking, codegen_function_options
    )
end

"""
    build_function_wrapper(sys::AbstractSystem, expr, args...; kwargs...)

Backwards-compatibility keyword-argument form of `build_function_wrapper`. The keyword
arguments (documented on `BuildFunctionWrapperOptions`) are bundled into a
`BuildFunctionWrapperOptions` and forwarded to the primary method,
[`build_function_wrapper(sys, expr, args, opts::BuildFunctionWrapperOptions)`](@ref). This
method exists only for backwards compatibility; new code should construct a
`BuildFunctionWrapperOptions` and call that method directly.
`chunk_size` and `require_chunking` are wrapper options and are forwarded to that
constructor, rather than being collected into the Symbolics code-generation options.
"""
Base.@nospecializeinfer function build_function_wrapper(
        sys::AbstractSystem, @nospecialize(expr), @nospecialize(args...); p_start = 2,
        p_end = nothing, compress_args = UnitRange{Int}[],
        non_standard_param_layout = false, u_arg::Integer = -1,
        wrap_delays = is_dde(sys), histfn = DDE_HISTORY_FUN, histfn_symbolic = histfn,
        wrap_code = (identity, identity),
        create_bindings = false, @nospecialize(output_type::Union{Nothing, Type} = nothing), mkarray = nothing,
        wrap_mtkparameters = true, extra_assignments = Assignment[],
        n_param_buffers::Int = -1, chunk_sharing::Symbol = :recompute,
        chunk_size::Integer = 0, require_chunking::Bool = false,
        optimize = nothing, @nospecialize(kwargs...)
    )
    # Thin, backwards-compatible keyword entry point: bundle the options into a single
    # `BuildFunctionWrapperOptions` (computing the `sys`-dependent defaults here, where
    # `sys`/`args` are in scope) and dispatch to the struct-based method below, whose body
    # is compiled once regardless of the options. This shim is the one place that accepts
    # loose code-generation keywords: `wrap_code` and `optimize` (which the struct-based
    # method reads back out of `codegen`) together with any other keywords in `kwargs...`
    # ride into a `CodegenFunctionOptions` (which drops any it does not recognize) passed
    # via `codegen_function_options`.
    opts = BuildFunctionWrapperOptions(;
        p_start, p_end, compress_args, non_standard_param_layout, u_arg, wrap_delays,
        histfn, histfn_symbolic, create_bindings, output_type, mkarray,
        wrap_mtkparameters, extra_assignments, n_param_buffers, chunk_sharing,
        chunk_size, require_chunking,
        codegen_function_options = Symbolics.CodegenFunctionOptions(; wrap_code, optimize, kwargs...)
    )
    return build_function_wrapper(sys, expr, collect(Any, args), opts)
end

# An explicitly requested container is chunked only if it is a plain `Array` (`nothing`, the
# container of the runtime arguments, is handled in `_build_chunked`): the `vcat` of the slices
# would lose or duplicate the metadata of labelled and static containers.
_is_plain_array_type(::Nothing) = true
_is_plain_array_type(T) = T isa Type && T <: Array

# Contiguous slices of the output vector `expr`, each reaching about `target` statements of
# `ir`, or `nothing` if the function should not be chunked. Only the statements reachable from
# the elements of `expr` are counted (a graph traversal, `ir` is typically shared with much
# unrelated work), and each slice is grown element by element until its own reachable
# statements, which are exactly what its helper has to compile, reach `target`.
#
# With `opaque_calls_once`, automatic mode also returns `nothing` if more than one slice would
# reach the same opaque call (`_is_opaque_call`), whose cost is unknown, rather than have each
# helper evaluate it. The chunked sparse Jacobian asks for this, since it falls back to its
# whole evaluator; other functions, such as a right-hand side, are split as without it.
function _chunk_ranges(
        ir::IRStructure{VartypeT}, expr, chunk_size::Int; opaque_calls_once::Bool = false
    )
    chunk_size == 0 && return nothing
    expr isa AbstractVector{SymbolicT} || return nothing
    auto = chunk_size < 0
    single_opaque = auto && opaque_calls_once
    target = auto ? DEFAULT_CHUNK_SIZE : chunk_size
    idxs = map(Base.Fix1(getindex, ir), expr)
    nverts = length(ir)
    visited = falses(nverts)
    reachable = Int32[]
    for idx in idxs
        visited[idx] && continue
        SU.get_reachability!(reachable, ir, idx; visited)
        visited[idx] = true
        push!(reachable, idx)
    end
    total = length(reachable)
    total > (auto ? DEFAULT_CHUNK_THRESHOLD : target) || return nothing

    ranges = UnitRange{Int}[]
    chunked = 0
    start = 1
    empty!(reachable)
    fill!(visited, false)
    # The slice whose helper first reaches each opaque call (with `single_opaque` only).
    opaque_owner = single_opaque ? zeros(Int32, nverts) : Int32[]
    for (i, idx) in enumerate(idxs)
        if !visited[idx]
            SU.get_reachability!(reachable, ir, idx; visited)
            visited[idx] = true
            push!(reachable, idx)
        end
        if length(reachable) >= target || i == length(idxs)
            push!(ranges, start:i)
            chunked += length(reachable)
            if single_opaque
                slice = Int32(length(ranges))
                for node in reachable
                    _is_opaque_call(ir[node]) || continue
                    # Each helper reaching a call evaluates it once more.
                    opaque_owner[node] == 0 || return nothing
                    opaque_owner[node] = slice
                end
            end
            start = i + 1
            empty!(reachable)
            fill!(visited, false)
        end
    end
    length(ranges) > 1 || return nothing
    # Helpers recompute the statements shared between slices.
    auto && chunked > DEFAULT_MAX_CHUNK_DUPLICATION * total && return nothing
    return ranges
end

# The pure scalar functions that the chunking heuristic counts as ordinary statements when
# their operands are numbers of Julia's own types (`_is_known_numeric_type`): arithmetic,
# elementary, comparison and logical functions, `ifelse`, `getindex`, and scalar special
# functions. The functions of NaNMath, which are all scalar math, count too
# (`_is_pure_scalar_function`). A tuple rather than a hashed set, whose hashes of functions
# would not survive precompilation.
const _PURE_SCALAR_FUNCTIONS = (
    +, -, *, /, \, ^, //, inv, div, rem, mod, fld, cld, mod1, abs, abs2, sign, signbit,
    copysign, flipsign, sqrt, cbrt, exp, exp2, exp10, expm1, log, log2, log10, log1p,
    sin, cos, tan, sec, csc, cot, asin, acos, atan, asec, acsc, acot,
    sinh, cosh, tanh, sech, csch, coth, asinh, acosh, atanh, asech, acsch, acoth,
    sind, cosd, tand, sinpi, cospi, deg2rad, rad2deg, hypot, min, max, clamp,
    floor, ceil, round, trunc, real, imag, conj, zero, one, identity, float, muladd, fma,
    ifelse, !, &, |, xor, <, <=, >, >=, ==, !=, isless, isequal, iszero, isone, isnan,
    isinf, isfinite, getindex, gamma, SpecialFunctions.loggamma, SpecialFunctions.digamma,
    SpecialFunctions.trigamma, SpecialFunctions.erf, SpecialFunctions.erfc,
    SpecialFunctions.erfinv, SpecialFunctions.erfcinv, SpecialFunctions.erfcx,
    SpecialFunctions.beta, SpecialFunctions.logbeta, SpecialFunctions.besselj0,
    SpecialFunctions.besselj1, SpecialFunctions.bessely0, SpecialFunctions.bessely1,
)

function _is_pure_scalar_function(f)
    any(g -> g === f, _PURE_SCALAR_FUNCTIONS) && return true
    return f isa Function && parentmodule(typeof(f)) === NaNMath
end

# Whether values of the symbolic type `T` are numbers of the types of Julia itself (or
# ForwardDiff duals), or `Array`s of them, for which the methods of `_PURE_SCALAR_FUNCTIONS`
# are those of Julia and these packages rather than of a user.
function _is_known_numeric_type(@nospecialize(T))
    T isa Union && return _is_known_numeric_type(T.a) && _is_known_numeric_type(T.b)
    T isa Type || return false
    T <: Array && return _is_known_numeric_type(eltype(T))
    T <: Number || return false
    return nameof(Base.moduleroot(parentmodule(T))) in (:Core, :Base, :ForwardDiff)
end

# Whether the statement `x` is a call whose cost the chunking heuristic cannot see, which
# automatic recompute chunking must not evaluate in more than one helper. Each call counts as
# one statement however expensive it is, so splitting could otherwise evaluate a shared
# forcing function in every helper. Only a call of a pure scalar function on operands of
# known numeric types is taken as cheap; any other call is opaque, including a callable
# parameter, a registered function, and a method of a generic function of Julia on a type of
# a user (such as `Base.atan(::Forcing, t)`), whose dispatch selects user code. A dependent
# variable such as `x(t)` is a call of a symbolic function but an input of the generated code.
function _is_opaque_call(x::SymbolicT)
    iscall(x) || return false
    f = operation(x)
    f isa SymbolicT && return isparameter(f)
    _is_pure_scalar_function(f) || return true
    return !all(a -> _is_known_numeric_type(SU.symtype(a)), arguments(x))
end

"""
    _chunk_inputs_disjoint(dests::Tuple, args::Tuple)

Whether the inputs `args` of a chunked in-place function provably share no memory with
the buffers `dests` it writes (its output, and its scratch in scratch mode), nor do those
buffers overlap each other. Only then may the helpers write `dests` directly. Otherwise the
caller writes into fresh buffers and copies the output at the end, so no input value that is
reachable through the fields of the arguments can be read after an earlier helper has
overwritten it.

The proof is structural and does not rely on `Base.dataids`, which wrappers need not
forward:

  - A buffer in `dests` must be an `Array`, or a `SubArray` of one; the byte range of that
    `Array` is what the helpers may write.
  - An input `Array` is disjoint if its byte range does not meet a buffer and, unless its
    elements are pointer-free isbits values, if each element is assigned and disjoint.
  - Pointer-free isbits values (numbers, `nothing`, ...) refer to no other memory.
  - `String`s and `Symbol`s are immutable. Types and modules are not walked: like other
    global state, the fields of a type and the globals of a module are not covered.
  - A `Dict` is disjoint if its storage does not meet a buffer and its keys and values are
    disjoint; with pointer-free isbits keys and values, only its storage is checked.
    Walking its keys and values visits every slot of the table, empty or not, so it costs
    the number of slots (`length(d.slots)`) of the budget, charged before the walk.
  - Any other value (`Tuple`, `MTKParameters`, `SubArray`, `PermutedDimsArray`, `Ref`,
    closures, interpolations, custom wrappers, ...) is disjoint if all its fields are
    defined and disjoint. The fields of a mutable object are stored in that object, which
    Julia never allocates inside an `Array`; an `Array` that `unsafe_wrap`s the address of an
    object is not covered.

The walk gives up, which takes the copying path, when it has visited more values (or
dictionary slots) than the budget `_walk_budget(dests)` (at least `_MIN_WALK_BUDGET`, otherwise the length of the
buffers, which bounds the cost of the copying path), beyond the nesting depth
`_MAX_WALK_DEPTH`, at pointers (`Ptr`, `Core.LLVMPtr`), at undefined fields and array
elements, at `@atomic` fields that may hold references, at a `Memory` reached directly, and
at values with no fields that are not isbits (such as a `Core.SimpleVector`), whose contents
it cannot read. A value whose static type is abstract is walked by a dynamically dispatched
call, and what is reached through it is walked for at most `_MAX_HOP_BUDGET` (511) values,
after which the walk takes the copying path. The copying path is correct for any input,
because the inputs are not written until all helpers have run.

Not covered, because it is not reachable through the fields of the arguments: global state
read by registered functions, raw addresses held as integers or wrapped by `unsafe_wrap`, and
separate `mmap` views of the same file.
"""
function _chunk_inputs_disjoint(dests::Tuple, args::Tuple)
    roots = map(_storage_root, dests)
    _roots_known(roots) || return false
    _dest_roots_disjoint(roots) || return false
    a, b = _root_pair(roots)
    return _each_disjoint_from(a, b, _walk_budget(dests), args...) >= 0
end

# The `Array` whose memory a destination buffer writes, or `nothing` if it is not known, and
# whether that is known from the type of the buffer alone.
_storage_root(x::Array) = x
_storage_root(x::SubArray) = _storage_root(parent(x))
_storage_root(x) = nothing
_has_storage_root(::Type{<:Array}) = true
_has_storage_root(::Type{<:SubArray{T, N, P}}) where {T, N, P} = _has_storage_root(P)
_has_storage_root(::Type) = false

_roots_known(::Tuple{Vararg{Array}}) = true
_roots_known(_) = false

# The walk passes the destination arrays, which are heap objects, rather than isbits byte
# ranges, so that dynamically dispatched calls over abstractly typed values need no boxing.
_root_pair(roots::Tuple{Array}) = (roots[1], nothing)
_root_pair(roots::Tuple{Array, Array}) = roots

_dest_roots_disjoint(::Tuple{Any}) = true
_dest_roots_disjoint(r::Tuple{Any, Any}) = _span_clear(r[1], nothing, _storage_span(r[2]))

# Byte range of the memory of an `Array` or a `Memory`.
function _storage_span(x)
    start = UInt(pointer(x))
    return (start, start + UInt(sizeof(x)))
end

function _span_off(root, s)
    r = _storage_span(root)
    return s[2] <= r[1] || r[2] <= s[1]
end
_span_clear(a, b, s) = _span_off(a, s) && (b === nothing || _span_off(b, s))

# The number of values the walk may visit before it gives up. The copying path costs a copy
# of the buffers and a copy back, so a walk of about as many steps costs no more than the
# path it may avoid; the floor keeps the fast path for small outputs with ordinary inputs.
const _MIN_WALK_BUDGET = 256
_walk_budget(dests::Tuple) = max(_MIN_WALK_BUDGET, sum(length, dests))

# Deep structures take the copying path; the budget also ends cycles.
const _MAX_WALK_DEPTH = 16
# A walk of a value whose type is not known where it is read is a dynamically dispatched
# call, which boxes its `Int` arguments and result unless they are small enough for Julia's
# cache of boxed integers. Such a call is given at most this much of the budget.
const _MAX_HOP_BUDGET = 511
# Values of concrete type are walked inline, up to this many per generated walk.
const _MAX_INLINE_NODES = 64

# Splat recursion rather than `all` with a closure, which can box over heterogeneous tuples.
# `Vararg{Any, N}` makes Julia specialize on the remaining arguments instead of boxing them.
# The walk returns the remaining budget, or -1 if it gave up.
_each_disjoint_from(a, b, budget) = budget
function _each_disjoint_from(a, b, budget, x, rest::Vararg{Any, N}) where {N}
    budget = _disjoint_walk(a, b, 0, budget, x)
    budget < 0 && return budget
    return _each_disjoint_from(a, b, budget, rest...)
end

# A pointer is the only way an isbits value can refer to other memory. Generators may only
# call functions defined before them.
function _ptr_free_type(T)
    isprimitivetype(T) && return !(T <: Ptr || T <: Core.LLVMPtr)
    return all(_ptr_free_type, fieldtypes(T))
end
_ptr_free_isbits(T) = isconcretetype(T) && isbitstype(T) && _ptr_free_type(T)

# Statements that walk the value `val` of declared type `T`, `level` values below the value
# the generated walk was called with. They decrement `budget` per value visited, per call,
# and per array element that needs no visit of its own, and return -1 from the walk if it
# gives up, or `nothing` if `val` needs no check. A value of concrete
# type is walked inline: passing an immutable that holds references to a call that
# inference leaves dynamic, as it may for this recursion, would allocate a box for it. A
# value of abstract type, or of a type that repeats on the current inline path (which keeps
# recursive types from expanding exponentially), is walked by a call.
function _walk_stmts(T, val, level, seen, nodes)
    if isconcretetype(T) && isbitstype(T)
        return _ptr_free_type(T) ? nothing : :(return -1)
    end
    (T === String || T === Symbol || T === Module || T <: Type) && return nothing
    level < _MAX_WALK_DEPTH || return :(return -1)
    if !isconcretetype(T) || T in seen || nodes[] >= _MAX_INLINE_NODES
        return _walk_call(val, level)
    end
    nodes[] += 1
    seen = (seen..., T)
    y = gensym(:value)
    body = Expr(:block, :(budget -= 1), :(budget < 0 && return -1))
    if T <: Array
        push!(body.args, :(_span_clear(a, b, _storage_span($y)) || return -1))
        if !_ptr_free_isbits(eltype(T))
            i = gensym(:i)
            el = _walk_stmts(eltype(T), :(@inbounds $y[$i]), level + 1, seen, nodes)
            # Elements such as `String`s need no visit, but they still cost a step each.
            el === nothing && (el = :(budget -= 1; budget < 0 && return -1))
            push!(
                body.args, :(
                    for $i in eachindex($y)
                        isassigned($y, $i) || return -1
                        $el
                    end
                )
            )
        end
    elseif T <: Dict
        for field in (:slots, :keys, :vals)
            span = :(_storage_span(getfield($y, $(QuoteNode(field)))))
            push!(body.args, :(_span_clear(a, b, $span) || return -1))
        end
        K, V = keytype(T), valtype(T)
        if !(_ptr_free_isbits(K) && _ptr_free_isbits(V))
            k, v = gensym(:key), gensym(:val)
            kex = _walk_stmts(K, k, level + 1, seen, nodes)
            vex = _walk_stmts(V, v, level + 1, seen, nodes)
            # Keys and values that need no check, such as `Symbol`s, need no loop. The loop
            # visits every slot of the table, empty or not, so it costs the number of slots,
            # charged before it runs: a large reserved table with few entries gives up.
            if !(kex === vex === nothing)
                nslots = :(length(getfield($y, :slots)))
                push!(body.args, :(budget -= $nslots), :(budget < 0 && return -1))
                push!(
                    body.args, :(
                        for ($k, $v) in $y
                            $kex
                            $vex
                        end
                    )
                )
            end
        end
    elseif fieldcount(T) == 0
        # A value that is not isbits yet has no fields holds memory the walk cannot read,
        # such as the elements of a `Core.SimpleVector`.
        return :(return -1)
    else
        for i in 1:fieldcount(T)
            FT = fieldtype(T, i)
            _ptr_free_isbits(FT) && continue
            # An `@atomic` field may be written concurrently; it is not read.
            Base.isfieldatomic(T, i) && return :(return -1)
            push!(body.args, :(isdefined($y, $i) || return -1))
            fex = _walk_stmts(FT, :(getfield($y, $i)), level + 1, seen, nodes)
            fex === nothing || push!(body.args, fex)
        end
    end
    return :(
        let $y = $val
            $body
        end
    )
end

function _walk_call(val, level)
    given, rest = gensym(:given), gensym(:rest)
    return quote
        budget -= 1
        budget < 0 && return -1
        $given = min(budget, $_MAX_HOP_BUDGET)
        $rest = _disjoint_walk(a, b, depth + $level, $given, $val)::Int
        $rest < 0 && return -1
        budget -= $given - $rest
    end
end

# The walk of `x`, starting `depth` values below an argument: the remaining budget, or -1.
@generated function _disjoint_walk(a, b, depth, budget, x)
    stmts = _walk_stmts(x, :x, 0, (), Ref(0))
    return quote
        depth < $_MAX_WALK_DEPTH || return -1
        $stmts
        return budget
    end
end

# A copy of a buffer with its type, so that the helpers are compiled for one output type
# whichever path is taken. A `SubArray` is copied into a new parent that holds only its
# elements, if its index types allow it (integers, unit and step ranges, slices of `OneTo`
# and integer vectors). Otherwise it keeps its indices into an uninitialised parent of the
# type and size of the original one, a view itself if that is a view: one allocation of that
# size, of which only the viewed elements are written. Undefined elements (`#undef`) of a
# buffer of references stay undefined in the copy, as `copy` keeps them for an `Array`; a
# buffer of isbits values is copied in bulk.
_same_type_copy(x::Array) = copy(x)
function _same_type_copy(x::SubArray)
    y = _same_type_similar(x)
    _store_assigned!(y, x)
    return y
end

# Store the elements of `src` into `dest`, which has its shape, leaving the elements of
# `dest` whose counterparts in `src` are undefined as they are.
function _store_assigned!(dest, src)
    if isbitstype(eltype(src))
        copyto!(dest, src)
    else
        for (i, j) in zip(eachindex(dest), eachindex(src))
            isassigned(src, j) && (dest[i] = src[j])
        end
    end
    return dest
end

# Store into `out` what the helpers of a chunked in-place function wrote into `target`, unless
# they wrote `out` itself. `target` is a copy of `out` (`_chunk_output_target`), so elements
# that are undefined in `target` were undefined in `out` and were not written: they stay
# undefined in `out` rather than being read.
function _copy_back!(out, target)
    target === out || _store_assigned!(out, target)
    return out
end

# As `_copy_back!(out, target)`, but the increasing positions `skipped` (zeros skipped by
# `skipzeros`) were not written by any helper and are not stored: they hold the values `out`
# had when it was copied, which must not overwrite a value an earlier position stored into
# an element of `out` that they share (a view with repeated indices).
function _copy_back!(out, target, skipped::Vector{Int})
    target === out && return out
    isempty(skipped) && return _copy_back!(out, target)
    next = 1
    for (k, (i, j)) in enumerate(zip(eachindex(out), eachindex(target)))
        if next <= length(skipped) && skipped[next] == k
            next += 1
            continue
        end
        if isbitstype(eltype(target)) || isassigned(target, j)
            out[i] = target[j]
        end
    end
    return out
end
_same_type_similar(x::Array) = similar(x)
function _same_type_similar(x::SubArray)
    y = _compact_view(x)
    y isa typeof(x) && return y
    return typeof(x)(_same_type_similar(parent(x)), x.indices, x.offset1, x.stride1)
end
function _compact_view(x::SubArray)
    indices = map(_compact_index, x.indices)
    any(isnothing, indices) && return nothing
    extents = map(i -> i isa Integer ? 1 : length(i), x.indices)
    N = ndims(parent(x))
    dims = ntuple(k -> k <= length(extents) ? extents[k] : 1, Val(N))
    return view(similar(parent(x), dims), indices...)
end
_compact_index(i::Integer) = one(i)
_compact_index(i::Base.OneTo) = typeof(i)(length(i))
_compact_index(i::UnitRange) = typeof(i)(1, length(i))
_compact_index(i::StepRange) = typeof(i)(1, 1, length(i))
_compact_index(i::Base.Slice{<:Base.OneTo}) = typeof(i)(_compact_index(i.indices))
_compact_index(i::Vector{<:Integer}) = typeof(i)(1:length(i))
_compact_index(i) = nothing

# The buffer a chunked in-place function writes into: `out` itself if no input can alias it,
# otherwise a copy that is written back after all helpers have run. An `out` whose memory is
# not known from its type is always copied, so the result has a single type.
function _chunk_output_target(out, args::Tuple)
    _has_storage_root(typeof(out)) || return copy(out)
    return _chunk_inputs_disjoint((out,), args) ? out : _same_type_copy(out)
end

# The local name of the buffer the helpers of a chunked in-place function write. It is fixed
# rather than a `gensym`, so that building the same function twice gives equal expressions
# and hence the same `RuntimeGeneratedFunction`, which is compiled once. If an argument or a
# helper already uses the name, a numbered one that none uses is taken.
function _chunk_target_name(signature, helpers)
    used = _referenced_names!(Set{Symbol}(), signature)
    foreach(helper -> _referenced_names!(used, helper), helpers)
    name = :__mtk_chunk_target
    i = 0
    while name in used
        i += 1
        name = Symbol(:__mtk_chunk_target_, i)
    end
    return name
end

# Combine the helper functions `helpers` (generated anonymous `:function` expressions with the
# same signature) into one function with that signature. The in-place version calls each
# helper in turn and returns `out`, the out-of-place version `vcat`s the results of the helpers.
# A helper writes its slice before later helpers read the inputs. With `protect_output`,
# unless the inputs provably
# share no memory with `out` (`_chunk_inputs_disjoint`), the in-place version therefore runs
# the helpers on a copy of `out` and copies it back at the end, so that, like the unchunked
# function, it reads every input value reachable through the fields of its arguments before
# it stores into `out`. The helpers are called from one place, with a target of one type
# (`_chunk_output_target`), so each is compiled once. The helpers are marked (`_mark_helper`)
# so that `eval_or_rgf` may compile them separately. `skipped` are the increasing output
# positions that no helper writes (zeros skipped by `skipzeros`), which the copy back of the
# in-place version does not store.
function _call_chunks(helpers::Vector{Expr}, iip::Bool,
        skipped::Vector{Int} = Int[]; protect_output::Bool = true)
    signature = helpers[1].args[1]
    all(arg -> arg isa Symbol, signature.args) || return nothing
    body = Expr(:block)
    out = signature.args[1]
    target = out
    if iip && protect_output
        target = _chunk_target_name(signature, helpers)
        inputs = Expr(:tuple)
        append!(inputs.args, @view signature.args[2:end])
        choose = GlobalRef(@__MODULE__, :_chunk_output_target)
        push!(body.args, :($target = $choose($out, $inputs)))
    end
    results = Expr(:call, :vcat)
    for helper in helpers
        call = Expr(:call, _mark_helper(helper), target)
        append!(call.args, @view signature.args[2:end])
        push!(iip ? body.args : results.args, call)
    end
    if iip
        if protect_output
            copyback = Expr(:call, GlobalRef(@__MODULE__, :_copy_back!), out, target)
            isempty(skipped) || push!(copyback.args, skipped)
            push!(body.args, copyback)
        end
        push!(body.args, out)
    else
        push!(body.args, results)
    end
    return Expr(:function, signature, body)
end

# Build `expr` as the `chunk_ranges` slices, each by a recursive call of
# `build_function_wrapper` that makes its own minimal IR, and combine the helpers. Returns
# `nothing` if the helpers cannot be combined. The out-of-place function is the `vcat` of the
# slices only if the container type is given explicitly as a plain `Array`; otherwise it is the
# ordinary whole-function one, since its container is decided by the runtime arguments and
# `vcat` of the slices would not preserve it (it is only compiled if called).
function _build_chunked(sys, expr, args, opts::BuildFunctionWrapperOptions, chunk_ranges)
    vcat_oop = opts.output_type !== nothing || opts.codegen.similarto !== nothing
    helper_iip_config = (vcat_oop, true)
    oop_helpers = Expr[]
    iip_helpers = Expr[]
    for range in chunk_ranges
        helper_opts = setproperties(
            opts, (;
                chunk_size = 0, require_chunking = false,
                codegen = setproperties(
                    opts.codegen, (; outputidxs = collect(range), iip_config = helper_iip_config)
                ),
            )
        )
        oop, iip = build_function_wrapper(sys, expr[range], args, helper_opts)
        vcat_oop && push!(oop_helpers, oop)
        push!(iip_helpers, iip)
    end
    # The helpers write no zero with `skipzeros`, as the unchunked function does not, so the
    # copy back must not store those positions either.
    skipped = Int[]
    if opts.codegen.skipzeros
        for (i, x) in enumerate(expr)
            _iszero(x) && push!(skipped, i)
        end
    end
    # Automatic chunking (chunk_size = -1) without require_chunking writes out directly
    # and requires out to share no memory with the inputs.
    iip = _call_chunks(iip_helpers, true, skipped;
        protect_output = opts.chunk_size > 0 || opts.require_chunking)
    iip === nothing && return nothing
    if vcat_oop
        oop = _call_chunks(oop_helpers, false)
    else
        whole_opts = setproperties(
            opts, (;
                chunk_size = 0, require_chunking = false,
                codegen = setproperties(opts.codegen, (; iip_config = (true, false))),
            )
        )
        oop = build_function_wrapper(sys, expr, args, whole_opts)[1]
    end
    oop === nothing && return nothing
    return oop, iip
end

# The in-place function that fills the stored values of the sparse matrix `jac`, split into
# helpers, or `nothing`. The `optimize` rules of `codegen_options` are written for the whole
# matrix, so they are applied to it first, to the same `ir` and `jac` as in the unchunked
# function, and its optimized stored values are then split over the optimized IR, by
# `_chunk_ranges` (with `opaque_calls_once`) or `_build_scratch_chunked`. The helpers apply
# no rules of their own. A matrix whose rules change its sparsity pattern, or give anything
# other than a sparse matrix of symbolic values, is left whole. The out-of-place function is
# a stub: the caller generates the whole one.
function _chunk_stored_values(ir, jac::SparseMatrixCSC, args, codegen_options, chunk_size, chunk_sharing)
    optimized_ir, optimized = SU.Code.apply_optimization_rules(
        ir, Symbolics._recursive_unwrap(jac), codegen_options.optimize
    )
    optimized isa SparseMatrixCSC && size(optimized) == size(jac) &&
        optimized.colptr == jac.colptr && rowvals(optimized) == rowvals(jac) || return nothing
    all(x -> x isa SymbolicT, nonzeros(optimized)) || return nothing
    vals = SymbolicT[x for x in nonzeros(optimized)]
    codegen_options = setproperties(
        codegen_options, (; optimize = nothing, iip_config = (false, true))
    )
    if chunk_sharing === :scratch
        return _build_scratch_chunked(optimized_ir, vals, args, codegen_options, chunk_size)
    end
    for x in vals
        SU.populate_ir!(optimized_ir, x)
    end
    ranges = _chunk_ranges(optimized_ir, vals, Int(chunk_size); opaque_calls_once = true)
    ranges === nothing && return nothing
    helpers = Expr[]
    for range in ranges
        helper_options = setproperties(codegen_options, (; outputidxs = collect(range)))
        push!(
            helpers, Symbolics.codegen_function(optimized_ir, vals[range], args, helper_options)[2]
        )
    end
    skipped = Int[]
    if codegen_options.skipzeros
        for (i, x) in enumerate(vals)
            _iszero(x) && push!(skipped, i)
        end
    end
    iip = _call_chunks(helpers, true, skipped)
    iip === nothing && return nothing
    return Symbolics.get_unimplemented_fn(length(args), "out-of-place"), iip
end

"""
    build_function_wrapper(sys::AbstractSystem, expr, args, opts::BuildFunctionWrapperOptions)

A wrapper around `build_function` which performs the necessary transformations for
code generation of all types of systems. `expr` is the expression returned from the
generated functions, and `args` is the `Vector{Any}` of arguments.

Options are supplied as a `BuildFunctionWrapperOptions`; see its docstring for the
available options. This is the primary method — the keyword-argument form of
`build_function_wrapper` is a backwards-compatibility shim that bundles its keywords into a
`BuildFunctionWrapperOptions` and calls this method.
"""
Base.@nospecializeinfer function build_function_wrapper(
        sys::AbstractSystem, @nospecialize(expr), args::Vector{Any},
        opts::BuildFunctionWrapperOptions
    )
    (;
        p_start, p_end, compress_args, non_standard_param_layout, u_arg, wrap_delays,
        histfn_symbolic, create_bindings, output_type, mkarray, wrap_mtkparameters,
        extra_assignments, n_param_buffers, chunk_size, chunk_sharing,
    ) = opts
    orig_args = args
    # Resolve the `sys`/`args`-dependent defaults (left as `nothing` when constructing the
    # options without a `sys` in scope). `length(args)` here is the original argument count,
    # before `wrap_delays` may insert the history-function argument below.
    p_end = p_end === nothing ? (is_time_dependent(sys) ? length(args) - 1 : length(args)) : p_end
    wrap_delays = wrap_delays === nothing ? is_dde(sys) : wrap_delays
    # `-1` is the "unset" sentinel used below (`pbuf_end`). Direct callers may leave
    # `n_param_buffers` as `nothing`; normalize it to the sentinel here.
    n_param_buffers = n_param_buffers === nothing ? -1 : n_param_buffers
    isscalar = !(expr isa AbstractArray || symbolic_type(expr) == ArraySymbolic())
    # A sparse matrix that must be chunked is split by its stored values, after `optimize`
    # has been applied to the whole matrix (`_chunk_stored_values`).
    stored_values = opts.require_chunking && expr isa SparseMatrixCSC
    # Copy so the in-place mutations below (`insert!`, `deleteat!`, `setindex!`) do not
    # affect the caller's vector.
    args = copy(args)
    assignments = Assignment[]

    if u_arg != -1
        args[u_arg] isa AbstractVector ||
            throw(ArgumentError("argument at u_arg = $u_arg must be a Vector, got $(typeof(args[u_arg]))"))
    end

    u_argument_name = if u_arg == -1
        generated_argument_name
    else
        push!(assignments, Assignment(generated_argument_name(u_arg), :___mtkunknowns___))
        i -> i == u_arg ? :___mtkunknowns___ : generated_argument_name(i)
    end
    # turn delayed unknowns into calls to the history function
    if wrap_delays
        param_arg = is_split(sys) ? MTKPARAMETERS_ARG : generated_argument_name(p_start)
        delayfn_expr = STerm(
            Base.Fix1, SArgsT((histfn_symbolic, param_arg));
            type = SU.FnType{Tuple, Vector{Real}, Any}, shape = SU.Unknown(1)
        )
        for (i, var) in enumerate(unknowns(sys))
            Moshi.Match.@match var begin
                BSImpl.Term(; f) && if f isa SymbolicT end => begin
                    rhs = STerm(
                        ComposedFunction, SArgsT((Base.Fix2(getindex, i), delayfn_expr));
                        type = SU.FnType{Tuple, Real, Any}, shape = UnitRange{Int}[]
                    )
                    push!(assignments, Assignment(f, rhs))
                end
                _ => nothing
            end
        end

        # add extra argument
        insert!(args, p_start, histfn_symbolic)
        p_start += 1
        p_end += 1
    end

    ir_info = get_ir_info(sys)
    ir = get_irstructure(sys)
    pref = has_preface(sys) ? preface(sys) : nothing
    expr = ir_info.obs_subber(expr)
    expr = lower_codegen_record_arguments(ir, expr, args, extra_assignments, pref, ir_info.obs_subber)
    stmts = SU.IRStructureSearchBuffer(ir, Set{SymbolicT}())
    SU.search_variables!(stmts, expr; is_atomic = Returns(true))
    for subexpr in stmts
        SU.populate_ir!(ir, subexpr)
    end

    # A very large function is split into helpers that each fill a slice of the output, decided
    # here from the reachable statements, before any of the work below is done on the whole
    # function. The chunked in-place function copies array inputs that alias `out` first.
    if opts.chunk_sharing === :recompute && chunk_size != 0 && opts.codegen.iip_config == (true, true) && !wrap_delays &&
            !create_bindings && isempty(compress_args) && isempty(extra_assignments) &&
            pref === nothing &&
            all(==(identity), opts.codegen.wrap_code) && opts.codegen.outputidxs === nothing &&
            mkarray === nothing && _is_plain_array_type(output_type) &&
            _is_plain_array_type(opts.codegen.similarto)
        chunk_ranges = _chunk_ranges(
            ir, expr, chunk_size; opaque_calls_once = opts.require_chunking
        )
        if chunk_ranges !== nothing
            chunked = _build_chunked(sys, expr, orig_args, opts, chunk_ranges)
            chunked === nothing || return chunked
        end
    end
    opts.require_chunking && opts.chunk_sharing === :recompute && !stored_values &&
        return nothing

    # Subset the `IRStructure` so that optimization passes run on the minimal set of
    # expressions
    ir = SU.subset_ir(ir, stmts)

    # We don't use `replace_node!` here to insert the observed, and instead prefer to
    # substitute as done above. The issue arises due to array variables passed scalarized
    # to the function. Consider a case where `p1` and `p2` are array parameters, `p1 => p2`
    # is a binding, and `p2` is passed scalarized to the function. Codegen for `Func` adds
    # `p2[1] => Symbol("...")` to `rewrites`, expecting that `SU.Code.codegen_ir!` checks
    # this and doesn't actually try to codegen the `getindex`. However, if an expression
    # has `p1[1]`, then `replace_node!(ir, p1, p2)` won't update this expression. As a result,
    # when codegen hits `p1[1]`, it won't use the replacement and codegen the `getindex`, which
    # generates `p2[1]`. `p2` unscalarized is not defined because `array_variable_assignments`
    # doesn't find it in the expression. Thus, where codegen should generate something like
    # `var"##cse#1234" = __mtk_arg_2[13]`, it will generate
    # ```julia
    # var"##cse#1234" = var"p2"
    # var"##cse#1235" = var"##cse#1234"[1]
    # ```

    required_arrvars = Set{SymbolicT}()
    search_buffer = SU.IRStructureSearchBuffer(ir, required_arrvars)
    SU.search_variables!(search_buffer, expr; is_atomic = find_arrvars_is_atomic, recurse = find_arrvars_recurse)

    # assignments for reconstructing scalarized array symbolics
    if non_standard_param_layout
        append!(assignments, array_variable_assignments(args...; filter_vars = required_arrvars, argument_name = u_argument_name))
    else
        # `n_param_buffers` marks the boundary between the `reorder_parameters` buffers and
        # any `cachesyms` the caller appended to the parameter slice (cachesyms are always a
        # suffix). When it is `-1` (unspecified) the whole slice is parameters (no cachesym
        # tail). The cache always stores the PARAM-ONLY decomposition (shared, propagated to
        # SCC subsystems); the per-call cachesym tail is decomposed fresh and merged below.
        pbuf_end = n_param_buffers == -1 ? p_end : (p_start + n_param_buffers - 1)
        cached = check_mutable_cache(sys, ParameterArrayAssignments, ParameterArrayAssignments, nothing)
        if cached isa ParameterArrayAssignments
            param_var_to_arridxs = cached.var_to_arridxs
        else
            param_var_to_arridxs = compute_array_variable_buffer_idxs(args[p_start:pbuf_end])
            store_to_mutable_cache!(sys, ParameterArrayAssignments, ParameterArrayAssignments(param_var_to_arridxs))
        end
        # Merge the cachesym tail, shifting its slice-relative buffer indices past the
        # parameter buffers. cachesyms are prior-SCC unknowns / CSE temporaries -- never array
        # parameters -- so their array-variable keyset is disjoint from the params'. The
        # merged dict is identical to decomposing the whole `args[p_start:p_end]` slice.
        if pbuf_end < p_end
            merged = copy(param_var_to_arridxs)
            tail = compute_array_variable_buffer_idxs(
                args[(pbuf_end + 1):p_end]; ignore_vars = keys(merged)
            )
            shift = pbuf_end - p_start + 1
            for (arrvar, idxs) in tail
                merged[arrvar] = [(i + shift, j) for (i, j) in idxs]
            end
            param_var_to_arridxs = merged
        end
        append!(
            assignments, array_variable_buffer_idxs_to_assignments(
                param_var_to_arridxs; buffer_offset = p_start - 1, filter_vars = required_arrvars
            )
        )
        other_assigns = array_variable_assignments(args...; ignore_vars = keys(param_var_to_arridxs), filter_vars = required_arrvars, argument_name = u_argument_name, ignore_arg_idxs = p_start:p_end)
        append!(assignments, other_assigns)
    end

    append!(assignments, extra_assignments)

    for (i, arg) in enumerate(args)
        # Make sure to use the proper names for arguments
        args[i] = if u_arg != -1 && i == u_arg
            DestructuredArgs(arg, MTKUNKNOWNS_ARG; create_bindings)
        elseif symbolic_type(arg) == NotSymbolic() && arg isa AbstractArray
            DestructuredArgs(arg, generated_argument_name(i); create_bindings)
        else
            arg
        end
    end

    # wrap into a single MTKParameters argument
    if is_split(sys) && wrap_mtkparameters
        if p_start > p_end
            # In case there are no parameter buffers, still insert an argument
            args = [args[1:(p_start - 1)]; MTKPARAMETERS_ARG; args[(p_end + 1):end]]
        else
            # cannot apply `create_bindings` here since it doesn't nest
            args = [args[1:(p_start - 1)]; DestructuredArgs(collect(args[p_start:p_end]), MTKPARAMETERS_ARG); args[(p_end + 1):end]]
        end
    end

    sort!(compress_args; by = first)
    reverse!(compress_args)
    for (i, range) in enumerate(compress_args)
        compressed = DestructuredArgs(args[range], Symbol(:__compressed, i))
        deleteat!(args, range)
        insert!(args, first(range), compressed)
    end

    # add preface assignments
    if pref !== nothing
        append!(assignments, pref)
    end

    wrap_code = opts.codegen.wrap_code .∘ wrap_assignments(false, assignments)

    # handling of `output_type` and `mkarray`. A `similarto` already present on
    # `opts.codegen` (set directly via `codegen_function_options` by callers such as
    # `generate_history`, bypassing the `output_type` wrapper option) takes precedence over
    # the `output_type`-derived value, matching the pre-`BuildFunctionWrapperOptions`
    # behaviour where such an explicit `similarto` was passed as a later keyword argument.
    similarto = opts.codegen.similarto
    if output_type === Tuple
        expr = MakeTuple(Tuple(expr))
    elseif mkarray === nothing
        similarto = similarto === nothing ? output_type : similarto
    else
        expr = mkarray(expr, output_type)
    end

    optimize = resolve_optimize_option(opts.codegen.optimize)
    # Write the wrapper-derived code-generation options (the composed `wrap_code`, the
    # `output_type`-derived `similarto`, and the resolved `optimize`) into the nested
    # `CodegenFunctionOptions`. `setproperties` overrides only these fields and preserves the
    # rest (`nanmath`, `checkbounds`, `iip_config`, ...), so `codegen_function` still sees a
    # single concrete `CodegenFunctionOptions` type and is compiled once.
    codegen_options = setproperties(opts.codegen, (; wrap_code, similarto, optimize))
    if stored_values
        expr isa SparseMatrixCSC && opts.chunk_size != 0 && !wrap_delays &&
            !create_bindings && isempty(compress_args) && isempty(extra_assignments) &&
            pref === nothing && all(==(identity), opts.codegen.wrap_code) &&
            opts.codegen.outputidxs === nothing || return nothing
        return _chunk_stored_values(
            ir, expr, args, codegen_options, opts.chunk_size, opts.chunk_sharing
        )
    end
    if opts.chunk_sharing === :scratch && opts.chunk_size != 0 &&
            !wrap_delays && !create_bindings && isempty(compress_args) &&
            isempty(extra_assignments) && pref === nothing &&
            all(==(identity), opts.codegen.wrap_code)
        ir, expr = SU.Code.apply_optimization_rules(ir, Symbolics._recursive_unwrap(expr), optimize)
        codegen_options = setproperties(codegen_options, (; optimize = nothing))
        chunked = _build_scratch_chunked(ir, expr, args, codegen_options, opts.chunk_size)
        chunked === nothing || return chunked
    end
    opts.require_chunking && return nothing
    return Symbolics.codegen_function(ir, expr, args, codegen_options)
end

resolve_optimize_option(x) = x
resolve_optimize_option(::Nothing) = nothing

"""
    $(TYPEDEF)

A wrapper around a generated in-place and out-of-place function. The type-parameter `P`
must be a `Tuple` type `Tuple{A, B, C}` where the first element `A` is the index of the
parameter object in the arguments, the second `B` is the expected number of arguments in
the out-of-place variant of the function, and the third `C` is a boolean indicating whether
the generated functions are for a split system. Encoding these as a `Tuple` type (rather
than a tuple value) allows dispatching on the individual elements. For scalar functions,
the inplace variant can be `nothing`.

For backward compatibility, `P` may also be provided as the old 3-tuple *value* form
`(A, B, C)`, which is converted to the `Tuple{A, B, C}` type form.
"""
struct GeneratedFunctionWrapper{P, O, I} <: Function
    f_oop::O
    f_iip::I
end

# Normalize the `P` type parameter to a `Tuple{...}` type. The old form passed a tuple
# *value* (e.g. `(2, 3, true)`); the new form is a `Tuple` *type* (e.g. `Tuple{2, 3, true}`).
_gfw_params_type(P::Tuple) = Tuple{P...}
_gfw_params_type(::Type{P}) where {P <: Tuple} = P

function GeneratedFunctionWrapper{P}(foop::O, fiip::I) where {P, O, I}
    return GeneratedFunctionWrapper{_gfw_params_type(P), O, I}(foop, fiip)
end

# The wrapped functions are stateless generated functions, so there is nothing to
# deep-copy. Overriding this as the identity avoids `deepcopy` recursing into the
# function internals, which improves `juliac` trimmability.
Base.deepcopy_internal(gfw::GeneratedFunctionWrapper, ::IdDict) = gfw

function GeneratedFunctionWrapper{P}(::Type{Val{true}}, foop, fiip; kwargs...) where {P}
    return :($(GeneratedFunctionWrapper{_gfw_params_type(P)})($foop, $fiip))
end

function GeneratedFunctionWrapper{P}(
        ::Type{Val{false}}, foop, fiip;
        compiler_options::CompilerOptions = CompilerOptions(), kws...
    ) where {P}
    return GeneratedFunctionWrapper{P}(
        eval_or_rgf(foop; compiler_options, kws...),
        eval_or_rgf(fiip; compiler_options, kws...)
    )
end

function (gfw::GeneratedFunctionWrapper{Tuple{PIdx, NArgs, Split}})(args::Vararg{Any, NArgs}) where {PIdx, NArgs, Split}
    if args[PIdx] isa SciMLBase.DespecializedParameters
        if PIdx == 1
            # Parameter-only readers can dispatch without rebuilding the argument tuple.
            p = SciMLBase.unwrap_parameters(args[1])
            return gfw.f_oop(p, Base.tail(args)...)
        end
        return SciMLBase.invoke_with_despecialized_parameters(
            gfw.f_oop, args, args[PIdx], Val(PIdx)
        )
    end
    # non-split systems just call it as-is
    Split || return gfw.f_oop(args...)
    if args[PIdx] isa Union{Tuple, MTKParameters} && !(args[PIdx] isa Tuple{Vararg{Number}})
        # for split systems, call it as-is if the parameter object is a tuple or MTKParameters
        # but not if it is a tuple of numbers
        return gfw.f_oop(args...)
    end
    # The user provided a single buffer/tuple for the parameter object, so wrap that
    # one in a tuple
    @set! args[PIdx] = (args[PIdx], nothing)
    return gfw.f_oop(args...)
end

function (gfw::GeneratedFunctionWrapper{Tuple{PIdx, NArgs, Split}})(args::Vararg{Any, N}) where {PIdx, NArgs, Split, N}
    # IIP case has one more argument
    if NArgs + 1 != N
        throw(MethodError(gfw, args))
    end
    if args[PIdx + 1] isa SciMLBase.DespecializedParameters
        return SciMLBase.invoke_with_despecialized_parameters(
            gfw.f_iip, args, args[PIdx + 1], Val(PIdx + 1)
        )
    end
    Split || return gfw.f_iip(args...)
    if args[PIdx + 1] isa Union{Tuple, MTKParameters} && !(args[PIdx + 1] isa Tuple{Vararg{Number}})
        return gfw.f_iip(args...)
    end
    @set! args[PIdx + 1] = (args[PIdx + 1], nothing)
    return gfw.f_iip(args...)
end

function SciMLBase.numargs(::GeneratedFunctionWrapper{Tuple{P, N, S}}) where {P, N, S}
    return (N, N + 1)
end

"""
    $(TYPEDSIGNATURES)

Optionally compile a method and optionally wrap it in a `GeneratedFunctionWrapper` on the
basis of `expression` `wrap_gfw`, both of type `Union{Type{Val{true}}, Type{Val{false}}}`.
`gfw_args` is the first type parameter of `GeneratedFunctionWrapper`. `f` is a tuple of
function expressions of the form `(oop, iip)` or a single out-of-place function expression.

# Keyword Arguments

- `compiler_options`: A [`CompilerOptions`](@ref) controlling LLVM optimization level,
  compilation mode, and type inference for the generated function.

All other keyword arguments are forwarded to `eval_or_rgf`.
"""
function maybe_compile_function(
        expression, wrap_gfw::Type{Val{true}},
        gfw_args::Tuple{Int, Int, Bool}, f::NTuple{2, Expr};
        compiler_options::CompilerOptions = CompilerOptions(), kwargs...
    )
    return GeneratedFunctionWrapper{gfw_args}(expression, f...; compiler_options, kwargs...)
end

function maybe_compile_function(
        expression::Type{Val{false}}, wrap_gfw::Type{Val{false}},
        gfw_args::Tuple{Int, Int, Bool}, f::NTuple{2, Expr};
        compiler_options::CompilerOptions = CompilerOptions(), kwargs...
    )
    return eval_or_rgf.(f; compiler_options, kwargs...)
end

function maybe_compile_function(
        expression::Type{Val{true}}, wrap_gfw::Type{Val{false}},
        gfw_args::Tuple{Int, Int, Bool}, f::Union{Expr, NTuple{2, Expr}};
        compiler_options::CompilerOptions = CompilerOptions(), kwargs...
    )
    return f
end

function maybe_compile_function(
        expression, wrap_gfw::Type{Val{true}},
        gfw_args::Tuple{Int, Int, Bool}, f::Expr;
        compiler_options::CompilerOptions = CompilerOptions(), kwargs...
    )
    return GeneratedFunctionWrapper{gfw_args}(expression, f, nothing; compiler_options, kwargs...)
end

function maybe_compile_function(
        expression::Type{Val{false}}, wrap_gfw::Type{Val{false}},
        gfw_args::Tuple{Int, Int, Bool}, f::Expr;
        compiler_options::CompilerOptions = CompilerOptions(), kwargs...
    )
    return eval_or_rgf(f; compiler_options, kwargs...)
end
