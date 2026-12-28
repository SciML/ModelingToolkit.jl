<!-- sciml-agents-repo v0.2.2 sha256:0x06026abf64ba generated, do not edit; see AGENTS.md -->
_Rules for this repository alone, generated from what maintainers said in reviews of agent work here and from this repository's earlier `AGENTS.md`. The whole file is replaced at each update, so do not edit it: to change it, open an issue in this repository._

# AGENTS.md

Repository-specific conventions for ModelingToolkit.jl. See `CONTRIBUTING.md` for the
style and formatting rules that apply to every SciML repository.

## Code generation

### Never `gensym` a name that ends up in generated code

Names embedded in an `Expr` that is handed to `eval_or_rgf` / `RuntimeGeneratedFunction`
must be fixed symbols, not `gensym`s. A `gensym` embeds a process-global counter, so the
same system lowers to a different `Expr` in the precompile process than in the user
session. That defeats the `RuntimeGeneratedFunctions` Expr-hash cache: precompiled bodies
are never hit, every `Expr` is a distinct type, and constructing the same problem twice
recompiles the generated function.

Use a fixed sentinel instead, prefixed `__mtk_` (see `generated_argument_name`) or
suffixed `ₘₜₖ` (see `HOMOTOPY_LAMBDA`, `__log_assertions_ₘₜₖ`). Both make a collision with
a user-chosen symbol implausible; where a collision would silently produce wrong code
rather than an error, guard against it explicitly as `lower_homotopy` does.

`gensym` remains fine for names that never reach generated code, such as the default
`name` of a system built by `modelingtoolkitize`.

### Build `Expr`s by pushing, not splatting

Prefer `push!`/`append!` onto `expr.args` over `Expr(head, xs...)`. The splat is a
dynamic call whose argument count is unknown to the compiler, so it inflates codegen time
and infers poorly:

```julia
# no
Expr(:tuple, buffers...)

# yes
tup = Expr(:tuple)
append!(tup.args, buffers)
```

### Keep codegen-side containers concretely typed vectors

Collections that codegen iterates over — parameter groups, buffer lists, argument lists —
should be a concretely typed `Vector`, not a tuple of tuples. Tuples force the whole
surrounding loop to specialize on the shape of each individual system, which is
catastrophic for inference and compile time. Reserve tuples for values that genuinely
need to be heterogeneous or statically sized in the *generated* code.

## Local QA environments

`Pkg.develop` can rewrite tracked `[sources]` entries in QA projects to absolute
checkout paths (`test/qa/Project.toml` at the root or in a sublibrary). Record the
pre-test diff and inspect it again after QA.
Restore only paths introduced by local environment setup; preserve intentional
dependency edits and pre-existing changes. Commit portable repository-relative paths.

## Reduced test runs

Preserve the official runner's module-loading context when reducing a test group.
Earlier testsets can load solver extensions required by later files. Read the root or
sublibrary test macro and group order, and include the required public solver packages
in the local environment. A missing initializer module is a setup failure, not a
numerical regression result.

## Walking and rewriting system expressions

- Write a new operator that rewrites system equations (as `homotopy` and `limited` do) against the system's shared IR from `get_irstructure(sys)`, following the template in `lib/ModelingToolkitBase/src/systems/homotopy_operator.jl`, and use the `IRStructure` method of `SU.query`. Never recurse naively over the expression tree: on large multibody models that stalls.
- Collect variables or particular subterms with `SU.search_variables!` or `Symbolics.get_variables!` over an `SU.IRStructureSearchBuffer(ir, buffer)`, passing an `is_atomic` predicate to pick out subterms such as array derivatives, as `codegen.jl` does. Do not write a custom recursive collector.
- Build one substituter per rule set, `SU.IRSubstituter{false}(ir, rules)` (or `SU.Substituter{false}(rules)` when there is no IR), and apply it to every expression that needs it. Do not call `substitute` once per expression or rebuild the substituter on every call; have a function return it so callers reuse its cache.

## Inference in symbolic and parameter code

- Test whether a symbolic value is an array with `SU.is_array_shape(SU.shape(x))`. When the code needs the dimensions, typeassert `SU.shape(x)::SU.ShapeVecT` (or branch on `sh isa SU.ShapeVecT`) and compute sizes with `length(sh)` and `prod(length, sh; init = 1)`, not `size`.
- Typeassert the result of an untyped symbolic accessor when the type is known, such as `operation(v)::Differential` or `isequal(op, D)::Bool`, so the calls that follow do not dispatch dynamically.
- When a function receives a parameter object that may be wrapped (despecialized problems), unwrap it once with `_unwrap_mtk_parameters` and pass the unwrapped value to an inner function that does the loop, so the loop body specializes on `MTKParameters`.
- Generate code for array equations and array variables through `SU.ArrayMaker`, in `generate_rhs` and `array_variable_assignments` (`codegen_utils.jl`), with each equation writing its contiguous region of the output. If those functions produce poor code for a case, fix them instead of adding a parallel code path.

## Helpers, closures and comments

- Write a helper that captures nothing as a plain function, not a singleton callable struct. A helper that needs state takes it as extra arguments, or is a callable struct with fields; if a closure stays, capture its variables explicitly in a `let` block and check `@code_typed` for boxing.
- Keep comments and docstrings short: a one-line reason with a spec link rather than a paragraph, single-quoted field docstrings (`"The FMI version." fmi_version::Int`), and one docstring on a `function f end` stub instead of one per method.

## Systems, problems and registration

- A new `System` field must be handled in `flatten` and every other function that combines or namespaces hierarchical systems. Data that defines a variable's identity (such as a poissonian's rate) is parsed and stored in the system, where it is namespaced like bindings, not kept in variable metadata.
- Do not change the signatures of problem constructors. Define them with `@fallback_iip_specialize` like the others in `lib/ModelingToolkitBase/src/problems/`, take optional values from the system as positional defaults (as `tspan = default_tspan(sys)` does), and put a shared check in one helper that every constructor calls, so all give the same error.
- Report a system a problem type cannot handle from `check_compatible_system`, so every constructor gives the same error. Symbolic event options (such as `save_positions`) follow the integrator's semantics instead of defining new ones.
- When `@register_symbolic` registers a callable struct that returns another callable, declare the return type as `SymbolicUtils.FnType{Tuple{Real}, Real, Nothing}` (adjusted to the signature), not the default `Real`.

## Documentation and tutorials

- When updating a tutorial or example for an API change, keep its explanatory comments, parameters and computed values, and keep the current recommended syntax: `@named`, the analysis-point syntax, and `mtkcompile(sys; inputs = ...)` for inputs. Never move an example to a legacy or deprecated API (such as the symbol-based input API), and fix a library error rather than rewriting the example around it.
- Document only supported ModelingToolkit API: no `@deprecated` constructors, no Symbolics or SymbolicUtils names on ModelingToolkit API pages, and no temporary limitation written up as intended behavior.

## Tests, QA and fixes

- Do not add a test for a pure performance change, a new export, or one more problem construction: ModelingToolkit's suite is large and slow. A new test must cover behavior no existing test covers, independent of the path that set it up.
- Fix the root cause. A fallback path, a guard or a refactor that makes a failure disappear but leaves the underlying bug in place gets sent back.
