using ModelingToolkitBase, Test
using ModelingToolkitBase: unwrap, complete, unknowns, parameters
using ModelingToolkitBase: has_array_equations, accepts_array_equations
using Symbolics
using SciMLBase
using SymbolicIndexingInterface: getp
using OrdinaryDiffEqBDF: DFBDF
using DiffEqBase: BrownFullBasicInit
using ModelingToolkitBase: generate_rhs, eval_or_rgf
using SciMLStructures: canonicalize, replace, Constants, Tunable
using ForwardDiff
using StaticArrays: StaticArray, SVector
using SymbolicUtils.Code: Assignment, Func, LiteralExpr

# A system whose interior is written as one array equation over slices, as produced by a
# finite-difference PDE discretization that does not scalarize.
function heat_array_system(n)
    @independent_variables t
    @variables u(t)[1:n]
    D = Differential(t)
    dx = 1 / (n - 1)
    # Residual (cardinalized) form, as a finite-difference discretization emits it: the
    # derivative sits inside the expression rather than being the equation's whole LHS.
    lap = (u[1:(n - 2)] .- 2 .* u[2:(n - 1)] .+ u[3:n]) ./ dx^2
    interior = broadcast(-, D(u[2:(n - 1)]), lap) ~ zeros(n - 2)
    eqs = [interior, u[1] ~ 0.0, u[n] ~ 0.0]
    @named sys = System(eqs, t, collect(u), [])
    return complete(sys), u, t, D
end

@testset "array equations reach DAEProblem" begin
    n = 11
    sys, u, t, D = heat_array_system(n)
    xs = range(0.0, 1.0, length = n)
    op = vcat(
        [u[i] => sinpi(xs[i]) for i in 1:n],
        [D(u[i]) => 0.0 for i in 1:n]
    )

    prob = DAEProblem(sys, op, (0.0, 0.1); build_initializeprob = false)

    # one output row per element of the array equation, not one per equation
    @test length(prob.u0) == n
    @test prob.u0 isa Vector{Float64}

    # the interior points are differential, the two boundary points algebraic
    @test prob.differential_vars !== nothing
    @test count(prob.differential_vars) == n - 2

    # the residual evaluates: no `Differential` survives into the generated code
    out = zeros(n)
    du = zeros(n)
    prob.f(out, du, prob.u0, prob.p, 0.0)
    @test all(isfinite, out)
    # with du = 0 the interior residual is minus the Laplacian, which is nonzero here
    @test any(!iszero, out)
end

@testset "array unknowns flatten under an array equation" begin
    n = 11
    @independent_variables t
    @variables u(t)[1:n]
    D = Differential(t)
    @named sys = System([D(u) ~ -u], t, [u], [])
    sys = complete(sys)
    op = [u => zeros(n), D(u) => zeros(n)]
    # `flat_unknowns` flattens `u`, so the array equation over the array unknown
    # constructs directly
    prob = ODEProblem(sys, op, (0.0, 0.1); build_initializeprob = false)
    @test length(prob.u0) == n
end

@testset "array-equation DAE solves to the analytic solution" begin
    n = 21
    sys, u, t, D = heat_array_system(n)
    xs = range(0.0, 1.0, length = n)
    op = vcat(
        [u[i] => sinpi(xs[i]) for i in 1:n],
        [D(u[i]) => 0.0 for i in 1:n]
    )
    tend = 0.1
    prob = DAEProblem(sys, op, (0.0, tend); build_initializeprob = false)
    # `du0` above is not consistent; the solver's own DAE initialization supplies it.
    sol = solve(
        prob, DFBDF(); initializealg = BrownFullBasicInit(),
        reltol = 1.0e-8, abstol = 1.0e-8, saveat = [tend]
    )
    @test SciMLBase.successful_retcode(sol)
    exact = [exp(-pi^2 * tend) * sinpi(xi) for xi in xs]
    # second-order spatial discretization on 21 points
    @test maximum(abs.(sol.u[end] .- exact)) < 5.0e-3
end

@testset "array equations over a 2D slice keep their shape" begin
    # A derivative of a 2D slice must substitute a 2D array of scalar derivatives; a
    # flattened one does not broadcast against the surrounding slices and codegen fails
    # with a DimensionMismatch.
    n = 6
    @independent_variables t
    @variables w(t)[1:n, 1:n]
    D = Differential(t)
    dx = 1 / (n - 1)
    inner = 2:(n - 1)
    lap = (
        w[1:(n - 2), inner] .+ w[3:n, inner] .+ w[inner, 1:(n - 2)] .+
            w[inner, 3:n] .- 4 .* w[inner, inner]
    ) ./ dx^2
    eqs = Equation[broadcast(-, D(w[inner, inner]), lap) ~ zeros(n - 2, n - 2)]
    for i in 1:n
        push!(eqs, w[i, 1] ~ 0.0)
        push!(eqs, w[i, n] ~ 0.0)
    end
    for j in inner
        push!(eqs, w[1, j] ~ 0.0)
        push!(eqs, w[n, j] ~ 0.0)
    end
    @named sys2d = System(eqs, t, vec(collect(w)), [])
    sys2d = complete(sys2d)

    op = vcat(
        [w[i, j] => 0.25 for i in 1:n, j in 1:n] |> vec,
        [D(w[i, j]) => 0.0 for i in 1:n, j in 1:n] |> vec
    )
    prob = DAEProblem(sys2d, op, (0.0, 0.01); build_initializeprob = false)
    @test length(prob.u0) == n * n
    out = zeros(n * n)
    prob.f(out, zeros(n * n), prob.u0, prob.p, 0.0)
    @test all(isfinite, out)
end

@testset "array equations written as `D(slice) ~ rhs`" begin
    # The residual form above puts the derivative inside the expression. The equivalent
    # `D(u[2:n-1]) ~ rhs` form has no scalar `toterm` name for its LHS, which the
    # derivative-substitution machinery has to skip rather than trip over.
    n = 11
    @independent_variables t
    @variables u(t)[1:n]
    D = Differential(t)
    dx = 1 / (n - 1)
    lap = (u[1:(n - 2)] .- 2 .* u[2:(n - 1)] .+ u[3:n]) ./ dx^2
    eqs = [D(u[2:(n - 1)]) ~ lap, u[1] ~ 0.0, u[n] ~ 0.0]
    @named sys = System(eqs, t, collect(u), [])
    sys = complete(sys)

    xs = range(0.0, 1.0, length = n)
    op = vcat([u[i] => sinpi(xs[i]) for i in 1:n], [D(u[i]) => 0.0 for i in 1:n])
    prob = DAEProblem(sys, op, (0.0, 0.1); build_initializeprob = false)
    @test length(prob.u0) == n
    total = ModelingToolkitBase.build_explicit_observed_function(sys, sum(u))
    interior = ModelingToolkitBase.build_explicit_observed_function(sys, u[2:(n - 1)])
    @test total(prob.u0, prob.p, 0.0) ≈ sum(prob.u0)
    @test interior(prob.u0, prob.p, 0.0) ≈ prob.u0[2:(n - 1)]

    # the residual matches the analytic derivative of the initial condition
    out = zeros(n)
    du = zeros(n)
    du[2:(n - 1)] .= [-pi^2 * sinpi(x) for x in xs[2:(n - 1)]]
    prob.f(out, du, prob.u0, prob.p, 0.0)
    @test maximum(abs, out) < 1.0e-1

    sol = solve(
        prob, DFBDF(); initializealg = BrownFullBasicInit(), reltol = 1.0e-8,
        abstol = 1.0e-8, saveat = [0.1]
    )
    @test SciMLBase.successful_retcode(sol)
    @test maximum(abs, sol.u[end] .- [exp(-pi^2 * 0.1) * sinpi(x) for x in xs]) < 1.0e-2
end

@testset "has_array_equations detects every array-equation form" begin
    n = 5
    @independent_variables t
    @variables u(t)[1:n]
    D = Differential(t)
    lap = u[1:(n - 2)] .- 2 .* u[2:(n - 1)] .+ u[3:n]
    @test has_array_equations([zeros(n - 2) ~ broadcast(-, lap)])
    @test has_array_equations([broadcast(-, lap) ~ zeros(n - 2)])
    @test has_array_equations([D(u[2:(n - 1)]) ~ lap])
    @test !has_array_equations([u[1] ~ 0.0, u[n] ~ 0.0])
    @test !has_array_equations(Equation[])
end

@testset "accepting array equations is a per-constructor capability" begin
    @test accepts_array_equations(DAEFunction)
    @test accepts_array_equations(NonlinearFunction)
    @test accepts_array_equations(ODEFunction)
    @test !accepts_array_equations(SDEFunction)
    @test !accepts_array_equations(ImplicitDiscreteFunction)
    # Optimization vectorizes `costs` and `constraints`, not `equations`:
    # `check_no_equations` rejects them before this gate is reached.
    @test !accepts_array_equations(OptimizationFunction)
    @test !accepts_array_equations(MultiObjectiveOptimizationFunction)
end

@testset "symbolic jacobian from array residuals" begin
    n = 11
    sys, u, t, D = heat_array_system(n)
    xs = range(0.0, 1.0, length = n)
    op = vcat(
        [u[i] => sinpi(xs[i]) for i in 1:n],
        [D(u[i]) => 0.0 for i in 1:n]
    )
    # the jacobian is built from the scalarized `full_equations`, one row per residual;
    # `sparse = true` is not tested because `W_sparsity` requires a semi-explicit mass
    # matrix, which no residual-form DAE has
    prob = DAEProblem(sys, op, (0.0, 0.1); build_initializeprob = false, jac = true)
    J = zeros(n, n)
    γ = 2.0
    prob.f.jac(J, prob.du0, prob.u0, prob.p, γ, 0.0)
    dx = 1 / (n - 1)
    # residual row 1 is `lap[1] - D(u[2])`
    @test J[1, 1:3] ≈ [1, -2 - γ * dx^2, 1] ./ dx^2
    # residual row `n - 1` is `0 - u[1]`
    @test J[n - 1, 1] ≈ -1
    @test count(!iszero, J) == 3 * (n - 2) + 2
    sol = solve(
        prob, DFBDF(); initializealg = BrownFullBasicInit(), reltol = 1.0e-8,
        abstol = 1.0e-8, saveat = [0.1]
    )
    @test SciMLBase.successful_retcode(sol)
    @test maximum(abs, sol.u[end] .- [exp(-pi^2 * 0.1) * sinpi(x) for x in xs]) < 1.0e-2
end

@testset "structural keywords passed to DAEProblem are dropped with a warning" begin
    sys, u, t, D = heat_array_system(5)
    op = vcat([u[i] => 0.0 for i in 1:5], [D(u[i]) => 0.0 for i in 1:5])
    prob = DAEProblem(sys, op, (0.0, 0.1); build_initializeprob = false)
    prob2 = @test_logs (:warn, r"differential_vars") DAEProblem(
        sys, op, (0.0, 0.1); build_initializeprob = false,
        differential_vars = fill(true, 5)
    )
    @test prob2.differential_vars == prob.differential_vars
end

@testset "structural keyword warns exactly once with default initialization" begin
    sys, u, t, D = heat_array_system(5)
    op = vcat([u[i] => 0.0 for i in 1:5], [D(u[i]) => 0.0 for i in 1:5])
    @test_logs (:warn, r"overdetermined_initialization") (:warn, r"differential_vars") begin
        DAEProblem(sys, op, (0.0, 0.1); differential_vars = fill(true, 5))
    end
end

@testset "recommended remedies for dropped structural keywords take effect" begin
    sys, u, t, D = heat_array_system(5)
    op = vcat([u[i] => 0.0 for i in 1:5], [D(u[i]) => 0.0 for i in 1:5])
    prob = DAEProblem(sys, op, (0.0, 0.1); build_initializeprob = false)
    mask = fill(true, 5)
    @test prob.differential_vars != mask
    @test_logs (:warn, r"\Qremake(prob; differential_vars = mask)\E") begin
        DAEProblem(sys, op, (0.0, 0.1); build_initializeprob = false, differential_vars = mask)
    end
    @test remake(prob; differential_vars = mask).differential_vars == mask

    @variables x(t)
    @named odesys = System([D(x) ~ -x], t)
    odesys = complete(odesys)
    M = reshape([2.0], 1, 1)
    odeprob = ODEProblem(odesys, [x => 1.0], (0.0, 1.0))
    @test_logs (:warn, r"\Qremake(prob; f = remake(prob.f; mass_matrix = M))\E") begin
        ODEProblem(odesys, [x => 1.0], (0.0, 1.0); mass_matrix = M)
    end
    @test odeprob.f.mass_matrix != M
    @test remake(odeprob; f = remake(odeprob.f; mass_matrix = M)).f.mass_matrix == M

    @test_logs (:warn, "Ignoring unsupported keyword argument `mass_matrix` for this problem constructor.") begin
        DAEProblem(sys, op, (0.0, 0.1); build_initializeprob = false, mass_matrix = M)
    end
    @test_logs (:warn, "Ignoring unsupported keyword argument `differential_vars` for this problem constructor.") begin
        ODEProblem(odesys, [x => 1.0], (0.0, 1.0); differential_vars = [false])
    end
end

@testset "array derivative code size" begin
    syntax_nodes(x) = x isa Expr ? 1 + sum(syntax_nodes, x.args; init = 0) : 1
    sizes = Int[]
    for n in (24, 96)
        @independent_variables t
        @variables x(t)[1:n]
        D = Differential(t)
        sys = complete(System([D(x) ~ -x], t, collect(x), []; name = :array_decay))
        generated = DAEFunction(sys; expression = Val{true})
        @test isequal(generated, DAEFunction(sys; expression = Val{true}))
        push!(sizes, syntax_nodes(generated))
        prob = DAEProblem(
            sys, [x => ones(n), D(x) => -ones(n)], (0.0, 1.0);
            build_initializeprob = false
        )
        sol = solve(prob, DFBDF(); reltol = 1.0e-8, abstol = 1.0e-10)
        @test SciMLBase.successful_retcode(sol)
        @test sol(1.0; idxs = x) ≈ fill(exp(-1), n) rtol = 1.0e-6
    end
    @test sizes[1] == sizes[2]
end

@testset "derivatives in observed expressions" begin
    @independent_variables t
    @variables u(t)[1:6] z(t) v(t)
    D = Differential(t)
    sys = complete(
        System(
            [D(u) ~ -u .+ v, D(z) ~ -z], t, [collect(u); z], [];
            observed = [v ~ D(z)], name = :mixed
        )
    )
    prob = DAEProblem(
        sys, [u => ones(6), z => 1.0, D(u) => -ones(6), D(z) => -1.0],
        (0.0, 1.0); build_initializeprob = false
    )
    out = zeros(7)
    prob.f(out, prob.du0, prob.u0, prob.p, 0.0)
    @test out ≈ [-ones(6);0.0]
end

@testset "interleaved derivative arguments" begin
    @independent_variables t
    @variables x(t)[1:6] z(t)
    D = Differential(t)
    vars = [x[1]; z; collect(x)[2:end]]
    sys = complete(System([D(x) ~ -x, D(z) ~ -z], t, vars, []; name = :interleaved))
    prob = DAEProblem(
        sys, [x => ones(6), z => 2.0, D(x) => -ones(6), D(z) => -2.0],
        (0.0, 1.0); build_initializeprob = false
    )
    sol = solve(prob, DFBDF(); reltol = 1.0e-8, abstol = 1.0e-10)
    @test SciMLBase.successful_retcode(sol)
    @test sol(1.0; idxs = x) ≈ fill(exp(-1), 6) rtol = 1.0e-6
    @test sol(1.0; idxs = z) ≈ 2exp(-1) rtol = 1.0e-6
end

@testset "array derivatives in observed expressions" begin
    @independent_variables t
    @variables u(t)[1:6] v(t)[1:6] z(t)[1:6]
    D = Differential(t)
    sys = complete(
        System(
            [D(u) ~ -u .+ v, D(z) ~ -z], t,
            [collect(u); collect(z)], []; observed = [v ~ D(z)], name = :array_observed
        )
    )
    prob = DAEProblem(
        sys, [
            u => ones(6), z => fill(2.0, 6),
            D(u) => fill(-3.0, 6), D(z) => fill(-2.0, 6),
        ], (0.0, 1.0);
        build_initializeprob = false
    )
    out = zeros(12)
    prob.f(out, prob.du0, prob.u0, prob.p, 0.0)
    @test out ≈ zeros(12)
end

@testset "array derivative sentinel collision" begin
    @independent_variables t
    @variables x(t)[1:6]
    @parameters __mtk_dae_du[1:6]
    D = Differential(t)
    sys = complete(
        System(
            [D(x) ~ -x .+ __mtk_dae_du], t, collect(x),
            [__mtk_dae_du]; name = :collision
        )
    )
    @test_throws ArgumentError DAEFunction(sys)
end

@testset "Multidimensional derivative code size" begin
    syntax_nodes(x) = x isa Expr ? 1 + sum(syntax_nodes, x.args; init = 0) : 1
    for layouts in (((4, 6), (8, 12)), ((2, 3, 4), (4, 6, 4)))
        sizes = Int[]
        for dims in layouts
            ranges = map(n -> 1:n, dims)
            @independent_variables t
            @variables x(t)[ranges...]
            D = Differential(t)
            vars = vec(collect(Symbolics.scalarize(x)))
            sys = complete(System([D(x) ~ -x], t, vars, []; name = :multidimensional_decay))
            push!(sizes, syntax_nodes(DAEFunction(sys; expression = Val{true})))
            initial = reshape(collect(1.0:prod(dims)), dims) / prod(dims)
            prob = DAEProblem(sys, [x => initial, D(x) => -initial], (0.0, 1.0); build_initializeprob = false)
            sol = solve(prob, DFBDF(); reltol = 1.0e-8, abstol = 1.0e-10)
            @test SciMLBase.successful_retcode(sol)
            @test sol(1.0; idxs = x) ≈ exp(-1) .* initial rtol = 1.0e-6
        end
        @test sizes[1] == sizes[2]
    end
end

@testset "one-element slice equations are written without scalar indexing" begin
    # Longer than SymbolicUtils' `FILL_ARR_LIMIT`, so the residual is written region by
    # region rather than scalarized as a whole.
    n = 32
    @independent_variables t
    @variables u(t)[1:n]
    D = Differential(t)
    interior = D(u[2:n]) ~ u[1:(n - 1)] .- u[2:n]
    iip_code(boundary) = string(
        ModelingToolkitBase.generate_rhs(
            complete(System([interior, boundary], t, collect(u), []; name = :sys));
            implicit_dae = true, expression = Val{true}
        )[2]
    )
    # A one-element slice equation is written through a view of the output, which arrays
    # that disallow scalar indexing (such as GPU arrays) need; a scalar equation is not.
    # That needs Symbolics' `scalarize_single_element_regions` option and a SymbolicUtils
    # that honours it (newer than 4.50.0); otherwise the scalarized form is kept.
    view_writes = hasfield(Symbolics.CodegenFunctionOptions, :scalarize_single_element_regions) &&
        pkgversion(Symbolics.SymbolicUtils) > v"4.50.0"
    @test occursin("batched_setindex!", iip_code(D(u[1:1]) ~ -u[1:1])) == !view_writes
    @test occursin("batched_setindex!", iip_code(u[1:1] ~ zeros(1))) == !view_writes
    @test occursin("batched_setindex!", iip_code(0 ~ u[1]))

    @named sys = System([interior, D(u[1:1]) ~ -u[1:1]], t, collect(u), [])
    sys = complete(sys)
    op = vcat([u[i] => 0.0 for i in 1:n], [D(u[i]) => 0.0 for i in 1:n])
    prob = DAEProblem(sys, op, (0.0, 1.0); build_initializeprob = false)
    uv = collect(range(1.0, 2.0; length = n))
    duv = collect(range(0.1, 0.8; length = n))
    out = zeros(n)
    prob.f(out, duv, uv, prob.p, 0.0)
    @test out ≈ [uv[1:(n - 1)] .- uv[2:n] .- duv[2:n]; -uv[1] - duv[1]]
end

@testset "mixed array initial parameters with split=$split" for split in (true, false)
    @independent_variables t
    @variables a(t)[1:2, 1:3] b(t)[1:2] z(t)
    @parameters q
    D = Differential(t)
    A = reshape(collect(1.0:6.0), 2, 3)
    B = [7.0, 8.0]
    dA = reshape(collect(21.0:26.0), 2, 3)
    dB = [27.0, 28.0]
    sys = complete(
        System([D(a) ~ -a, D(z) ~ -z, D(b) ~ -b], t, [a, z, b], [q]; name = :mixed);
        split
    )
    op = [
        a => A, z => 9.0, b => B, q => 2.0, D(a) => dA .* q,
        D(z) => 29q, D(b) => dB .* q,
    ]
    u0 = vcat(vec(A), 9.0, B)
    du0 = 2 .* vcat(vec(dA), 29.0, dB)
    prob = DAEProblem(sys, op, (0.0, 1.0); build_initializeprob = false)
    @test prob.u0 == u0
    @test prob.du0 == du0
    out = zeros(length(u0))
    prob.f(out, prob.du0, prob.u0, prob.p, 0.0)
    @test out == -(u0 + du0)
    split || @test prob.p isa Vector{Float64}
    odeprob = ODEProblem(sys, op, (0.0, 1.0); build_initializeprob = false)
    @test odeprob.u0 == u0
    initial_values = [
        Initial(a) => A .+ 100, Initial(b) => B .+ 100,
        Initial(z) => 109.0, Initial(D(a)) => dA .+ 200,
        Initial(D(b)) => dB .+ 200, Initial(D(z)) => 229.0,
    ]
    initial_prob = DAEProblem(sys, [op; initial_values], (0.0, 1.0); build_initializeprob = false)
    for (sym, value) in [
            (Initial(a[2, 3]), 106.0), (Initial(b[2]), 108.0),
            (Initial(z), 109.0), (Initial(D(a[1, 2])), 223.0),
            (Initial(D(b[1])), 227.0), (Initial(D(z)), 229.0), (q, 2.0),
        ]
        @test getp(sys, sym)(initial_prob) == value
    end
end

oop_bytes(f, du, u, p, t) = @allocated f(du, u, p, t)

# The `Float64` branch of a generated OOP residual, i.e. the default lowering.
function default_branch(ex::Expr)
    body = ex.args[2]
    Meta.isexpr(body, :block) && length(body.args) == 1 &&
        Meta.isexpr(body.args[1], :if) || return nothing
    return Expr(:function, ex.args[1], body.args[1].args[2])
end

@testset "OOP DAE residual promotes Dual inputs" begin
    @independent_variables t
    @parameters k
    D = Differential(t)
    tval = 0.3
    # sizes around the length at which SymbolicUtils switches residual containers
    for n in (4, 5, 8, 16, 17, 20), split in (true, false)
        @variables u(t)[1:n]
        lap = u[1:(n - 2)] .- 2 .* u[2:(n - 1)] .+ u[3:n]
        eqs = [
            broadcast(-, D(u[2:(n - 1)]), k .* lap) ~ zeros(n - 2),
            u[1] ~ sin(t), u[n] ~ 0.0,
        ]
        op = vcat(
            [u[i] => (0.1 * i)^2 for i in 1:n], [D(u[i]) => 0.01 * i for i in 1:n],
            [k => 2.0]
        )
        sys = complete(System(eqs, t, collect(u), [k]; name = :sys); split)
        prob = DAEProblem{false}(sys, op, (0.0, 1.0); build_initializeprob = false)
        du0, u0, p = prob.du0, prob.u0, prob.p
        f = prob.f
        resid = @inferred f(du0, u0, p, tval)
        @test eltype(resid) === Float64
        @test length(resid) == n

        Ju = ForwardDiff.jacobian(x -> f(du0, x, p, tval), u0)
        @test Ju[1, 1:3] ≈ [2.0, -4.0, 2.0]
        Jdu = ForwardDiff.jacobian(x -> f(x, u0, p, tval), du0)
        @test Jdu ≈ [j == i + 1 && i <= n - 2 ? -1.0 : 0.0 for i in 1:n, j in 1:n]
        Jt = ForwardDiff.derivative(x -> f(du0, u0, p, x), tval)
        @test Jt[n - 1] ≈ cos(tval)
        @test count(!iszero, Jt) == 1

        withk = split ? (θ -> replace(Tunable(), p, θ)) : identity
        Jp = ForwardDiff.jacobian(θ -> f(du0, u0, withk(θ), tval), [2.0])
        @test Jp[1:(n - 2), 1] ≈ fill(0.02, n - 2)
        @test all(iszero, Jp[(n - 1):n, 1])

        oop_expr, _ = generate_rhs(sys; implicit_dae = true, expression = Val{true})
        f_oop = eval_or_rgf(oop_expr)
        @test ForwardDiff.jacobian(x -> f_oop(du0, x, p, tval), u0) ≈ Ju

        # `Float64` arguments run exactly the default lowering
        default_expr = default_branch(oop_expr)
        if default_expr === nothing
            # only a residual built from its element values has a single lowering
            @test resid isa StaticArray
            @test !occursin("promoted_zeros", string(oop_expr))
            continue
        end
        @test !occursin("promoted_zeros", string(default_expr))
        @test occursin("promoted_zeros", string(oop_expr))
        f_default = eval_or_rgf(default_expr)
        r_default = f_default(du0, u0, p, tval)
        r_oop = @inferred f_oop(du0, u0, p, tval)
        @test typeof(r_oop) === typeof(r_default)
        @test r_oop == r_default
        oop_bytes(f_default, du0, u0, p, tval)
        oop_bytes(f_oop, du0, u0, p, tval)
        @test oop_bytes(f_oop, du0, u0, p, tval) == oop_bytes(f_default, du0, u0, p, tval)
    end
end

@testset "OOP DAE residual ignores callable parameters" begin
    n = 20
    @independent_variables t
    @variables u(t)[1:n]
    @parameters (gain::Function)(..)
    D = Differential(t)
    sys = complete(
        System([D(u) ~ gain(t) .* u], t, [u], [gain]; name = :sys); split = false
    )
    oop_expr, _ = generate_rhs(sys; implicit_dae = true, expression = Val{true})
    f_oop = eval_or_rgf(oop_expr)
    resid = @inferred f_oop(zeros(n), ones(n), [sin], 0.3)
    @test resid isa Vector{Float64}
    @test resid ≈ fill(sin(0.3), n)
end

function scaled_array_dae(n; split = true, tunable = true)
    @independent_variables t
    @variables u(t)[1:n]
    @parameters k [tunable = tunable]
    D = Differential(t)
    sys = complete(System([D(u) ~ k .* u], t, [u], [k]; name = :sys); split)
    op = [u => ones(n), D(u) => zeros(n), k => 2.0]
    return sys, DAEProblem{false}(sys, op, (0.0, 1.0); build_initializeprob = false)
end

@testset "OOP DAE residual keeps value-derived element types" begin
    for n in (4, 20)
        sys, prob = scaled_array_dae(n)
        u = Union{Float32, Float64}[isodd(i) ? 1.0f0 : 2.0 for i in 1:n]
        resid = DAEFunction{false}(sys)(fill(0.5, n), u, prob.p, 0.0)
        @test eltype(resid) === Float64
        @test resid == [isodd(i) ? 1.5 : 3.5 for i in 1:n]
    end

    sys, prob = scaled_array_dae(4)
    p = replace(Tunable(), prob.p, [big(2) // 1])
    resid = DAEFunction{false}(sys)(fill(big(1) // 7, 4), fill(big(1) // 3, 4), p, 0.0)
    @test eltype(resid) === Rational{BigInt}
    @test resid == fill(big(11) // 21, 4)
end

@testset "OOP DAE residual promotes every parameter layout" begin
    n = 20
    du, u = fill(0.5, n), ones(n)

    sys, prob = scaled_array_dae(n)
    single(θ) = θ
    tuple_buffers(θ) = Tuple(replace(Tunable(), prob.p, θ))
    for withk in (single, tuple_buffers)
        J = ForwardDiff.jacobian(θ -> prob.f(du, u, withk(θ), 0.3), [2.0])
        @test J == ones(n, 1)
    end

    sys, prob = scaled_array_dae(n; tunable = false)
    _, repack, _ = canonicalize(Constants(), prob.p)
    J = ForwardDiff.jacobian(θ -> prob.f(du, u, repack(θ), 0.3), [2.0])
    @test J == ones(n, 1)

    @independent_variables t
    @variables v(t)[1:n]
    @parameters (gain::Function)(..) k
    D = Differential(t)
    sys = complete(
        System([D(v) ~ gain(t) * k .* v], t, [v], [gain, k]; name = :sys); split = false
    )
    f = DAEFunction{false}(sys)
    ps = parameters(sys; initial_parameters = true)
    withk(θ) = Any[isequal(x, gain) ? sin : isequal(x, k) ? θ : 0.0 for x in ps]
    @test f(du, u, withk(2.0), 0.3) ≈ fill(2sin(0.3) - 0.5, n)
    J = ForwardDiff.derivative(θ -> f(du, u, withk(θ), 0.3), 2.0)
    @test J ≈ fill(sin(0.3), n)
end

struct ResidualSamples{T} <: AbstractVector{Union{Missing, T}}
    values::Vector{Union{Missing, T}}
    reads::Base.RefValue{Int}
end
Base.size(samples::ResidualSamples) = size(samples.values)
Base.IndexStyle(::Type{<:ResidualSamples}) = IndexLinear()
function Base.getindex(samples::ResidualSamples, i::Int)
    samples.reads[] += 1
    return samples.values[i]
end

sample_gain(samples, t) = coalesce(samples[round(Int, t)], 2.0)
@register_symbolic sample_gain(samples::AbstractVector, t::Real)

@testset "OOP DAE residual reads only the requested $T sample" for (T, gain3) in (
        (Float64, 3.0), (Float32, 3.0f0), (Int64, 3), (Union{Float32, Float64}, 3.0f0),
    )
    n = 20
    @independent_variables t
    @variables u(t)[1:n]
    @parameters samples::Vector{Union{Missing, T}}
    D = Differential(t)
    sys = complete(
        System([D(u) ~ sample_gain(samples, t) .* u], t, [u], [samples]; name = :sys);
        split = false
    )
    f = DAEFunction{false}(sys)
    du, state = fill(0.5, n), ones(n)
    for len in (16, 10_000)
        table = ResidualSamples{T}(fill!(Vector{Union{Missing, T}}(undef, len), missing), Ref(0))
        table.values[end] = gain3
        for (time, gain) in ((1.0, 2.0), (Float64(len), 3.0))
            table.reads[] = 0
            @test f(du, state, [table], time) == fill(gain - 0.5, n)
            @test table.reads[] == 1
        end
        J = ForwardDiff.jacobian(x -> f(du, x, [table], Float64(len)), state)
        @test J == [3.0 * (i == j) for i in 1:n, j in 1:n]
    end
end

@testset "OOP DAE residual keeps a whole-function wrapper" begin
    for n in (4, 20)
        sys, _ = scaled_array_dae(n)
        wrap = _ -> LiteralExpr(:((du, u, p, t) -> p[1] .* u .- du))
        f = DAEFunction{false}(sys; wrap_code = (wrap, identity), checkbounds = true)
        @test f(fill(0.5, n), ones(n), [2.0], 0.0) == fill(1.5, n)
    end
end

@testset "OOP DAE residual stays real with complex parameters" begin
    n = 20
    @independent_variables t
    @variables u(t)[1:n]
    @parameters k
    D = Differential(t)
    sys = complete(System([D(u) ~ abs(k) .* u], t, [u], [k]; name = :sys); split = false)
    f = DAEFunction{false}(sys)
    du = fill(0.5, n)
    for p in (Any[3.0 + 4im], [3.0 + 4im])
        resid = f(du, ones(n), p, 0.0)
        @test resid isa Vector{Float64}
        @test resid == fill(4.5, n)
        J = ForwardDiff.jacobian(x -> f(du, x, p, 0.0), ones(n))
        @test J isa Matrix{Float64}
        @test J == [5.0 * (i == j) for i in 1:n, j in 1:n]
    end
end

@testset "OOP DAE residual ignores `zeros` in a wrapper preamble" begin
    sys, _ = scaled_array_dae(4; split = false)
    wrap = ex -> Func(ex.args, ex.kwargs, ex.body, [ex.pre; :(scratch = $zeros(2))])
    f = DAEFunction{false}(sys; wrap_code = (wrap, identity))
    resid = f(fill(big(1) // 7, 4), fill(big(1) // 3, 4), [big(2) // 1], 0.0)
    @test resid isa SVector{4, Rational{BigInt}}
    @test resid == fill(big(11) // 21, 4)
    u = fill(ForwardDiff.Dual(1.0, 1.0), 4)
    resid = f(fill(0.5, 4), u, [2.0], 0.0)
    @test resid isa SVector{4, eltype(u)}
    @test ForwardDiff.partials.(resid, 1) == fill(2.0, 4)
end

@testset "OOP DAE residual accepts extra wrapper arguments" begin
    n = 20
    sys, _ = scaled_array_dae(n; split = false)
    du, u = fill(0.5, n), ones(n)
    option = Assignment(:residual_option, 0)
    for (args, kwargs, extra, keywords) in (
            ([], [option], (), (; residual_option = 1)),
            ([option], [], (1,), (;)),
            ([:(rest...)], [], (1, 2), (;)),
        )
        wrap = ex -> Func([ex.args; args], [ex.kwargs; kwargs], ex.body, ex.pre)
        oop_expr, _ = generate_rhs(
            sys; implicit_dae = true, expression = Val{true}, wrap_code = (wrap, identity)
        )
        # `RuntimeGeneratedFunction`s do not support these signatures.
        f = eval(oop_expr)
        @test Base.invokelatest(f, du, u, [2.0], 0.0) == fill(1.5, n)
        @test Base.invokelatest(f, du, u, [2.0], 0.0, extra...; keywords...) == fill(1.5, n)
        J = ForwardDiff.derivative(1.0) do x
            Base.invokelatest(f, du, fill(x, n), [2.0], 0.0, extra...; keywords...)
        end
        @test J == fill(2.0, n)
    end
end

@testset "OOP DAE residual accepts write-only wrapper arguments" begin
    n = 20
    sys, _ = scaled_array_dae(n; split = false)
    du, u, p = fill(0.5, n), ones(n), [2.0]
    for arg in (:_, :(_::Int), :__)
        @testset "$arg" begin
            wrap = ex -> Func([ex.args; arg], ex.kwargs, ex.body, ex.pre)
            oop_expr, _ = generate_rhs(
                sys; implicit_dae = true, expression = Val{true}, wrap_code = (wrap, identity)
            )
            f = eval(oop_expr)
            @test Base.invokelatest(f, du, u, p, 0.0, 1) == fill(1.5, n)
            J = ForwardDiff.derivative(1.0) do x
                Base.invokelatest(f, du, fill(x, n), p, 0.0, 1)
            end
            @test J == fill(2.0, n)
        end
    end
end

@testset "array DAE promotion lowers the in-place residual once" begin
    sys, prob = scaled_array_dae(20)
    iip_lowerings = Ref(0)
    count_iip = ex -> (iip_lowerings[] += 1; ex)
    oop, iip = generate_rhs(
        sys; implicit_dae = true, expression = Val{false},
        wrap_code = (identity, count_iip)
    )
    @test iip_lowerings[] == 1
    du, u = fill(0.5, 20), ones(20)
    @test oop(du, u, prob.p, 0.0) == fill(1.5, 20)
    out = zeros(20)
    iip(out, du, u, prob.p, 0.0)
    @test out == fill(1.5, 20)
end

@testset "IIP-only array DAE residual" begin
    @independent_variables t
    @parameters k
    @variables z(t)[1:20]
    D = Differential(t)
    for split in (true, false), expression in (Val{true}, Val{false})
        sys = complete(System([D(z) ~ k .* z], t, [z], [k]; name = :sys); split)
        prob = DAEProblem(
            sys, [z => ones(20), D(z) => zeros(20), k => 2.0], (0.0, 1.0);
            build_initializeprob = false
        )
        _, iip = generate_rhs(sys; implicit_dae = true, iip_config = (false, true), expression)
        f = expression === Val{true} ? eval_or_rgf(iip) : iip
        out = zeros(20)
        f(out, prob.du0, prob.u0, prob.p, 0.0)
        @test out == 2 .* prob.u0 .- prob.du0
    end
end
