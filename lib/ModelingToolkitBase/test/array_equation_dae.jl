using ModelingToolkitBase, Test
using ModelingToolkitBase: unwrap, complete, unknowns
using ModelingToolkitBase: has_array_equations, accepts_array_equations
using Symbolics
using SciMLBase
using SymbolicIndexingInterface: getp
using OrdinaryDiffEqBDF: DFBDF
using LinearAlgebra: Diagonal
using DiffEqBase: BrownFullBasicInit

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

    empty!(sizes)
    for n in (36, 384)
        @independent_variables t
        @variables x(t)[0:(n - 1)]
        D = Differential(t)
        vars = [x[i] for i in 0:(n - 1)]
        sys = complete(System([zeros(n) ~ D(x)], t, vars, []; name = :offset_derivative))
        push!(sizes, syntax_nodes(DAEFunction(sys; expression = Val{true})))

        f = DAEFunction(sys)
        du = Float64.(1:n)
        u = zeros(n)
        out = similar(du)
        f(out, du, u, nothing, 0.0)
        @test out == du
        @test f(du, u, nothing, 0.0) == du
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
    @parameters __mtk_dae_du[1:6] __mtk_dae_du_1[1:6] __mtk_dae_du_2[1:6]
    D = Differential(t)
    ps = [__mtk_dae_du, __mtk_dae_du_1, __mtk_dae_du_2]
    for n in eachindex(ps)
        sys = complete(
            System(
                [D(x) ~ -x .+ sum(ps[1:n])], t, collect(x),
                ps[1:n]; name = :collision
            )
        )
        prob = DAEProblem(
            sys, [
                x => ones(6), D(x) => fill(sum(1:n) - 1.0, 6),
                [p => fill(Float64(i), 6) for (i, p) in enumerate(ps[1:n])]...,
            ],
            (0.0, 1.0); build_initializeprob = false
        )
        out = zeros(6)
        prob.f(out, prob.du0, prob.u0, prob.p, 0.0)
        @test out == zeros(6)
        @test prob.f(prob.du0, prob.u0, prob.p, 0.0) == zeros(6)
    end
end

@testset "DAEFunction derivative slices with offset axes" begin
    for origin in (0, 2)
        @testset "origin = $origin" begin
            @independent_variables t
            @variables x(t)[origin:(origin + 3)]
            D = Differential(t)
            interior = origin:(origin + 2)
            boundary = origin + 3
            vars = [x[i] for i in origin:boundary]
            sys = complete(
                System(
                    [D(x[interior]) ~ -x[interior], D(x[boundary]) ~ -x[boundary]],
                    t, vars, []; name = :offset_decay
                )
            )
            f = DAEFunction(sys)
            u = collect(1.0:4.0)
            du = -2u
            out = zeros(4)
            f(out, du, u, nothing, 0.0)
            @test out == u
            @test f(du, u, nothing, 0.0) == u
        end
    end
end

@testset "DAEFunction column slices with offset axes" begin
    @independent_variables t
    @variables m(t)[0:2, 1:2]
    D = Differential(t)
    vars = vec([m[i, j] for i in 0:2, j in 1:2])
    u = Float64.(1:6)
    du = [2.0, 5.0, 11.0, 19.0, 29.0, 41.0]
    for (eqs, expected) in (
            ([zeros(3) ~ D(m[:, j]) for j in 1:2], du),
            ([D(m[:, j]) ~ 3 .* m[:, j] for j in 1:2], 3u - du),
        )
        f = DAEFunction(complete(System(eqs, t, vars, []; name = :offset_columns)))
        out = fill(NaN, 6)
        f(out, du, u, nothing, 0.0)
        @test out == expected
        @test f(du, u, nothing, 0.0) == expected
    end
end

@testset "Observed arrays of an offset derivative" begin
    @independent_variables t
    D = Differential(t)
    du = [2.0, 5.0, 11.0, 19.0, 29.0]
    # `v[1]` reads the derivative at position `k`, scaled by `c`.
    for (axis, c, k) in ((1:4, 1, 1), (0:3, 2, 2))
        @variables x(t)[0:3] v(t)[axis] z(t)
        vars = [[x[i] for i in 0:3]; z]
        observed = [v ~ (c == 1 ? D(x) : c .* D(x))]
        sys = complete(System([zeros(4) ~ D(x), D(z) ~ v[1]], t, vars, []; observed, name = :observed_origin))
        f = DAEFunction(sys)
        u = zeros(5)
        out = similar(du)
        f(out, du, u, nothing, 0.0)
        @test out[end] == c * du[k] - du[end]
        @test f(du, u, nothing, 0.0)[end] == c * du[k] - du[end]

        forced = complete(System([D(x) ~ du[1:4] .* t, D(z) ~ v[1]], t, vars, []; observed, name = :observed_forced))
        prob = DAEProblem(DAEFunction{true}(forced), zeros(5), [0.0, 0.0, 0.0, 0.0, 10.0], (0.0, 1.0), nothing; differential_vars = trues(5))
        sol = solve(prob, DFBDF(); reltol = 1.0e-8, abstol = 1.0e-10)
        @test SciMLBase.successful_retcode(sol)
        @test sol(1.0; idxs = z) ≈ 10 + c * du[k] / 2 rtol = 1.0e-7
    end
end

@testset "One-based matrix times an offset derivative" begin
    @independent_variables t
    @variables x(t)[0:3]
    D = Differential(t)
    weights = [3.0, 5.0, 7.0, 9.0]
    eq = zeros(4) ~ Diagonal(weights) * D(x)
    sys = complete(System([eq], t, [x[i] for i in 0:3], []; name = :derivative_product))
    f = DAEFunction(sys)
    du = [1.0, 3.0, 7.0, 13.0]
    u = zeros(4)
    out = similar(du)
    @test f(du, u, nothing, 0.0) == weights .* du
    @test begin
        f(out, du, u, nothing, 0.0)
        out == weights .* du
    end
end

@testset "One-based forcing for whole offset derivatives" begin
    for ranges in ((0:3,), (0:1, 2:4))
        @independent_variables t
        @variables x(t)[ranges...]
        D = Differential(t)
        vars = vec([x[Tuple(i)...] for i in CartesianIndices(ranges)])
        du = Float64.(1:length(vars))
        forcing = reshape(2du .+ 1, length.(ranges))
        sys = complete(System([D(x) ~ forcing], t, vars, []; name = :offset_forcing))
        f = DAEFunction(sys)
        u = zeros(length(du))
        out = similar(du)
        expected = vec(forcing) - du
        @test f(du, u, nothing, 0.0) == expected
        @test begin
            f(out, du, u, nothing, 0.0)
            out == expected
        end
    end
end

@testset "Offset axes through observed array dependencies" begin
    @independent_variables t
    @variables x(t)[0:3] v(t)[1:4] w(t)[1:4]
    D = Differential(t)
    du = Float64.(1:4)
    forcing = [3.0, 5.0, 7.0, 9.0]
    sys = complete(
        System(
            [w ~ forcing], t, [x[i] for i in 0:3], [];
            observed = [v ~ D(x), w ~ 2 .* v], name = :offset_dependencies
        )
    )
    u = zeros(4)
    out = similar(du)
    f = DAEFunction(sys)
    f(out, du, u, nothing, 0.0)
    @test out == forcing - 2du
    @test f(du, u, nothing, 0.0) == forcing - 2du
end

@testset "Fused residual beside an offset derivative" begin
    function residual_allocations(origin, n)
        @independent_variables t
        axis = origin:(origin + 3)
        @variables a(t)[axis] v(t)[1:n]
        D = Differential(t)
        sys = complete(
            System(
                [zeros(4) ~ D(a), D(v) ~ -3 .* v], t,
                [[a[i] for i in axis]; collect(v)], []; name = :mixed_axes
            )
        )
        f = DAEFunction(sys; fuse_broadcasts = true)
        u = Float64.(1:(n + 4))
        du = reverse(u)
        expected = [du[1:4]; -3 .* u[5:end] - du[5:end]]
        out = similar(du)
        f(out, du, u, nothing, 0.0)
        @test out == expected
        @test f(du, u, nothing, 0.0) == expected
        return @allocated f(out, du, u, nothing, 0.0)
    end

    for n in (384, 4096)
        @test residual_allocations(0, n) <= residual_allocations(1, n) + 1024
    end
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
