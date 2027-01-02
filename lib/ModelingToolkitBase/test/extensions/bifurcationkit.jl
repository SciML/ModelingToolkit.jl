using BifurcationKit, ModelingToolkitBase, Test
using ModelingToolkitBase: t_nounits as t, D_nounits as D
# BifurcationKit v0.8.9 changed the `bothside` keyword from a `Bool` to a `Val`.
const BOTHSIDE = pkgversion(BifurcationKit) >= v"0.8.9" ? Val(true) : true
# Simple pitchfork diagram, compares solution to native BifurcationKit, checks they are identical.
# Checks using `jac=false` option.
if @isdefined(ModelingToolkit)
    # Creates model.
    @variables x(t) y(t)
    @parameters μ α
    eqs = [
        0 ~ μ * x - x^3 + α * y,
        0 ~ -y,
    ]
    @named nsys = System(eqs, [x, y], [μ, α])
    nsys = complete(nsys)
    # Creates BifurcationProblem
    bif_par = μ
    p_start = [μ => -1.0, α => 1.0]
    u0_guess = [x => 1.0, y => 1.0]
    plot_var = x
    bprob = BifurcationProblem(
        nsys,
        u0_guess,
        p_start,
        bif_par;
        plot_var = plot_var,
        jac = false
    )

    # Conputes bifurcation diagram.
    p_span = (-4.0, 6.0)
    opts_br = ContinuationPar(max_steps = 500, p_min = p_span[1], p_max = p_span[2])
    bif_dia = bifurcationdiagram(bprob, PALC(), 2, (args...) -> opts_br; bothside = BOTHSIDE)

    # Computes bifurcation diagram using BifurcationKit directly (without going through MTK).
    function f_BK(u, p)
        x, y = u
        μ, α = p
        return [μ * x - x^3 + α * y, -y]
    end
    bprob_BK = BifurcationProblem(
        f_BK,
        [1.0, 1.0],
        [-1.0, 1.0],
        (BifurcationKit.@optic _[1]);
        record_from_solution = (x, p; k...) -> x[1]
    )
    bif_dia_BK = bifurcationdiagram(
        bprob_BK,
        PALC(),
        2,
        (args...) -> opts_br;
        bothside = BOTHSIDE
    )

    # Compares results.
    @test getfield.(bif_dia.γ.branch, :x) ≈ getfield.(bif_dia_BK.γ.branch, :x)
    @test getfield.(bif_dia.γ.branch, :param) ≈ getfield.(bif_dia_BK.γ.branch, :param)
    @test bif_dia.γ.specialpoint[1].x == bif_dia_BK.γ.specialpoint[1].x
    @test bif_dia.γ.specialpoint[1].param == bif_dia_BK.γ.specialpoint[1].param
    @test bif_dia.γ.specialpoint[1].type == bif_dia_BK.γ.specialpoint[1].type
end

# Lotka–Volterra model, checks exact position of bifurcation variable and bifurcation points.
# Checks using ODESystem input.
let
    # Creates a Lotka–Volterra model.
    @parameters α a b
    @variables x(t) y(t) z(t)
    eqs = [
        D(x) ~ -x + a * y + x^2 * y,
        D(y) ~ b - a * y - x^2 * y,
    ]
    @named sys = System(eqs, t)
    sys = complete(sys)
    # Creates BifurcationProblem
    bprob = BifurcationProblem(
        sys,
        [x => 1.5, y => 1.0],
        [a => 0.1, b => 0.5],
        b;
        plot_var = x
    )

    # Computes bifurcation diagram.
    p_span = (0.0, 2.0)
    opt_newton = NewtonPar(tol = 1.0e-9, max_iterations = 2000)
    opts_br = ContinuationPar(
        dsmax = 0.05,
        max_steps = 500,
        newton_options = opt_newton,
        p_min = p_span[1],
        p_max = p_span[2],
        n_inversion = 4
    )
    bif_dia = bifurcationdiagram(bprob, PALC(), 2, (args...) -> opts_br; bothside = BOTHSIDE)

    # Tests that the diagram has the correct values (x = b)
    all([b.x ≈ b.param for b in bif_dia.γ.branch])

    # Tests that we get two Hopf bifurcations at the correct positions.
    hopf_points = sort(
        getfield.(
            filter(sp -> sp.type == :hopf, bif_dia.γ.specialpoint),
            :x
        );
        by = x -> x[1]
    )
    @test length(hopf_points) == 2
    @test hopf_points[1] ≈ [0.41998733080424205, 1.5195495712453098]
    @test hopf_points[2] ≈ [0.7899715592573977, 1.0910379583813192]
end

# Simple fold bifurcation model, checks exact position of bifurcation variable and bifurcation points.
# Checks that default parameter values are accounted for.
# Checks that observables (that depend on other observables, as in this case) are accounted for.
if @isdefined(ModelingToolkit)
    # Creates model, and uses `mtkcompile` to generate observables.
    @parameters μ p = 2
    @variables x(t) y(t) z(t)
    eqs = [
        0 ~ μ - x^3 + 2x^2,
        0 ~ p * μ - y,
        0 ~ y - z,
    ]
    @named nsys = System(eqs, [x, y, z], [μ, p])
    nsys = mtkcompile(nsys)

    # Creates BifurcationProblem.
    bif_par = μ
    p_start = [μ => 1.0]
    u0_guess = [x => 1.0, y => 0.1, z => 0.1]
    plot_var = x
    bprob = BifurcationProblem(nsys, u0_guess, p_start, bif_par; plot_var = plot_var)

    # Computes bifurcation diagram.
    p_span = (-4.3, 12.0)
    opt_newton = NewtonPar(tol = 1.0e-9, max_iterations = 20)
    opts_br = ContinuationPar(
        dsmax = 0.05,
        max_steps = 500,
        newton_options = opt_newton,
        p_min = p_span[1],
        p_max = p_span[2],
        n_inversion = 4
    )
    bif_dia = bifurcationdiagram(bprob, PALC(), 2, (args...) -> opts_br; bothside = BOTHSIDE)

    # Tests that the diagram has the correct values (x = b)
    all([b.x ≈ 2 * b.param for b in bif_dia.γ.branch])

    # Tests that we get two fold bifurcations at the correct positions.
    fold_points = sort(
        getfield.(
            filter(sp -> sp.type == :bp, bif_dia.γ.specialpoint),
            :param
        )
    )
    @test length(fold_points) == 2
    @test fold_points ≈ [-1.1851851706940317, -5.6734983580551894e-6] # test that they occur at the correct parameter values).
end

if @isdefined(ModelingToolkit)
    @component function FOL(; name, τ = nothing)
        pars = @parameters begin
            τ = τ # parameters
        end

        systems = @named begin
        end

        vars = @variables begin
            x(t) # dependent variables
            RHS(t)
        end

        equations = Equation[
            RHS ~ τ + x^2 - 0.1
            D(x) ~ RHS
        ]

        return System(equations, t, vars, pars; name, systems)
    end

    @mtkcompile fol = FOL()

    par = [fol.τ => 0.0]
    u0 = [fol.x => -1.0, fol.RHS => 0.9]
    #prob = ODEProblem(fol, u0, (0.0, 1.), par)

    bif_par = fol.τ
    bp = BifurcationProblem(fol, u0, par, bif_par)
    opts_br = ContinuationPar(
        p_min = -1.0,
        p_max = 1.0
    )
    bf = bifurcationdiagram(bp, PALC(), 2, opts_br)

    @test bf.γ.specialpoint[1].param ≈ 0.1 atol = 1.0e-4 rtol = 1.0e-4

    # Test with plot variable as observable
    pvar = ModelingToolkitBase.get_var_to_name(fol)[:RHS]
    bp = BifurcationProblem(fol, u0, par, bif_par; plot_var = pvar)
    opts_br = ContinuationPar(
        p_min = -1.0,
        p_max = 1.0
    )
    bf = bifurcationdiagram(bp, PALC(), 2, opts_br)
    @test bf.γ.specialpoint[1].param ≈ 0.1 atol = 1.0e-4 rtol = 1.0e-4
end

@testset "With array parameters" begin
    @variables X1(t) X2(t)
    @parameters k1 k2 Γ[1:1]
    eqs = [
        0 ~ -k1 * X1 + k2 * (-X1 + Γ[1])
        0 ~ X2 + X1 - Γ[1]
    ]
    @mtkcompile nsys2 = System(eqs; maybe_zeros = [k1, k2])

    @test_nowarn BifurcationKit.BifurcationProblem(
        nsys2, [X1 => 5.0, X2 => 8.0], [k1 => 8.0, k2 => 1.0, Γ => [13.0]], k1; plot_var = X1
    )
end

@testset "Symbol inputs (issue #4250)" begin
    @variables x(t) y(t)
    @parameters mu alpha
    eqs = [
        0 ~ mu * x - x^3 + alpha * y,
        0 ~ -y,
    ]
    @named nsys = System(eqs, [x, y], [mu, alpha])
    nsys = complete(nsys)

    p_span = (-4.0, 6.0)
    opts_br = ContinuationPar(max_steps = 500, p_min = p_span[1], p_max = p_span[2])

    bprob_sym = BifurcationProblem(
        nsys, [x => 1.0, y => 1.0], [mu => -1.0, alpha => 1.0], mu; plot_var = x
    )
    bprob_symbol = BifurcationProblem(
        nsys, [:x => 1.0, :y => 1.0], [:mu => -1.0, :alpha => 1.0], :mu; plot_var = :x
    )

    dia_sym = bifurcationdiagram(bprob_sym, PALC(), 2, (args...) -> opts_br; bothside = BOTHSIDE)
    dia_symbol = bifurcationdiagram(bprob_symbol, PALC(), 2, (args...) -> opts_br; bothside = BOTHSIDE)

    @test getfield.(dia_symbol.γ.branch, :x) ≈ getfield.(dia_sym.γ.branch, :x)
    @test getfield.(dia_symbol.γ.branch, :param) ≈ getfield.(dia_sym.γ.branch, :param)
    @test dia_symbol.γ.specialpoint[1].param ≈ dia_sym.γ.specialpoint[1].param
end

@testset "Initialize conservation parameter" begin
    @variables X1(t) X2(t)
    @parameters k1 k2 Γ = missing [guess = 1.0]
    eqs = [
        0 ~ -k1 * X1 + k2 * (-X1 + Γ)
        0 ~ X2 + X1 - Γ
    ]
    @mtkcompile sys = System(eqs)

    prob = BifurcationProblem(sys, [X1 => 1.0, X2 => 1.0], [k1 => 1.0, k2 => 1.0], k1)
    @test BifurcationKit.getparam(prob) == 1.0
    @test prob.params[findfirst(isequal(Γ), parameters(sys))] ≈ 2.0
end

@testset "Explicit parameter initialization preserves the continuation seed" begin
    @variables x
    @parameters a b
    @named sys = System(
        [0 ~ b - a * x], [x], [a, b]; bindings = [b => missing],
        guesses = [b => 1.0], initialization_eqs = [b ~ 3.0]
    )
    sys = complete(sys)
    prob = BifurcationProblem(sys, [x => 0.5], [a => 2.0], a)
    u0 = BifurcationKit.getu0(prob)
    p = BifurcationKit.getparams(prob)
    @test u0 == [0.5]
    @test p[findfirst(isequal(b), parameters(sys))] ≈ 3.0
    @test BifurcationKit.residual(prob, u0, p) ≈ [2.0]
end

@testset "Initialize conservation parameter from a supplied observable" begin
    @variables X1(t) X2(t)
    @parameters k1 k2 Γ
    @named sys = System(
        [D(X1) ~ -k1 * X1 + k2 * (Γ - X1)], t, [X1], [k1, k2, Γ];
        observed = [X2 ~ Γ - X1], bindings = [Γ => missing], guesses = [Γ => 1.0]
    )
    sys = complete(sys)

    prob = BifurcationProblem(
        sys, [X1 => 1.0, X2 => 2.0], [k1 => 2.0, k2 => 1.0], k1; plot_var = X2
    )
    u0 = BifurcationKit.getu0(prob)
    @test BifurcationKit.residual(prob, u0, BifurcationKit.getparams(prob)) ≈ [0.0]
    @test BifurcationKit.record_from_solution(prob)(u0, 2.0) ≈ 2.0
end

@testset "Completed array equilibrium" begin
    @variables u(t)[1:2]
    @parameters a
    @named sys = System([D(u) ~ -a * u], t, [u], [a])
    sys = complete(sys)
    prob = BifurcationProblem(sys, [u => [1.0, 2.0]], [a => 2.0], a)
    u0 = BifurcationKit.getu0(prob)
    p = BifurcationKit.getparams(prob)
    @test BifurcationKit.residual(prob, u0, p) ≈ [-2.0, -4.0]
    @test BifurcationKit.jacobian(prob, u0, p) ≈ [-2.0 0.0; 0.0 -2.0]

    @named affine = System([D(u) ~ [1.0, 2.0] .- u .+ a], t, [u], [a])
    affine = complete(affine)
    prob = BifurcationProblem(affine, [u => [0.0, 0.0]], [a => 0.0], a)
    u0 = BifurcationKit.getu0(prob)
    p = BifurcationKit.getparams(prob)
    @test BifurcationKit.residual(prob, u0, p) ≈ [1.0, 2.0]
    @test BifurcationKit.jacobian(prob, u0, p) ≈ [-1.0 0.0; 0.0 -1.0]
end

@testset "Completed higher-order equilibrium" begin
    @variables x(t)
    @parameters a
    @named sys = System([D(D(x)) ~ a - x], t, [x], [a])
    sys = complete(sys)
    for inplace in (true, false)
        prob = BifurcationProblem(sys, [x => 0.5], [a => 2.0], a; inplace)
        u0 = BifurcationKit.getu0(prob)
        @test length(u0) == 1
        @test BifurcationKit.residual(prob, u0, BifurcationKit.getparams(prob)) ≈ [1.5]
    end
end

@testset "Initialize parameter from an observed array system" begin
    @variables x(t)[1:2] y(t)
    @parameters a p
    @named sys = System(
        [D(x) ~ p .- a .* x], t, [x], [a, p]; observed = [y ~ p],
        bindings = [p => missing], guesses = [p => 1.0]
    )
    sys = complete(sys)
    prob = BifurcationProblem(sys, [x => [1.0, 2.0], y => 3.0], [a => 1.0], a)
    u0 = BifurcationKit.getu0(prob)
    params = BifurcationKit.getparams(prob)
    @test BifurcationKit.residual(prob, u0, params) ≈ [2.0, 1.0]
    @test BifurcationKit.jacobian(prob, u0, params) ≈ [-1.0 0.0; 0.0 -1.0]
end
