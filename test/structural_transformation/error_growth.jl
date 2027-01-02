using Test
using ModelingToolkit, OrdinaryDiffEqBDF, LinearAlgebra
using ModelingToolkit: t_nounits as t, D_nounits as D

# A capacitor that discharges into a ladder of `n` sections, `rs` in series and `rp` to ground.
function ladder(n, rs, rp)
    @variables c(t) v(t)[1:n]
    left(i) = i == 1 ? c : v[i - 1]
    current(i) = i > n ? 0.0 : (left(i) - v[i]) / rs
    eqs = [D(c) ~ -current(1); [0 ~ current(i) - current(i + 1) - v[i] / rp for i in 1:n]]
    return System(eqs, t; name = :ladder), c, v
end

# Charge that diffuses while its potential follows from a Poisson equation on an `n` x `n` grid.
function charge(n)
    h = 1 / (n + 1)
    @variables u(t)[1:n, 1:n] φ(t)[1:n, 1:n]
    at(x, i, j) = 1 <= i <= n && 1 <= j <= n ? x[i, j] : 0.0
    laplace(x, i, j) = (at(x, i - 1, j) + at(x, i + 1, j) + at(x, i, j - 1) + at(x, i, j + 1) - 4x[i, j]) / h^2
    eqs = [
        [D(u[i, j]) ~ 0.1 * laplace(u, i, j) - φ[i, j] for i in 1:n for j in 1:n];
        [0 ~ laplace(φ, i, j) + u[i, j] for i in 1:n for j in 1:n]
    ]
    return System(eqs, t; name = :charge), u, φ, h
end

# The limit needs the size of the coefficients: `a` has a default value, `b` doesn't.
@parameters a = 150.0 b
@testset "Eliminated variables of a chain are exact, rs = $rs" for (rs, rp, ratio) in ((1.5, 1.5, 1), (a, 1.5, 100), (b, 1.5, 100))
    n = 60
    sys, c, v = ladder(n, rs, rp)
    ss = mtkcompile(sys)
    @test length(unknowns(mtkcompile(sys; max_error_growth = Inf))) < length(unknowns(ss)) < n
    op = [c => 1.0]
    rs === b && push!(op, b => 150.0)
    prob = ODEProblem(ss, op, (0.0, 1.0); guesses = [v[i] => 0.0 for i in 1:n])
    sol = solve(prob, FBDF(); reltol = 1.0e-8, abstol = 1.0e-8)
    @test SciMLBase.successful_retcode(sol)
    A = SymTridiagonal([(i < n ? 2.0 : 1.0) + ratio for i in 1:n], fill(-1.0, n - 1))
    for k in (1, length(sol.t))
        @test [sol[v[i]][k] for i in 1:n] ≈ A \ [sol[c][k]; zeros(n - 1)] rtol = 1.0e-12
    end
end

@testset "A Poisson equation in a time-dependent system is exact" begin
    n = 12
    sys, u, φ, h = charge(n)
    ss = mtkcompile(sys)
    prob = ODEProblem(
        ss, [u[i, j] => sin(pi * i * h) * j * h for i in 1:n for j in 1:n], (0.0, 1.0);
        guesses = [φ[i, j] => 0.0 for i in 1:n for j in 1:n]
    )
    sol = solve(prob, FBDF(); reltol = 1.0e-8, abstol = 1.0e-8)
    @test SciMLBase.successful_retcode(sol)
    T = Matrix(SymTridiagonal(fill(-2.0, n), fill(1.0, n - 1)))
    A = (kron(I(n), T) + kron(T, I(n))) / h^2
    for k in (1, length(sol.t))
        U, Φ = [sol[u[i, j]][k] for i in 1:n for j in 1:n], [sol[φ[i, j]][k] for i in 1:n for j in 1:n]
        @test Φ ≈ -(A \ U) rtol = 1.0e-10
    end
end

@testset "Chains that don't amplify errors are eliminated as before" begin
    n = 60
    @variables x(t) y(t)[1:n]
    eqs = [D(x) ~ y[n] - x; y[1] ~ x - 0.1y[n]; [y[i] ~ 0.5y[i - 1] + sin(x) for i in 2:n]]
    @named sys = System(eqs, t)
    @test length(unknowns(mtkcompile(sys))) == length(unknowns(mtkcompile(sys; max_error_growth = Inf)))
end

positive_sqrt(x) = x > 0 ? sqrt(x) : error("$x is not positive")
@register_symbolic positive_sqrt(x)

@testset "Default values that a coefficient can't be evaluated with" begin
    @parameters q = -1.0 m = missing [guess = 0.5]
    @testset "$a" for a in (sqrt(q), positive_sqrt(q), ifelse(m > 0, 0.5, 0.25))
        @variables x(t) y(t)[1:4]
        eqs = [D(x) ~ y[4] - x; y[1] ~ x - 0.1y[4]; [y[i] ~ a * y[i - 1] + x for i in 2:4]]
        @named sys = System(eqs, t)
        @test length(unknowns(mtkcompile(sys))) < 5
        @test length(unknowns(mtkcompile(sys; max_error_growth = Inf))) == 2
    end
end
