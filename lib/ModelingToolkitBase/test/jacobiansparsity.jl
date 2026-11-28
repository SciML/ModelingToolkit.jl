using ModelingToolkitBase, SparseArrays, OrdinaryDiffEq, DiffEqBase, BenchmarkTools
import SymbolicUtils as SU
using Test
using LinearAlgebra: I
import Symbolics

N = 3
xyd_brusselator = range(0, stop = 1, length = N)
brusselator_f(x, y, t) = (((x - 0.3)^2 + (y - 0.6)^2) <= 0.1^2) * (t >= 1.1) * 5.0
lim(a, N) = ModelingToolkitBase.ifelse(a == N + 1, 1, ModelingToolkitBase.ifelse(a == 0, N, a))
function brusselator_2d_loop(du, u, p, t)
    A, B, alpha, dx = p
    alpha = alpha / dx^2
    return @inbounds for I in CartesianIndices((N, N))
        i, j = Tuple(I)
        x, y = xyd_brusselator[I[1]], xyd_brusselator[I[2]]
        ip1, im1, jp1, jm1 = lim(i + 1, N), lim(i - 1, N), lim(j + 1, N),
            lim(j - 1, N)
        du[
            i,
            j,
            1,
        ] = alpha * (
            u[im1, j, 1] + u[ip1, j, 1] + u[i, jp1, 1] + u[i, jm1, 1] -
                4u[i, j, 1]
        ) +
            B + u[i, j, 1]^2 * u[i, j, 2] - (A + 1) * u[i, j, 1] +
            brusselator_f(x, y, t)
        du[
            i,
            j,
            2,
        ] = alpha * (
            u[im1, j, 2] + u[ip1, j, 2] + u[i, jp1, 2] + u[i, jm1, 2] -
                4u[i, j, 2]
        ) +
            A * u[i, j, 1] - u[i, j, 1]^2 * u[i, j, 2]
    end
end

# Test with tuple parameters
p = (3.4, 1.0, 10.0, step(xyd_brusselator))

function init_brusselator_2d(xyd)
    N = length(xyd)
    u = zeros(N, N, 2)
    for I in CartesianIndices((N, N))
        x = xyd[I[1]]
        y = xyd[I[2]]
        u[I, 1] = 22 * (y * (1 - y))^(3 / 2)
        u[I, 2] = 27 * (x * (1 - x))^(3 / 2)
    end
    return u
end

u0 = init_brusselator_2d(xyd_brusselator)
prob_ode_brusselator_2d = ODEProblem(
    brusselator_2d_loop,
    u0, (0.0, 11.5), p
)
sys = complete(modelingtoolkitize(prob_ode_brusselator_2d))

# test sparse jacobian pattern only.
prob = ODEProblem(sys, unknowns(sys) .=> vec(u0), (0, 11.5), sparse = true, jac = false)
JP = prob.f.jac_prototype
@test findnz(
    Symbolics.jacobian_sparsity(
        map(x -> x.rhs, equations(sys)),
        unknowns(sys)
    )
)[1:2] ==
    findnz(JP)[1:2]

# test sparse jacobian
prob = ODEProblem(sys, unknowns(sys) .=> vec(u0), (0, 11.5), sparse = true, jac = true)
#@test_nowarn solve(prob, Rosenbrock23())
@test findnz(calculate_jacobian(sys, sparse = true))[1:2] ==
    findnz(prob.f.jac_prototype)[1:2]
out = similar(prob.f.jac_prototype)
@test (@ballocated $(prob.f.jac.f_iip)($out, $(prob.u0), $(prob.p), 0.0)) == 0 # should not allocate

# test when not sparse
prob = ODEProblem(sys, unknowns(sys) .=> vec(u0), (0, 11.5), sparse = false, jac = true)
@test prob.f.jac_prototype == nothing

prob = ODEProblem(sys, unknowns(sys) .=> vec(u0), (0, 11.5), sparse = false, jac = false)
@test prob.f.jac_prototype == nothing

# test when u0 is nothing
f = DiffEqBase.ODEFunction(sys, u0 = nothing, sparse = true, jac = true)
@test findnz(f.jac_prototype)[1:2] == findnz(JP)[1:2]
@test eltype(f.jac_prototype) == Float64

f = DiffEqBase.ODEFunction(sys, u0 = nothing, sparse = true, jac = false)
@test findnz(f.jac_prototype)[1:2] == findnz(JP)[1:2]
@test eltype(f.jac_prototype) == Float64

# test sparsity index pattern checking
f = DiffEqBase.ODEFunction(sys, u0 = nothing, sparse = true, jac = true, checkbounds = true)
out = sparse([1.0 0.0; 0.0 1.0]) # choose a wrong size on purpose
@test size(out) != size(f.jac_prototype) # check that the size is indeed wrong
@test_throws AssertionError f.jac.f_iip(out, u0, p, 0.0) # check that we get an error

# test when u0 is not Float64
u0 = similar(init_brusselator_2d(xyd_brusselator), Float32)
prob_ode_brusselator_2d = ODEProblem(
    brusselator_2d_loop,
    u0, (0.0, 11.5), p
)
sys = complete(modelingtoolkitize(prob_ode_brusselator_2d))

prob = ODEProblem(sys, unknowns(sys) .=> vec(u0), (0, 11.5), sparse = true, jac = false)
@test eltype(prob.f.jac_prototype) == Float32

prob = ODEProblem(sys, unknowns(sys) .=> vec(u0), (0, 11.5), sparse = true, jac = true)
@test eltype(prob.f.jac_prototype) == Float32

if @isdefined(ModelingToolkit)
    @testset "W matrix sparsity" begin
        t = ModelingToolkitBase.t_nounits
        D = ModelingToolkitBase.D_nounits
        @parameters g
        @variables x(t) y(t) λ(t)
        eqs = [
            D(D(x)) ~ λ * x
            D(D(y)) ~ λ * y - g
            x^2 + y^2 ~ 1
        ]
        @mtkcompile pend = System(eqs, t) reassemble_alg = StructuralTransformations.DefaultReassembleAlgorithm(; inline_linear_sccs = false)

        u0 = [x => 1, y => 0]
        prob = ODEProblem(
            pend, [u0; [g => 1]], (0, 11.5), guesses = [λ => 1], sparse = true, jac = true
        )
        jac, jac! = generate_jacobian(pend; expression = Val{false}, sparse = true, checkbounds = true)
        jac_prototype = ModelingToolkitBase.jacobian_sparsity(pend)
        W_prototype = ModelingToolkitBase.W_sparsity(pend)
        @test nnz(W_prototype) == nnz(jac_prototype) + 2

        # jac_prototype should be the same as W_prototype
        @test findnz(prob.f.jac_prototype)[1:2] == findnz(W_prototype)[1:2]

        u = zeros(5)
        p = prob.p
        t = 0.0
        @test_throws AssertionError jac!(similar(jac_prototype, Float64), u, p, t)

        W, W! = generate_W(pend; expression = Val{false}, sparse = true, checkbounds = true)
        γ = 0.1
        M = sparse(calculate_massmatrix(pend))
        @test_throws AssertionError W!(similar(jac_prototype, Float64), u, p, γ, t)
        @test W!(similar(W_prototype, Float64), u, p, γ, t) ==
            0.1 * M + jac!(similar(W_prototype, Float64), u, p, t)
    end

    @testset "Issue#3556: Numerical accuracy" begin
        t = ModelingToolkitBase.t_nounits
        D = ModelingToolkitBase.D_nounits
        @parameters g
        @variables x(t) y(t) [state_priority = 10] λ(t)
        eqs = [
            D(D(x)) ~ λ * x
            D(D(y)) ~ λ * y - g
            x^2 + y^2 ~ 1
        ]
        @mtkcompile pend = System(eqs, t) reassemble_alg = StructuralTransformations.DefaultReassembleAlgorithm(; inline_linear_sccs = false)
        prob = ODEProblem(
            pend, [x => 0.0, D(x) => 1.0, g => 1.0], (0.0, 1.0);
            guesses = [y => 1.0, λ => 1.0], jac = true, sparse = true
        )
        J = deepcopy(prob.f.jac_prototype)
        prob.f.jac(J, prob.u0, prob.p, 1.0)
        # this currently works but may not continue to do so
        # see https://github.com/SciML/ModelingToolkit.jl/pull/3556#issuecomment-2792664039
        @test J == prob.f.jac(prob.u0, prob.p, 1.0)
        @test J ≈ prob.f.jac(prob.u0, prob.p, 1.0)
    end

    @testset "Sparse Jacobian of array unknowns fits the prototype" begin
        t = ModelingToolkitBase.t_nounits
        D = ModelingToolkitBase.D_nounits
        N = 25
        @variables x(t)[1:N]
        eqs = [D(x[i]) ~ prod(x[j] for j in 1:N if (i + j) % 3 == 0) for i in 1:N]
        @mtkcompile sys = System(eqs, t)
        prob = ODEProblem(sys, collect(x .=> 1.0), (0.0, 1.0); jac = true, sparse = true)
        # the in-place Jacobian writes one value per stored entry of its own pattern
        # into `jac_prototype`, out of bounds if that pattern is larger
        @test findnz(calculate_jacobian(sys; sparse = true))[1:2] ==
            findnz(prob.f.jac_prototype)[1:2]
        J = similar(prob.f.jac_prototype)
        prob.f.jac(J, prob.u0, prob.p, 0.0)
        @test J == prob.f.jac(prob.u0, prob.p, 0.0)
    end

    # https://github.com/SciML/ModelingToolkit.jl/issues/3871
    @testset "Issue#3871: Sparsity with observed derivatives" begin
        t = ModelingToolkitBase.t_nounits
        D = ModelingToolkitBase.D_nounits
        @variables x(t) y(t)
        @mtkcompile sys = System([D(x) ~ x * D(y), D(y) ~ x - y], t) reassemble_alg = StructuralTransformations.DefaultReassembleAlgorithm(; inline_linear_sccs = false)
        @test ModelingToolkitBase.jacobian_sparsity(sys) == [1 1; 1 1] # all nonzero
        J1 = calculate_jacobian(sys)
        J2 = isequal(unknowns(sys)[1], x) ? [2x - y -x; 1 -1] : [-1 1; -x 2x - y] # analytical result
        @test isequal(J1, J2)
        prob = ODEProblem(sys, [x => 1.0, y => 0.0], (0.0, 1.0); jac = true, sparse = true)
        sol = solve(prob, FBDF())
        @test SciMLBase.successful_retcode(sol)
        ts = ModelingToolkitBase.get_tearing_state(sys)
        for ieq in 1:2
            vars1 = ts.fullvars[ModelingToolkitBase.BipartiteGraphs.𝑠neighbors(ts.structure.graph, ieq)]
            vars2 = SU.search_variables(equations(sys)[ieq])
            @test issetequal(vars1, vars2)
        end
    end
end

# The opaque scalar call keeps its derivative unexpanded on every supported Symbolics version,
# so the guard assertions here are unconditional.
@testset "Sparse nonlinear prototype with jac = false" begin
    t = ModelingToolkitBase.t_nounits
    n = 4
    @variables x(t) y2(t) v[1:n]

    opaque_scalar(x) = x * x
    Symbolics.@register_symbolic opaque_scalar(x::Real)

    # the residual is `rhs - lhs`, so a dependence through the lhs is in the pattern
    @named lhssys = System([x ~ 1], [x], [])
    lhssys = complete(lhssys)
    lhsprob = NonlinearProblem(lhssys, [x => 2.0]; jac = false, sparse = true)
    @test nnz(lhsprob.f.jac_prototype) == 1

    # array-derived residuals keep their exact (diagonal) pattern
    arr = 2v
    @named diagsys = System([0 ~ arr[i] - 1 for i in 1:n], [v], [])
    diagsys = complete(diagsys)
    diagprob = NonlinearProblem(diagsys, [v => ones(n)]; jac = false, sparse = true)
    @test nnz(diagprob.f.jac_prototype) == n

    @named nlsys = System([0 ~ opaque_scalar(x) - 1], [x], [])
    nlsys = complete(nlsys)

    # `SymbolicADDisallowed` is never swallowed
    nlsys_noad = SU.setmetadata(
        nlsys, ModelingToolkitBase.SymbolicADDisallowed, "test reason"
    )
    @test_throws ArgumentError NonlinearProblem(
        nlsys_noad, [x => 2.0]; jac = false, sparse = true
    )

    # the guard must reject the opaque call in both modes, with its own diagnostic
    for sparse in (false, true)
        err = try
            calculate_jacobian(nlsys; sparse)
        catch err
            err
        end
        @test err isa ArgumentError
        @test err isa ArgumentError && startswith(err.msg, ModelingToolkitBase.OPAQUE_JACOBIAN_ERROR_PREFIX)
        @test err isa ArgumentError && occursin("opaque_scalar", err.msg)
    end
    @test_throws ArgumentError NonlinearProblem(nlsys, [x => 2.0]; jac = true)
    @test_throws ArgumentError NonlinearProblem(nlsys, [x => 2.0]; jac = true, sparse = true)

    # only a pattern is needed, not a Jacobian
    nlprob = NonlinearProblem(nlsys, [x => 2.0]; jac = false, sparse = true)
    @test nlprob.f.jac_prototype isa SparseMatrixCSC
    @test collect(zip(findnz(nlprob.f.jac_prototype)[1:2]...)) == [(1, 1)]

    # the opaque operator on the rhs with a variable only on the lhs
    @named lhsopsys = System([y2 ~ opaque_scalar(x), x ~ 1], [x, y2], [])
    lhsopsys = complete(lhsopsys)
    lhsopprob = NonlinearProblem(
        lhsopsys, [x => 2.0, y2 => 1.0]; jac = false, sparse = true
    )
    lhsopidx = findfirst(
        v -> isequal(v, SU.unwrap(y2)), ModelingToolkitBase.flat_unknowns(lhsopsys)
    )
    @test (1, lhsopidx) in zip(findnz(lhsopprob.f.jac_prototype)[1:2]...)
    # hand-derived: row 1 (`y2 - opaque_scalar(x)`) depends on x and y2, row 2 (`x - 1`) on x only
    xidx = 3 - lhsopidx
    @test sort(collect(zip(findnz(lhsopprob.f.jac_prototype)[1:2]...))) ==
        sort([(1, xidx), (1, lhsopidx), (2, xidx)])
end

# Needs the opaque array operator handling of Symbolics.jl PR #2118; without it Symbolics
# returns zeros for these Jacobian entries, which is detected by the probe below.
@testset "Opaque array operators without derivative rules are an error" begin
    t = ModelingToolkitBase.t_nounits
    D = ModelingToolkitBase.D_nounits
    n = 4
    K = spdiagm(-1 => -ones(n - 1), 0 => 2ones(n), 1 => -ones(n - 1))
    @variables u(t)[1:n] x(t) y(t)
    @parameters A[1:n, 1:n] b[1:n]

    opaque_apply(A, x) = A * x
    Symbolics.@register_array_symbolic opaque_apply(A::AbstractMatrix, x::AbstractVector) begin
        size = (length(x),)
        eltype = promote_type(Float64, eltype(x))
        ndims = 1
    end

    symbolics_handles_opaque = !all(
        e -> isequal(e, 0),
        Symbolics.jacobian(Symbolics.scalarize(opaque_apply(A, u)), Symbolics.scalarize(u))
    )
    if symbolics_handles_opaque

        @named opsys = System([D(u) ~ opaque_apply(A, u)], t, [u], [A])
        opsys = complete(opsys)
        opop = Dict{Any, Any}(A => K, u => ones(n))
        @test_throws ArgumentError calculate_jacobian(opsys)
        @test_throws ArgumentError calculate_jacobian(opsys; sparse = true)
        err = try
            calculate_jacobian(opsys)
        catch err
            err
        end
        @test occursin("opaque_apply", err.msg) && occursin("jac", err.msg)
        @test_throws ArgumentError ODEProblem(
            opsys, opop, (0.0, 1.0); jac = true, build_initializeprob = false
        )
        # without a symbolic Jacobian the conservative dense pattern is still available
        @test all(ModelingToolkitBase.jacobian_sparsity(opsys) .== true)
        @test_nowarn ODEProblem(opsys, opop, (0.0, 1.0); sparse = true)
        # the fallback prototype keeps every analytical nonzero position of `A`
        opprob = ODEProblem(opsys, opop, (0.0, 1.0); sparse = true, jac = false)
        @test all(i -> opprob.f.jac_prototype[i...] != 0, zip(findnz(K)[1:2]...))

        # a registered call with a derivative rule is differentiated
        ruled(x) = [x, 2x]
        Symbolics.@register_array_symbolic ruled(x::Real) begin
            size = (2,)
            eltype = Float64
            ndims = 1
        end
        Symbolics.@register_derivative ruled(x) 1 Symbolics.SConst([1.0, 2.0])
        @named rulesys = System([D(y) ~ ruled(y)[2]], t, [y], [])
        rulesys = complete(rulesys)
        @test_nowarn calculate_jacobian(rulesys)

        # a call that does not depend on the unknowns is a constant of the Jacobian
        @named constsys = System([D(u) ~ -u + opaque_apply(A, b)], t, [u], [A, b])
        constsys = complete(constsys)
        @test SU.unwrap_const.(calculate_jacobian(constsys)) == -Matrix(I, n, n)
        @test_nowarn ODEProblem(
            constsys, Dict{Any, Any}(A => K, b => ones(n), u => ones(n)), (0.0, 1.0);
            jac = true, sparse = true
        )

        # an element of an array parameter is an ordinary scalar coefficient
        @parameters Q[1:2, 1:2]
        @named elsys = System([D(x) ~ Q[1, 1] * x], t, [x], [Q])
        elsys = complete(elsys)
        @test isequal(only(calculate_jacobian(elsys)), Q[1, 1])

        # a registered function with a derivative rule for the unknown, and a
        # sparse matrix parameter as a non-differentiated argument
        @parameters Ap::SparseMatrixCSC{Float64, Int} [tunable = false]
        offset(A, x) = x + sum(A)
        Symbolics.@register_symbolic offset(A::SparseMatrixCSC, x::Real)
        Symbolics.@register_derivative offset(A, x) 2 Symbolics.SConst(1.0)
        @named offsys = System([D(x) ~ offset(Ap, x)], t, [x], [Ap])
        offsys = complete(offsys)
        @test SU.unwrap_const(only(calculate_jacobian(offsys))) == 1
        @test_nowarn ODEProblem(
            offsys, Dict{Any, Any}(Ap => K, x => 1.0), (0.0, 1.0);
            jac = true, build_initializeprob = false
        )
    else
        @info "Skipping the opaque array operator assertions: the installed Symbolics discards the derivative of an opaque array call before the guard runs; they wait for a Symbolics release containing Symbolics.jl#2118" symbolics_version = pkgversion(Symbolics)
    end
end

@testset "Jacobian guard with respect to the independent variable" begin
    t = ModelingToolkitBase.t_nounits
    D = ModelingToolkitBase.D_nounits
    @variables x(t) y(t)

    opaque_square(a) = a * a
    Symbolics.@register_symbolic opaque_square(a::Real)
    ruled_square(a) = a * a
    Symbolics.@register_symbolic ruled_square(a::Real)
    Symbolics.@register_derivative ruled_square(a) 1 2a

    # differentiating an opaque call with respect to `t` itself must not leave `Differential(t)`
    @named tsys = System([0 ~ opaque_square(t) + x], t, [x], [])
    tsys = complete(tsys)
    for sparse in (false, true)
        err = try
            calculate_jacobian(tsys; dvs = [t], sparse)
        catch err
            err
        end
        @test err isa ArgumentError
        @test err isa ArgumentError && startswith(err.msg, ModelingToolkitBase.OPAQUE_JACOBIAN_ERROR_PREFIX)
    end

    # a registered derivative rule is used with respect to `t`
    @named rsys = System([0 ~ ruled_square(t) + x], t, [x], [])
    rsys = complete(rsys)
    # (the unknown `x(t)` also depends on `t`, which contributes its state derivative)
    @test isequal(only(calculate_jacobian(rsys; dvs = [t])), D(x) + 2t)

    # ordinary DAE Jacobians, whose residuals contain state derivatives, are unchanged
    @named daesys = System([0 ~ -2x - 3y + D(x), 0 ~ x - y], t, [x, y], [])
    daesys = complete(daesys)
    @test SU.unwrap_const.(calculate_jacobian(daesys)) == [-2 -3; 1 -1]
    @test SU.unwrap_const.(Matrix(calculate_jacobian(daesys; sparse = true))) == [-2 -3; 1 -1]
end
