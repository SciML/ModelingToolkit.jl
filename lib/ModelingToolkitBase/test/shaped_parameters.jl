using ModelingToolkitBase, Test
using ModelingToolkitBase: unwrap, complete, shaped_parameter, MTKParameters
using Symbolics
using SymbolicUtils
using SciMLBase
import SciMLStructures
using SparseArrays, LinearAlgebra
import OffsetArrays
import ForwardDiff
using StaticArrays
using SymbolicIndexingInterface: getp, setp, setp_oop, parameter_index, remake_buffer, ProblemState
using OrdinaryDiffEqBDF: DFBDF
using DiffEqBase: BrownFullBasicInit

struct BlockOp
    A::SparseMatrixCSC{Float64, Int}
end
Base.size(op::BlockOp) = size(op.A)
apply_op(op::BlockOp, x::AbstractVector) = op.A * x
@register_array_symbolic apply_op(op::BlockOp, x::AbstractVector) begin
    size = (size(op, 1),)
    eltype = Float64
    ndims = 1
end

@independent_variables t
D = Differential(t)

@testset "declaration" begin
    K = shaped_parameter(:K, SparseMatrixCSC{Float64, Int}, 4, 6)
    @test size(K) == (4, 6)
    @test SymbolicUtils.symtype(unwrap(K)) == SparseMatrixCSC{Float64, Int}
    @test ModelingToolkitBase.isparameter(K)
    @test !ModelingToolkitBase.istunable(K)
    @test_throws "scalar type" shaped_parameter(:a, Float64, 4, 6)
    @test size(shaped_parameter(:A, Matrix{Float64}, 4, 6)) == (4, 6)
    for T in (Matrix{Float64}, SparseMatrixCSC{Float64, Int}, BlockOp)
        @test_throws "not tunable" shaped_parameter(:K2, T, 4, 6; tunable = true)
    end
    @variables u(t)[1:6] w(t)[1:4]
    @test size(K * u) == (4,)
    @test (w ~ K * u) isa Equation
    @test_throws ArgumentError shaped_parameter(:K, SparseMatrixCSC, 4, 6)
    @test_throws ArgumentError shaped_parameter(:K, BlockOp)
    @test_throws ArgumentError shaped_parameter(:K, BlockOp, 0, 3)
    @test_throws ArgumentError shaped_parameter(:K, BlockOp, 3, -1)
    @test_throws ArgumentError shaped_parameter(:K, BlockOp, 3, 1:0)
    @test size(shaped_parameter(:K, BlockOp, 1:4, 3)) == (4, 3)
    @test_throws "offset" shaped_parameter(:K, BlockOp, 2:5, 3)
    @test_throws "offset" shaped_parameter(:A, Matrix{Float64}, 2:5, 3)
    @test_throws "needs 2 dimensions" shaped_parameter(:A, Matrix{Float64}, 4)
    @test_throws "needs 2 dimensions" shaped_parameter(:A, SparseMatrixCSC{Float64, Int}, 4, 3, 2)
end

@testset "rectangular registered operator" begin
    Kop = shaped_parameter(:Kop, BlockOp, 4, 6)
    @variables u(t)[1:6] w(t)[1:4]
    @test size(apply_op(Kop, u)) == (4,)
    @test (w ~ apply_op(Kop, u)) isa Equation
end

@testset "two fields with unequal block sizes build a DAEProblem" begin
    nu, nw = 7, 3
    Kuu = sparse(2.0I, nu, nu) + 0.1 * sprand(nu, nu, 0.3)
    Kuw = sprand(nu, nw, 0.6)
    Kwu = sprand(nw, nu, 0.6)
    Kww = sparse(3.0I, nw, nw)
    Muu = sparse(1.0I, nu, nu)
    Mww = sparse(1.0I, nw, nw)
    blocks = (Muu = Muu, Mww = Mww, Kuu = Kuu, Kuw = Kuw, Kwu = Kwu, Kww = Kww)
    ps = Dict(
        k => shaped_parameter(k, BlockOp, size(A)...) for (k, A) in pairs(blocks)
    )
    @variables u(t)[1:nu] w(t)[1:nw]
    eqs = [
        zeros(nu) ~ apply_op(ps[:Muu], D(u)) + apply_op(ps[:Kuu], u) + apply_op(ps[:Kuw], w),
        zeros(nw) ~ apply_op(ps[:Mww], D(w)) + apply_op(ps[:Kwu], u) + apply_op(ps[:Kww], w),
    ]
    @named sys = System(eqs, t, [u, w], collect(values(ps)))
    csys = complete(sys)

    u0, w0 = rand(nu), rand(nw)
    du0 = -(Kuu * u0 + Kuw * w0)
    dw0 = -(Kwu * u0 + Kww * w0)
    op = Dict{Any, Any}(u => u0, w => w0, D(u) => du0, D(w) => dw0)
    for (k, A) in pairs(blocks)
        op[ps[k]] = BlockOp(A)
    end
    prob = DAEProblem(
        csys, op, (0.0, 1.0); initializealg = BrownFullBasicInit(),
        build_initializeprob = false
    )

    Kfull = [Kuu Kuw; Kwu Kww]
    hand!(r, dx, x) = (r .= dx; mul!(r, Kfull, x, 1, 1); r)
    res = zeros(nu + nw)
    prob.f(res, [du0; dw0], [u0; w0], prob.p, 0.0)
    @test norm(res) < 1.0e-12
    dx, x = rand(nu + nw), rand(nu + nw)
    prob.f(res, dx, x, prob.p, 0.0)
    @test res ≈ hand!(zeros(nu + nw), dx, x)

    sol = solve(prob, DFBDF(); reltol = 1.0e-10, abstol = 1.0e-10)
    @test SciMLBase.successful_retcode(sol)
    @test length(sol[w][end]) == nw
    @test sol.u[end] ≈ exp(-Matrix(Kfull)) * [u0; w0] rtol = 1.0e-5
end

@testset "declared shape is validated against supplied values" begin
    struct NoSizeOp
        c::Float64
    end
    @variables u(t)[1:6]
    Kop = shaped_parameter(:Kop, BlockOp, 4, 6)
    Nop = shaped_parameter(:Nop, NoSizeOp, 4, 6)
    @named sys = System([zeros(6) ~ D(u) + u], t, [u], [Kop, Nop])
    csys = complete(sys)
    good = BlockOp(sprand(4, 6, 0.5))
    badrows = BlockOp(sprand(5, 6, 0.5))
    badcols = BlockOp(sprand(4, 5, 0.5))
    u0 = Dict(u => zeros(6), D(u) => zeros(6))
    for bad in (badrows, badcols)
        @test_throws DimensionMismatch DAEProblem(
            csys, merge(u0, Dict(Kop => bad, Nop => NoSizeOp(1.0))), (0.0, 1.0);
            build_initializeprob = false
        )
    end
    prob = DAEProblem(
        csys, merge(u0, Dict(Kop => good, Nop => NoSizeOp(1.0))), (0.0, 1.0);
        build_initializeprob = false
    )
    @test getp(prob, Nop)(prob) == NoSizeOp(1.0)
    @test_throws DimensionMismatch remake(prob; p = [Kop => badrows])
    @test_throws DimensionMismatch remake(prob; p = [Kop => badcols])
    replacement = BlockOp(sparse(1:4, 1:4, fill(2.0, 4), 4, 6))
    prob2 = remake(prob; p = [Kop => replacement])
    @test getp(prob2, Kop)(prob2).A == replacement.A
    @test getp(prob, Kop)(prob).A == good.A
    @test good.A != replacement.A

    ps = prob.p
    for bad in (badrows, badcols)
        @test_throws DimensionMismatch setp(csys, Kop)(ps, bad)
        @test_throws DimensionMismatch (ps[parameter_index(csys, Kop)] = bad)
        @test_throws DimensionMismatch remake_buffer(csys, ps, [parameter_index(csys, Kop)], [bad])
        # a non-concrete `vals` eltype takes the non-generated `remake_buffer` route
        @test_throws DimensionMismatch remake_buffer(csys, ps, [parameter_index(csys, Kop)], Any[bad])
    end
    setp(csys, Kop)(ps, good)
    @test getp(csys, Kop)(ps) === good
    setp(csys, Nop)(ps, NoSizeOp(2.0))
    @test getp(csys, Nop)(ps) == NoSizeOp(2.0)
end

@testset "bindings of shaped opaque parameters are rejected" begin
    @variables u(t)[1:6]
    Kop = shaped_parameter(:Kop, BlockOp, 4, 6)
    Nop = shaped_parameter(:Nop, NoSizeOp, 4, 6)
    Sop = shaped_parameter(:Sop, SparseMatrixCSC{Float64, Int}, 4, 6)
    Uop = shaped_parameter(:Uop, UniformScaling{Float64}, 4, 6)
    eqs = [zeros(6) ~ D(u) + u]
    cases = (
        (Kop, BlockOp(sprand(4, 6, 0.5))), (Nop, NoSizeOp(1.0)),
        (Sop, spzeros(4, 6)), (Uop, 1.0I), (Sop, missing),
    )
    for (p, val) in cases
        @test_throws r"bindings of shaped opaque parameters are not supported" System(
            eqs, t, [u], [p]; bindings = [p => val], name = :bad
        )
    end
end

@testset "shape-preserving bindings of parameters declared without shaped_parameter still work" begin
    A = sparse([1.0 2 3; 4 5 6])
    sym = SymbolicUtils.Sym{SymbolicUtils.SymReal}(
        :K; type = SparseMatrixCSC{Float64, Int},
        shape = SymbolicUtils.ShapeVecT([1:2, 1:3])
    )
    K = Symbolics.wrap(ModelingToolkitBase.toparam(sym))
    @variables u(t)[1:3] w(t)[1:2]
    sys = System([w ~ K * u], t, [u, w], [K]; bindings = [K => A], name = :legacy)
    @test sys isa System
    @test_throws "has size (3, 3), but K has size (2, 3)" System(
        [w ~ K * u], t, [u, w], [K]; bindings = [K => sparse(ones(3, 3))], name = :wrongsize
    )
end

@testset "shaped_parameter systems cannot be completed unsplit" begin
    @variables u(t)[1:6]
    Kop = shaped_parameter(:Kop, BlockOp, 4, 6)
    @named sys = System([zeros(6) ~ D(u) + u], t, [u], [Kop])
    @test_throws "split = false" complete(sys; split = false)
    @test_throws "split = false" complete(sys; split = false, flatten = false)
    @test complete(sys) isa System
    # an element of a shaped parameter carries no metadata of its own
    Kd = shaped_parameter(:Kd, Matrix{Float64}, 2, 2)
    @variables y(t)
    @named esys = System([D(y) ~ Kd[2, 2]], t, [y], [Kd[2, 2]])
    @test_throws "split = false" complete(esys; split = false)
    # the internal split = false snapshots of the parent and initialization system are not checked
    @variables x[1:6]
    @named init = System([zeros(6) ~ x], [x], [Kop]; is_initializesystem = true)
    @named isys = System([zeros(6) ~ D(u) + u], t, [u], [Kop]; initializesystem = init)
    @test complete(isys; split = true) isa System
    @test_throws "split = false" complete(isys; split = false)
    # a fully substituted dense binding needs no parameter slot, so there is nothing to check
    @named bound = System([D(y) ~ Kd[1, 2]], t, [y], [Kd]; bindings = [Kd => [1.0 2.0; 3.0 4.0]])
    for split in (true, false)
        prob = ODEProblem(complete(bound; split), [y => 0.0], (0.0, 1.0))
        @test prob.f([0.0], prob.p, 0.0) == [2.0]
    end
end

struct VecFn end
(::VecFn)(x) = [x, 2x]
Base.size(::VecFn) = (5,)

@testset "array-returning callable parameters are not size-checked against the callable" begin
    @parameters (f::VecFn)(..)[1:2]
    @variables u(t)[1:2]
    @named sys = System([D(u) ~ f(t)], t, [u], [f])
    csys = complete(sys)
    ps = MTKParameters(csys, Dict(f => VecFn()))
    @test getp(csys, f)(ps) isa VecFn
    @test_nowarn System([D(u) ~ f(t)], t, [u], [f]; bindings = [f => VecFn()], name = :bound)
end

@testset "declared shape is validated for sparse matrix parameters" begin
    T = SparseMatrixCSC{Float64, Int}
    @variables u(t)[1:6]
    K = shaped_parameter(:K, T, 4, 6)
    @named sys = System([zeros(6) ~ D(u) + u], t, [u], [K])
    csys = complete(sys)
    u0 = Dict(u => zeros(6), D(u) => zeros(6))
    for bad in (spzeros(5, 6), spzeros(4, 5))
        @test_throws DimensionMismatch MTKParameters(csys, Dict(K => bad))
        @test_throws DimensionMismatch DAEProblem(
            csys, merge(u0, Dict(K => bad)), (0.0, 1.0); build_initializeprob = false
        )
    end
    prob = DAEProblem(
        csys, merge(u0, Dict(K => spzeros(4, 6))), (0.0, 1.0); build_initializeprob = false
    )
    @test_throws DimensionMismatch remake(prob; p = [K => spzeros(5, 6)])
    replacement = sparse(1:4, 1:4, fill(3.0, 4), 4, 6)
    prob2 = remake(prob; p = [K => replacement])
    @test getp(prob2, K)(prob2) == replacement
    @test getp(prob, K)(prob) == spzeros(4, 6)
    @test_throws DimensionMismatch remake_buffer(
        csys, prob.p, [parameter_index(csys, K)], Any[spzeros(5, 6)]
    )
end

@testset "parameters without a declared shape are not size-checked" begin
    @parameters legacy::BlockOp any_p::Any
    @variables u(t)[1:2]
    @named sys = System([zeros(2) ~ D(u) + u], t, [u], [legacy, any_p])
    csys = complete(sys)
    ps = MTKParameters(csys, Dict(legacy => BlockOp(sprand(2, 3, 0.5)), any_p => ones(2)))
    @test getp(csys, legacy)(ps) isa BlockOp
    @test getp(csys, any_p)(ps) == ones(2)
end

const OffsetMat = OffsetArrays.OffsetMatrix{Float64, Matrix{Float64}}

# An operator whose size is that of a field that can be mutated after it is stored.
mutable struct MutableOp
    M::Matrix{Float64}
end
Base.size(op::MutableOp) = size(op.M)

@testset "shaped array parameters are validated by axes" begin
    A = shaped_parameter(:A, OffsetMat, 2, 2)
    @variables x(t)
    @named sys = System([D(x) ~ A[1, 1]], t, [x], [A])
    csys = complete(sys)
    raw = [1.0 2.0; 3.0 4.0]
    mat = OffsetArrays.OffsetArray(raw, 1:2, 1:2)
    offset = OffsetArrays.OffsetArray(raw, 0:1, 0:1)
    @test axes(offset) == (0:1, 0:1)
    du = zeros(1)

    ps = MTKParameters(csys, Dict(A => mat))
    prob = ODEProblem(csys, Dict(x => 0.0, A => mat), (0.0, 1.0))
    prob.f(du, [0.0], prob.p, 0.0)
    @test du[1] == 1.0

    idx = parameter_index(csys, A)
    @test_throws DimensionMismatch MTKParameters(csys, Dict(A => offset))
    @test_throws DimensionMismatch ODEProblem(csys, Dict(x => 0.0, A => offset), (0.0, 1.0))
    @test_throws DimensionMismatch setp(csys, A)(ps, offset)
    @test_throws DimensionMismatch (ps[idx] = offset)
    @test_throws DimensionMismatch remake(prob; p = [A => offset])
    @test_throws DimensionMismatch remake_buffer(csys, ps, [idx], [offset])
    @test_throws DimensionMismatch remake_buffer(csys, ps, [idx], Any[offset])
    @test_throws DimensionMismatch remake_buffer(csys, ps, [A], [offset])
    @test getp(csys, A)(ps) == mat
end

@testset "indexed updates are validated against the declared shape, not the stored value" begin
    Mop = shaped_parameter(:Mop, MutableOp, 2, 2)
    @variables u(t)[1:2]
    @named sys = System([zeros(2) ~ D(u) + u], t, [u], [Mop])
    csys = complete(sys)
    ps = MTKParameters(csys, Dict(Mop => MutableOp(ones(2, 2))))
    stored = getp(csys, Mop)(ps)
    stored.M = zeros(3, 2)
    idx = parameter_index(csys, Mop)
    bad = MutableOp(zeros(3, 2))
    good = MutableOp(fill(2.0, 2, 2))

    @test_throws DimensionMismatch setp(csys, Mop)(ps, bad)
    @test_throws DimensionMismatch (ps[idx] = bad)
    @test_throws DimensionMismatch remake_buffer(csys, ps, [idx], [bad])
    @test_throws DimensionMismatch remake_buffer(csys, ps, [idx], Any[bad])

    setp(csys, Mop)(ps, good)
    @test getp(csys, Mop)(ps) === good
    other = MutableOp(fill(3.0, 2, 2))
    ps[idx] = other
    @test getp(csys, Mop)(ps) === other
    for vals in ([good], Any[good])
        remade = remake_buffer(csys, ps, [idx], vals)
        @test getp(csys, Mop)(remade) === good
    end
end

@testset "bindings of dense shaped parameters are validated by axes" begin
    A = shaped_parameter(:A, Matrix{Float64}, 2, 2)
    @variables x(t)
    raw = [1.0 2.0; 3.0 4.0]
    offset = OffsetArrays.OffsetArray(raw, 0:1, 0:1)
    based = OffsetArrays.OffsetArray(raw, 1:2, 1:2)
    function rhs(binding)
        @named sys = System([D(x) ~ A[1, 1]], t, [x], [A]; bindings = [A => binding])
        prob = ODEProblem(complete(sys), Dict(x => 0.0), (0.0, 1.0))
        du = zeros(1)
        prob.f(du, [0.0], prob.p, 0.0)
        return du[1]
    end
    @test rhs(raw) == 1.0
    @test rhs(based) == 1.0
    @test_throws DimensionMismatch rhs(offset)
    @test_throws DimensionMismatch System(
        [D(x) ~ A[1, 1]], t, [x], [A]; bindings = [A => offset], name = :bad
    )
    # values supplied as initial conditions or defaults are validated when the buffer is built
    @named sys = System([D(x) ~ A[1, 1]], t, [x], [A]; initial_conditions = [A => offset])
    @test_throws DimensionMismatch ODEProblem(complete(sys), Dict(x => 0.0), (0.0, 1.0))
    @named plain = System([D(x) ~ A[1, 1]], t, [x], [A])
    @test_throws DimensionMismatch ODEProblem(
        complete(set_defaults(plain, [A => offset])), Dict(x => 0.0), (0.0, 1.0)
    )
end

@testset "completion enforces the binding restrictions on set_defaults bindings" begin
    @variables x(t)
    Sbig = shaped_parameter(:Sbig, SparseMatrixCSC{Float64, Int}, 2, 2)
    Ssmall = shaped_parameter(:Ssmall, SparseMatrixCSC{Float64, Int}, 1, 1)
    @named sys = System([D(x) ~ Sbig[2, 2]], t, [x], [Sbig, Ssmall])
    @test_throws r"bindings of shaped opaque parameters are not supported" complete(
        set_defaults(sys, [Sbig => Ssmall])
    )
    Abig = shaped_parameter(:Abig, Matrix{Float64}, 2, 2)
    Asmall = shaped_parameter(:Asmall, Matrix{Float64}, 1, 1)
    @named dense = System([D(x) ~ Abig[2, 2]], t, [x], [Abig, Asmall])
    @test_throws "has size (1, 1), but Abig has size (2, 2)" complete(
        set_defaults(dense, [Abig => Asmall])
    )
    @test complete(dense) isa System
end

@testset "dense shaped parameters cannot be bound to values of unknown shape" begin
    A = shaped_parameter(:A, Matrix{Float64}, 2, 2)
    @parameters B::Matrix{Float64}
    @variables x(t)
    for rhs in (B, 2 * B)
        @test_throws "unknown shape" System(
            [D(x) ~ A[2, 2]], t, [x], [A, B]; bindings = [A => rhs], name = :bad
        )
    end
    @named sys = System([D(x) ~ A[2, 2]], t, [x], [A, B])
    @test_throws "unknown shape" complete(set_defaults(sys, [A => B]))
    @test_throws "unknown shape" complete(set_defaults(sys, [A => 2 * B]))
    @test complete(sys) isa System
end

@testset "shaped parameters whose declared array type is not preserved by construction are rejected" begin
    view_value = view(ones(2, 2), :, :)
    A = shaped_parameter(:A, typeof(view_value), 2, 2)
    @variables x(t)
    @named sys = System([D(x) ~ A[2, 2]], t, [x], [A])
    csys = complete(sys)
    @test_throws "is declared with the type" MTKParameters(csys, Dict(A => view_value))
end

@testset "shaped bindings reaching a value of unknown shape through other bindings are rejected" begin
    A = shaped_parameter(:A, Matrix{Float64}, 2, 2)
    @parameters B[1:2, 1:2] C::Matrix{Float64}
    @variables x(t)
    @test_throws "unknown shape" System(
        [D(x) ~ A[2, 2]], t, [x], [A, B, C]; bindings = [A => B, B => C], name = :chain
    )
    @named sys = System([D(x) ~ A[2, 2]], t, [x], [A, B, C]; bindings = [B => C])
    @test_throws "unknown shape" complete(set_defaults(sys, [A => B]))
    @test_throws "unknown shape" complete(set_defaults(sys, [A => 2 * B]))
    offset = OffsetArrays.OffsetArray([1.0 2.0; 3.0 4.0], 0:1, 0:1)
    @test_throws "axes that differ from those declared" System(
        [D(x) ~ A[1, 1]], t, [x], [A, B]; bindings = [A => B, B => offset], name = :offsetchain
    )
    @named offsetbound = System([D(x) ~ A[1, 1]], t, [x], [A, B]; bindings = [B => offset])
    @test_throws "axes that differ from those declared" complete(set_defaults(offsetbound, [A => B]))
    @named known = System([D(x) ~ A[2, 2]], t, [x], [A, B, C])
    @test complete(set_defaults(known, [A => B])) isa System
    # a cycle of bindings terminates
    cyclic = Dict{ModelingToolkitBase.SymbolicT, ModelingToolkitBase.SymbolicT}(
        unwrap(A) => unwrap(B), unwrap(B) => unwrap(A)
    )
    @test ModelingToolkitBase.unverifiable_binding(unwrap(A), cyclic) === nothing
end

@testset "whole replacements of a shaped parameter must have the declared array type" begin
    K = shaped_parameter(:K, SparseMatrixCSC{Float64, Int}, 2, 2)
    @variables x(t)
    @named sys = System([D(x) ~ K[2, 2]], t, [x], [K])
    csys = complete(sys)
    prob = ODEProblem(csys, Dict(x => 0.0, K => spzeros(2, 2)), (0.0, 1.0))
    ps = prob.p
    idx = parameter_index(csys, K)
    dense = ones(2, 2)
    @test_throws ArgumentError remake_buffer(csys, ps, [K], [dense])
    @test_throws ArgumentError remake_buffer(csys, ps, [K], Any[dense])
    @test_throws ArgumentError remake_buffer(csys, ps, [idx], [dense])
    @test_throws ArgumentError remake_buffer(csys, ps, [idx], Any[dense])
    @test_throws ArgumentError remake(prob; p = [K => dense])
    # in-place updates convert to the buffer's element type, so the declared type is kept
    setp(csys, K)(ps, dense)
    @test getp(csys, K)(ps) isa SparseMatrixCSC
    ps[idx] = 2 .* dense
    @test getp(csys, K)(ps) isa SparseMatrixCSC
    @test getp(csys, K)(ps) == 2 .* dense
    replacement = sparse(1:2, 1:2, fill(2.0, 2), 2, 2)
    @test getp(csys, K)(remake_buffer(csys, ps, [K], [replacement])) == replacement
    @test getp(csys, K)(remake_buffer(csys, ps, [idx], Any[replacement])) == replacement
end

@testset "ordinary non-tunable array parameters accept compatible replacements" begin
    @parameters A[1:2, 1:2]::Float64 [tunable = false]
    @variables x(t)
    @named sys = System([D(x) ~ A[1, 1]], t, [x], [A])
    csys = complete(sys)
    ps = MTKParameters(csys, Dict(A => ones(2, 2)))
    idx = parameter_index(csys, A)
    replacement = fill(2.0f0, 2, 2)
    for remade in (
            remake_buffer(csys, ps, [A], [replacement]),
            remake_buffer(csys, ps, [idx], [replacement]),
            remake_buffer(csys, ps, [idx], Any[replacement]),
        )
        @test getp(csys, A)(remade) == replacement
    end
end

struct ConvertedOp
    M::Matrix{Float64}
end
Base.size(op::ConvertedOp) = size(op.M)
struct SizelessInput end
Base.convert(::Type{ConvertedOp}, ::SizelessInput) = ConvertedOp(ones(3, 2))

@testset "in-place updates validate the converted value that is stored" begin
    A = shaped_parameter(:A, ConvertedOp, 2, 2)
    @variables u(t)[1:2]
    @named sys = System([zeros(2) ~ D(u) + u], t, [u], [A])
    csys = complete(sys)
    original = ConvertedOp(ones(2, 2))
    ps = MTKParameters(csys, Dict(A => original))
    idx = parameter_index(csys, A)
    @test_throws DimensionMismatch setp(csys, A)(ps, SizelessInput())
    @test_throws DimensionMismatch (ps[idx] = SizelessInput())
    @test getp(csys, A)(ps) === original
end

@testset "ParameterIndex stays isbits for shaped and ordinary parameters" begin
    K = shaped_parameter(:K, SparseMatrixCSC{Float64, Int}, 2, 3)
    M = shaped_parameter(:M, Matrix{Float64}, 2, 2)
    @parameters p q[1:2, 1:2]::Float64 [tunable = false]
    @variables x(t)
    @named sys = System([D(x) ~ p + M[1, 1] + q[1, 1]], t, [x], [K, M, p, q])
    csys = complete(sys)
    for param in (K, M, p, q, M[1, 1], q[1, 1])
        @test isbits(parameter_index(csys, param))
    end
    @test parameter_index(csys, K).shape == (1:2, 1:3)
    @test parameter_index(csys, M[1, 1]).shape === nothing
    @test parameter_index(csys, q).shape === nothing
end

# `@parameters` assigns `A`, so this is a function to keep it apart from the shaped declaration.
equivalent_to_A() = only(@parameters A[1:2, 1:2]::Float64 [tunable = false])

@testset "equivalent symbols resolve to the index of the shaped declaration" begin
    @variables x(t)
    rhs(prob) = prob.f([0.0], prob.p, 0.0)[1]
    A = shaped_parameter(:A, Matrix{Float64}, 2, 2)
    equivalent = equivalent_to_A()
    @named sys = System([D(x) ~ A[1, 1]], t, [x], [A])
    csys = complete(sys)
    prob = ODEProblem(csys, [x => 0.0, A => ones(2, 2)], (0.0, 1.0))
    replacement = fill(3.0, 2, 2)
    for ic in (ModelingToolkitBase.get_index_cache(csys), copy(ModelingToolkitBase.get_index_cache(csys)))
        @test parameter_index(ic, equivalent) == parameter_index(ic, A) == parameter_index(ic, :A)
        @test parameter_index(ic, equivalent).shape == (1:2, 1:2)
        @test parameter_index(ic, equivalent[1, 1]) == parameter_index(ic, A[1, 1])
        @test parameter_index(ic, equivalent[1, 1]).shape === nothing
    end
    for p in (A, equivalent, :A)
        @test rhs(remake(prob; p = [p => replacement])) == 3.0
    end
    @test rhs(prob) == 1.0

    # a parameter added later must not join a buffer of shaped parameters
    @parameters extra[1:2, 1:2]::Float64 [tunable = false]
    added = ModelingToolkitBase.with_additional_constant_parameter(csys, extra)
    @test parameter_index(added, extra).shape === nothing
    @test parameter_index(added, A) == parameter_index(csys, A)

    # an equivalent symbol that reaches the cache through a callback
    affect = ModelingToolkitBase.ImperativeAffect(
        (m, o, ctx, integ) -> (; A = 2 .* m.A); modified = (; A = equivalent)
    )
    @named evsys = System(
        [D(x) ~ A[1, 1]], t, [x], [A]; discrete_events = [[0.5] => affect]
    )
    @test parameter_index(complete(evsys), A).shape == (1:2, 1:2)

    # namespaced: each component keeps its own parameter and its declared shape
    component(name) = System([D(x) ~ A[1, 1]], t, [x], [A]; name)
    @named outer = System(Equation[], t; systems = [component(:a), component(:b)])
    counter = complete(outer)
    @test parameter_index(counter, counter.a.A).shape == (1:2, 1:2)
    @test parameter_index(counter, counter.b.A).shape == (1:2, 1:2)
    ps = MTKParameters(counter, Dict(counter.a.A => ones(2, 2), counter.b.A => replacement))
    @test getp(counter, counter.a.A)(ps) == ones(2, 2)
    @test getp(counter, counter.b.A)(ps) == replacement

    Aoff = shaped_parameter(:Aoff, OffsetMat, 2, 2)
    unmarked = Symbolics.wrap(
        ModelingToolkitBase.toparam(
            SymbolicUtils.Sym{SymbolicUtils.SymReal}(
                :Aoff; type = OffsetMat, shape = SymbolicUtils.ShapeVecT([1:2, 1:2])
            )
        )
    )
    @named offsys = System([D(x) ~ Aoff[1, 1]], t, [x], [Aoff])
    coff = complete(offsys)
    raw = [1.0 2.0; 3.0 4.0]
    offset = OffsetArrays.OffsetArray(raw, 0:1, 0:1)
    prob = ODEProblem(coff, [x => 0.0, Aoff => OffsetArrays.OffsetArray(raw, 1:2, 1:2)], (0.0, 1.0))
    ps = prob.p
    idx = parameter_index(coff, unmarked)
    @test idx == parameter_index(coff, Aoff)
    @test_throws DimensionMismatch ODEProblem(coff, [x => 0.0, unmarked => offset], (0.0, 1.0))
    @test_throws DimensionMismatch setp(coff, unmarked)(ps, offset)
    @test_throws DimensionMismatch setp_oop(coff, unmarked)(ps, offset)
    @test_throws DimensionMismatch remake(prob; p = [unmarked => offset])
    @test_throws DimensionMismatch remake_buffer(coff, ps, [unmarked], [offset])
    @test_throws DimensionMismatch remake_buffer(coff, ps, [idx], [offset])
    @test_throws DimensionMismatch remake_buffer(coff, ps, [idx], Any[offset])
    @test rhs(prob) == 1.0
end

@testset "shaped replacements are accepted after a neighbor is remade with another type" begin
    A = shaped_parameter(:A, Matrix{Float64}, 2, 2)
    @parameters B[1:2, 1:2]::Float64 [tunable = false]
    @variables x(t)
    @named sys = System([D(x) ~ A[1, 1] + B[1, 1]], t, [x], [A, B])
    csys = complete(sys)
    prob = ODEProblem(csys, [x => 0.0, A => ones(2, 2), B => fill(2.0, 2, 2)], (0.0, 1.0))
    rhs(p) = prob.f([0.0], p, 0.0)[1]
    idx = parameter_index(csys, A)
    replacement = fill(3.0, 2, 2)
    inexact = fill(0.1, 2, 2)   # not representable as Float32
    for neighbor in (fill(2.0f0, 2, 2), fill(2, 2, 2))
        narrowed = remake_buffer(csys, prob.p, [B], Any[neighbor])
        @test getp(csys, B)(narrowed) == neighbor
        @test rhs(narrowed) == 3.0
        for value in (replacement, inexact), remade in (
                    setp_oop(csys, A)(narrowed, value),
                    remake_buffer(csys, narrowed, [idx], [value]),
                    remake_buffer(csys, narrowed, [idx], Any[value]),
                    remake_buffer(csys, narrowed, [A], [value]),
                )
            @test getp(csys, A)(remade) isa Matrix{Float64}
            @test getp(csys, A)(remade) == value
            @test getp(csys, B)(remade) == neighbor
            @test rhs(remade) == value[1, 1] + 2
        end
        setp(csys, A)(narrowed, inexact)
        @test getp(csys, A)(narrowed) == inexact
        # the declared type is still enforced
        @test_throws ArgumentError setp_oop(csys, A)(narrowed, fill(3.0f0, 2, 2))
        @test_throws ArgumentError remake_buffer(csys, narrowed, [idx], Any[fill(3.0f0, 2, 2)])
    end
    @test rhs(prob.p) == 3.0

    # the declaration is the reference even if the whole constants portion was replaced
    vals, repack, _ = SciMLStructures.canonicalize(SciMLStructures.Constants(), prob.p)
    replaced = repack(big.(vals))
    @test rhs(setp_oop(csys, A)(replaced, replacement)) == 5.0
    # and a valid replacement is stored exactly even if the supplied buffers are narrower
    narrower = repack(Float32.(vals))
    mixed = ModelingToolkitBase.ParameterIndex[idx]
    for remade in (
            setp_oop(csys, A)(narrower, inexact),
            remake_buffer(csys, narrower, [idx], [inexact]),
            remake_buffer(csys, narrower, mixed, [inexact]),
            remake_buffer(csys, narrower, [idx], Any[inexact]),
        )
        @test getp(csys, A)(remade) == inexact
        @test getp(csys, B)(remade) == fill(2.0, 2, 2)
    end
    @test eltype(getp(csys, A)(narrower)) == Float32
    @test @inferred(remake_buffer(csys, prob.p, (idx,), (inexact,))) isa MTKParameters
    # promotion to a wider float type is not exact for integers
    N = shaped_parameter(:N, Matrix{Int}, 2, 2)
    M = shaped_parameter(:M, Matrix{Int}, 2, 2)
    @named intsys = System([D(x) ~ N[1, 1] + M[1, 1]], t, [x], [N, M])
    cint = complete(intsys)
    ints = MTKParameters(cint, Dict(N => ones(Int, 2, 2), M => fill(2, 2, 2)))
    intvals, intrepack, _ = SciMLStructures.canonicalize(SciMLStructures.Constants(), ints)
    intidx = parameter_index(cint, N)
    big_int = fill(2^24 + 1, 2, 2)   # not representable as Float32
    for remade in (
            setp_oop(cint, N)(intrepack(Float32.(intvals)), big_int),
            remake_buffer(cint, intrepack(Float32.(intvals)), [intidx], [big_int]),
            remake_buffer(cint, intrepack(Float32.(intvals)), [intidx], Any[big_int]),
        )
        @test getp(cint, N)(remade) == big_int
        @test getp(cint, M)(remade) == fill(2, 2, 2)
    end
    # nor may widening change the entries that are not replaced
    P = shaped_parameter(:P, Matrix{Float64}, 2, 2)
    Q = shaped_parameter(:Q, Matrix{Float64}, 2, 2)
    @named pair = System([D(x) ~ P[1, 1] + Q[1, 1]], t, [x], [P, Q])
    cpair = complete(pair)
    floats = MTKParameters(cpair, Dict(P => ones(2, 2), Q => ones(2, 2)))
    _, floatrepack, _ = SciMLStructures.canonicalize(SciMLStructures.Constants(), floats)
    kept = setp_oop(cpair, P)(floatrepack(fill(2^53 + 1, 8)), inexact)
    @test getp(cpair, P)(kept) == inexact
    @test getp(cpair, Q)(kept) == fill(2^53 + 1, 2, 2)
    # derivative values in the buffer are kept
    dual = repack(ForwardDiff.Dual.(vals, 1.0))
    @test getp(csys, A)(setp_oop(csys, A)(dual, inexact)) == inexact
    @test eltype(getp(csys, B)(setp_oop(csys, A)(dual, inexact))) <: ForwardDiff.Dual
end

@testset "bindings through equivalent symbols are validated against the declaration" begin
    A = shaped_parameter(:A, Matrix{Float64}, 2, 2)
    B = shaped_parameter(:B, Matrix{Float64}, 1, 1)
    C = shaped_parameter(:C, Matrix{Float64}, 2, 2)
    @variables x(t)
    @named sys = System([D(x) ~ A[2, 2]], t, [x], [A, B, C])
    for flatten in (true, false)
        @test_throws "has size (1, 1), but A has size (2, 2)" complete(
            set_defaults(sys, [equivalent_to_A() => B]); flatten
        )
        @test complete(set_defaults(sys, [equivalent_to_A() => C]); flatten) isa System
        nested = System(
            Equation[], t; systems = [set_defaults(sys, [A => B])], name = :nested
        )
        @test_throws "has size (1, 1)" complete(nested; flatten)
        valid = System(Equation[], t; systems = [set_defaults(sys, [A => C])], name = :valid)
        @test complete(valid; flatten) isa System
    end
    @named outer = System(Equation[], t; systems = [set_defaults(sys, [equivalent_to_A() => B])])
    @test_throws "has size (1, 1)" complete(outer)
    @test_throws "has size (1, 1)" System(
        [D(x) ~ A[2, 2]], t, [x], [A, B]; bindings = [equivalent_to_A() => B], name = :bad
    )

    # a binding is substituted as is, so it must have the declared element type if that is known
    F = shaped_parameter(:F, Matrix{Float32}, 2, 2)
    @parameters G[1:2, 1:2]::Float64 R[1:2, 1:2]
    @named typed = System([D(x) ~ A[2, 2]], t, [x], [A, F, G, R])
    for val in (F, ones(Float32, 2, 2), ones(Int, 2, 2))
        @test_throws "element type" System(
            [D(x) ~ A[2, 2]], t, [x], [A, F]; bindings = [A => val], name = :bad
        )
    end
    @test_throws "element type" complete(set_defaults(typed, [A => F]))
    @test_throws "element type" complete(set_defaults(typed, [A => G, G => F]))
    for val in (G, R)
        @test complete(set_defaults(typed, [A => val])) isa System
    end

    K = shaped_parameter(:K, SparseMatrixCSC{Float64, Int}, 2, 2)
    L = shaped_parameter(:L, SparseMatrixCSC{Float64, Int}, 2, 2)
    unmarked = Symbolics.wrap(
        ModelingToolkitBase.toparam(
            SymbolicUtils.Sym{SymbolicUtils.SymReal}(
                :K; type = SparseMatrixCSC{Float64, Int}, shape = SymbolicUtils.ShapeVecT([1:2, 1:2])
            )
        )
    )
    @named opaque = System([D(x) ~ K[2, 2]], t, [x], [K, L])
    @test_throws r"bindings of shaped opaque parameters are not supported" complete(
        set_defaults(opaque, [unmarked => L])
    )
end

takes_matrix(M::Matrix{Float64}) = M[1, 1]
@register_symbolic takes_matrix(M::Matrix{Float64})

@testset "a static operating point keeps the declared type" begin
    A = shaped_parameter(:A, Matrix{Float64}, 2, 2)
    @parameters q
    @variables x(t) y(t)
    @named sys = System([D(x) ~ takes_matrix(A) + q, D(y) ~ x], t, [x, y], [A, q])
    csys = complete(sys)
    op = SVector{4, Pair{Any, Any}}(x => 0.0, y => 0.0, q => 1.0, A => fill(3.0, 2, 2))
    prob = ODEProblem(csys, op, (0.0, 1.0))
    @test prob.u0 isa SVector
    @test prob.p.tunable isa SVector
    @test getp(csys, A)(prob) isa Matrix{Float64}
    @test prob.f(prob.u0, prob.p, 0.0)[1] == 4.0
    for remade in (remake(prob; p = [A => fill(5.0, 2, 2)]), remake(prob; p = [q => 3.0]))
        @test getp(csys, A)(remade) isa Matrix{Float64}
        @test remade.f(remade.u0, remade.p, 0.0)[1] == 6.0
    end

    # the initialization problem and the parameters rebuilt from it as well
    @parameters r = missing [guess = 1.0]
    @named isys = System(
        [D(x) ~ takes_matrix(A) + r], t, [x], [A, r]; initialization_eqs = [r ~ A[1, 1] + 1]
    )
    cisys = complete(isys)
    prob = ODEProblem(
        cisys, SVector{2, Pair{Any, Any}}(x => 0.0, A => fill(3.0, 2, 2)), (0.0, 1.0)
    )
    data = prob.f.initialization_data
    @test data !== nothing
    data.update_initializeprob!(data.initializeprob, prob)
    @test getp(data.initializeprob, A)(data.initializeprob) isa Matrix{Float64}
    initsol = solve(data.initializeprob)
    @test getp(cisys, A)(data.initializeprobpmap(prob, initsol)) isa Matrix{Float64}
end

@testset "reconstruction keeps the values of replaced shaped buffers" begin
    A = shaped_parameter(:A, Matrix{Float64}, 2, 2)
    F = shaped_parameter(:F, Matrix{Int}, 2, 2)
    @variables x(t)
    @named sys = System([D(x) ~ A[1, 1] + F[1, 1]], t, [x], [A, F])
    csys = complete(sys)
    ps = MTKParameters(csys, Dict(A => fill(0.1, 2, 2), F => ones(Int, 2, 2)))
    reconstruct = ModelingToolkitBase.MTKParametersReconstructor(csys, csys)
    state(p) = ProblemState(; u = [0.0], p, t = 0.0)
    same = reconstruct(state(ps), ps)
    @test getp(csys, A)(same) isa Matrix{Float64}
    @test getp(csys, F)(same) isa Matrix{Int}
    vals, repack, _ = SciMLStructures.canonicalize(SciMLStructures.Constants(), ps)
    dual = reconstruct(state(repack(ForwardDiff.Dual.(vals, 1.0))), ps)
    @test eltype(getp(csys, A)(dual)) <: ForwardDiff.Dual
    @test all(==(1.0), ForwardDiff.partials.(getp(csys, A)(dual), 1))
end

@testset "out-of-place element updates do not mutate the original array" begin
    @variables x(t)
    for (T, dims, element, make) in (
            (SparseMatrixCSC{Float64, Int}, (2, 2), (1, 1), () -> spzeros(2, 2)),
            (SparseVector{Float64, Int}, (2,), (1,), () -> spzeros(2)),
        )
        K = shaped_parameter(:K, T, dims...)
        @named sys = System([D(x) ~ x], t, [x], [K])
        csys = complete(sys)
        ps = ODEProblem(csys, [x => 1.0, K => make()], (0.0, 1.0)).p
        index = K[element...]
        value(p) = getp(csys, K)(p)[element...]

        updated = setp_oop(csys, index)(ps, 3.0)
        @test value(updated) == 3.0
        @test value(ps) == 0.0
        pindex = parameter_index(csys, index)
        @test value(remake_buffer(csys, ps, [pindex], [4.0])) == 4.0
        @test value(ps) == 0.0

        replacement = make()
        both = setp_oop(csys, (K, index))(ps, (replacement, 3.0))
        @test value(both) == 3.0
        @test replacement[element...] == 0.0
        @test value(ps) == 0.0
    end
end
