using ModelingToolkit, ModelingToolkitStandardLibrary, NonlinearSolve, CommonSolve
using OrdinaryDiffEqRosenbrock, OrdinaryDiffEqNonlinearSolve
using ADTypes, LinearAlgebra, SparseArrays, Test
using SparseConnectivityTracer: TracerSparsityDetector
using SparseMatrixColorings: GreedyColoringAlgorithm
using ModelingToolkit: t_nounits as t, D_nounits as D
using ModelingToolkitStandardLibrary.Electrical
import ModelingToolkitStandardLibrary.Blocks
import ModelingToolkit.DI

const SPARSE_AD = AutoSparse(
    AutoForwardDiff(); sparsity_detector = TracerSparsityDetector(),
    coloring_algorithm = GreedyColoringAlgorithm()
)
const FREQS = (0.3im, 1.7im, 9.0im)

"Transfer matrix of a descriptor system, or of a state-space system, at `s`."
response(m, s) = m.C * ((s * Matrix(get(m, :E, I(size(m.A, 1)))) - Matrix(m.A)) \ Matrix(m.B)) + m.D
"The same if the last half of the columns of `B` and `D` belongs to the input derivatives."
function response_du(m, s)
    H = response(m, s)
    nu = size(H, 2) ÷ 2
    return H[:, 1:nu] + s * H[:, (nu + 1):end]
end
"Whether two systems have approximately equal matrices, sparse or not."
agree(m1, m2, ks = (:E, :A, :B, :C, :D)) = all(k -> Matrix(m1[k]) ≈ Matrix(m2[k]), ks)

@variables x(t) = 1.0 w(t) = 0.5 z(t) [guess = 1.0] u(t) = 0.0 y(t)
@parameters a = 2.0
# keeps the algebraic unknown `z` after `mtkcompile`
semi_explicit(gu = 0; name = :sys) = System(
    [D(x) ~ -a * x + z + u, D(w) ~ x - w * z, 0 ~ z^3 + z - x - gu * u, y ~ z + 3w], t; name
)
op = Dict(x => 1.0, w => 0.5, u => 0.2)

@testset "Sparse AD backend" begin
    dense, ssys = linearize(semi_explicit(), [u], [y]; op)
    @test length(unknowns(ssys)) == 3
    lin_fun, ssys = linearization_function(semi_explicit(), [u], [y]; op, autodiff = SPARSE_AD)
    reduced, _ = linearize(ssys, lin_fun; op)
    @test all(M -> M isa SparseMatrixCSC, reduced)
    @test map(Matrix, reduced) == dense
end

@testset "Descriptor system of a model with algebraic unknowns (gu = $gu)" for gu in (0, 1)
    sys = semi_explicit(gu)
    allow_input_derivatives = true
    reduced, = linearize(sys, [u], [y]; op, allow_input_derivatives)
    symbolic, = linearize(sys, [u], [y]; op, descriptor = true)
    @test all(M -> M isa SparseMatrixCSC{Float64, Int}, symbolic[(:E, :A, :B, :C, :D)])
    @test symbolic.E == Diagonal([1, 1, 0])
    # the dense and sparse blocks of AD give the same system
    for autodiff in (AutoForwardDiff(), SPARSE_AD)
        lin_fun, ssys = linearization_function(sys, [u], [y]; op, autodiff)
        ad, = linearize(ssys, lin_fun; op, descriptor = true)
        @test issparse(ad.E) == issparse(ad.A) == (autodiff === SPARSE_AD)
        @test agree(ad, symbolic)
        @test ad.g ≈ symbolic.g && ad.h ≈ symbolic.h
        # and the option of `solve` is independent of how the function was built
        prob = LinearizationProblem(lin_fun, 0.0)
        @test keys(solve(prob; descriptor = true)[1]) == keys(ad)
        @test keys(solve(prob; allow_input_derivatives)[1]) == (:A, :B, :C, :D)
    end
    for s in FREQS
        @test response(symbolic, s) ≈ (gu == 0 ? response : response_du)(reduced, s)
    end
    # the reduced system from the symbolic Jacobians
    lin_fun, ssys = linearization_function(sys, [u], [y]; op, descriptor = true)
    from_symbolic, = linearize(ssys, lin_fun; op, allow_input_derivatives, descriptor = false)
    @test agree(from_symbolic, reduced, (:A, :B, :C, :D))
    evaluated, = linearize(sys, [u], [y]; op, descriptor = true, eval_expression = true, eval_module = @__MODULE__)
    @test agree(evaluated, symbolic)
end

"RLC ladder of `N` sections (series R-L, shunt C) terminated by `Rt`, from the source to the last node."
function ladder(N; R = 1 / N, L = 1 / N, C = 1 / N, Rt = 1.0)
    Ls = [Inductor(; L, i = 0.0, name = Symbol(:L, k)) for k in 1:N]
    Cs = [Capacitor(; C, v = 0.0, name = Symbol(:C, k)) for k in 1:N]
    Rs = [Resistor(; R, name = Symbol(:R, k)) for k in 1:N]
    @named src = Voltage()
    @named gnd = Ground()
    @named load = Resistor(; R = Rt)
    eqs = [src.V.u ~ u, connect(src.n, gnd.g), y ~ Cs[N].v, connect(Cs[N].p, load.p), connect(load.n, gnd.g)]
    for k in 1:N
        push!(eqs, connect(k == 1 ? src.p : Cs[k - 1].p, Rs[k].p), connect(Rs[k].n, Ls[k].p))
        push!(eqs, connect(Ls[k].n, Cs[k].p), connect(Cs[k].n, gnd.g))
    end
    return System(eqs, t; systems = [src, gnd, load, Ls..., Cs..., Rs...], name = :ladder)
end

"Closed-form transfer function of the ladder from its chain matrices, with resistance `R[k]` in section `k`."
function ladder_response(R, s; L = 1 / length(R), C = 1 / length(R), Rt = 1.0)
    T = prod([1 (Rk + s * L); 0 1] * [1 0; s * C 1] for Rk in R)
    return 1 / (T[1, 1] + T[1, 2] / Rt)
end

@testset "Affine model: no AD, sparse, parameters without a rebuild" begin
    N = 10
    sys = ladder(N)
    lin_fun, ssys = linearization_function(sys, [u], [y]; op = Dict(u => 0.0), descriptor = true)
    @test lin_fun.uf_jac.jac === lin_fun.pf_jac.jac === lin_fun.h_jac.jac === lin_fun.hp_jac.jac === nothing
    m, = linearize(ssys, lin_fun; op = Dict(u => 0.0))
    @test nnz(m.A) < 5 * size(m.A, 1)
    @test iszero(m.g)
    m2, = linearize(ssys, lin_fun; op = Dict(u => 0.0, ssys.R1.R => 5.0))
    for s in FREQS
        @test only(response(m, s)) ≈ ladder_response(fill(0.1, N), s)
        @test only(response(m2, s)) ≈ ladder_response([5.0; fill(0.1, N - 1)], s)
    end
end

@testset "Constant terms" begin
    # affine: exact and independent of the operating point, with a coefficient in t
    @named sys = System([D(x) ~ -a * t * x + u + sin(t) + a, y ~ x], t)
    lin_fun, ssys = linearization_function(sys, [u], [y]; op = Dict(x => 0.1, u => 0.3), descriptor = true)
    for (tt, x0) in ((0.0, 0.1), (0.7, 1.0e8))
        m, = linearize(ssys, lin_fun; t = tt, op = Dict(x => x0, u => 0.3))
        @test m.A == [-2tt;;]
        @test m.g == [sin(tt) + 2.0]
    end
    # not affine: the Taylor constant
    @named sys = System([D(x) ~ x^2 + a * x * u], t)
    m, = linearize(sys, [u], [x]; op = Dict(x => 3.0, u => 0.5), descriptor = true)
    @test m.A ≈ [7.0;;] && m.B ≈ [6.0;;]
    @test m.g ≈ [9.0 + 3.0 - 7.0 * 3.0 - 6.0 * 0.5]
    # of the outputs: `y = C x + D u + h` holds at the operating point on every path
    @named sys = System([D(x) ~ -x + u, y ~ x + 3, z ~ x^2 + a * u + t], t)
    opy = Dict(x => 1.0, u => 0.5)
    from_symbolic, = linearize(sys, [u], [y, z]; op = opy, t = 2.0, descriptor = true)
    @test from_symbolic.h[1] == 3.0
    lin_fun, ssys = linearization_function(sys, [u], [y, z]; op = opy)
    from_blocks, = linearize(ssys, lin_fun; op = opy, t = 2.0, descriptor = true)
    for m in (from_symbolic, from_blocks)
        @test m.C * [1.0] + m.D * [0.5] + m.h ≈ [4.0, 1.0 + 1.0 + 2.0]
        @test m.h ≈ [3.0, 1.0]
        @test m.g ≈ [0.0] atol = 1.0e-14
    end
end

# registered functions without derivative rules
cube(x) = x^3
sumcubes(v) = sum(cube, v)
@register_symbolic cube(x)
@register_symbolic sumcubes(v::AbstractVector)

@testset "Rows and coefficients of all kinds agree with AD" begin
    @variables v(t)[1:2] = [1.0, 2.0] r(t)[1:2] = [0.5, 0.25]
    @parameters b = 2a arr[1:2] = [2.0, 3.0] i::Int = 2
    @named sys = System(
        [
            D(x) ~ b * x + arr[1] * w + arr[i] * u - sign(x)
            D(w) ~ cube(w) + ifelse(x > 0, x, 2x) + r[1]
            D(v[1]) ~ sumcubes(v) + x + r[1] * r[2]
            D(v[2]) ~ b * arr[i] * v[1] - r[2]
        ], t
    )
    @variables y1(t) y2(t)
    ins = [u; collect(r)]
    opv = Dict(x => 1.5, w => 0.5, v => [1.0, 2.0], u => 0.3, r => [0.5, 0.25])
    for outputs in ([x, v[1] + 2 * v[2] + r[2]], [x * w, sumcubes(v) + u], [])
        outs = [y1, y2][eachindex(outputs)]
        @named out = System(Equation[outs .~ outputs;], t)
        full = extend(out, sys; name = :full)
        lin_fun, ssys = linearization_function(full, ins, outs; op = opv)
        ad, = linearize(ssys, lin_fun; op = opv, descriptor = true)
        m, = linearize(full, ins, outs; op = opv, descriptor = true)
        @test agree(m, ad)
        @test m.g ≈ ad.g && m.h ≈ ad.h
    end
    # no inputs
    @named autonomous = System([D(x) ~ z - a * x, 0 ~ z^3 + z - x, y ~ z], t)
    m, = linearize(autonomous, [], [y]; op = Dict(x => 1.0), descriptor = true)
    @test size(m.B) == (2, 0) && size(m.D) == (1, 0) && issparse(m.B)
end

@testset "Several operating points" begin
    sys = semi_explicit()
    sol = solve(ODEProblem(mtkcompile(sys; inputs = [u]), [u => 0.2], (0.0, 1.0)), Rodas5P())
    ts = [0.0, 0.5, 1.0]
    points = LinearizationOpPoint(sol, ts)
    reduced, = linearize(sys, [u], [y]; op = points)
    ms, ssys, extras = linearize(sys, [u], [y]; op = points, descriptor = true)
    @test eltype(reduced) == @NamedTuple{A::Matrix{Float64}, B::Matrix{Float64}, C::Matrix{Float64}, D::Matrix{Float64}}
    @test isconcretetype(eltype(ms)) && length(ms) == length(extras) == 3
    lin_fun, ssys = linearization_function(sys, [u], [y]; op = LinearizationOpPoint(sol, 0.0), descriptor = true)
    staged, = linearize(ssys, lin_fun; op = points)
    sparse_reduced, = linearize(sys, [u], [y]; op = points, autodiff = SPARSE_AD)
    for k in 1:3, s in FREQS
        @test response(ms[k], s) ≈ response(reduced[k], s)
        @test response(staged[k], s) ≈ response(reduced[k], s)
        @test response(sparse_reduced[k], s) ≈ response(reduced[k], s)
    end
end

@testset "Analysis points and sensitivity functions" begin
    @named inp = Blocks.RealInput()
    @named outp = Blocks.RealOutput()
    @named plant = System(
        [D(x) ~ -a * x + z + inp.u, 0 ~ z^3 + z - x, outp.u ~ z], t; systems = [inp, outp]
    )
    @named gain = Blocks.Gain(; k = -2.0)
    loop = System(
        [connect(plant.outp, :plant_output, gain.input), connect(gain.output, :plant_input, plant.inp)],
        t; systems = [plant, gain], name = :loop
    )
    opl = Dict(plant.x => 1.0)
    for f in (
            (; kw...) -> linearize(loop, :plant_input, :plant_output; op = opl, kw...),
            (; kw...) -> linearize(loop, loop.plant_input, [plant.outp.u]; op = opl, kw...),
            (; kw...) -> get_sensitivity(loop, :plant_input; op = opl, kw...),
            (; kw...) -> get_comp_sensitivity(loop, :plant_output; op = opl, kw...),
            (; kw...) -> get_looptransfer(loop, :plant_input; op = opl, kw...),
        )
        reduced, = f()
        m, ssys = f(; descriptor = true)
        @test issparse(m.A) && size(m.A, 1) == length(unknowns(ssys)) == 2
        for s in FREQS
            @test response(m, s) ≈ response(reduced, s)
        end
    end
end

@testset "System without unknowns" begin
    @variables y2(t)
    @named sys = System([y ~ a * u + 1, y2 ~ u^2], t)
    opu = Dict(u => 3.0)
    m, = linearize(sys, [u], [y, y2]; op = opu, descriptor = true)
    @test all(issparse, m[(:E, :A, :B, :C, :D)])
    @test m.D ≈ [2.0; 6.0;;] && m.h ≈ [1.0, -9.0] && isempty(m.g)
    lin_fun, ssys = linearization_function(sys, [u], [y, y2]; op = opu)
    ad, = linearize(ssys, lin_fun; op = opu, descriptor = true)
    @test agree(m, ad) && ad.h ≈ m.h
end

@testset "A sparse AD fallback is not made dense" begin
    n = 200
    @variables q(t)[1:n] = ones(n)
    @named sys = System([D(q[i]) ~ -q[i]^2 for i in 1:n], t)
    lin_fun, _ = linearization_function(
        sys, [], [q[1]]; op = Dict(q => ones(n)), autodiff = SPARSE_AD, descriptor = true
    )
    args = (ones(n), map(DI.Constant, (lin_fun.prob.p, 0.0))...)
    @test lin_fun.uf_jac(args...) == Diagonal(fill(-2.0, n))
    @test (@allocated lin_fun.uf_jac(args...)) < 8 * n^2 / 2
end

@testset "Rows with whole arrays depend on their elements only" begin
    @variables v1(t)[1:2] = [1.0, 2.0] v2(t)[1:2] = [3.0, 4.0]
    @named sys = System([D(v[i]) ~ i == 1 ? sumcubes(v) : -v[2] for v in (v1, v2) for i in 1:2], t)
    opv = Dict(v1 => [1.0, 2.0], v2 => [3.0, 4.0])
    lin_fun, _ = linearization_function(sys, [], [v1[1]]; op = opv, descriptor = true)
    @test nnz(lin_fun.uf_jac.pattern) == 6
    # an element that is not an unknown brings in the variables it is computed from
    @variables q(t)[1:2]
    @named sys = System([D(x) ~ sumcubes(q) - x, D(q[1]) ~ -q[1], q[2] ~ 2x + u], t)
    opq = Dict(x => 1.5, q[1] => 0.5, u => 0.25)
    lin_fun, ssys = linearization_function(sys, [u], [x]; op = opq)
    ad, = linearize(ssys, lin_fun; op = opq, descriptor = true)
    m, = linearize(sys, [u], [x]; op = opq, descriptor = true)
    @test agree(m, ad) && m.g ≈ ad.g
end

@testset "Shared bindings are analyzed once" begin
    @parameters p1 = 1.0 p2 = 1.0
    ps = Any[p1, p2]
    for k in 3:40
        push!(ps, only(@parameters $(Symbol(:p, k)) = ps[k - 1] + ps[k - 2]))
    end
    @named sys = System([D(x) ~ ps[end] * x], t, [x], ps)
    m, = linearize(sys, [], [x]; op = Dict(x => 1.0), descriptor = true)
    @test m.A == [102334155.0;;] # the 40th Fibonacci number
end

@testset "State transformations keep the descriptor system" begin
    m, = linearize(semi_explicit(), [u], [y]; op, descriptor = true)
    perm = [3, 1, 2]
    r = ModelingToolkit.reorder_unknowns(m, 1:3, perm)
    @test keys(r) == keys(m) && issparse(r.A) && issparse(r.E)
    @test r.E == m.E[perm, perm] && r.A == m.A[perm, perm] && r.B == m.B[perm, :]
    @test r.C == m.C[:, perm] && r.D == m.D && r.g == m.g[perm] && r.h == m.h
    T = [1.0 2.0 0.0; 0.0 1.0 0.5; 1.0 0.0 1.0]
    s = ModelingToolkit.similarity_transform(m, T)
    @test T * s.g ≈ m.g && s.h == m.h
    @test all(f -> response(s, f) ≈ response(m, f), FREQS)
end

@testset "System with split = false" begin
    @parameters b = 4.0
    @named sys = System([y ~ a * u + b], t)
    m, = linearize(
        sys, [u], [y]; op = Dict(u => 1.0), descriptor = true, split = false,
        initialize = false, specialize = ModelingToolkit.SciMLBase.FullSpecialize
    )
    @test m.D == [2.0;;] && m.h == [4.0]
end

# without a method for dual numbers
gain(v::Float64) = v + 1
@register_symbolic gain(v)

@testset "Affine rows are not evaluated with dual numbers" begin
    @variables y2(t)
    @named static = System([y ~ gain(a) * u, y2 ~ u^2], t)
    @named dynamic = System([D(x) ~ u - gain(a) * x, D(w) ~ u^2 - w^3, y ~ gain(a) * x, y2 ~ w * u], t)
    for specialize in (nothing, ModelingToolkit.SciMLBase.FullSpecialize)
        m, = linearize(static, [u], [y, y2]; op = Dict(u => 1.0), descriptor = true, specialize)
        @test m.D ≈ [3.0; 2.0;;]
        m, ssys = linearize(dynamic, [u], [y, y2]; op = Dict(x => 1.0, w => 2.0, u => 1.0), descriptor = true, specialize)
        m = ModelingToolkit.reorder_unknowns(m, unknowns(ssys), [x, w])
        @test m.A ≈ [-3.0 0.0; 0.0 -12.0] && m.B ≈ [1.0; 2.0;;]
        @test m.C ≈ [3.0 0.0; 0.0 1.0] && m.D ≈ [0.0; 2.0;;]
    end
end

@testset "Output offset keeps the precision of the time" begin
    @named sys = System([y ~ t], t)
    m, = linearize(
        sys, [], [y]; descriptor = true, t = big"1e400",
        specialize = ModelingToolkit.SciMLBase.FullSpecialize
    )
    @test eltype(m.h) == BigFloat
    @test m.h == [big"1e400"]
    @named sys = System([y ~ t + 0.5], t)
    m, = linearize(sys, [], [y]; descriptor = true, t = 0, specialize = ModelingToolkit.SciMLBase.FullSpecialize)
    @test eltype(m.h) == Float64
    @test m.h == [0.5]
end
