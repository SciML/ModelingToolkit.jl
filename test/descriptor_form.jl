using ModelingToolkit, ModelingToolkitStandardLibrary, Test
using ModelingToolkit: t_nounits as t, D_nounits as D
using ModelingToolkitStandardLibrary.Electrical
using ModelingToolkitStandardLibrary.Electrical: OnePort
using SparseArrays, LinearAlgebra, Random
using Setfield: @set
using SymbolicIndexingInterface: getp, setp
using Symbolics: unwrap
import SymbolicUtils
import DescriptorSystems
using ModelingToolkit: SystemCompatibilityError

@component function CubicConductor(; name, G = 1.0)
    @named oneport = OnePort()
    @unpack v, i = oneport
    pars = @parameters G = G
    return extend(System([i ~ G * v^3], t, [], pars; name), oneport)
end

@variables u(t) [input = true] y(t) [output = true]

"""
RLC ladder of `N` sections (series R-L, shunt C), driven through a voltage source by
`source` (the input `u` above by default), with output `y` the last capacitor voltage and
the equations `extra` added. `term` is the termination: `:R` a
resistor, `:cubic` a conductor with `i = G v^3`, `:diode` a resistor and a diode in parallel.
"""
function ladder(
        N; term = :R, R = 1 / N, L = 1 / N, C = 1 / N, Rt = 1.0, source = u, extra = Equation[]
    )
    Ls = [Inductor(; L, i = 0.0, name = Symbol(:L, k)) for k in 1:N]
    Cs = [Capacitor(; C, v = 0.0, name = Symbol(:C, k)) for k in 1:N]
    Rs = [Resistor(; R, name = Symbol(:R, k)) for k in 1:N]
    @named src = Voltage()
    @named gnd = Ground()
    eqs = Equation[extra; src.V.u ~ source; connect(src.n, gnd.g)]
    prev = src.p
    for k in 1:N
        push!(eqs, connect(prev, Rs[k].p), connect(Rs[k].n, Ls[k].p))
        push!(eqs, connect(Ls[k].n, Cs[k].p), connect(Cs[k].n, gnd.g))
        prev = Ls[k].n
    end
    systems = Any[src, gnd, Ls..., Cs..., Rs...]
    if term in (:R, :diode)
        @named Rt = Resistor(; R = Rt)
        push!(eqs, connect(prev, Rt.p), connect(Rt.n, gnd.g))
        push!(systems, Rt)
    end
    if term == :cubic
        @named nl = CubicConductor()
        push!(eqs, connect(prev, nl.p), connect(nl.n, gnd.g))
        push!(systems, nl)
    elseif term == :diode
        @named Dp = Diode(; Is = 1.0e-6, n = 1)
        push!(eqs, connect(prev, Dp.p), connect(Dp.n, gnd.g))
        push!(systems, Dp)
    end
    push!(eqs, y ~ Cs[N].v)
    return System(eqs, t; systems, name = :ladder)
end

compiled(N; kw...) = mtkcompile(ladder(N; kw...); inputs = [u], outputs = [y])
flat(N; kw...) = complete(ladder(N; kw...))

"Transfer function `C (sE - A)^{-1} B + D`, densely (tests only, small models)."
transfer(E, A, B, C, D, s) = C * ((s * Matrix(E) - Matrix(A)) \ Matrix(B)) + Matrix(D)

"Closed-form transfer function of the ladder from its chain (ABCD) matrices; `R` may vary per section."
function ladder_transfer(N, s; R = 1 / N, L = 1 / N, C = 1 / N, Rt = 1.0)
    T = Matrix{ComplexF64}(I, 2, 2)
    for k in 1:N
        Rk = R isa AbstractVector ? R[k] : R
        T = T * [1 (Rk + s * L); 0 1] * [1 0; s * C 1]
    end
    return 1 / (T[1, 1] + T[1, 2] / Rt)
end

const FREQS = (0.3im, 1.7im, 9.0im)

@testset "Residuals reproduced, sparse, no dense n x n (N = $N)" for N in (10, 1000)
    sys = compiled(N)
    ds = DescriptorForm(sys, [u], [y])
    E, A, B, C, Dm = ds()
    @test all(M -> M isa SparseMatrixCSC{Float64, Int}, (E, A, B, C, Dm))
    n = length(ds.unknowns)
    @test size(E) == size(A) == (length(ds.equations), n)
    @test size(B) == (length(ds.equations), 1) && size(C) == (1, n)
    ds()
    N == 1000 && @test (@allocated ds()) < 8 * n^2 / 10
    @test nnz(A) < 10n

    rng = Xoshiro(1)
    x = rand(rng, n)
    dx = rand(rng, n)
    uval = rand(rng)
    tt = rand(rng)
    p = ds.p
    subs = Dict{Any, Any}(t => tt, u => uval)
    for (j, xj) in enumerate(ds.unknowns)
        subs[xj] = x[j]
        subs[D(xj)] = dx[j]
    end
    for par in parameters(sys)
        isequal(par, unwrap(u)) && continue
        subs[par] = getp(sys, par)(p)
    end
    resid = [SymbolicUtils.unwrap_const(unwrap(substitute(eq.lhs - eq.rhs, subs))) for eq in ds.equations]
    @test norm(E * dx - A * x - B * [uval] - ds.g(tt) - resid, Inf) < 1.0e-12
end

@testset "Compiled and flattened agree; shuffled equations change only the row order" begin
    N = 10
    csys = compiled(N)
    fsys = flat(N)
    dc = DescriptorForm(csys, [u], [y])
    df = DescriptorForm(fsys, [u], [y])
    @test length(df.unknowns) > length(dc.unknowns)
    @test issubset(Set(dc.unknowns), Set(df.unknowns))
    @test descriptor_form(csys, [u], [y])() == dc()
    for s in FREQS
        @test transfer(dc()..., s) ≈ transfer(df()..., s) rtol = 1.0e-10
    end

    expanded = flatten(expand_connections(ladder(N)))
    eqs = equations(expanded)
    df = DescriptorForm(complete(expanded), [u], [y])
    shuffled = complete(@set expanded.eqs = eqs[randperm(Xoshiro(2), length(eqs))])
    dsh = DescriptorForm(shuffled, [u], [y])
    @test Set(string.(dsh.unknowns)) == Set(string.(df.unknowns))
    perm = [findfirst(==(u), string.(dsh.unknowns)) for u in string.(df.unknowns)]
    E1, A1, B1, C1, D1 = df()
    M2 = dsh()
    E2, A2, C2 = (M2[k][:, perm] for k in (1, 2, 4))
    B2, D2 = M2[3], M2[5]
    rows(E, A, B) = sortslices(Matrix([E A B]); dims = 1)
    @test rows(E1, A1, B1) == rows(E2, A2, B2)
    @test C1 == C2 && D1 == D2
end

@testset "Nonlinear element in the block is refused, naming the equation" begin
    fsys = flat(4; term = :cubic)
    nleq = only(filter(eq -> occursin("nl₊G", string(eq)), equations(expand_connections(fsys))))
    err = try
        DescriptorForm(fsys, [u], [y])
        nothing
    catch e
        e
    end
    @test err isa ArgumentError
    @test occursin(string(nleq), sprint(showerror, err))

    nlvars = Set(filter(x -> startswith(string(x), "nl₊"), unknowns(fsys)))
    linear = [x for x in unknowns(fsys) if !(x in nlvars)]
    ds = DescriptorForm(fsys, [u], [y]; unknowns = linear)
    E, A, B, C, Dm = ds()
    @test isempty(intersect(Set(ds.unknowns), nlvars))
    @test size(E, 2) == length(ds.unknowns)
    @test !any(eq -> occursin("nl₊", string(eq)), ds.equations)
end

@testset "Singular E is returned as is" begin
    fsys = flat(10)
    ds = DescriptorForm(fsys, [u], [y])
    E, A, = ds()
    @test E isa SparseMatrixCSC
    @test size(E, 1) == size(E, 2) == length(ds.equations)
    @test rank(Matrix(E)) < size(E, 1)
    @test rank(Matrix(E)) == 20
end

@testset "Parameter change honoured without rebuilding" begin
    for sys in (compiled(10), flat(10))
        ds = DescriptorForm(sys, [u], [y])
        E1, A1, B1, C1, D1 = ds()
        E2, A2, B2, C2, D2 = ds([sys.R1.R => 5.0])
        p = copy(ds.p)
        setp(sys, sys.R1.R)(p, 5.0)
        @test ds(p) == (E2, A2, B2, C2, D2)
        @test E1 == E2 && B1 == B2
        @test A1 != A2
        @test only(transfer(E2, A2, B2, C2, D2, 1.7im)) ≈
            ladder_transfer(10, 1.7im; R = [5.0; fill(0.1, 9)]) rtol = 1.0e-8
        @test ds() == (E1, A1, B1, C1, D1)
    end
end

@testset "Forcing goes to g: folded in when compiled, an algebraic row when flattened" begin
    N = 3
    @parameters p1 = 2.0 p2 = 0.5 w = 3.0
    @variables d(t) s(t)
    # compiled: tearing moves `d`, `s` and the source voltage to the observed equations
    csys = mtkcompile(ladder(N; source = s, extra = [d ~ p1 * p2, s ~ sin(w * t - d)]); outputs = [y])
    ds = DescriptorForm(csys, [], [y])
    @test !any(x -> occursin(r"^(d|s|src₊V₊u)\(t\)$", string(x)), ds.unknowns)
    @test size(ds()[3], 2) == 0
    for tt in (0.0, 0.4)
        # the source drives the first inductor, L1 * i1' = s - ..., with L1 = 1 / N
        @test count(!iszero, ds.g(tt)) == 1
        @test abs(sum(ds.g(tt))) ≈ N * abs(sin(3.0 * tt - 1.0))
        @test abs(sum(ds.g(tt, [csys.p1 => 4.0]))) ≈ N * abs(sin(3.0 * tt - 2.0))
    end
    # flattened: the source node stays an algebraic unknown whose row carries the forcing
    fsys = complete(ladder(N; source = s, extra = [s ~ sin(w * t)]))
    ds = DescriptorForm(fsys, [], [y])
    row = only(findall(!iszero, ds.g(0.4)))
    @test abs(ds.g(0.4)[row]) ≈ sin(1.2)
    @test iszero(ds()[1][row, :])
end

@testset "Explicit t forcing goes to g" begin
    @parameters a = 2.0 b = 1.0
    @variables x(t) = 0.0 z(t)
    @named sys = System([D(x) ~ -a * x + b * cos(t) + 1, 0 ~ z - x - t], t)
    sys = complete(sys)
    ds = DescriptorForm(sys, [], [z])
    E, A, B, C, Dm = ds()
    @test Matrix(E) == [1 0; 0 0]
    # the row of `0 ~ z - x - t` is `lhs - rhs = x - z + t`
    @test Matrix(A) == [-2 0; -1 1]
    @test ds.g(0.5) ≈ [cos(0.5) + 1, -0.5]
end

@testset "Small-signal form at a DC operating point agrees with linearize" begin
    N = 3
    R, Rt, Is = 1 / N, 1.0, 1.0e-6
    Vt = 1.380649e-23 * 300.15 / 1.602176634e-19 # the Diode's k T / q
    u0 = 0.8
    # DC: inductors short, capacitors open; the node voltage solves one scalar equation
    f(v) = (u0 - v) / (N * R) - v / Rt - Is * (exp(v / Vt) - 1)
    df(v) = -1 / (N * R) - 1 / Rt - Is / Vt * exp(v / Vt)
    v = 0.3
    for _ in 1:100
        v -= f(v) / df(v)
    end
    I0 = (u0 - v) / (N * R)
    sys = ladder(N; term = :diode)
    fsys = complete(sys)
    nodes = [u0 - k * R * I0 for k in 1:N]
    opstate = Dict{Any, Any}(u => u0)
    for k in 1:N
        opstate[getproperty(fsys, Symbol(:L, k)).i] = I0
        opstate[getproperty(fsys, Symbol(:C, k)).v] = nodes[k]
    end
    # the Diode has an initial value v = 0 that must be overridden
    opstate[fsys.Dp.v] = v
    lsys, csys, extras = linearize(sys, [u], [y]; op = opstate)
    # the operating point linearize settled on, for every unknown of its compiled system
    cop = Dict{Any, Any}(u => u0)
    merge!(cop, Dict(unknowns(csys) .=> extras.x))
    dsc = DescriptorForm(csys, [u], [y]; op = cop)
    @test !isempty(dsc.linearized)
    # and for every unknown of the uncompiled model
    vals = Dict{Any, Any}(unwrap(k) => val for (k, val) in cop)
    for par in parameters(csys)
        isequal(par, unwrap(u)) || (vals[par] = getp(csys, par)(dsc.p))
    end
    fop = Dict{Any, Any}(u => u0)
    for x in unknowns(fsys)
        isequal(x, unwrap(u)) && continue
        ex = substitute(ModelingToolkit.substitute_observed(csys, x), vals; fold = Val(true))
        fop[x] = SymbolicUtils.unwrap_const(unwrap(ex))
    end
    ds = DescriptorForm(fsys, [u], [y]; op = fop)
    @test length(ds.linearized) == 1
    for s in FREQS
        Hl = lsys.C * ((s * I - lsys.A) \ lsys.B) + lsys.D
        @test transfer(ds()..., s) ≈ Hl rtol = 1.0e-10
        @test transfer(dsc()..., s) ≈ Hl rtol = 1.0e-10
    end
    # without an operating point the diode is refused
    @test_throws ArgumentError DescriptorForm(fsys, [u], [y])
end

@testset "Frequency response from the sparse matrices matches the closed form" begin
    N = 10
    sys = compiled(N)
    E, A, B, C, Dm = DescriptorForm(sys, [u], [y])()
    for s in FREQS
        H = C * ((s * E - A) \ Vector(B[:, 1])) + Dm[:, 1]
        @test only(H) ≈ ladder_transfer(N, s) rtol = 1.0e-8
    end
end

@testset "Coefficients through bindings and indexed array parameters" begin
    @parameters a = 3.0 b = 2a
    @variables x(t) = 1.0
    @named sys = System([b * D(x) ~ -x], t)
    sys = complete(sys)
    ds = DescriptorForm(sys, [], [x])
    @test Matrix(ds()[1]) == [6.0;;]
    @test Matrix(ds([a => 4.0])[1]) == [8.0;;]

    @parameters arr[1:2] = [2.0, 3.0] i::Int = 2
    @named sys = System([D(x) ~ arr[1] * x + arr[2]], t)
    ds = DescriptorForm(complete(sys), [], [x])
    @test Matrix(ds()[2]) == [2.0;;] && ds.g(0.0) == [3.0]
    @test Matrix(ds([arr => [5.0, 7.0]])[2]) == [5.0;;] && ds.g(0.0, [arr => [5.0, 7.0]]) == [7.0]
    @named sym = System([D(x) ~ arr[i] * x], t)
    ds = DescriptorForm(complete(sym), [], [x])
    @test Matrix(ds()[2]) == [3.0;;] && Matrix(ds([i => 1])[2]) == [2.0;;]
end

@testset "Number types follow the values: no silent rounding" begin
    @variables x(t) = 1.0
    # defaults are stored as `MTKParameters` stores them, as for an `ODEProblem`; a wider
    # value passed to `ds(p)` widens the result
    @parameters p = 2.0
    @named sys = System([D(x) ~ (p - 2^53) * x], t)
    A = DescriptorForm(complete(sys), [], [x])([p => big(2)^53 + 1])[2]
    @test eltype(A) == BigFloat && Matrix(A) == [1;;]
    @named sq = System([D(x) ~ (x - 2^52)^2], t)
    @test Matrix(DescriptorForm(complete(sq), [], [x]; op = [x => (2^53 + 1) // 2])()[2]) == [1;;]
    @named bigc = System([D(x) ~ big"1e-400" * x], t)
    A = DescriptorForm(complete(bigc), [], [x])()[2]
    @test eltype(A) == BigFloat && A[1, 1] == big"1e-400"
end

@testset "Operating values are needed only for variables that remain" begin
    @variables x(t) = 1.0 y(t) = 1.0 z(t) = 1.0
    @named sys = System([D(x) ~ z^2 + y, D(z) ~ x, D(y) ~ -y], t)
    ds = DescriptorForm(complete(sys), [], [x]; op = [z => 3.0])
    E, A, = ds()
    zcol = findfirst(isequal(unwrap(z)), ds.unknowns)
    ycol = findfirst(isequal(unwrap(y)), ds.unknowns)
    row = only(ds.linearized)
    @test A[row, zcol] == 6.0 && A[row, ycol] == 1.0
    @test ds.g(0.0)[row] == -9.0
    # a coefficient of x' that depends on x is evaluated at op
    @named cap = System([(1 + x^2) * D(x) ~ -x], t)
    ds = DescriptorForm(complete(cap), [], [x]; op = Dict(x => 2.0))
    @test Matrix(ds()[1]) == [5.0;;] && Matrix(ds()[2]) == [-1.0;;] && ds.g(0.0) == [0.0]
end

# a registered function without a derivative rule
cube(x) = x^3
@register_symbolic cube(x)

"The message of the exception thrown by `f()`, or `\"\"` if it throws none."
function errmsg(f)
    try
        f()
    catch e
        e isa Union{ArgumentError, SystemCompatibilityError} && return sprint(showerror, e)
        rethrow()
    end
    return ""
end

@testset "Affinity, input operating values, block rows and array operating values" begin
    @variables x(t) = 1.0 z(t) = 1.0 w(t)[1:2] = [1.0, 1.0] v(t) = 3.0 [input = true]
    # sign differentiates to zero, but is not affine; with op the Taylor constant keeps it
    @named sgn = System([D(x) ~ x + sign(x), D(z) ~ z], t)
    @test occursin("not affine", errmsg(() -> DescriptorForm(complete(sgn), [], [x])))
    ds = DescriptorForm(complete(sgn), [], [x]; op = [x => 2.0])
    row = only(ds.linearized)
    @test ds()[2][row, findfirst(isequal(unwrap(x)), ds.unknowns)] == 1.0 && ds.g(0.0)[row] == 1.0
    @test occursin("not affine", errmsg(() -> DescriptorForm(complete(sgn), [], [sign(x) - sign(z)])))
    # an equation reading `z` through `sign` is outside the block `[x]`
    @named blk = System([D(x) ~ x + sign(z), D(z) ~ z], t)
    @test isempty(DescriptorForm(complete(blk), [], [x]; unknowns = [x]).equations)
    # an input missing from op is zero, not its initial value
    @named sq = System([D(x) ~ v^2], t)
    for sys in (complete(sq), mtkcompile(sq; inputs = [v]))
        ds = DescriptorForm(sys, [v], [x]; op = [x => 1.0])
        @test Matrix(ds()[3]) == [0;;] && ds.g(0.0) == [0.0]
    end
    # a missing derivative rule throws; a nonlinear term in x' is refused even with op
    @named cub = System([D(x) ~ cube(x)], t)
    @test_throws Exception DescriptorForm(complete(cub), [], [x]; op = [x => 1.0])
    @named sd = System([D(x) ~ x + sign(D(x))], t)
    @test occursin("affine in the derivatives", errmsg(() -> DescriptorForm(complete(sd), [], [x]; op = [x => 1.0])))
    # a state whose initial value is an omitted input starts from the zero input
    @named ic = System([D(x) ~ x^2 + v], t; initial_conditions = [x => v])
    @test all(iszero, DescriptorForm(complete(ic), [v], [x]; op = Dict()).op)
    # integers: overrides that Float64 would round are refused, operating values are floats
    @parameters p = 2.0
    @named bigp = System([D(x) ~ (p - 2^53) * x], t)
    ds = DescriptorForm(complete(bigp), [], [x])
    @test occursin(string(2^53 + 1), errmsg(() -> ds([p => 2^53 + 1])))
    @named cb = System([D(x) ~ x^3], t)
    ds = DescriptorForm(complete(cb), [], [x]; op = [x => 10^10])
    @test Matrix(ds()[2]) == [3.0e20;;] && ds.g(0.0) == [-2.0e30]
    # a whole-array operating value for scalarized states
    @named arr = System([D(w[1]) ~ w[1]^2, D(w[2]) ~ w[2]^2], t)
    ds = DescriptorForm(complete(arr), [], [w[1]]; op = [w => [3.0, 4.0]])
    @test sort(nonzeros(ds()[2])) == [6.0, 8.0]
end


@testset "Refusals name the offending item" begin
    @variables x(t) = 1.0 z(t) w(t)[1:2] [input = true] v(t) [input = true]
    @parameters a = 3.0 c = 3a
    # jumps (a Poisson process compiled to a jump), noise, events, no independent variable
    @poissonians dN(2.0)
    @brownians B
    @named poisson = System([D(x) ~ -x + dN], t)
    @named noisy = System([D(x) ~ -x], t; noise_eqs = [1.0])
    @named event = System([D(x) ~ -x], t; discrete_events = [[1.0] => [x ~ Pre(x) + 1]])
    @named static = System([0 ~ a * z - 1])
    @named plain = System([D(x) ~ -x], t)
    @test occursin("split", errmsg(() -> DescriptorForm(complete(plain; split = false), [], [x])))
    for (sys, word) in ((mtkcompile(poisson), "jumps"), (complete(noisy), "noise"), (complete(event), "events"), (complete(static), "time-dependent"))
        @test occursin(word, errmsg(() -> DescriptorForm(sys, [], [])))
    end
    # inputs: arrays and their elements, duplicates, parameters, observed variables
    @named arr = System([D(x) ~ w[1]^2 + w[2]], t)
    for wi in (w, w[1])
        @test occursin(r"refused: .*w\(t\)", errmsg(() -> DescriptorForm(complete(arr), [wi], [x])))
    end
    @named fed = System([D(x) ~ x + v + c], t)
    for inp in ([v, v], [a], [c])
        @test occursin("refused: $(inp[1])", errmsg(() -> DescriptorForm(complete(fed), inp, [x])))
    end
    @named obs = System([z ~ v, D(x) ~ z], t)
    @test occursin("refused: z", errmsg(() -> DescriptorForm(mtkcompile(obs; inputs = [v]), [z], [x])))
    # operators other than D(x) and symbols that are not unknowns, inputs or parameters
    k = ShiftIndex(t)
    @variables xd(..) = 1.0
    @named shifted = System([x(k) ~ 0.5x(k - 1)], t)
    @test occursin("operators", errmsg(() -> DescriptorForm(complete(shifted), [], [])))
    for (rhs, bad) in ((Pre(x) - x, Pre(x)), (D(v) - x, D(v)), (D(a) - x, D(a)), (xd(t - 1), xd(t - 1)), (B - x, B))
        @named sys = System([D(x) ~ rhs + v], t)
        @test occursin(string(bad), errmsg(() -> DescriptorForm(complete(sys), [v], [x])))
    end
    @named second = System([D(D(x)) ~ -x], t)
    @test occursin("operators", errmsg(() -> DescriptorForm(complete(second), [], [])))
    # coefficients in t, coefficients of x' in x', derivatives in op
    @parameters arr[1:2] = [2.0, 3.0]
    for rhs in (-t * x, arr[ifelse(t < 1, 1, 2)] * x)
        @named tv = System([D(x) ~ rhs], t)
        @test occursin("depends on t", errmsg(() -> DescriptorForm(complete(tv), [], [x])))
    end
    @named dsq = System([D(x) ~ x^2 + D(x)^2], t)
    @test occursin("affine in the derivatives", errmsg(() -> DescriptorForm(complete(dsq), [], [x]; op = [x => 2.0])))
    @named sq = System([D(x) ~ x^2], t)
    for op in ([x => 2.0, D(x) => 1.0], Dict(x => 2.0, D(x) => 1.0))
        @test occursin("takes no derivatives", errmsg(() -> DescriptorForm(complete(sq), [], [x]; op)))
    end
    # outputs: a coefficient in t, an undeclared variable, a constant remainder, x'
    @variables q(t)
    for out in (t * x, x + q, x + 1, D(x))
        @test occursin("output $out", errmsg(() -> DescriptorForm(complete(sq), [], [out]; op = [x => 2.0])))
    end
end

@testset "DescriptorTransfer: both paths agree with a sparse solve; auto picks by size and E" begin
    sparse_solve(E, A, B, C, Dm, s) = C * ((s * E - A) \ Matrix(B)) + Dm
    freqs = (FREQS..., 0.5 + 2.0im, -0.2 + 0.0im)
    for (N, auto) in ((10, UpperHessenberg), (ModelingToolkit.HESSENBERG_MAX ÷ 2 + 1, SparseMatrixCSC))
        sys = compiled(N)
        ds = DescriptorForm(sys, [u], [y])
        @test ds()[1] == I
        @test DescriptorTransfer(ds).A isa auto
        for p in (nothing, [sys.R1.R => 5.0])
            Gh = DescriptorTransfer(ds, p; method = :hessenberg)
            Gs = DescriptorTransfer(ds, p; method = :sparse)
            @test Gh.A isa UpperHessenberg && Gs.A isa SparseMatrixCSC
            for s in freqs
                ref = sparse_solve(ds(p)..., s)
                @test Gh(s) ≈ ref rtol = 1.0e-10
                @test Gs(s) ≈ ref rtol = 1.0e-10
            end
        end
    end
    # integer and rational s, unsigned included, give the float result
    ds = DescriptorForm(compiled(10), [u], [y])
    for method in (:hessenberg, :sparse)
        G = DescriptorTransfer(ds; method)
        @test !(G(2.0) ≈ G(-2.0))
        for s in (UInt(2), 2, Int8(2), 2 // 1)
            @test G(s) ≈ G(2.0) rtol = 1.0e-14
        end
    end
    # a dense A takes the Hessenberg path above the size threshold
    n = 2 * ModelingToolkit.HESSENBERG_MAX
    rng = Xoshiro(3)
    M = (sparse(1.0I, n, n), sparse(randn(rng, n, n)), sparse(randn(rng, n, 2)), sparse(randn(rng, 3, n)), sparse(randn(rng, 3, 2)))
    Ga = ModelingToolkit.descriptor_transfer(M..., :auto)
    @test Ga.A isa UpperHessenberg
    @test Ga(0.7im) ≈ ModelingToolkit.descriptor_transfer(M..., :sparse)(0.7im) rtol = 1.0e-10
    # singular E: auto and :sparse take the sparse path, :hessenberg is refused
    ds = DescriptorForm(flat(4), [u], [y])
    @test DescriptorTransfer(ds).A isa SparseMatrixCSC
    for s in freqs
        @test only(DescriptorTransfer(ds)(s)) ≈ ladder_transfer(4, s) rtol = 1.0e-10
    end
    @test occursin("requires E = I", errmsg(() -> DescriptorTransfer(ds; method = :hessenberg)))
    @test occursin("`method` must be", errmsg(() -> DescriptorTransfer(ds; method = :dense)))
    # a block with fewer equations than unknowns, no unknowns, and BigFloat coefficients
    @variables x(t) = 0.0 z(t) = 0.0 w(t) = 0.0
    @named blk = System([D(x) ~ u, D(z) ~ w, D(w) ~ u], t)
    ds = DescriptorForm(complete(blk), [u], [z]; unknowns = [x, z])
    @test occursin("1 equations and 2 unknowns", errmsg(() -> DescriptorTransfer(ds)))
    @named ff = System([y ~ 2u], t)
    ds = DescriptorForm(mtkcompile(ff; inputs = [u], outputs = [y]), [u], [y])
    @test DescriptorTransfer(ds)(1im) == DescriptorTransfer(ds; method = :hessenberg)(1im) == [2;;]
    @parameters a = 1.0
    @named lag = System([D(x) ~ -a * x + u], t)
    ds = DescriptorForm(complete(lag), [u], [x])
    @test DescriptorTransfer(ds, [a => big"1.0"])(1im) ≈ [0.5 - 0.5im;;]
    @test occursin("BigFloat", errmsg(() -> DescriptorTransfer(ds, [a => big"1.0"]; method = :hessenberg)))
end

@testset "descriptor_system agrees with DescriptorTransfer, sparse and dense (chess)" begin
    reldiff(a, b) = maximum(abs, a - b) / maximum(abs, b)
    ws = [0.1, 1.0, 7.5]
    for (name, sys) in (("compiled ladder, E = I", compiled(10)), ("flattened ladder, singular E", flat(4)))
        ds = DescriptorForm(sys, [u], [y])
        G = DescriptorTransfer(ds)
        @test G.A isa (ds()[1] == I ? UpperHessenberg : SparseMatrixCSC)
        dsys = descriptor_system(ds)
        full = DescriptorSystems.dss2full(dsys)
        @test dsys isa DescriptorSystems.SparseDescriptorStateSpace
        err = 0.0
        for M in (dsys, full)
            for s in (FREQS..., 0.5 + 2.0im)
                err = max(err, reldiff(DescriptorSystems.evalfr(M, s), G(s)))
            end
            H = DescriptorSystems.freqresp(M, ws)
            err = max(err, maximum(reldiff(H[:, :, k], G(im * w)) for (k, w) in enumerate(ws)))
        end
        println("descriptor_system vs DescriptorTransfer, $name: max relative difference $err")
        @test err < 1.0e-10
    end
    @variables x(t) = 0.0 z(t) = 0.0 w(t) = 0.0
    @named blk = System([D(x) ~ u, D(z) ~ w, D(w) ~ u], t)
    ds = DescriptorForm(complete(blk), [u], [z]; unknowns = [x, z])
    @test occursin("1 equations and 2 unknowns", errmsg(() -> descriptor_system(ds)))
end
