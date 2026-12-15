using ModelingToolkit, ModelingToolkitStandardLibrary, LinearSolve, Test
using ModelingToolkit: t_nounits as t, D_nounits as D
using ModelingToolkitStandardLibrary.Electrical
using ModelingToolkitStandardLibrary.Electrical: OnePort
using SparseArrays, LinearAlgebra, Random
using Setfield: @set
using SymbolicIndexingInterface: getp, setp
using Symbolics: unwrap
import SymbolicUtils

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
    ds = descriptor_form(sys, [u], [y])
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
    dc = descriptor_form(csys, [u], [y])
    df = descriptor_form(fsys, [u], [y])
    @test length(df.unknowns) > length(dc.unknowns)
    @test issubset(Set(dc.unknowns), Set(df.unknowns))
    for s in FREQS
        @test transfer(dc()..., s) ≈ transfer(df()..., s) rtol = 1.0e-10
    end

    expanded = flatten(expand_connections(ladder(N)))
    eqs = equations(expanded)
    df = descriptor_form(complete(expanded), [u], [y])
    shuffled = complete(@set expanded.eqs = eqs[randperm(Xoshiro(2), length(eqs))])
    dsh = descriptor_form(shuffled, [u], [y])
    @test Set(string.(dsh.unknowns)) == Set(string.(df.unknowns))
    perm = indexin(string.(df.unknowns), string.(dsh.unknowns))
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
        descriptor_form(fsys, [u], [y])
        nothing
    catch e
        e
    end
    @test err isa ArgumentError
    @test occursin(string(nleq), sprint(showerror, err))

    nlvars = Set(filter(x -> startswith(string(x), "nl₊"), unknowns(fsys)))
    linear = [x for x in unknowns(fsys) if !(x in nlvars)]
    ds = descriptor_form(fsys, [u], [y]; unknowns = linear)
    E, A, B, C, Dm = ds()
    @test isempty(intersect(Set(ds.unknowns), nlvars))
    @test size(E, 2) == length(ds.unknowns)
    @test !any(eq -> occursin("nl₊", string(eq)), ds.equations)
end

@testset "Singular E is returned as is" begin
    fsys = flat(10)
    ds = descriptor_form(fsys, [u], [y])
    E, A, = ds()
    @test E isa SparseMatrixCSC
    @test size(E, 1) == size(E, 2) == length(ds.equations)
    @test rank(Matrix(E)) < size(E, 1)
    @test rank(Matrix(E)) == 20
end

@testset "Parameter change honoured without rebuilding" begin
    for sys in (compiled(10), flat(10))
        ds = descriptor_form(sys, [u], [y])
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

@testset "Forcing unknowns are eliminated into g and reported" begin
    N = 3
    @parameters p1 = 2.0 p2 = 0.5 w = 3.0
    @variables d(t) s(t)
    fsys = complete(ladder(N; source = s, extra = [d ~ p1 * p2, s ~ sin(w * t - d)]))
    ds = descriptor_form(fsys, [], [y])
    forcedvars = Set(eq.lhs for eq in ds.forcing)
    @test unwrap(fsys.d) in forcedvars
    @test unwrap(fsys.s) in forcedvars
    @test unwrap(fsys.src.V.u) in forcedvars
    @test !any(in(forcedvars), ds.unknowns)
    @test size(ds()[3], 2) == 0
    for tt in (0.0, 0.4)
        g = ds.g(tt)
        @test count(!iszero, g) == 1
        @test abs(sum(g)) ≈ abs(sin(3.0 * tt - 1.0))
        @test abs(sum(ds.g(tt, [fsys.p1 => 4.0]))) ≈ abs(sin(3.0 * tt - 2.0))
    end
    # the forcing drives the block like the input does
    dsu = descriptor_form(flat(N), [u], [y])
    @test length(ds.unknowns) < length(dsu.unknowns)
end

@testset "Explicit t forcing goes to g" begin
    @parameters a = 2.0 b = 1.0
    @variables x(t) = 0.0 z(t)
    @named sys = System([D(x) ~ -a * x + b * cos(t) + 1, 0 ~ z - x - t], t)
    sys = complete(sys)
    ds = descriptor_form(sys, [], [z])
    E, A, B, C, Dm = ds()
    @test Matrix(E) == [1 0; 0 0]
    # the row of `0 ~ z - x - t` is `lhs - rhs = x - z + t`
    @test Matrix(A) == [-2 0; -1 1]
    @test ds.g(0.5) ≈ [cos(0.5) + 1, -0.5]
    # a coefficient in t is not forcing: refused
    @named tv = System([D(x) ~ -t * x, 0 ~ z - x], t)
    @test_throws ArgumentError descriptor_form(complete(tv), [], [z])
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
    dsc = descriptor_form(csys, [u], [y]; op = cop)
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
    ds = descriptor_form(fsys, [u], [y]; op = fop)
    @test length(ds.linearized) == 1
    for s in FREQS
        Hl = lsys.C * ((s * I - lsys.A) \ lsys.B) + lsys.D
        @test transfer(ds()..., s) ≈ Hl rtol = 1.0e-10
        @test transfer(dsc()..., s) ≈ Hl rtol = 1.0e-10
    end
    # without an operating point the diode is refused
    @test_throws ArgumentError descriptor_form(fsys, [u], [y])
end

@testset "Frequency response from the sparse matrices matches the closed form" begin
    N = 10
    sys = compiled(N)
    E, A, B, C, Dm = descriptor_form(sys, [u], [y])()
    for s in FREQS
        H = C * ((s * E - A) \ Vector(B[:, 1])) + Dm[:, 1]
        @test only(H) ≈ ladder_transfer(N, s) rtol = 1.0e-8
    end
end

@testset "Output coefficient in t is refused, naming the output" begin
    @variables x(t) = 1.0
    @named sys = System([D(x) ~ -x], t)
    sys = complete(sys)
    err = try
        descriptor_form(sys, [], [t * x])
        nothing
    catch e
        e
    end
    @test err isa ArgumentError
    @test occursin("output", sprint(showerror, err))
    @test occursin(string(t * x), sprint(showerror, err))
end

@testset "An unknown with a parameter pivot is kept, not eliminated" begin
    @parameters p = 1.0
    @variables x(t) = 0.0 z(t)
    @named sys = System([p * z ~ 0, D(x) ~ z], t)
    sys = complete(sys)
    ds = descriptor_form(sys, [], [x])
    @test isempty(ds.forcing)
    @test Set(string.(ds.unknowns)) == Set(string.([x, z]))
    # with p = 0 the equation p * z ~ 0 no longer fixes z, and the form says so
    rowz = findfirst(eq -> occursin("p", string(eq)), ds.equations)
    colz = findfirst(v -> isequal(v, unwrap(z)), ds.unknowns)
    @test ds()[2][rowz, colz] == -1.0
    @test ds([p => 0.0])[2][rowz, colz] == 0.0
end

@testset "Indexed array parameters" begin
    @parameters a[1:2] = [2.0, 3.0]
    @variables x(t) = 0.0
    @named sys = System([D(x) ~ a[1] * x + a[2]], t)
    sys = complete(sys)
    ds = descriptor_form(sys, [], [x])
    E, A, = ds()
    @test Matrix(A) == [2.0;;]
    @test ds.g(0.0) == [3.0]
    @test Matrix(ds([a => [5.0, 7.0]])[2]) == [5.0;;]
end

@testset "A system completed with split = false is refused clearly" begin
    @variables x(t) = 0.0
    @named sys = System([D(x) ~ -x], t)
    err = try
        descriptor_form(complete(sys; split = false), [], [x])
        nothing
    catch e
        e
    end
    @test err isa ArgumentError
    @test occursin("split", sprint(showerror, err))
end

@testset "Nonlinear in a derivative is refused even with op; derivatives in op are refused" begin
    @variables x(t)
    @named sys = System([D(x) ~ x^2 + D(x)^2], t)
    sys = complete(sys)
    err = try
        descriptor_form(sys, [], [x]; op = Dict(x => 2.0))
        nothing
    catch e
        e
    end
    @test err isa ArgumentError
    @test occursin("derivative", sprint(showerror, err))
    # linearisation is at x' = 0, so an operating value of a derivative is refused
    @named lin = System([D(x) ~ x^2], t)
    lin = complete(lin)
    @test_throws ArgumentError descriptor_form(lin, [], [x]; op = Dict(x => 2.0, D(x) => 3.0))
    # a coefficient of x' that depends on x is evaluated at op
    @named cap = System([(1 + x^2) * D(x) ~ -x], t)
    cap = complete(cap)
    ds = descriptor_form(cap, [], [x]; op = Dict(x => 2.0))
    E, A, = ds()
    @test Matrix(E) == [5.0;;]
    @test Matrix(A) == [-1.0;;]
    @test ds.g(0.0) == [0.0]
end

@testset "Dependencies are recomputed after forcing substitution" begin
    @variables x(t) y(t) z(t)
    @named sys = System([z ~ 0, D(x) ~ x + z * y, D(y) ~ y^2], t)
    sys = complete(sys)
    ds = descriptor_form(sys, [], [x]; unknowns = [x])
    @test length(ds.equations) == 1
    E, A, = ds()
    @test Matrix(E) == [1.0;;] && Matrix(A) == [1.0;;]
end

@testset "Input derivatives and higher derivatives are refused" begin
    @variables x(t) w(t) [input = true]
    @named sys = System([D(x) ~ x + D(w)], t)
    sys = complete(sys)
    for op in (nothing, Dict(x => 2.0))
        err = try
            descriptor_form(sys, [w], [x]; op)
            nothing
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin(string(D(w)), sprint(showerror, err))
    end
    @named plain = System([D(x) ~ x + w], t)
    plain = complete(plain)
    for op in (nothing, Dict(x => 2.0))
        @test_throws ArgumentError descriptor_form(plain, [w], [x + D(w)]; op)
    end
    @named second = System([D(D(x)) ~ -x], t)
    @test_throws ArgumentError descriptor_form(complete(second), [], [x])
end

@testset "Parameters reached only through bindings" begin
    @parameters a = 3.0 b = 2a
    @variables x(t) = 1.0
    @named sys = System([b * D(x) ~ -x], t)
    sys = complete(sys)
    ds = descriptor_form(sys, [], [x])
    @test Matrix(ds()[1]) == [6.0;;]
    @test Matrix(ds([a => 4.0])[1]) == [8.0;;]
end

@testset "A time-independent system is refused clearly" begin
    @parameters a = 2.0
    @variables q r
    @named sys = System([a * q ~ r, r ~ q + 1])
    err = try
        descriptor_form(complete(sys), [], [q])
        nothing
    catch e
        e
    end
    @test err isa ArgumentError
    @test occursin("time", sprint(showerror, err))
end

@testset "Shifts and Pre are refused, not read as the variable" begin
    k = ShiftIndex(t)
    @variables x(t) = 1.0
    @named shifted = System([x(k) ~ 0.5x(k - 1)], t)
    err = try
        descriptor_form(complete(shifted), [], [])
        nothing
    catch e
        e
    end
    @test err isa ArgumentError
    @test occursin("operators", sprint(showerror, err))
    @named pre = System([D(x) ~ -x + Pre(x)], t)
    @test_throws ArgumentError descriptor_form(complete(pre), [], [x])
end

@testset "Unsupported operators are refused before any row filtering" begin
    @parameters p = 2.0
    @variables x(t) = 1.0
    for rhs in (D(p) - x, D(x^2) - x, ModelingToolkit.SampleTime() - x)
        @named sys = System([D(x) ~ rhs], t)
        err = try
            descriptor_form(complete(sys), [], [x])
            nothing
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin("operators", sprint(showerror, err))
    end
end

@testset "Derivative operating points are refused whatever the container of op" begin
    @variables x(t) = 1.0
    @named sys = System([D(x) ~ x^2], t)
    sys = complete(sys)
    for op in ([x => 2.0, D(x) => 1.0], Dict(x => 2.0, D(x) => 1.0), (x => 2.0, D(x) => 1.0))
        @test_throws ArgumentError descriptor_form(sys, [], [x]; op)
    end
    ds = descriptor_form(sys, [], [x]; op = [x => 2.0])
    @test Matrix(ds()[2]) == [4.0;;]
end

@testset "Symbols that would reach code generation undeclared are refused" begin
    @variables x(t) = 1.0
    # a delayed state
    @variables xd(..) = 1.0
    @named delayed = System([D(xd(t)) ~ xd(t - 1)], t)
    err = try
        descriptor_form(complete(delayed), [], [xd(t)])
        nothing
    catch e
        e
    end
    @test err isa ArgumentError
    @test occursin("not an unknown, input or parameter", sprint(showerror, err))
    # a Jacobian through a callable parameter
    @parameters (f::Function)(..) = sin
    @named callable = System([D(x) ~ f(x) + x], t)
    @test_throws ArgumentError descriptor_form(complete(callable), [], [x]; op = [x => 2.0])
    # an output depending on a variable outside the system
    @variables w(t)
    @named plain = System([D(x) ~ -x], t)
    err = try
        descriptor_form(complete(plain), [], [w * x])
        nothing
    catch e
        e
    end
    @test err isa ArgumentError
    @test occursin("not an unknown, input or parameter", sprint(showerror, err))
end

@testset "Operating values are needed only for variables that remain" begin
    @variables x(t) = 1.0 y(t) = 1.0 z(t) = 1.0
    @named sys = System([D(x) ~ z^2 + y, D(z) ~ x, D(y) ~ -y], t)
    ds = descriptor_form(complete(sys), [], [x]; op = [z => 3.0])
    E, A, = ds()
    iz = findfirst(isequal(unwrap(z)), ds.unknowns)
    iy = findfirst(isequal(unwrap(y)), ds.unknowns)
    row = only(ds.linearized)
    @test A[row, iz] == 6.0 && A[row, iy] == 1.0
    @test ds.g(0.0)[row] == -9.0
end

# a registered function without a derivative rule
stimulus(tt) = sin(tt)
@register_symbolic stimulus(tt)

"The message of the `ArgumentError` thrown by `f()`, or `\"\"` if it throws none."
function argerror(f)
    try
        f()
    catch e
        e isa ArgumentError && return sprint(showerror, e)
        rethrow()
    end
    return ""
end

@testset "Narrowed API: refusals name the offending item" begin
    @variables x(t) = 1.0 z(t) w(t)[1:2] [input = true] v(t) [input = true]
    @parameters a = 3.0 b = 2a c = 3b
    # array inputs and their elements, compiled or not
    @named arr = System([D(x) ~ w[1]^2 + w[2]], t)
    for wi in (w, w[1])
        @test occursin("array", argerror(() -> descriptor_form(complete(arr), [wi], [x])))
    end
    carr = mtkcompile(arr; inputs = [w], outputs = [x])
    @test occursin("array", argerror(() -> descriptor_form(carr, [w], [x]; op = [w[1] => 3.0, w[2] => 4.0])))
    # parameter inputs, bound or not
    @named bound = System([c ~ D(x)], t)
    for p in (a, c)
        msg = argerror(() -> descriptor_form(complete(bound), [p], [x]))
        @test occursin("parameter", msg) && occursin(string(p), msg)
    end
    # an observed variable named as an input
    @named obs = System([z ~ v, D(x) ~ z], t)
    cobs = mtkcompile(obs; inputs = [v], outputs = [x])
    @test occursin(string(z), argerror(() -> descriptor_form(cobs, [z], [x]; op = [v => 2.0])))
    # array indices that are not integer literals
    @parameters arr2[1:2] = [2.0, 3.0] i::Int = 2
    for coeff in (arr2[ifelse(t < 1, 1, 2)], arr2[i])
        @named idx = System([D(x) ~ coeff * x], t)
        @test occursin("index", argerror(() -> descriptor_form(complete(idx), [], [x])))
    end
    # array operating values, of any length
    @named sq = System([D(x) ~ x^2], t)
    for val in ([3.0], [3.0, 4.0])
        @test occursin("op", argerror(() -> descriptor_form(complete(sq), [], [x]; op = [x => val])))
    end
    # a delayed state, even in an equation that would otherwise be eliminated as forcing
    @variables xd(..) = 1.0
    @named delayed = System([D(xd(t)) ~ -xd(t), z ~ xd(t - 1)], t)
    @test occursin("z(t) ~ xd(", argerror(() -> descriptor_form(complete(delayed), [], [xd(t)])))
    # an undeclared variable in a nonlinear output, which the Jacobian would drop
    @variables q(t)
    @test occursin(string(q), argerror(() -> descriptor_form(complete(sq), [], [x^2 + q]; op = [x => 3.0])))
    # coefficients that are not Float64
    @parameters p = 2.0
    @named bigc = System([D(x) ~ big"1e-400" * x + p], t)
    @test occursin("BigFloat", argerror(() -> descriptor_form(complete(bigc), [], [x])))
    @test occursin("op", argerror(() -> descriptor_form(complete(sq), [], [x]; op = [x => big"3.0"])))
    # parameter overrides and integers that Float64 does not represent exactly
    @named lin = System([D(x) ~ p * x + p], t)
    ds = descriptor_form(complete(lin), [], [x])
    for val in (big"1e-400", big"1e400")
        @test occursin("Float64", argerror(() -> ds([p => val])))
        @test occursin("Float64", argerror(() -> ds.g(1.0, [p => val])))
    end
    @named shifted = System([D(x) ~ (x - 2^53)^2], t)
    @test occursin("op", argerror(() -> descriptor_form(complete(shifted), [], [x]; op = [x => 2^53 + 1])))
    # a forcing substitution that brings in a derivative the form cannot hold
    @named stim = System([z ~ stimulus(t), D(x) ~ D(z) - x], t)
    @test occursin("forcing", argerror(() -> descriptor_form(complete(stim), [], [x])))
    # stochastic systems
    @brownians B
    @named noisy = System([D(x) ~ -x], t; noise_eqs = [1.0])
    @named brown = System([D(x) ~ -x + B], t)
    for sys in (noisy, brown)
        @test occursin("stochastic", argerror(() -> descriptor_form(complete(sys), [], [x])))
    end
    # duplicate inputs
    @named fed = System([D(x) ~ x + v], t)
    @test occursin("more than once", argerror(() -> descriptor_form(complete(fed), [v, v], [x])))
end
