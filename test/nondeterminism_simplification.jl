using ModelingToolkit, OrdinaryDiffEq
using ModelingToolkit: t_nounits as t, D_nounits as D, IfLifting, parameter_index,
    continuous_events
using ModelingToolkitBase: canonical_sort, conditions
using Symbolics: unwrap
using Test
import Symbolics

# Types created anew on every compile have `objectid`-based hashes. Repeated compilation
# with GC pressure exposes any `Dict`/`Set` iteration order that reaches the output.
const NRUNS = 150

function ndistinct(build, dump)
    seen = Set{String}()
    for _ in 1:NRUNS
        push!(seen, dump(build()))
        GC.gc(true)
    end
    return length(seen)
end

@testset "Deterministic nonnumeric parameter buffer layout" begin
    function build()
        @variables x(t) = 1.0
        @parameters k = 1.0
        ps = ModelingToolkit.SymbolicParam[k]
        for i in 1:6
            nm = gensym(:NN)
            FT = @eval Main (
                struct $nm end;
                $nm
            )
            p = ModelingToolkit.toparam(unwrap(Symbolics.variable(Symbol(:nn, i); T = FT)))
            push!(ps, ModelingToolkit.setdefault(p, FT.instance))
        end
        return mtkcompile(System([D(x) ~ -k * x], t, [x], ps; name = :sys))
    end
    function slots(ss)
        ps = sort(parameters(ss); by = string)
        return [string(p) => parameter_index(ss, p).idx for p in ps]
    end
    ss = build()
    @test slots(ss)[2:end] == ["nn$i" => (i, 1) for i in 1:6]
    @test ndistinct(build, string ∘ slots) == 1
end

@testset "Deterministic if-lifting" begin
    function build()
        @variables x1(t) = 0.1 x2(t) = 0.2 x3(t) = 0.3 x4(t) = 0.4
        @parameters a = 1.0 b = 2.0 c = 3.0
        eqs = [
            D(x1) ~ ifelse(x2 < 0.5, a * x2, -a * x2) + ifelse(x3 > 0.1, 0.1, -0.1)
            D(x2) ~ ifelse(x1 < 0.0, b, -b) + ifelse(x4 < x3, 1.0, 2.0)
            D(x3) ~ ifelse(x2 < x1, c * x1, c * x4) - ifelse(x4 > 0.2, x3, -x3)
            D(x4) ~ ifelse(x3 < 0.3, x1, x2) + ifelse(x1 > x4, 0.5, -0.5)
        ]
        return mtkcompile(System(eqs, t; name = :top); additional_passes = [IfLifting])
    end
    function dump(ss)
        io = IOBuffer()
        for sec in (equations, unknowns, parameters, observed)
            foreach(e -> println(io, e), sec(ss))
        end
        foreach(cb -> println(io, conditions(cb)), continuous_events(ss))
        return String(take!(io))
    end
    @test ndistinct(build, dump) == 1
end

@testset "Deterministic if-lifting of commutative operands" begin
    function callback_layout(combine)
        @variables x(t)
        ps = map(1:6) do i
            name = gensym(:ConditionParameter)
            T = @eval Main (
                struct $name <: Real end;
                $name
            )
            return ModelingToolkit.toparam(unwrap(Symbolics.variable(Symbol(:p, i); T)))
        end
        rhs = combine(ifelse(x < p + i, x, -x) for (i, p) in enumerate(ps))
        @named sys = System([D(x) ~ rhs], t, [x], ps)
        ss = mtkcompile(sys; additional_passes = [IfLifting])
        return [
            string(only(conditions(cb))) => string(only(cb.affect.modified))
                for cb in continuous_events(ss)
        ]
    end

    @testset "$combine" for combine in (sum, prod)
        expected = callback_layout(combine)
        @test length(unique(first.(expected))) == 6
        @test sort(last.(expected)) == ["ifelse_cond_$i(t)" for i in 1:6]
        layouts = [callback_layout(combine) for _ in 1:16]
        @test length(unique([expected; layouts...])) == 6
        @test all(==(expected), layouts)
    end
end

@testset "Condition variables do not capture user variables" begin
    @variables x(t)
    @discretes ifelse_cond_1(t)::Bool
    eqs = [D(x) ~ ifelse(t < 1, 1, 2) + ifelse(ifelse_cond_1, 10, 0)]
    @named sys = System(eqs, t, [x], [ifelse_cond_1])
    ss = mtkcompile(sys; additional_passes = [IfLifting])
    @test sort(string.(parameters(ss))) == ["ifelse_cond_1(t)", "ifelse_cond_2(t)"]
    prob = ODEProblem(ss, [ss.x => 0.0, ss.ifelse_cond_1 => false], (0.0, 2.0))
    sol = solve(prob, Tsit5())
    @test !sol.ps[ss.ifelse_cond_1]
    @test sol(2.0; idxs = ss.x) ≈ 3.0
end

@testset "Condition variables do not capture the independent variable" begin
    @independent_variables ifelse_cond_1
    @variables x(ifelse_cond_1)
    d = Differential(ifelse_cond_1)
    @named sys = System([d(x) ~ ifelse(ifelse_cond_1 < 1, 1, 2)], ifelse_cond_1)
    lifted = IfLifting(sys)
    @test isequal(lifted.ifelse_cond_1, ifelse_cond_1)
    @test string(only(parameters(lifted))) == "ifelse_cond_2(ifelse_cond_1)"
end

@testset "`canonical_sort` does not depend on the input order" begin
    @variables a(t)[1:200] z(t)
    exprs = unwrap.([a[129], D(z), z^3, a[128], z, z^2])
    expected = string.(canonical_sort(exprs))
    @test findfirst(==(string(a[128])), expected) < findfirst(==(string(a[129])), expected)
    for shift in 0:(length(exprs) - 1)
        permuted = circshift(exprs, shift)
        @test string.(canonical_sort(permuted)) == expected
        @test string.(canonical_sort(reverse(permuted))) == expected
    end
end
