using ModelingToolkitBase, ComponentArrays, BenchmarkTools
using ModelingToolkitBase: t_nounits as t, D_nounits as D
const MTKB = ModelingToolkitBase
@variables x(t)[1:3000]
sys = mtkcompile(System(
    [D(x[i]) ~ (x[mod1(i + 1, 3000)] - 2x[i] + x[mod1(i - 1, 3000)])^2 / (1 + x[i]^2)
     for i in 1:3000],
    t;
    name = :repro))
u = ComponentVector(a = ones(1000), b = ones(1000), c = ones(1000))
du = similar(u)
p = MTKB.MTKParameters(sys, [])
f = MTKB.generate_rhs(sys; expression = Val{false})[2]
measure(f, du, u, p) = @allocated f(du, u, p, 0.0)
f(du, u, p, 0.0)
measure(f, du, u, p)
println("bytes = ", measure(f, du, u, p))
display(@benchmark $f($du, $u, $p, 0.0) seconds=2)
