using ModelingToolkitBase, ComponentArrays, Test
using ModelingToolkitBase: t_nounits as t, D_nounits as D

@testset "default RHS writes directly to disjoint ComponentVector blocks" begin
    n = 3000
    @variables x(t)[1:n]
    eqs = [D(x[i]) ~ (x[mod1(i + 1, n)] - 2x[i] + x[mod1(i - 1, n)])^2 / (1 + x[i]^2)
           for i in 1:n]
    sys = mtkcompile(System(eqs, t; name = :disjoint_outputs))
    u = ComponentVector(a = sin.(1:1000), b = cos.(1:1000), c = sin.(1001:2000))
    du = similar(u)
    p = ModelingToolkitBase.MTKParameters(sys, [])
    f = ModelingToolkitBase.generate_rhs(sys; expression = Val{false})[2]
    allocations(f, du, u, p) = @allocated f(du, u, p, 0.0)
    f(du, u, p, 0.0)
    allocations(f, du, u, p)
    @test allocations(f, du, u, p) == 0
    @test du ≈
          [(u[mod1(i + 1, n)] - 2u[i] + u[mod1(i - 1, n)])^2 / (1 + u[i]^2) for i in 1:n]
end
