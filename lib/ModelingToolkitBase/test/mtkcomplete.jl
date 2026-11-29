using ModelingToolkitBase
using ModelingToolkitBase: t_nounits as t, D_nounits as D, iscomplete, get_parent, get_systems
using SymbolicIndexingInterface: variable_index

@testset "@mtkcomplete creates a named, complete system" begin
    @variables x(t)
    @mtkcomplete sys = System([D(x) ~ 2x], t)
    @test nameof(sys) == :sys
    @test iscomplete(sys)
end

@testset "@mtkcomplete with kwargs" begin
    @variables x(t) y(t) z(t)
    @mtkcomplete sys = System([D(x) ~ 2x, z ~ y + x], t; observed = [y ~ 2x + 3])
    @test nameof(sys) == :sys
    @test iscomplete(sys)
    @test isequal(observed(sys), [y ~ 2x + 3])
end

@testset "@mtkcomplete for time-independent system" begin
    @variables x(t)
    @mtkcomplete sys = System([x ~ 1])
    @test nameof(sys) == :sys
    @test iscomplete(sys)
end

@testset "complete snapshots subsystem collections" begin
    @variables x(t) added₊x(t) y(t) child₊y(t) child₊added₊y(t)

    for flatten in (true, false)
        children = System[]
        eq = D(x) ~ -2x
        @named parent = System([eq], t; systems = children)
        completed = complete(parent; flatten)

        push!(children, System([eq], t; name = :added))
        @test isequal(equations(completed), [eq])
        @test variable_index(completed, x) == 1
        @test variable_index(completed, added₊x) === nothing
    end

    k = ShiftIndex(t)
    grandchildren = System[]
    @named child = System([y ~ 2y(k - 1) + 1], t; systems = grandchildren)
    @named parent = System(Equation[], t; systems = [child])
    completed = complete(parent; flatten = false)

    push!(grandchildren, System([y ~ 2y(k - 1) + 1], t; name = :added))
    @test isequal(equations(completed), [child₊y ~ 2child₊y(k - 1) + 1])
    @test variable_index(completed, child₊y) == 1
    @test variable_index(completed, child₊added₊y) === nothing
end

@testset "mtkcompile snapshots the property hierarchy" begin
    @variables x(t) added₊x(t)
    children = System[]
    @named parent = System([D(x) ~ -2x], t; systems = children)
    compiled = mtkcompile(parent)

    push!(children, System([D(x) ~ -2x], t; name = :added))
    @test propertynames(compiled) == [:x, :t]
    @test isequal(compiled.x, x)
    @test isequal(equations(compiled), [D(x) ~ -2x])
    @test variable_index(compiled, x) == 1
    @test variable_index(compiled, added₊x) === nothing
end

@testset "Retained subsystem vectors after $operation" for (operation, finish) in (
        ("flattened completion", sys -> complete(sys; flatten = true)),
        ("hierarchical completion", sys -> complete(sys; flatten = false)),
        ("compilation", mtkcompile),
    )
    @variables x(t) added₊x(t) child₊x(t) child₊added₊x(t)
    eq = D(x) ~ -2x
    added = System([eq], t; name = :added)

    children = System[]
    model = finish(System([eq], t; name = :model, systems = children))
    push!(children, added)
    @test propertynames(model) == [:x, :t]
    @test isequal(equations(model), [eq])
    @test variable_index(model, x) == 1
    @test variable_index(model, added₊x) === nothing

    grandchildren = System[]
    child = System([eq], t; name = :child, systems = grandchildren)
    model = finish(System(Equation[], t; name = :model, systems = [child]))
    push!(grandchildren, added)
    @test propertynames(model) == [:child, :t]
    @test propertynames(model.child) == [:x, :t]
    @test isequal(equations(model), [D(child₊x) ~ -2child₊x])
    @test variable_index(model, child₊x) == 1
    @test variable_index(model, child₊added₊x) === nothing

    root_children = System[]
    root = System([eq], t; name = :root, systems = root_children)
    model = finish(System([eq], t; name = :model, parent = root))
    push!(root_children, added)
    @test propertynames(model) == [:x, :t]
    @test isequal(equations(model), [eq])
    @test variable_index(model, x) == 1
    @test variable_index(model, added₊x) === nothing
end

@testset "Completion preserves shared subsystem identity" begin
    depth = 16
    originals = [System(Equation[], t; name = :leaf)]
    for level in 1:depth
        child = last(originals)
        push!(originals, System(Equation[], t; name = Symbol(:layer, level), systems = [child], parent = child))
    end

    completed = complete(last(originals); flatten = false)
    pending = [completed]
    seen = Set{UInt}()
    shared = true
    while !isempty(pending)
        sys = pop!(pending)
        id = objectid(sys)
        id in seen && continue
        push!(seen, id)

        children = get_systems(sys)
        parent = get_parent(sys)
        if parent !== nothing
            shared &= only(children) === parent
            push!(pending, parent)
        end
        append!(pending, children)
    end

    @test length(seen) == depth + 1
    @test shared
    @test all(sys -> objectid(sys) ∉ seen, originals)
end

@testset "Disabling homotopy preserves a shared subsystem" begin
    @variables x(t)
    @named leaf = System([D(x) ~ homotopy(-2x, -x)], t)
    @named left = System(Equation[], t; systems = [leaf])
    @named right = System(Equation[], t; systems = [leaf])
    @named root = System(Equation[], t; systems = [left, right])

    compiled = mtkcompile(root; homotopy = false)
    left_leaf = only(get_systems(compiled.left))
    right_leaf = only(get_systems(compiled.right))
    @test left_leaf === right_leaf
    @test isequal(equations(left_leaf), [D(x) ~ -2x])
end

@testset "Subsystem snapshots preserve cycles" begin
    @variables x(t) leaf₊x(t) branch₊leaf₊x(t) added₊x(t)
    eq = D(x) ~ -2x
    added = System([eq], t; name = :added)

    @testset "$operation at depth $depth" for (operation, finish) in (
                ("hierarchical completion", sys -> complete(sys; flatten = false)),
                ("flattened completion", complete),
                ("compilation", mtkcompile),
            ), depth in (1, 2)
        children = System[]
        root = System(Equation[], t; name = :root, systems = children)
        leaf = System([eq], t; name = :leaf, parent = root)
        if depth == 1
            push!(children, leaf)
            state = leaf₊x
            names = [:leaf, :t]
        else
            push!(children, System(Equation[], t; name = :branch, systems = [leaf]))
            state = branch₊leaf₊x
            names = [:branch, :t]
        end

        model = finish(root)
        push!(children, added)

        @test propertynames(model) == names
        @test isequal(equations(model), [D(state) ~ -2state])
        @test variable_index(model, state) == 1
        @test variable_index(model, added₊x) === nothing

        hierarchy = model
        while (parent = get_parent(hierarchy)) !== nothing
            hierarchy = parent
        end
        copied_leaf = hierarchy
        for _ in 1:depth
            copied_leaf = only(get_systems(copied_leaf))
        end
        @test get_parent(copied_leaf) === hierarchy
    end

    @testset "Self-referencing child vector" begin
        children = System[]
        root = System(Equation[], t; name = :root, systems = children)
        push!(children, root)

        snapshot = ModelingToolkitBase.copy_subsystem_collections(root)
        push!(children, added)
        @test only(get_systems(snapshot)) === snapshot
    end
end
