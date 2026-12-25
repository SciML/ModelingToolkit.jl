struct __Despecialize1 <: ReversibleTransformations end
struct __Despecialize2 <: ReversibleTransformations end
struct __Despecialize3 <: ReversibleTransformations end
struct __Despecialize4 <: AbstractSystem end
struct __Despecialize5 <: AbstractSystem end
struct __Despecialize6 <: AbstractSystem end

reverse_transformation_by_default(::__Despecialize1) = true
reverse_transformation_by_default(::__Despecialize2) = true
reverse_transformation_by_default(::__Despecialize3) = true

singular_check(::__Despecialize1) = SymbolicT[]
singular_check(::__Despecialize2) = SymbolicT[]
singular_check(::__Despecialize3) = SymbolicT[]

__mtkcompile(
        sys::__Despecialize4;
        inputs::OrderedSet{SymbolicT} = OrderedSet{SymbolicT}(),
        outputs::OrderedSet{SymbolicT} = OrderedSet{SymbolicT}(),
        disturbance_inputs::OrderedSet{SymbolicT} = OrderedSet{SymbolicT}(),
        sort_eqs = true, verbose::MTKVerbosity = MTKVerbosity(),
        kwargs...
) = nothing
__mtkcompile(
        sys::__Despecialize5;
        inputs::OrderedSet{SymbolicT} = OrderedSet{SymbolicT}(),
        outputs::OrderedSet{SymbolicT} = OrderedSet{SymbolicT}(),
        disturbance_inputs::OrderedSet{SymbolicT} = OrderedSet{SymbolicT}(),
        sort_eqs = true, verbose::MTKVerbosity = MTKVerbosity(),
        kwargs...
) = nothing
__mtkcompile(
        sys::__Despecialize6;
        inputs::OrderedSet{SymbolicT} = OrderedSet{SymbolicT}(),
        outputs::OrderedSet{SymbolicT} = OrderedSet{SymbolicT}(),
        disturbance_inputs::OrderedSet{SymbolicT} = OrderedSet{SymbolicT}(),
        sort_eqs = true, verbose::MTKVerbosity = MTKVerbosity(),
        kwargs...
) = nothing

simplify_sde_system(::__Despecialize4; verbose::MTKVerbosity = DEFAULT_MTK_VERBOSE, kws...) = nothing
simplify_sde_system(::__Despecialize5; verbose::MTKVerbosity = DEFAULT_MTK_VERBOSE, kws...) = nothing
simplify_sde_system(::__Despecialize6; verbose::MTKVerbosity = DEFAULT_MTK_VERBOSE, kws...) = nothing

torn_system_jacobian_sparsity(::__Despecialize4) = nothing
torn_system_jacobian_sparsity(::__Despecialize5) = nothing
torn_system_jacobian_sparsity(::__Despecialize6) = nothing
