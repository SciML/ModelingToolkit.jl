struct __Despecialize1 <: ReversibleTransformations end
struct __Despecialize2 <: ReversibleTransformations end
struct __Despecialize3 <: ReversibleTransformations end

reverse_transformation_by_default(::__Despecialize1) = true
reverse_transformation_by_default(::__Despecialize2) = true
reverse_transformation_by_default(::__Despecialize3) = true

singular_check(::__Despecialize1) = SymbolicT[]
singular_check(::__Despecialize2) = SymbolicT[]
singular_check(::__Despecialize3) = SymbolicT[]

