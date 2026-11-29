module MTKDynamicQuantitiesExt

import DynamicQuantities
const DQ = DynamicQuantities

using ModelingToolkitBase, Symbolics, SymbolicUtils, JumpProcesses
using ModelingToolkitBase: get_unit, check_units, __get_unit_type, validate, VariableUnit,
    JumpType, setdefault, ValidationError, _validate
using SymbolicUtils: isconst, issym, isadd, ismul, ispow, unwrap
using Symbolics: SymbolicT, value
using DataStructures: OrderedSet
import SciMLBase
import ModelingToolkitBase as MTK
import SymbolicUtils as SU

function __init__()
    MTK.t = let
        only(@independent_variables t [unit = DQ.u"s"])
    end
    SymbolicUtils.hashcons(unwrap(MTK.t), true)
    MTK.D = Differential(MTK.t)

    # Workaround for Julia 1.10 compiler bug (Issue #4211)
    # On Julia 1.10, loading this extension can cause collect_vars! to fail
    # to properly call collect_var! until collect_var! has been called directly.
    # This forces correct method compilation before user code runs.
    if VERSION < v"1.11"
        _force_collect_var_compilation()
    end
    return nothing
end

# Helper function to force collect_var! compilation on Julia 1.10.
# This works around a method invalidation bug where the mutual recursion between
# collect_vars! and collect_var! breaks after this extension loads.
function _force_collect_var_compilation()
    @variables _dummy_t
    @parameters _dummy_p
    @variables _dummy_x(_dummy_t) = _dummy_p
    _us = OrderedSet{SymbolicT}()
    _ps = OrderedSet{SymbolicT}()
    MTK.collect_var!(_us, _ps, unwrap(_dummy_x), unwrap(_dummy_t); depth = 0)
    return nothing
end
#For dispatching get_unit
const Conditional = Union{typeof(ifelse)}
const Comparison = Union{typeof.([==, !=, ≠, <, <=, ≤, >, >=, ≥])...}

MTK.check_units(::Nothing, _...) = true

function __get_literal_unit(x)
    if x isa Pair
        x = x[1]
    end
    if !(x isa Union{Num, SymbolicT})
        return nothing
    end
    v = value(x)
    u = getmetadata(v, VariableUnit, nothing)
    return u isa DQ.AbstractQuantity ? screen_unit(u) : u
end

function __get_scalar_unit_type(v)
    u = __get_literal_unit(v)
    if u isa DQ.AbstractQuantity
        return Val(:DynamicQuantities)
    end
    return nothing
end

function MTK.__get_unit_type(v1, v2, v3)
    vs′ = (v1, v2, v3)
    for vs in vs′
        if vs isa AbstractVector
            for v in vs
                u = __get_scalar_unit_type(v)
                u === nothing || return u
            end
        else
            v = vs
            u = __get_scalar_unit_type(v)
            u === nothing || return u
        end
    end
    return nothing
end

MTK.get_unit(x::DQ.AbstractQuantity) = screen_unit(x)
const unitless = DQ.Quantity(1.0)
get_literal_unit(x) = screen_unit(something(__get_literal_unit(x), unitless))

"""
Find the unit of a symbolic item.
"""
MTK.get_unit(x::Real) = unitless
MTK.get_unit(x::AbstractArray) = map(get_unit, x)
MTK.get_unit(x::Num) = get_unit(unwrap(x))
MTK.get_unit(x::Symbolics.Arr) = get_unit(unwrap(x))
MTK.get_unit(op::Differential, args) = get_unit(args[1]) / get_unit(op.x)^op.order
MTK.get_unit(op::typeof(getindex), args) = get_unit(args[1])
MTK.get_unit(x::SciMLBase.NullParameters) = unitless
MTK.get_unit(op::typeof(instream), args) = get_unit(args[1])

function screen_unit(result)
    return if result isa DQ.AbstractQuantity
        d = DQ.dimension(result)
        if d isa DQ.Dimensions
            return result
        elseif d isa DQ.SymbolicDimensions
            return DQ.uexpand(oneunit(result))
        else
            throw(ValidationError("$result doesn't have a recognized unit"))
        end
    else
        throw(ValidationError("$result doesn't have any unit."))
    end
end

const IntegerBackedExponent = Union{Integer, DQ.FixedRational}

unit_exponent_numerator(x::Integer) = x
unit_exponent_numerator(x::DQ.FixedRational) = x.num
unit_exponent_numerator(::Type{R}, x) where {R} = unit_exponent_numerator(convert(R, x))
function unit_exponent_numerator(::Type{DQ.FixedRational{T, N}}, x::Integer) where {T, N}
    return Base.Checked.checked_mul(T(x), T(N))
end

check_unit_arithmetic(op, args...) = nothing

function check_unit_arithmetic(::typeof(^), dims::DQ.Dimensions{R}, power::Real) where {R <: IntegerBackedExponent}
    if !(power isa Integer)
        R <: Integer || return nothing
        power = convert(R, power isa Rational || isinteger(power) ? power : rationalize(Int, power))
    end
    for name in fieldnames(typeof(dims))
        numerator = unit_exponent_numerator(getfield(dims, name))
        convert(typeof(numerator), Base.Checked.checked_mul(numerator, power))
    end
    return nothing
end

function check_unit_arithmetic(op::Union{typeof(*), typeof(/)}, left::DQ.Dimensions{L}, right::DQ.Dimensions{R}) where {L, R}
    exponent_type = promote_type(L, R)
    exponent_type <: IntegerBackedExponent || return nothing
    checked_op = op === (*) ? Base.Checked.checked_add : Base.Checked.checked_sub
    for name in fieldnames(typeof(left))
        checked_op(
            unit_exponent_numerator(exponent_type, getfield(left, name)),
            unit_exponent_numerator(exponent_type, getfield(right, name))
        )
    end
    return nothing
end

wide_unit_exponent(::Type{R}) where {R} = R
wide_unit_exponent(::Type{<:Integer}) = BigInt
wide_unit_exponent(::Type{<:Rational}) = Rational{BigInt}
wide_unit_exponent(::Type{DQ.FixedRational{T, N}}) where {T, N} = DQ.FixedRational{BigInt, N}

widen_unit(unit) = unit
function widen_unit(unit::DQ.AbstractQuantity{T, DQ.Dimensions{R}}) where {T, R}
    wide = wide_unit_exponent(R)
    wide === R && return unit
    return DQ.Quantity(DQ.ustrip(unit), convert(DQ.Dimensions{wide}, DQ.dimension(unit)))
end

checked_unit_arithmetic(op, units, args...) = op(units..., args...)
function checked_unit_arithmetic(op, units::Tuple{Vararg{DQ.AbstractQuantity}}, args...)
    try
        check_unit_arithmetic(op, map(DQ.dimension, units)..., args...)
        return op(units..., args...)
    catch err
        err isa Union{OverflowError, InexactError} || rethrow()
        # FixedRational addition and subtraction can wrap before the units cancel.
        wide = map(widen_unit, units)
        wide === units && rethrow()
        return op(wide..., args...)
    end
end

within_unit_exponent_bound(unit, bound) = false
@inline function within_unit_exponent_bound(
        unit::DQ.AbstractQuantity{T, DQ.Dimensions{DQ.FixedRational{Int32, N}}}, bound
    ) where {T, N}
    dims = DQ.dimension(unit)
    numerators = ntuple(i -> getfield(dims, i).num, Val(fieldcount(typeof(dims))))
    return all(n -> -bound <= n <= bound, numerators)
end

unit_operation(op, units) = op(units...)
function unit_operation(::typeof(/), units)
    # The numerator bound keeps the difference in range regardless of sign.
    bound = typemax(Int32) ÷ 2
    if length(units) == 2 && all(unit -> within_unit_exponent_bound(unit, bound), units)
        return /(units...)
    end
    return checked_unit_arithmetic(/, Tuple(units))
end

function unit_operation(::typeof(*), units)
    isempty(units) && return *()
    # The bound covers all intermediate sums, including before cancellation.
    bound = typemax(Int32) ÷ length(units)
    if all(unit -> within_unit_exponent_bound(unit, bound), units)
        return *(units...)
    end
    return foldl((left, right) -> checked_unit_arithmetic(*, (left, right)), units)
end

unit_power(base, power) = checked_unit_arithmetic(^, (base,), power)
@inline function unit_power(
        base::DQ.AbstractQuantity{T, DQ.Dimensions{DQ.FixedRational{Int32, N}}},
        power::Union{Int, Rational{Int}, Float64}
    ) where {T, N}
    power_bound = 32
    bound = typemax(Int32) ÷ power_bound
    # Converting a fractional power to FixedRational also scales it by N.
    if N <= bound && -power_bound <= power <= power_bound && within_unit_exponent_bound(base, bound)
        return base^power
    end
    return checked_unit_arithmetic(^, (base,), power)
end

function MTK.get_unit(op, args) # Fallback
    result = oneunit(unit_operation(op, get_unit.(args)))
    return try
        get_unit(result)
    catch
        throw(ValidationError("Unable to get unit for operation $op with arguments $args."))
    end
end

function MTK.get_unit(::Union{typeof(+), typeof(-)}, args)
    u = get_unit(args[1])
    if all(i -> get_unit(args[i]) == u, 2:length(args))
        return u
    end
end

function MTK.get_unit(op::Integral, args)
    unit = 1
    if op.domain.variables isa Vector
        for u in op.domain.variables
            unit *= get_unit(u)
        end
    else
        unit *= get_unit(op.domain.variables)
    end
    return get_unit(args[1]) * unit
end

equivalent(x, y) = isequal(x, y)
function MTK.get_unit(op::Conditional, args)
    terms = get_unit.(args)
    terms[1] == unitless ||
        throw(ValidationError(", in $op, [$(terms[1])] is not dimensionless."))
    equivalent(terms[2], terms[3]) ||
        throw(ValidationError(", in $op, units [$(terms[2])] and [$(terms[3])] do not match."))
    return terms[2]
end

function MTK.get_unit(op::typeof(mapreduce), args)
    return if args[2] == +
        get_unit(args[3])
    else
        throw(ValidationError("Unsupported array operation $op"))
    end
end

function MTK.get_unit(op::Comparison, args)
    terms = get_unit.(args)
    equivalent(terms[1], terms[2]) ||
        throw(ValidationError(", in comparison $op, units [$(terms[1])] and [$(terms[2])] do not match."))
    return unitless
end

function MTK.get_unit(x::SymbolicT)
    if isconst(x)
        return get_unit(value(x))
    elseif (u = __get_literal_unit(x)) !== nothing
        screen_unit(u)
    elseif issym(x)
        get_literal_unit(x)
    elseif isadd(x)
        terms = get_unit.(arguments(x))
        firstunit = terms[1]
        for other in terms[2:end]
            termlist = join(map(repr, terms), ", ")
            equivalent(other, firstunit) ||
                throw(ValidationError(", in sum $x, units [$termlist] do not match."))
        end
        return firstunit
    elseif ispow(x)
        pargs = arguments(x)
        base, expon = get_unit.(pargs)
        @assert oneunit(expon) == unitless
        if base == unitless
            unitless
        else
            isconst(pargs[2]) ? unit_power(base, unwrap_const(pargs[2])) : (1 * base)^pargs[2]
        end
    elseif iscall(x)
        op = operation(x)
        if issym(op) || (iscall(op) && iscall(operation(op))) # Dependent variables, not function calls
            return screen_unit(getmetadata(x, VariableUnit, unitless)) # Like x(t) or x[i]
        elseif iscall(op) && operation(op) === getindex
            gp = arguments(op)[1]
            return screen_unit(getmetadata(gp, VariableUnit, unitless))
        end  # Actual function calls:
        args = arguments(x)
        return get_unit(op, args)
    else # This function should only be reached by Terms, for which `iscall` is true
        throw(ArgumentError("Unsupported value $x."))
    end
end

"""
Get unit of term, returning nothing & showing warning instead of throwing errors.
"""
function safe_get_unit(term, info)
    side = nothing
    try
        side = get_unit(term)
    catch err
        if err isa DQ.DimensionError
            @warn("$info: $(err.x) and $(err.y) are not dimensionally compatible.")
        elseif err isa ValidationError
            @warn(info * err.message)
        elseif err isa MethodError
            @warn("$info: no method matching $(err.f) for arguments $(typeof.(err.args)).")
        else
            rethrow()
        end
    end
    return side
end

function MTK._validate(terms::Vector, labels::Vector{String}; info::String = "")
    valid = true
    first_unit = nothing
    first_label = nothing
    for (term, label) in zip(terms, labels)
        equnit = safe_get_unit(term, info * label)
        if equnit === nothing
            valid = false
        elseif !SU._iszero(term)
            if first_unit === nothing
                first_unit = equnit
                first_label = label
            elseif !equivalent(first_unit, equnit)
                valid = false
                str = "$info: units [$(first_unit)] for $(first_label) and [$(equnit)] for $(label) do not match."
                if oneunit(first_unit) == oneunit(equnit)
                    str *= " If there are non-SI units in the system, please use symbolic units like `us\"ms\"`"
                end
                @warn(str)
            end
        end
    end
    return valid
end

function MTK._validate(conn::Connection; info::String = "")
    valid = true
    syss = MTK.get_systems(conn)
    # Causal variable `connect(a.y, b.u)` stores `Vector{SymbolicT}`, not systems.
    if MTK.is_causal_variable_connection(conn)
        first_unit = nothing
        first_var = nothing
        for (i, var) in enumerate(syss)
            u = safe_get_unit(var, info * string(var) * "#$i")
            if u === nothing
                valid = false
            elseif first_unit === nothing
                first_unit = u
                first_var = var
            elseif !equivalent(first_unit, u)
                valid = false
                str = "$info: connected variables $first_var ($first_unit) and $var ($u) have mismatched units."
                if oneunit(first_unit) == oneunit(u)
                    str *= " If there are non-SI units in the system, please use symbolic units like `us\"ms\"`"
                end
                @warn(str)
            end
        end
        return valid
    end
    sys = first(syss)
    st = unknowns(sys)
    for i in 2:length(syss)
        s = syss[i]
        sst = unknowns(s)
        if length(st) != length(sst)
            valid = false
            @warn("$info: connected systems $(nameof(sys)) and $(nameof(s)) have $(length(st)) and $(length(sst)) unknowns, cannot connect.")
            continue
        end
        for (i, x) in enumerate(st)
            j = findfirst(isequal(x), sst)
            if j == nothing
                valid = false
                @warn("$info: connected systems $(nameof(sys)) and $(nameof(s)) do not have the same unknowns.")
            else
                aunit = safe_get_unit(x, info * string(nameof(sys)) * "#$i")
                bunit = safe_get_unit(sst[j], info * string(nameof(s)) * "#$j")
                if !equivalent(aunit, bunit)
                    valid = false
                    str = "$info: connected system unknowns $x ($aunit) and $(sst[j]) ($bunit) have mismatched units."
                    if oneunit(aunit) == oneunit(bunit)
                        str *= " If there are non-SI units in the system, please use symbolic units like `us\"ms\"`"
                    end
                    @warn(str)
                end
            end
        end
    end
    return valid
end

function MTK.validate(
        jump::Union{
            VariableRateJump,
            ConstantRateJump,
        }, t::SymbolicT;
        info::String = ""
    )
    newinfo = replace(info, "eq." => "jump")
    return _validate([jump.rate, 1 / t], ["rate", "1/t"], info = newinfo) && # Assuming the rate is per time units
        validate(jump.affect!, info = newinfo)
end

function MTK.validate(jump::MassActionJump, t::SymbolicT; info::String = "")
    left_symbols = [x[1] for x in jump.reactant_stoch] #vector of pairs of symbol,int -> vector symbols
    net_symbols = [x[1] for x in jump.net_stoch]
    all_symbols = vcat(left_symbols, net_symbols)
    allgood = _validate(all_symbols, string.(all_symbols); info)
    n = sum(x -> x[2], jump.reactant_stoch, init = 0)
    base_unitful = all_symbols[1] #all same, get first
    return allgood && _validate(
        [jump.scaled_rates, 1 / (t * base_unitful^n)],
        ["scaled_rates", "1/(t*reactants^$n))"]; info
    )
end

function MTK.validate(jumps::Vector{JumpType}, t::SymbolicT)
    labels = ["in Mass Action Jumps,", "in Constant Rate Jumps,", "in Variable Rate Jumps,"]
    majs = filter(x -> x isa MassActionJump, jumps)
    crjs = filter(x -> x isa ConstantRateJump, jumps)
    vrjs = filter(x -> x isa VariableRateJump, jumps)
    splitjumps = [majs, crjs, vrjs]
    return all([validate(js, t; info) for (js, info) in zip(splitjumps, labels)])
end

function MTK.validate(eq::Union{Inequality, Equation}; info::String = "")
    return if isconst(eq.lhs) && value(eq.lhs) isa Union{Connection, AnalysisPoint}
        tmp = value(eq.rhs)::Union{Connection, AnalysisPoint}
        if tmp isa AnalysisPoint
            tmp = value(MTK.to_connection(tmp).rhs)::Connection
        end
        _validate(tmp; info)
    else
        _validate([eq.lhs, eq.rhs], ["left", "right"]; info)
    end
end
function MTK.validate(
        eq::Equation,
        term::Union{SymbolicT, DQ.AbstractQuantity, Num}; info::String = ""
    )
    return _validate([eq.lhs, eq.rhs, term], ["left", "right", "noise"]; info)
end
function MTK.validate(eq::Equation, terms::Vector; info::String = "")
    return _validate(
        vcat([eq.lhs, eq.rhs], terms),
        vcat(["left", "right"], "noise  #" .* string.(1:length(terms))); info
    )
end

"""
Returns true iff units of equations are valid.
"""
function MTK.validate(eqs::Vector; info::String = "")
    return all([validate(eqs[idx], info = info * " in eq. #$idx") for idx in 1:length(eqs)])
end
function MTK.validate(eqs::Vector, noise::Vector; info::String = "")
    return all(
        [
            validate(eqs[idx], noise[idx], info = info * " in eq. #$idx")
                for idx in 1:length(eqs)
        ]
    )
end
function MTK.validate(eqs::Vector, noise::Matrix; info::String = "")
    return all(
        [
            validate(eqs[idx], noise[idx, :], info = info * " in eq. #$idx")
                for idx in 1:length(eqs)
        ]
    )
end
function MTK.validate(eqs::Vector, term::SymbolicT; info::String = "")
    return all([validate(eqs[idx], term, info = info * " in eq. #$idx") for idx in 1:length(eqs)])
end
MTK.validate(term::SymbolicT) = safe_get_unit(term, "") !== nothing

"""
Throws error if units of equations are invalid.
"""
function MTK.check_units(::Val{:DynamicQuantities}, eqs...)
    return validate(eqs...) ||
        throw(ValidationError("Some equations had invalid units. See warnings for details."))
end

end
