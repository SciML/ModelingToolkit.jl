# Implicit-function-theorem ForwardDiff dispatch for `NonlinearProblem` whose parameters
# are stored in `MTKParameters`.
#
# `NonlinearSolveBase`'s `DualAbstractNonlinearProblem` specialization only matches
# `p::Union{Dual, AbstractArray{<:Dual}}`. Without a matching method for `MTKParameters`,
# `ForwardDiff.derivative` through initialization solves (such as `FBDF()`'s default
# `OverrideInit()` using `FastShortcutNonlinearPolyalg()`) differentiates directly through
# quasi-Newton `postcondition` iterations and can silently return corrupted `Dual`
# partials with `retcode = Success`.

const _DualMTKNonlinearProblem = Union{
    NonlinearProblem{
        <:Union{ForwardDiff.Dual, AbstractArray{<:ForwardDiff.Dual}}, iip, <:MTKParameters,
    },
    NonlinearProblem{
        <:Union{Number, AbstractArray}, iip, <:MTKParameters{<:AbstractArray{<:ForwardDiff.Dual}},
    },
    NonlinearProblem{
        <:Union{Number, AbstractArray}, iip,
        <:MTKParameters{<:Any, <:AbstractArray{<:ForwardDiff.Dual}},
    },
} where {iip}

function _dual_type_join(dt, x::ForwardDiff.Dual)
    return dt === nothing ? typeof(x) : promote_type(dt, typeof(x))
end
function _dual_type_join(dt, x::AbstractArray{T}) where {T}
    if T <: ForwardDiff.Dual
        return dt === nothing ? T : promote_type(dt, T)
    elseif isconcretetype(T) && T <: Number
        return dt
    end
    for xi in x
        dt = _dual_type_join(dt, xi)
    end
    return dt
end
function _dual_type_join(dt, x::Tuple)
    for xi in x
        dt = _dual_type_join(dt, xi)
    end
    return dt
end
_dual_type_join(dt, x) = dt

function _detect_outer_dual_type(u0, p::MTKParameters)
    pdt = nothing
    for field in (p.tunable, p.initials, p.discrete, p.constant)
        pdt = _dual_type_join(pdt, field)
    end
    pdt === nothing && return nothing
    return _dual_type_join(pdt, u0)
end

_has_mtk_dual(p::MTKParameters) = _detect_outer_dual_type(nothing, p) !== nothing
_has_mtk_dual(_) = false

function _unwrap_dual_despecialized_params(p)
    p isa SciMLBase.DespecializedParameters || return p
    unwrapped = SciMLBase.unwrap_parameters(p)
    return _has_mtk_dual(unwrapped) ? unwrapped : p
end

_dual_params(::Type{ForwardDiff.Dual{Tag, V, N}}) where {Tag, V, N} = (Tag, V, N)

_strip_dual(::Type{Tag}, x::ForwardDiff.Dual{Tag}) where {Tag} = ForwardDiff.value(x)
_strip_dual(::Type{Tag}, x::Number) where {Tag} = x
function _strip_dual(::Type{Tag}, x::AbstractArray{T}) where {Tag, T}
    if T <: ForwardDiff.Dual{Tag}
        return map(ForwardDiff.value, x)
    elseif isconcretetype(T) && T <: Number && !(T <: ForwardDiff.Dual)
        return x
    end
    return map(xi -> _strip_dual(Tag, xi), x)
end
_strip_dual(::Type{Tag}, x::Tuple) where {Tag} = map(xi -> _strip_dual(Tag, xi), x)
_strip_dual(::Type{Tag}, x) where {Tag} = x

function _strip_dual(::Type{Tag}, x::SparseMatrixCSC{ForwardDiff.Dual{Tag, V, N}}) where {Tag, V, N}
    values = similar(x, V)
    map!(ForwardDiff.value, nonzeros(values), nonzeros(x))
    return values
end

function _primal_prototype(::Type{Tag}, x::AbstractArray{ForwardDiff.Dual{Tag, V, N}}) where {Tag, V, N}
    return similar(x, V)
end
_primal_prototype(::Type, x) = x

function _strip_dual_mtkp(::Type{Tag}, p::MTKParameters) where {Tag}
    return MTKParameters(
        _strip_dual(Tag, p.tunable),
        _strip_dual(Tag, p.initials),
        _strip_dual(Tag, p.discrete),
        _strip_dual(Tag, p.constant),
        p.nonnumeric,
        _strip_dual(Tag, p.caches),
    )
end

function _drop_u0_p(kwargs)
    return NamedTuple(k => v for (k, v) in pairs(kwargs) if k !== :u0 && k !== :p)
end

function _to_dual_container(::Type{DT}, x::Number) where {DT}
    return DT(x)
end
function _to_dual_container(::Type{DT}, x::AbstractArray) where {DT}
    return map(DT, x)
end

function _dual_mtk_fallback(prob, args; kwargs...)
    if !isempty(args) && first(args) isa SimpleNonlinearSolve.AbstractSimpleNonlinearSolveAlgorithm
        return invoke(
            CommonSolve.solve,
            Tuple{
                NonlinearProblem,
                SimpleNonlinearSolve.AbstractSimpleNonlinearSolveAlgorithm,
                Vararg{Any},
            },
            prob, args...; kwargs...
        )
    end
    return invoke(
        CommonSolve.solve,
        Tuple{AbstractNonlinearProblem, Vararg{Any}},
        prob, args...; kwargs...
    )
end

function _solve_dual_mtk_nonlinear(prob::_DualMTKNonlinearProblem, args; kwargs...)
    u0_kw = get(kwargs, :u0, nothing)
    p_kw = get(kwargs, :p, nothing)
    sensealg_kw = get(kwargs, :sensealg, nothing)
    u0_eff = u0_kw === nothing ? prob.u0 : u0_kw
    p_eff = p_kw === nothing ? prob.p : p_kw
    if sensealg_kw !== nothing || !(p_eff isa MTKParameters) || u0_eff === nothing ||
            (u0_eff isa AbstractArray && isempty(u0_eff))
        return _dual_mtk_fallback(prob, args; kwargs...)
    end
    DT = _detect_outer_dual_type(u0_eff, p_eff)
    DT === nothing && return _dual_mtk_fallback(prob, args; kwargs...)
    Tag, V, N = _dual_params(DT)

    u0_val = _strip_dual(Tag, u0_eff)
    p_val = _strip_dual_mtkp(Tag, p_eff)
    f = prob.f
    jac_prototype = _primal_prototype(Tag, f.jac_prototype)
    resid_prototype = _primal_prototype(Tag, f.resid_prototype)
    sparsity = f.sparsity === f.jac_prototype ? jac_prototype : _strip_dual(Tag, f.sparsity)
    if jac_prototype !== f.jac_prototype || resid_prototype !== f.resid_prototype || sparsity !== f.sparsity
        f = remake(f; jac_prototype, resid_prototype, sparsity)
    end
    primal_prob = remake(prob; f, u0 = u0_val, p = p_val)
    primal_kwargs = _drop_u0_p(kwargs)
    sol = CommonSolve.solve(primal_prob, args...; primal_kwargs...)

    u_star = sol.u
    dual_resid = sol.resid === nothing ? nothing : _to_dual_container(DT, sol.resid)
    if !SciMLBase.successful_retcode(sol)
        dual_u = _to_dual_container(DT, u_star)
        return SciMLBase.build_solution(
            prob, sol.alg, dual_u, dual_resid; sol.retcode, sol.stats, sol.original
        )
    end

    u_const = _to_dual_container(DT, u_star)
    ad_prob = NonlinearSolveBase.get_concrete_problem(prob; u0 = u_const, p = p_eff)
    r = if SciMLBase.isinplace(ad_prob)
        r_proto = ad_prob.f.resid_prototype
        rbuf = r_proto === nothing ? similar(u_const) : similar(r_proto, DT)
        ad_prob.f(rbuf, u_const, p_eff)
        rbuf
    else
        ad_prob.f(u_const, p_eff)
    end

    r_vec = r isa Number ? (r,) : vec(r)
    m = length(r_vec)
    B = Matrix{V}(undef, m, N)
    for (i, ri) in enumerate(r_vec)
        if ri isa ForwardDiff.Dual{Tag}
            ps = ForwardDiff.partials(ri)
            for j in 1:N
                B[i, j] = ps[j]
            end
        else
            for j in 1:N
                B[i, j] = zero(V)
            end
        end
    end
    if iszero(B)
        return SciMLBase.build_solution(
            prob, sol.alg, u_const, dual_resid; sol.retcode, sol.stats, sol.original
        )
    end

    dual_soln = if u_star isa Number
        J_u_scalar = ForwardDiff.derivative(u -> ad_prob.f(u, p_val), u_star)
        du_partials = ntuple(j -> -(B[1, j] / J_u_scalar), Val(N))
        ForwardDiff.Dual{Tag}(u_star, du_partials)
    else
        u_vec = u_star isa AbstractVector ? u_star : vec(u_star)
        J_u = if SciMLBase.isinplace(ad_prob)
            r_proto = ad_prob.f.resid_prototype
            du_cache = r_proto === nothing ? similar(u_star) :
                similar(r_proto, eltype(u_star))
            ForwardDiff.jacobian(
                (du, u) -> ad_prob.f(
                    du,
                    u_star isa AbstractVector ? u : ArrayInterface.restructure(u_star, u),
                    p_val
                ),
                du_cache, u_vec
            )
        else
            ForwardDiff.jacobian(
                u -> vec(
                    ad_prob.f(
                        u_star isa AbstractVector ? u : ArrayInterface.restructure(u_star, u),
                        p_val
                    )
                ),
                u_vec
            )
        end
        du_mat = if size(J_u, 1) == size(J_u, 2)
            F = LinearAlgebra.lu(J_u; check = false)
            LinearAlgebra.issuccess(F) ? -(F \ B) : -(LinearAlgebra.pinv(J_u) * B)
        else
            -(LinearAlgebra.pinv(J_u) * B)
        end
        dual_vec = [
            ForwardDiff.Dual{Tag}(u_vec[i], ntuple(j -> du_mat[i, j], Val(N)))
                for i in eachindex(u_vec)
        ]
        ArrayInterface.restructure(u_star, dual_vec)
    end
    return SciMLBase.build_solution(
        prob, sol.alg, dual_soln, dual_resid; sol.retcode, sol.stats, sol.original
    )
end

function CommonSolve.solve(
        prob::_DualMTKNonlinearProblem,
        alg::SimpleNonlinearSolve.AbstractSimpleNonlinearSolveAlgorithm,
        args...; kwargs...
    )
    return _solve_dual_mtk_nonlinear(prob, (alg, args...); kwargs...)
end

function CommonSolve.solve(prob::_DualMTKNonlinearProblem, args...; kwargs...)
    return _solve_dual_mtk_nonlinear(prob, args; kwargs...)
end
