function MTKTearing.input_timedomain(::Sample, _::MTKTearing.IOTimeDomainArgsT = nothing)
    return MTKTearing.InputTimeDomainElT[ContinuousClock()]
end
function MTKTearing.output_timedomain(s::Sample, _::MTKTearing.IOTimeDomainArgsT = nothing)
    return s.clock
end

function MTKTearing.input_timedomain(::Hold, args::MTKTearing.IOTimeDomainArgsT = nothing)
    if args !== nothing
        arg = args[1]
        if MTKTearing.has_time_domain(arg)
            return MTKTearing.InputTimeDomainElT[MTKTearing.get_time_domain(arg)]
        end
    end
    return MTKTearing.InputTimeDomainElT[MTKTearing.InferredDiscrete()] # the Hold accepts any discrete
end

function MTKTearing.input_timedomain(::SampleTime, arg = nothing)
    return MTKTearing.InputTimeDomainElT[]
end
function MTKTearing.output_timedomain(::SampleTime, arg = nothing)
    return MTKTearing.InferredDiscrete(1)
end

function MTKTearing.output_timedomain(::Hold, _::MTKTearing.IOTimeDomainArgsT = nothing)
    return ContinuousClock()
end

substitute_sample_time(eq::Equation, clock::TimeDomain) = eq

function substitute_sample_time(eq::Equation, clock::SciMLBase.PeriodicClock)
    dt = clock.dt
    dt === nothing && return eq
    rules = Dict{SymbolicT, SymbolicT}()
    for term in SU.search_variables(eq)
        iscall(term) || continue
        op = operation(term)
        if op isa SampleTime && op.init === nothing
            rules[term] = Symbolics.SConst(dt)
        end
    end
    return substitute(eq, rules)
end
