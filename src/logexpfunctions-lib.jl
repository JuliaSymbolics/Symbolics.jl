# Implement a few of the LogExpFunctions methods when those rely on boolean workflows.

const _LogExpScalar = Union{SymbolicScalar, Complex{Num}}

LogExpFunctions.log1mexp(x::_LogExpScalar) = log(1 - exp(x))
LogExpFunctions.log1pexp(x::_LogExpScalar) = log(1 + exp(x))
LogExpFunctions.logexpm1(x::_LogExpScalar) = log(exp(x) - 1)
LogExpFunctions.logmxp1(x::_LogExpScalar) = log(x) - x + 1
for (f, op) in ((:logaddexp, +), (:logsubexp, -))
    @eval begin
        LogExpFunctions.$(f)(x::_LogExpScalar, y::Real) = log($(op)(exp(x), exp(y)))
        LogExpFunctions.$(f)(x::Real, y::_LogExpScalar) = log($(op)(exp(x), exp(y)))
        LogExpFunctions.$(f)(x::_LogExpScalar, y::_LogExpScalar) = log($(op)(exp(x), exp(y)))
    end
end
function LogExpFunctions.logsumexp(x::Union{AbstractVector{<:_LogExpScalar}, Arr})
    return log(sum(exp, x; init = 0.0))
end
