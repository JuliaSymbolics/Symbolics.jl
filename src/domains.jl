import DomainSets: Domain, Interval, AbstractInterval
import Symbolics: value, Sym, Term, Num

struct VarDomainPairing
    variables::BasicSymbolic{VartypeT}
    domain::Domain
end

const DomainedVar = Union{SymbolicT, Num, CNum}

Base.:∈(variable::DomainedVar, domain::Domain) = VarDomainPairing(unwrap(variable), domain)
Base.:∈(variable::DomainedVar, domain::Interval) = VarDomainPairing(unwrap(variable), domain)

# Construct Interval domain from a Tuple
Base.:∈(variable::DomainedVar, domain::NTuple{2, Real}) = VarDomainPairing(variable, Interval(domain...))

# Multiple variables
Base.:∈(variables::NTuple{N, DomainedVar}, domain::Domain) where {N} = VarDomainPairing(unwrap.(variables), domain)

for D in (
        typeof(DomainSets.ℕ),
        DomainSets.Integers,
        DomainSets.RealNumbers,
        DomainSets.Rationals,
        DomainSets.ComplexNumbers,
        DomainSets.HalfLine{<:Any, :open},
        DomainSets.HalfLine{<:Any, :closed},
        DomainSets.NegativeHalfLine{<:Any, :open},
        DomainSets.NegativeHalfLine{<:Any, :closed},
    )
    @eval begin
        Base.:∈(variable::DomainedVar, domain::$D) = VarDomainPairing(unwrap(variable), domain)
        Base.:∈(variables::NTuple{N, DomainedVar}, domain::$D) where {N} =
            VarDomainPairing(unwrap.(variables), domain)
    end
end

# IntervalSets dispatches on this non-public concrete family, so the public
# `AbstractInterval` type is not specific enough to resolve the intersection.
function Base.:∈(variable::DomainedVar, domain::IntervalSets.TypedEndpointsInterval)
    return VarDomainPairing(unwrap(variable), domain)
end
function Base.:∈(
        variables::NTuple{N, DomainedVar}, domain::IntervalSets.TypedEndpointsInterval
    ) where {N}
    return VarDomainPairing(unwrap.(variables), domain)
end
