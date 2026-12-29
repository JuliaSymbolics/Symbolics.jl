module SymbolicsChainRulesCoreExt

using Symbolics
import ChainRulesCore
using ChainRulesCore: NoTangent, Tangent

# A split out-of-place `ShardedForm` fills its output in place, which Zygote cannot
# differentiate on its own: the cotangent of the output is cut back into those of the parts.
function ChainRulesCore.rrule(
        ::typeof(Symbolics._assemble_parts), ::Type{S}, parts::Tuple...
    ) where {S}
    function assemble_parts_pullback(ȳ)
        dy = ChainRulesCore.unthunk(ȳ)
        dy isa ChainRulesCore.AbstractZero &&
            return (NoTangent(), NoTangent(), map(_ -> dy, parts)...)
        offsets = cumsum(collect(map(length, parts))) .- collect(map(length, parts))
        dparts = ntuple(length(parts)) do i
            part = parts[i]
            Tangent{typeof(part)}(ntuple(j -> dy[offsets[i] + j], length(part))...)
        end
        return (NoTangent(), NoTangent(), dparts...)
    end
    return Symbolics._assemble_parts(S, parts...), assemble_parts_pullback
end

end
