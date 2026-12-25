module SymbolicsChainRulesCoreExt

using Symbolics
import ChainRulesCore

# the split out-of-place `ShardedForm` fills its output in place, which Zygote cannot
# differentiate; say so instead of leaving it to the mutation error
function ChainRulesCore.rrule(::typeof(Symbolics._fill_tuple!), out, offset, elems::Tuple)
    throw(
        ArgumentError(
            "Zygote, and other reverse-mode AD using ChainRules, is not supported by a split " *
                "`ShardedForm`. Use forward mode (e.g. ForwardDiff), or build the function " *
                "with `parallel = Symbolics.ShardedForm(nothing, ncalls)`."
        )
    )
end

end
