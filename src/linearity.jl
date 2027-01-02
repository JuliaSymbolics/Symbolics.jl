import SpecialFunctions
import Base.Broadcast

const linearity_map_1 = IdDict{Function, Bool}()
const linearity_map_2 = IdDict{Function, Tuple{Bool, Bool, Bool}}()

# 1-arg
const monadic_linear = [deg2rad, +, rad2deg, transpose, -, conj]

const monadic_nonlinear = [asind, log1p, acsch, erfc, digamma, acos, asec, acosh, airybiprime, acsc, cscd, log, tand, log10, csch, asinh, airyai, abs2, gamma, lgamma, erfcx, bessely0, cosh, sin, cos, atan, cospi, cbrt, acosd, bessely1, acoth, erfcinv, erf, dawson, inv, acotd, airyaiprime, erfinv, trigamma, asecd, besselj1, exp, acot, sqrt, sind, sinpi, asech, log2, tan, invdigamma, airybi, exp10, sech, erfi, coth, asin, cotd, cosd, sinh, abs, besselj0, csc, tanh, secd, atand, sec, acscd, cot, exp2, expm1, atanh, slog, ssqrt, scbrt]

for f in monadic_linear
    linearity_map_1[f] = true
end

for f in monadic_nonlinear
    linearity_map_1[f] = false
end

# 2-arg
for f in [+, rem2pi, -, >, isless, <, isequal, max, min, convert, <=, >=]
    linearity_map_2[f] = (true, true, true)
end

for f in [*]
    linearity_map_2[f] = (true, true, false)
end

for f in [/]
    linearity_map_2[f] = (true, false, false)
end
for f in [\]
    linearity_map_2[f] = (false, true, false)
end

for f in [hypot, atan, mod, rem, lbeta, ^, beta]
    linearity_map_2[f] = (false, false, false)
end

# Fallback assumption: Function is not linear, i.e., derivatives are non-zero
linearity_1(@nospecialize(f)) = get(linearity_map_1, f, false)
linearity_2(@nospecialize(f)) = get(linearity_map_2, f, (false, false, false))

# TermCombination datastructure

struct TermCombination
    terms::Set{Dict{Int, Int}} # idx => pow
end

@eval Base.one(::Type{TermCombination}) = $(TermCombination(Set([Dict{Int, Int}()])))
@eval Base.zero(::Type{TermCombination}) = $(TermCombination(Set{Dict{Int, Int}}()))

# the lattice value of a constant node: one monomial with no variables
const _scalar = one(TermCombination)

#=
function Base.:(==)(comb1::TermCombination, comb2::TermCombination)
    comb1.terms == comb2.terms && return true

    n1 = reduce(max, (k for (k,_) in Iterators.flatten(comb1.terms)), init=0)
    n2 = reduce(max, (k for (k,_) in Iterators.flatten(comb2.terms)), init=0)
    n = max(n1, n2)

    _sparse(comb1, n) == _sparse(comb2, n)
end
=#

# to make Mul and Add work
function Base.:^(comb::TermCombination, ::Number)
    isone(comb) && return comb
    iszero(comb) && return _scalar
    return comb * comb
end

function Base.:+(comb1::TermCombination, comb2::TermCombination)
    if isone(comb1) && !iszero(comb2)
        return comb2
    elseif isone(comb2) && !iszero(comb1)
        return comb1
    elseif comb1 === comb2
        return comb1
    end
    return TermCombination(union(comb1.terms, comb2.terms))
end

Base.:+(comb1::TermCombination) = comb1

function _merge(dict1, dict2)
    d = copy(dict1)
    for (k, v) in dict2
        d[k] = min(2, get(dict1, k, 0) + v)
    end
    return d
end

function Base.:*(comb1::TermCombination, comb2::TermCombination)
    if isone(comb1)
        return comb2
    elseif isone(comb2)
        return comb1
    elseif comb1 === comb2 # squaring optimization
        terms = comb1.terms
        # turns out it's enough to track
        # a^2*b^2
        # and a^2 + b^2 + ab
        # have the same hessian sparsity
        t = Dict(
            k => 2 for (k, _) in
                Iterators.flatten(terms)
        )
        TermCombination(Set([t]))
        #=
        # square each term
        t1 = [Dict(k=>2 for (k,_) in dict)
              for dict in comb1.terms]
        # multiply each term
        t2 = Dict{Int,Int}[]
        for i in 1:length(terms)
            for j in i+1:length(terms)
                push!(t2, _merge(terms[i], terms[j]))
            end
        end
        TermCombination(union(t1, t2))
        =#
    else
        Set(
            [
                _merge(dict1, dict2)
                    for dict1 in comb1.terms,
                    dict2 in comb2.terms
            ]
        ) |> TermCombination
    end
end
Base.:*(comb1::TermCombination) = comb1
Base.iszero(c::TermCombination) = isempty(c.terms)
Base.isone(c::TermCombination) = all(isempty, c.terms)

function _sparse(t::TermCombination, n)
    I = Int[]
    J = Int[]
    for dict in t.terms
        kv = collect(pairs(dict))
        for i in 1:length(kv)
            k, v = kv[i]
            if v >= 2
                push!(I, k)
                push!(J, k)
            end
            for j in (i + 1):length(kv)
                if v >= 1 && kv[j][2] >= 1
                    push!(I, k)
                    push!(J, kv[j][1])
                end
            end
        end
    end
    s1 = sparse(I, J, fill!(BitVector(undef, length(I)), true), n, n)
    return s1 .| s1'
end

_sparse(x::Number, n) = sparse(Int[], Int[], Int[], n, n)

# 1-arg functions
combine_terms_1(lin, term) = lin ? term : term * term

# 2-arg functions
function combine_terms_2(linearity, term1, term2)

    linear11, linear22, linear12 = linearity
    term = zero(TermCombination)
    if linear11
        if !linear12
            term += term1
        end
    else
        term += term1 * term1
    end

    if linear22
        if !linear12
            term += term2
        end
    else
        term += term2 * term2
    end

    if linear12
        term += term1 + term2
    else
        term += term1 * term2
    end
    return term
end

function combine_terms_ifelse_affine(cond, iftrue, iffalse)
    return cond * cond + iftrue + iffalse
end

# Linearity propagation (Hessian-sparsity abstract interpretation)

const _LINEARITY_IFELSE_OPS = (ifelse, ifelse_eager, ifelse_branching)

"""
    $TYPEDSIGNATURES

Bottom-up abstract interpretation of `ex` over the `TermCombination` lattice.
`seeds` maps each variable to its seed lattice value. Returns the lattice value
for `ex`, or `nothing` if `ex` is constant in the variables. With `affine`,
`ifelse` conditions depending on the variables make the expression non-affine
(see `combine_terms_ifelse_affine`); otherwise the condition is treated as
constant in differentiation. `cache` memoizes per subterm.
"""
function propagate_linearity(
        ex::SymbolicT, affine::Bool, seeds,
        cache::IdDict{SymbolicT, Union{Nothing, TermCombination}} = IdDict{SymbolicT, Union{Nothing, TermCombination}}()
    )
    # seed lookup at every node, not just leaves: indexed variables are call
    # nodes (`getindex(arr, i)`) yet are atomic variables of the analysis.
    seed = get(seeds, ex, nothing)
    seed !== nothing && return seed
    iscall(ex) || return nothing
    return get!(cache, ex) do
        _propagate_linearity_call(ex, affine, seeds, cache)
    end
end

function _propagate_linearity_call(ex::SymbolicT, affine::Bool, seeds, cache)
    op = operation(ex)
    args = arguments(ex)
    nargs = length(args)

    if op === (+)
        acc = _scalar
        owned = false
        for ai in args
            ai isa SymbolicT || continue
            ci = propagate_linearity(ai, affine, seeds, cache)
            (ci === nothing || isone(ci) || ci === acc) && continue
            if acc === _scalar
                acc = ci
                continue
            end
            # The first child may be shared with a seed or the cache.
            if !owned
                acc = TermCombination(copy(acc.terms))
                owned = true
            end
            union!(acc.terms, ci.terms)
        end
        return acc
    elseif op === (*)
        acc = _scalar
        for ai in args
            ai isa SymbolicT || continue
            ci = propagate_linearity(ai, affine, seeds, cache)
            ci === nothing && continue
            acc = acc * ci
        end
        return acc
    end

    vals = Vector{Union{Nothing, TermCombination}}(undef, nargs)
    for i in eachindex(args)
        ai = args[i]
        vals[i] = ai isa SymbolicT ? propagate_linearity(ai, affine, seeds, cache) : nothing
    end

    if op === (^) && nargs == 2
        base, expo = vals
        if expo !== nothing && !isone(expo)
            # a variable exponent couples everything either argument depends on. Squaring
            # their union keeps that as one term, so products of powers do not expand.
            deps = base === nothing ? expo : base + expo
            return deps * deps
        elseif base !== nothing
            x2 = unwrap_const(args[2])
            if x2 isa Number && isone(x2)
                return base
            end
            return base * base
        end
    end

    if op in _LINEARITY_IFELSE_OPS && nargs == 3
        xc = vals[1] === nothing ? _scalar : vals[1]::TermCombination
        xt = vals[2] === nothing ? _scalar : vals[2]::TermCombination
        xf = vals[3] === nothing ? _scalar : vals[3]::TermCombination
        if affine
            return combine_terms_ifelse_affine(xc, xt, xf)
        end
        # the condition is constant in differentiation
        return xt + xf
    end

    if nargs == 1
        x1 = vals[1]
        x1 === nothing && return _scalar
        return combine_terms_1(linearity_1(op), x1::TermCombination)
    elseif nargs == 2
        t1 = vals[1] === nothing ? _scalar : vals[1]::TermCombination
        t2 = vals[2] === nothing ? _scalar : vals[2]::TermCombination
        return combine_terms_2(linearity_2(op), t1, t2)
    end
    # unknown functions of arbitrary arity: nonzero partials in all arguments
    acc = one(TermCombination)
    for v in vals
        v === nothing && continue
        acc = acc + v
    end
    return acc^2
end
