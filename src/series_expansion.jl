const SeriesCoeff = Union{Int, Rational{Int}, BigInt, Rational{BigInt}, Float64, SymbolicT}
const SeriesDict = Dict{Rational{Int}, SeriesCoeff}

"""
    TruncatedSeries(coeffs::SeriesDict, order::Rational{Int}[, var, x0])

A truncated power/Laurent/Puiseux series `Σ coeffs[e] * (var - x0)^e + O((var - x0)^order)`.

`coeffs` maps an exponent `e` (`Rational{Int}`) to its coefficient (an `Int`, a
`Rational{Int}`, a `Float64`, or a symbolic value); only exponents below `order` are kept and zero
coefficients are dropped. `var` is the expansion variable (`nothing` for a series built
without one, printed as `x`) and `x0` the expansion point (default `0`). Arithmetic (`+`,
`*`) is only defined between series with the same variable and expansion point.

The coefficient dictionary is mutable. Expansion and arithmetic return fresh dictionaries.
The direct constructor retains the supplied dictionary.
"""
struct TruncatedSeries
    coeffs::SeriesDict
    order::Rational{Int}
    var::Union{Nothing, SymbolicT}
    x0::Union{Number, SymbolicT}
end

function TruncatedSeries(coeffs::SeriesDict, order::Rational{Int})
    return TruncatedSeries(coeffs, order, nothing, 0)
end

_ts_coeff(c::Int) = c
_ts_coeff(c::Rational{Int}) = c
_ts_coeff(c::Float64) = c
function _ts_coeff(c)::SeriesCoeff
    u = value(c)
    u isa SymbolicT && return u
    u isa Int && return u
    u isa Rational{Int} && return u
    u isa Float64 && return u
    u isa BigInt && return _narrow_coeff(u)
    u isa Rational{BigInt} && return _narrow_coeff(u)
    u isa Integer && return _narrow_coeff(BigInt(u))
    u isa Rational && return _narrow_coeff(Rational{BigInt}(u))
    u isa AbstractFloat && return Float64(u)
    u isa AbstractIrrational && return unwrap(Num(u))
    return u::SeriesCoeff
end

const _Exact = Union{Integer, Rational}
const _Real = Union{Integer, Rational, AbstractFloat}

_has_float(c::Number) = c isa AbstractFloat
function _has_float(c)
    u = unwrap_const(unwrap(c))
    u isa Number && return u isa AbstractFloat
    iscall(u) || return false
    # not `SymbolicUtils.query`, which does not visit the coefficient `0.5` of `0.5a`
    return any(_has_float, arguments(u))
end

"""
    _float_like(a, b)

`a` for arithmetic with `b`. An exact `a` too large for `Int` becomes `Float64` when `b`
holds a float, so float inputs never promote to `BigFloat`; so do such numbers in a symbolic
`a`, as the `1 // factorial(big(23))` of `a/23!`.
"""
function _float_like(a, b)
    a isa SymbolicT && return _has_float(b) ? _map_numbers(n -> _float_like(n, b), a) : a
    a isa _Exact || return a
    n = _narrow_coeff(a)
    n isa Union{Int, Rational{Int}} && return n
    return _has_float(b) ? Float64(n) : n
end

_ts_div(a::_Exact, b::_Exact) = big(a) // big(b)
_ts_div(a::AbstractFloat, b::_Real) = Float64(a) / Float64(b)
_ts_div(a::_Exact, b::AbstractFloat) = Float64(a) / Float64(b)
_ts_div(a, b) = _float_like(a, b) / _float_like(b, a)

_ts_mul(a::_Exact, b::_Exact) = (big(a) * big(b))
_ts_mul(a::AbstractFloat, b::_Real) = Float64(a) * Float64(b)
_ts_mul(a::_Exact, b::AbstractFloat) = Float64(a) * Float64(b)
_ts_mul(a::SymbolicT, b::AbstractFloat) = _ts_mul(b, a)
# a float times a symbolic term, as `1e300 * (a/10^330)`, is multiplied exactly and the
# numbers of the product are rounded after, so neither underflows nor promotes to `BigFloat`
function _ts_mul(a::AbstractFloat, b::SymbolicT)
    isfinite(a) || return _float_like(a, b) * b
    return unwrap(_map_numbers(_float_coeff, unwrap(Rational{BigInt}(a) * wrap(b))))
end
_ts_mul(a, b) = _float_like(a, b) * _float_like(b, a)

_ts_add(a::_Exact, b::_Exact) = (big(a) + big(b))
_ts_add(a::AbstractFloat, b::_Real) = Float64(a) + Float64(b)
_ts_add(a::_Exact, b::AbstractFloat) = Float64(a) + Float64(b)
_ts_add(a, b) = _float_like(a, b) + _float_like(b, a)

# Exponent sums and differences, widened to `Rational{BigInt}` when `Int` arithmetic could
# overflow; a result that does not fit `Rational{Int}` can only be compared, not stored.
const _small_exp_limit = isqrt(typemax(Int) ÷ 2)

function _small_exp(r::Rational{Int})
    limit = _small_exp_limit
    return -limit <= numerator(r) <= limit && denominator(r) <= limit
end
function _narrow_exp(r::Rational{BigInt})
    return _fits_int(numerator(r)) && _fits_int(denominator(r)) ? Rational{Int}(r) : r
end
function _exp_add(a::Rational{Int}, b::Rational{Int})
    return _small_exp(a) && _small_exp(b) ? a + b : _narrow_exp(Rational{BigInt}(a) + b)
end
# An exponent that is kept in a series must fit `Rational{Int}`
_store_exp(e::Rational{Int}) = e
function _store_exp(e)
    throw(
        ArgumentError(
            "the series exponent $e is too large to represent; exponents must " *
                "fit Rational{Int}"
        )
    )
end

function _exp_sub(a::Rational{Int}, b::Rational{Int})
    return _small_exp(a) && _small_exp(b) ? a - b : _narrow_exp(Rational{BigInt}(a) - b)
end

function _ts_clean(d, order::Rational{Int})
    out = SeriesDict()
    for (e, c) in d
        e >= order && continue
        _iszero(c) && continue
        out[e] = _ts_coeff(c)
    end
    return out
end

_series_zero(order) = TruncatedSeries(SeriesDict(), Rational{Int}(order))
_series_one(order) = _series_monomial(1, 0, order)

function _series_shift(s::TruncatedSeries, de::Rational{Int}, order)
    o = Rational{Int}(order)
    d = SeriesDict(e + de => c for (e, c) in s.coeffs)
    return TruncatedSeries(_ts_clean(d, o), o, s.var, s.x0)
end

function _series_truncate(s::TruncatedSeries, order)
    return _series_shift(s, 0 // 1, min(s.order, Rational{Int}(order)))
end

function _series_monomial(c, e, order)
    o = Rational{Int}(order)
    er = Rational{Int}(e)
    d = (er < o && !_iszero(c)) ? SeriesDict(er => _ts_coeff(c)) : SeriesDict()
    return TruncatedSeries(d, o)
end

function _series_valuation(s::TruncatedSeries)
    return isempty(s.coeffs) ? s.order : minimum(keys(s.coeffs))
end

Base.isempty(s::TruncatedSeries) = isempty(s.coeffs)

_series_coeff_at(s::TruncatedSeries, e) = get(s.coeffs, Rational{Int}(e), 0)

_same_point(a::Number, b::Number) = a == b
_same_point(a, b) = isequal(a, b)

function _check_basis(a::TruncatedSeries, b::TruncatedSeries)
    isequal(a.var, b.var) && _same_point(a.x0, b.x0) && return nothing
    throw(ArgumentError(lazy"cannot combine a series in $(_basis_string(a)) with a series in $(_basis_string(b)): the expansion variables or points differ"))
end

function Base.:+(a::TruncatedSeries, b::TruncatedSeries)
    _check_basis(a, b)
    o = min(a.order, b.order)
    d = SeriesDict()
    for (e, c) in a.coeffs
        e < o && (d[e] = c)
    end
    for (e, c) in b.coeffs
        e < o || continue
        d[e] = haskey(d, e) ? _ts_add(d[e], c) : c
    end
    return TruncatedSeries(_ts_clean(d, o), o, a.var, a.x0)
end

Base.:*(a::TruncatedSeries, b::TruncatedSeries) = _series_mul(a, b, typemax(Int) // 1)

# `a * b`, truncated at `omax`
function _series_mul(a::TruncatedSeries, b::TruncatedSeries, omax::Rational{Int})
    _check_basis(a, b)
    va = _series_valuation(a)
    vb = _series_valuation(b)
    o = min(a.order + vb, b.order + va, omax)
    d = SeriesDict()
    for (e1, c1) in a.coeffs, (e2, c2) in b.coeffs

        e = _exp_add(e1, e2)
        e < o || continue
        e = _store_exp(e)
        prod = _ts_mul(c1, c2)
        d[e] = haskey(d, e) ? _ts_add(d[e], prod) : prod
    end
    return TruncatedSeries(_ts_clean(d, o), o, a.var, a.x0)
end

function _series_scale(c, s::TruncatedSeries, mul = _ts_mul)
    _iszero(c) && return TruncatedSeries(SeriesDict(), s.order, s.var, s.x0)
    d = SeriesDict(e => mul(c, cc) for (e, cc) in s.coeffs)
    return TruncatedSeries(_ts_clean(d, s.order), s.order, s.var, s.x0)
end

function _unit_tail(s::TruncatedSeries, e0::Rational{Int}, c0, rel::Rational{Int})
    g = SeriesDict()
    for (e, c) in s.coeffs
        e > e0 && (g[e - e0] = _ts_div(c, c0))
    end
    return TruncatedSeries(_ts_clean(g, rel), rel)
end

function _compose_terms(delta::TruncatedSeries, order)
    isempty(delta) && return 0
    v = _series_valuation(delta)
    v > 0 || error("composition needs a vanishing inner series, got valuation $v")
    order <= 0 && return 0
    return Int(ceil(order / v))
end

"""
    _compose(c, delta, order)

`Σ_k c(k) * delta^k` truncated at `order`, for a series `delta` that vanishes at 0.
"""
function _compose(c, delta::TruncatedSeries, order::Rational{Int})
    acc = _series_monomial(c(0), 0, order)
    dpow = _series_one(order)
    for k in 1:_compose_terms(delta, order)
        dpow = _series_mul(dpow, delta, order)
        ck = c(k)
        _iszero(ck) || (acc = acc + _series_scale(ck, dpow))
    end
    return acc
end

# The exponents below `order` of `Σ_k c(k) * delta^k` that a float coefficient of `delta`, or a
# `c(k)` with `isfloat(k)`, can reach
function _float_exponents(c, isfloat, delta::TruncatedSeries, order::Rational{Int})
    function sums(as, bs)
        es = Set{Rational{Int}}()
        for a in as, b in bs
            e = _exp_add(a, b)
            e < order && push!(es, _store_exp(e))
        end
        return es
    end
    exps = keys(delta.coeffs)
    float_exps = [e for (e, v) in delta.coeffs if _has_float(v)]
    # the exponents of `delta^k`, and those of its terms with a float factor
    all_k, float_k = Set([0 // 1]), Set{Rational{Int}}()
    found = Set{Rational{Int}}()
    for k in 1:_compose_terms(delta, order)
        all_k, float_k = sums(all_k, exps), union(sums(float_k, exps), sums(all_k, float_exps))
        _iszero(c(k)) || union!(found, isfloat(k) ? all_k : float_k)
    end
    return found
end

# `f` applied to the numbers of the sums, products and quotients in `u`, as the `100.0` of
# `100.0a`; numbers inside other calls, such as an exponent, are kept
function _map_numbers(f, u)
    u isa Number && return f(u)
    u isa SymbolicT || return u
    SymbolicUtils.isconst(u) && return _map_numbers(f, unwrap_const(u))
    op = iscall(u) ? operation(u) : nothing
    op in (+, *, /) || return u
    args = arguments(u)
    op === (/) && return unwrap(wrap(_map_numbers(f, args[1])) / wrap(_map_numbers(f, args[2])))
    new = SymbolicUtils.ArgsT{VartypeT}()
    for a in args
        b = _map_numbers(f, a)
        push!(new, b isa SymbolicT ? b : SConst(b))
    end
    return op === (+) ? SymbolicUtils.add_worker(VartypeT, new) :
        SymbolicUtils.mul_worker(VartypeT, new)
end
_exact_number(v) = v isa AbstractFloat && isfinite(v) ? Rational{BigInt}(v) : v

# `scale * Σ_k c(k) * delta^k`, in exact arithmetic, so `delta^k` cannot overflow before it is
# scaled by `c(k) = 1/k!`, as in `exp(100.0x)`, or by `scale`, as in `0.01*sqrt(1 + 10^4x^2)`.
# Floats, also those in symbolic coefficients as `100.0a`, are converted to exact rationals, and
# only the exponents that a float reaches (`_float_exponents`) are rounded to `Float64`.
# `isfloat(k)` defaults to whether `c(k)` holds a float.
function _compose_exact(
        c, delta::TruncatedSeries, order::Rational{Int}; isfloat = nothing, scale = 1
    )
    floats = any(_has_float, values(delta.coeffs)) || _has_float(scale) ||
        (isfloat !== nothing && any(isfloat, 1:_compose_terms(delta, order)))
    rounded = isfloat === nothing ? c : (k -> isfloat(k) ? _float_coeff(c(k)) : c(k))
    if !floats
        s = _compose(rounded, delta, order)
        return isone(scale) ? s : _series_scale(scale, s)
    end
    isfloat = something(isfloat, k -> _has_float(c(k)))
    exact(v) = _map_numbers(_exact_number, v)
    ed = TruncatedSeries(SeriesDict(e => exact(v) for (e, v) in delta.coeffs), delta.order)
    # the constant term `c(0)` does not depend on `delta`
    s = _series_monomial(exact(rounded(0)), 0, order) + _compose(k -> k == 0 ? 0 : exact(c(k)), ed, order)
    # a float `scale` reaches every exponent
    fe = _has_float(scale) ? keys(s.coeffs) : _float_exponents(c, isfloat, delta, order)
    float0 = _has_float(rounded(0)) || _has_float(scale)
    sc = exact(scale)
    d = SeriesDict()
    for (e, v) in s.coeffs
        v = _ts_mul(sc, v)
        d[e] = e in fe || (iszero(e) && float0) ? _ts_coeff(_map_numbers(_float_coeff, v)) : v
    end
    return TruncatedSeries(_ts_clean(d, order), order)
end

function _split_const(f, arg, x, order::Rational{Int})
    s = _nseries(arg, x, max(order, 1 // 1))
    e0 = _series_valuation(s)
    e0 < 0 && throw(
        ArgumentError(
            lazy"$f of an expression with a pole (leading x^$e0) has no Laurent/Puiseux series at $x = 0"
        )
    )
    delta = TruncatedSeries(filter(p -> !iszero(p.first), s.coeffs), s.order)
    return _series_coeff_at(s, 0), delta
end

_exp_coeff(k) = 1 // factorial(big(k))
_sin_coeff(k) = isodd(k) ? (iseven(k ÷ 2) ? 1 : -1) // factorial(big(k)) : 0
_cos_coeff(k) = iseven(k) ? (iseven(k ÷ 2) ? 1 : -1) // factorial(big(k)) : 0
_log1p_coeff(k) = isodd(k) ? 1 // k : -1 // k
_binom_coeff(q, k) = prod(q - j for j in 0:(k - 1); init = big(1) // 1) // factorial(big(k))

function _fmt_exp(e::Rational{Int})
    return denominator(e) == 1 ? string(numerator(e)) : string("(", e, ")")
end

_fmt_pow(v::String, e::Rational{Int}) = e == 1 ? v : string(v, "^", _fmt_exp(e))

function _coeff_is(c, v)
    return !(value(c) isa AbstractFloat) && ((c isa Number && c == v) || isequal(value(c), v))
end

function _fmt_term(c, e::Rational{Int}, v::String)
    cc = (c isa Rational && denominator(c) == 1) ? numerator(c) : c
    if e == 0
        return string(cc)
    end
    xpart = _fmt_pow(v, e)
    if _coeff_is(cc, 1)
        return xpart
    elseif _coeff_is(cc, -1)
        return string("-", xpart)
    end
    cstr = _fmt_coeff(cc)
    return string(cstr, "*", xpart)
end

function _fmt_coeff(c)
    c isa Integer && return string(c)
    c isa Rational && return string("(", c, ")")
    u = value(c)
    if u isa SymbolicT && iscall(u)
        return string("(", c, ")")
    end
    return string(c)
end

_basis_string(s::TruncatedSeries) = s.var === nothing ? "x" : _shifted_var(s.var, s.x0)

function Base.show(io::IO, s::TruncatedSeries)
    v = _basis_string(s)
    oterm = string("O(", _fmt_pow(v, s.order), ")")
    if isempty(s.coeffs)
        print(io, oterm)
        return
    end
    terms = sort(collect(keys(s.coeffs)))
    io2 = IOBuffer()
    first = true
    for e in terms
        t = _fmt_term(s.coeffs[e], e, v)
        if first
            print(io2, t)
            first = false
        elseif startswith(t, "-")
            print(io2, " - ", t[2:end])
        else
            print(io2, " + ", t)
        end
    end
    print(io2, " + ", oterm)
    return print(io, String(take!(io2)))
end

# `occursin_info` for an integral, whose limits can hold `x` and whose variable is bound
function _series_has_var(expr, x)
    u, ux = unwrap(expr), unwrap(x)
    u isa SymbolicT && _has_integral(u) && return occursin_info(ux, u, false)
    return SymbolicUtils.query(isequal(ux), u)
end

_nseries(expr, x, order::Integer) = _nseries(expr, x, Rational{Int}(order))
# Drops the coefficients proven to be zero by `_certified_sign`: the leading ones, or all of
# them with `leading_only = false`. Every series goes through this, so a constant that is
# proven zero anywhere is zero everywhere.
function _drop_exact_zeros!(s; leading_only = true)
    if !leading_only
        filter!(p -> _certified_sign(last(p)) !== 0, s.coeffs)
        return s
    end
    while !isempty(s)
        e = _series_valuation(s)
        _certified_sign(s.coeffs[e]) === 0 || break
        delete!(s.coeffs, e)
    end
    return s
end

const _SERIES_CACHE = :Symbolics_expand_series_cache

# Within one `expand_series` call, the series of each subexpression is computed once for the
# largest cutoff asked, and lower cutoffs are truncations of it, so nested expressions such as
# `sqrt(1 + sin(sqrt(1 + sin(x))))` are not expanded again at each level
function _nseries(expr, x, order::Rational{Int})
    cache = get(task_local_storage(), _SERIES_CACHE, nothing)
    cache === nothing && return _drop_exact_zeros!(_nseries_impl(expr, x, order))
    key = (unwrap(expr), unwrap(x))
    s = get(cache, key, nothing)
    if s === nothing || s.order < order
        s = _drop_exact_zeros!(_nseries_impl(expr, x, order))
        cache[key] = s
    end
    t = s.order == order ? TruncatedSeries(copy(s.coeffs), s.order, s.var, s.x0) :
        _series_truncate(s, order)
    return _drop_exact_zeros!(t)
end

_is_held(u, op) = SymbolicUtils.isterm(u) && operation(u) === op

# `Σ args`, adding the coefficients of each exponent once
function _nseries_sum(args, x, order::Rational{Int})
    terms = Dict{Rational{Int}, Vector{SeriesCoeff}}()
    o = order
    for arg in args
        s = _nseries(arg, x, order)
        o = min(o, s.order)
        for (e, c) in s.coeffs
            push!(get!(() -> SeriesCoeff[], terms, e), c)
        end
    end
    d = SeriesDict()
    for (e, cs) in terms
        e < o && (d[e] = _sum_coeffs(cs))
    end
    return TruncatedSeries(_ts_clean(d, o), o)
end

# numbers are added with `_ts_add`, and symbolic values in one `add_worker`
function _sum_coeffs(cs)
    length(cs) == 1 && return only(cs)
    n, syms = 0, SymbolicUtils.ArgsT{VartypeT}()
    for c in cs
        c isa SymbolicT ? push!(syms, c) : (n = _ts_add(n, c))
    end
    isempty(syms) && return n
    s = length(syms) == 1 ? only(syms) : SymbolicUtils.add_worker(VartypeT, syms)
    return _ts_add(s, n)
end

function _nseries_impl(expr, x, order::Rational{Int})
    u = unwrap(expr)
    ux = unwrap(x)

    isequal(u, ux) && return _series_monomial(1, 1, order)

    _series_has_var(u, ux) || return _series_monomial(_closed_const(u), 0, order)

    # arithmetic held by `Symbolics.term`, as `term(/, 1, x)`, is expanded as the canonical one
    if SymbolicUtils.isadd(u) || _is_held(u, +)
        return _nseries_sum(arguments(u), x, order)

    elseif _is_held(u, -)
        args = arguments(u)
        neg = _series_scale(-1, _nseries(last(args), x, order))
        return length(args) == 1 ? neg : _nseries(first(args), x, order) + neg

    elseif SymbolicUtils.ismul(u) || _is_held(u, *)
        args = arguments(u)
        lead = [_lead_exp(a, x).exponent for a in args]
        n0 = sum(lead)
        n0 >= order && return _series_zero(order)
        acc = _series_one(order - n0)
        for (j, arg) in enumerate(args)
            fj = _nseries(arg, x, order - n0 + lead[j])
            acc = acc * fj
        end
        return _series_truncate(acc, order)

    elseif SymbolicUtils.isdiv(u) || (_is_held(u, /) && length(arguments(u)) == 2)
        num, den = arguments(u)
        return _nseries_div(num, den, x, order)

    elseif SymbolicUtils.ispow(u) || (_is_held(u, ^) && length(arguments(u)) == 2)
        base, expo = arguments(u)
        e = value(expo)
        q = _exp_rational(e)
        q === nothing && return _nseries(exp(expo * log(base)), x, order)
        s = _nseries_pow(base, q, x, order)
        return e isa AbstractFloat ? _series_float(s) : s

    elseif SymbolicUtils.isterm(u)
        op = operation(u)
        if op === complex
            throw(
                ArgumentError(
                    "series expansion is only supported for real expressions as of now"
                )
            )
        end
        # an operator acts on the whole function, not on its value at each point
        if op isa Union{Operator, Integral}
            if op isa Differential
                ex = expand_derivatives(u)
                isequal(ex, u) || return _nseries(ex, x, order)
            end
            return _nseries_diff(expr, x, order)
        end
        args = arguments(u)
        if length(args) != 1
            op in (max, min) && return _nseries_extremum(op, u, x, order)
            op === atan && return _nseries_atan2(u, x, order)
            op in _IFELSE_OPS && return _nseries_ifelse(u, x, order)
            op === hypot && length(args) == 2 && return _nseries_hypot(u, x, order)
            if op === clamp && length(args) == 3
                # equal bounds give a constant, also at a kink of the inner `max`
                lo, hi = args[2], args[3]
                if isequal(lo, hi) || !_series_has_var(lo, ux) && !_series_has_var(hi, ux) &&
                        _certified_sign(wrap(lo) - wrap(hi)) === 0
                    _check_real_operand(args[1], x, order)
                    s = _nseries(hi, x, order)
                    return _has_float(lo) || _has_float(hi) ? _series_float(s) : s
                end
                lo_bound = Symbolics.term(max, args[1], args[2])
                return _nseries(Symbolics.term(min, lo_bound, args[3]), x, order)
            end
            return _nseries_diff(expr, x, order)
        end
        a = only(args)
        if op === sqrt
            return _nseries_pow(a, 1 // 2, x, order)
        elseif op === exp
            return _nseries_exp(a, x, order)
        elseif op === sin || op === cos
            return _nseries_trig(op, a, x, order)
        elseif op === log
            return _nseries_log(a, x, order)
        elseif op === log1p
            return _nseries_log1p(a, x, order)
        elseif op === log2 || op === log10
            return _nseries(log(wrap(a)) / Symbolics.term(log, op === log2 ? 2 : 10), x, order)
        elseif op === exp2 || op === exp10
            return _nseries_exp_base(op, a, x, order)
        else
            return _nseries_unary(op, a, x, order)
        end
    end

    return _nseries_diff(expr, x, order)
end

const _IFELSE_OPS = (ifelse, ifelse_eager, ifelse_branching)

# Operators that are real and finite at every real argument, though not always smooth
const _REAL_TOTAL_OPS = (+, -, *, abs, sign, signbit, max, min, clamp, floor, ceil)

# Throws if `u` is not real near `x = 0`, as `sqrt(-1 + x)`, without asking for a series of a
# real-total operator such as `abs`, whose kink is irrelevant when the result is discarded,
# as in the operand of `clamp(abs(x), 1, 1)`; the arguments of such operators are checked,
# each shared subtree once
function _check_real_operand(u, x, order::Rational{Int}, seen = IdDict{Any, Nothing}())
    v = unwrap(u)
    haskey(seen, v) && return nothing
    seen[v] = nothing
    if v isa SymbolicT && iscall(v) && operation(v) in _REAL_TOTAL_OPS
        foreach(a -> _check_real_operand(a, x, order, seen), arguments(v))
    else
        _nseries(v, x, order)
    end
    return nothing
end

"""
    _exp_rational(e)

The exponent `e` as a `Rational{Int}`, or `nothing` if it is not a real number. Float
exponents are converted with `rationalize`, so `1.5` becomes `3//2` and `0.1` becomes
`1//10`.
"""
_exp_rational(e::_Exact) = Rational{Int}(e)
_exp_rational(e::AbstractFloat) = isfinite(e) ? rationalize(Int, e) : nothing
_exp_rational(e) = nothing

_float_coeff(c) = c isa _Exact ? Float64(c) : c
function _series_float(s::TruncatedSeries)
    return TruncatedSeries(SeriesDict(e => _float_coeff(c) for (e, c) in s.coeffs), s.order, s.var, s.x0)
end

struct _LeadingExponent
    exponent::Rational{Int}
    found::Bool
    sign::Union{Nothing, Int}
end

# The value of a constant without `x`, folded exactly; throws if it is not real or not finite.
# The series and the leading-exponent search both use it, so they agree on poles and zeros.
function _closed_const(u)
    cval = value(u)
    if cval isa Complex
        throw(
            ArgumentError(
                "series expansion is only supported for real expressions as of now"
            )
        )
    end
    # checked before and after folding: folding finds poles such as csc(π), but can
    # also cancel an invalid part such as sqrt(-2)^2
    _is_finite_coeff(cval) || throw(ArgumentError(lazy"$u is not finite"))
    cval = _fold_exact_numeric(cval)
    # a constant proven to be exactly zero, such as log(1), is stored as 0
    cval isa SymbolicT && _certified_sign(cval) == 0 && (cval = 0)
    _is_finite_coeff(cval) || throw(ArgumentError(lazy"$u is not finite"))
    return cval
end

# The leading exponent, or a lower bound when the search reaches the cutoff.
function _lead_exp(expr, x; start = 4 // 1, cap = 256 // 1, exact = false)
    lead = _estimate_lead_exp(expr, x, start, cap)
    if exact && !lead.found
        _series_has_var(unwrap(expr), unwrap(x)) ||
            throw(ArgumentError(lazy"$expr is zero, so the quotient is not finite"))
        if lead.exponent < cap
            lead = _probe_lead_exp(expr, x, max(start, lead.exponent), cap)
        end
        lead.found ||
            throw(ArgumentError(lazy"no nonzero term of $expr below $x^$(_fmt_exp(cap)); it may be identically zero"))
    end
    return lead
end

# the factors are validated finite, so one zero factor makes the product zero
_multiply_signs(a, b) = a === 0 || b === 0 ? 0 : a === nothing || b === nothing ? nothing : a * b

function _estimate_lead_exp(expr, x, start, cap)
    u = unwrap(expr)
    ux = unwrap(x)
    isequal(u, ux) && return _LeadingExponent(1 // 1, true, 1)
    if !_series_has_var(u, ux)
        s = _certified_sign(_closed_const(u))
        # sign 0 with `found = false` means proven identically zero
        return s === 0 ? _LeadingExponent(cap, false, 0) :
            _LeadingExponent(0 // 1, true, s)
    end
    if SymbolicUtils.ismul(u) || _is_held(u, *)
        e, found, s = 0 // 1, true, 1
        for arg in arguments(u)
            lead = _lead_exp(arg, x; start, cap)
            e += lead.exponent
            found &= lead.found
            s = _multiply_signs(s, lead.sign)
        end
        return _LeadingExponent(e, found, s)
    elseif SymbolicUtils.isdiv(u) || (_is_held(u, /) && length(arguments(u)) == 2)
        num, den = arguments(u)
        nv = _lead_exp(num, x; start, cap)
        dv = _lead_exp(den, x; start, exact = true)
        return _LeadingExponent(nv.exponent - dv.exponent, nv.found, _multiply_signs(nv.sign, dv.sign))
    end
    power = _rational_power(u)
    if power !== nothing
        base, q = power
        return _lead_exp_power(base, q, x; start, cap)
    end
    return _probe_lead_exp(u, x, start, cap)
end

function _probe_lead_exp(expr, x, start, cap)
    probe = min(Rational{Int}(start), Rational{Int}(cap))
    while true
        s = _nseries(expr, x, probe)
        if !isempty(s)
            e = _series_valuation(s)
            return _LeadingExponent(e, true, _certified_sign(s.coeffs[e]))
        end
        probe >= cap && break
        probe = min(2probe, Rational{Int}(cap))
    end
    return _LeadingExponent(cap, false, nothing)
end

function _rational_power(u)
    if SymbolicUtils.ispow(u) || (_is_held(u, ^) && length(arguments(u)) == 2)
        base, expo = arguments(u)
        q = _exp_rational(value(expo))
        q === nothing || return (base, q)
    elseif SymbolicUtils.isterm(u) && operation(u) === sqrt
        return (only(arguments(u)), 1 // 2)
    end
    return nothing
end

function _lead_exp_power(base, q, x; start, cap)
    iszero(q) && return _LeadingExponent(0 // 1, true, 1)
    base_cap = q < 0 ? 256 // 1 : cap
    if 0 < q < 1
        if _small_exp(cap) && _small_exp(q)
            base_cap = cap / q
        else
            required = _narrow_exp(Rational{BigInt}(cap) / q)
            required isa Rational{Int} && (base_cap = required)
        end
    end
    lead = _lead_exp(base, x; start, cap = base_cap, exact = q < 0)
    checked = q > 0 && denominator(q) != 1 ?
        _power_domain_lead(base, x, lead, start, base_cap) : lead
    _check_real_pow(checked.sign, q, checked.exponent, base, x)
    s = checked.sign == -1 && iseven(numerator(q)) ? 1 : checked.sign
    e = q * checked.exponent
    return _LeadingExponent(e, lead.found || (checked.found && e < cap), s)
end

function _power_domain_lead(base, x, lead, start, cap)
    lead.found && return lead
    bound = max(513 // 1, cap)
    if lead.exponent < bound
        lead = _probe_lead_exp(base, x, max(start, lead.exponent), bound)
    end
    lead.found || throw(
        ArgumentError(
            lazy"could not determine the real domain of the fractional power of $base from terms below $x^$(_fmt_exp(bound))"
        )
    )
    return lead
end

function _nseries_div(num, den, x, order::Rational{Int})
    dv = _lead_exp(den, x; exact = true).exponent
    nv = _lead_exp(num, x).exponent
    nv - dv >= order && return _series_zero(order)
    recip = _nseries_reciprocal(den, x, order - nv, dv)
    num_s = _nseries(num, x, order + dv)
    return _series_truncate(num_s * recip, order)
end

function _nseries_reciprocal(den, x, order::Rational{Int}, dv::Rational{Int})
    rel_order = order + dv
    rel_order <= 0 && return _series_zero(order)
    den_s = _nseries(den, x, dv + rel_order)
    u0 = _series_coeff_at(den_s, dv)
    if _iszero(u0)
        _series_has_var(unwrap(den), unwrap(x)) ||
            throw(ArgumentError(lazy"$den is zero, so the quotient is not finite"))
        error("reciprocal: denominator leading coefficient is zero (bad valuation $dv)")
    end

    uexps = sort!(Rational{Int}[e - dv for e in keys(den_s.coeffs) if e - dv > 0])
    # The exponents of the reciprocal are the sums of exponents in `uexps` below `rel_order`
    reach, todo = Set((0 // 1,)), [0 // 1]
    while !isempty(todo)
        e = pop!(todo)
        for f in uexps
            (ef = _exp_add(e, f)) < rel_order || break
            ef = _store_exp(ef)
            ef in reach || (push!(reach, ef); push!(todo, ef))
        end
    end

    r = SeriesDict()
    r[0 // 1] = _ts_div(1, u0)
    for e in sort!(collect(reach))
        iszero(e) && continue
        s = 0
        for f in uexps
            f > e && break
            rem = _exp_sub(e, f)
            rem isa Rational{Int} && haskey(r, rem) || continue
            s = _ts_add(s, _ts_mul(_series_coeff_at(den_s, dv + f), r[rem]))
        end
        _iszero(s) || (r[e] = _ts_coeff(-_ts_div(s, u0)))
    end

    return _series_shift(TruncatedSeries(r, rel_order), -dv, order)
end

function _nseries_pow(base, q::Rational{Int}, x, order::Rational{Int}; real_root = false)
    if q == 0
        # `base^0` is 1, but `base` must still be real
        _check_real_operand(base, x, order)
        return _series_one(order)
    end
    if q > 0 && denominator(q) == 1
        p = Int(q)
        v = _lead_exp(base, x).exponent
        b = _nseries(base, x, max(order - (p - 1) * v, v + 1))
        res = nothing
        while p > 0
            isodd(p) && (res = res === nothing ? b : res * b)
            p >>= 1
            p > 0 && (b = b * b)
        end
        return _series_truncate(res, order)
    end
    cap = q < 0 ? 256 // 1 : max(256 // 1, order / q)
    lead = _lead_exp(base, x; cap, exact = q < 0)
    if q > 0 && !real_root
        lead = _power_domain_lead(base, x, lead, 4 // 1, cap)
    end
    e0 = lead.exponent
    base_s = nothing
    if !lead.found
        e0 * q >= order && return _series_zero(order)
        base_s = _nseries(base, x, order / q)
        isempty(base_s) && return _series_zero(order)
        e0 = _series_valuation(base_s)
    end
    rel = order - e0 * q
    if rel <= 0
        real_root || _check_real_pow(lead.sign, q, e0, base, x)
        return _series_zero(order)
    end
    if base_s === nothing || base_s.order < e0 + rel
        base_s = _nseries(base, x, e0 + rel)
    end
    c0 = _series_coeff_at(base_s, e0)
    _iszero(c0) && error("_nseries_pow: base leading coefficient zero")
    coefficient_sign = denominator(q) == 1 ? nothing : _certified_sign(c0)
    negative_root = real_root && coefficient_sign == -1
    scale_sign = negative_root ? 1 : coefficient_sign
    _check_real_pow(scale_sign, q, e0, base, x)
    scale = _pow_const(negative_root ? -c0 : c0, q; coefficient_sign = scale_sign)
    g = _unit_tail(base_s, e0, c0, rel)
    scale = negative_root ? -scale : scale
    # a float scale is applied before rounding, as `0.01` in `sqrt(0.0001 + x^2)`, whose terms
    # `binomial(1//2, k) * 10^4k` overflow `Float64` by themselves
    if _has_float(scale)
        acc = _compose_exact(k -> _binom_coeff(q, k), g, rel; scale)
        return _series_shift(acc, e0 * q, order)
    end
    acc = _compose_exact(k -> _binom_coeff(q, k), g, rel)
    return _series_shift(_series_scale(scale, acc), e0 * q, order)
end

"""
    _iroot(n, k)

The non-negative integer `r` with `r^k == n`, or `nothing` if `n` is not a perfect
`k`-th power.
"""
function _iroot(n::BigInt, k::Int)
    n < 0 && return nothing
    n < 2 && return n
    r = big(2)^cld(ndigits(n; base = 2), k)  # integer Newton iteration from above
    while true
        s = ((k - 1) * r + n ÷ r^(k - 1)) ÷ k
        s < r || break
        r = s
    end
    return r^k == n ? r : nothing
end

function _requires_positive_x(expr, x)
    u, ux = unwrap(expr), unwrap(x)
    u isa SymbolicT || return false
    # the branches of a conditional are not visited
    unbranched(t) = iscall(t) && !(operation(t) in _IFELSE_OPS)
    return SymbolicUtils.query(u; recurse = unbranched) do t
        unbranched(t) && !isequal(t, ux) || return false
        power = _rational_power(t)
        power === nothing && return false
        base, q = power
        iseven(denominator(q)) || return false
        lead = _lead_exp(base, x)
        e = lead.exponent
        return lead.found && lead.sign == 1 && isodd(numerator(e)) && isodd(denominator(e))
    end
end

function _check_real_pow(
        s, q::Rational{Int}, e::Rational{Int} = 0 // 1, base = nothing, x = nothing
    )
    denominator(q) == 1 && return nothing
    s == -1 && throw(
        ArgumentError(
            "series expansion is only supported for real expressions as of now"
        )
    )
    # an uncertified sign (`nothing`) can be positive, so it is checked too
    if s !== 0 && iseven(denominator(q)) && isodd(denominator(e)) && iseven(numerator(e))
        v = e * q
        isodd(numerator(v)) && !_requires_positive_x(base, x) &&
            throw(
            ArgumentError(
                "the principal fractional power requires an absolute value at the expansion point"
            )
        )
    end
    return nothing
end

_root_term(v, q) = q == 1 // 2 ? Symbolics.term(sqrt, v) : Symbolics.term(^, v, q)

"""
    _pow_const(c0, q)

`c0^q` for a nonzero constant `c0`: exact when `c0` is rational and the root is
rational, a `Float64` when `c0` is a float, symbolic otherwise. Fractional powers of
negative numbers throw, since their principal value is complex.
"""
function _pow_const(
        c0, q::Rational{Int};
        coefficient_sign = denominator(q) == 1 ? nothing : _certified_sign(c0)
    )
    vc = value(c0)
    _check_real_pow(coefficient_sign, q)
    vc isa AbstractFloat && return Float64(vc)^Float64(q)
    vc isa Union{Integer, Rational} || return _root_term(vc, q)
    b = Rational{BigInt}(vc)
    denominator(q) == 1 && return _narrow_coeff(b^numerator(q))
    rn = _iroot(numerator(b), denominator(q))
    rd = _iroot(denominator(b), denominator(q))
    (rn === nothing || rd === nothing) && return _root_term(vc, q)
    return _narrow_coeff((rn // rd)^numerator(q))
end

function _nseries_exp(arg, x, order::Rational{Int})
    c0, delta = _split_const(exp, arg, x, order)
    s = _compose_exact(_exp_coeff, delta, order)
    return _iszero(c0) ? s : _series_scale(_sym_call(exp, c0), s)
end

function _sym_call(op, c)
    sc = op(wrap(c))
    return _fold_exact_numeric(unwrap(sc))
end

# `b^(c0 + d) = b^c0 * exp(log(b)*d)`, so `exp2(1) == 2` exactly. A float coefficient of `d`
# gives a float `log(b)`, so `exp2(100.0x)` takes the overflow-safe path of `exp(100.0x)`.
# Other coefficients, also symbolic ones with a float such as `0.5a`, keep `log(b)` exact, so
# `exp2(0.5a*x) - 1 - log(2)*0.5a*x` cancels its linear term. `b^c0` is the scale of the
# composition, applied before rounding, so the high terms of `exp2(1000.0 + x)` do not underflow.
function _nseries_exp_base(op, arg, x, order::Rational{Int})
    b = op === exp2 ? 2 : 10
    c0, delta = _split_const(op, arg, x, order)
    lb = Symbolics.term(log, b)
    d = SeriesDict(
        e => _ts_mul(c isa AbstractFloat ? log(Float64(b)) : lb, c) for (e, c) in delta.coeffs
    )
    p = _iszero(c0) ? 1 : c0 isa _Exact ?
        something(_exact_arith(^, (b, c0)), Symbolics.term(^, b, c0)) : _sym_call(op, c0)
    ds = TruncatedSeries(_ts_clean(d, delta.order), delta.order)
    return _compose_exact(_exp_coeff, ds, order; scale = p)
end

# `hypot(a, b) = sqrt(a^2 + b^2)`. With a float constant term and numeric coefficients, `a`
# and `b` are divided by the larger constant and expanded in exact arithmetic, and the scale
# is applied before rounding, so neither `hypot(1e200 + x, 1e200)` nor high terms of
# `hypot(0.01, x)` overflow or underflow
function _nseries_hypot(u, x, order::Rational{Int})
    a, b = map(wrap, arguments(u))
    o = max(order, 1 // 1)
    sa, sb = _nseries(a, x, o), _nseries(b, x, o)
    const_term(t) = _series_valuation(t) < 0 ? nothing : value(_series_coeff_at(t, 0))
    cs = (const_term(sa), const_term(sb))
    numeric(t) = all(c -> c isa _Real && isfinite(c), values(t.coeffs))
    if all(c -> c isa _Real, cs) && any(c -> c isa AbstractFloat, cs) && numeric(sa) &&
            numeric(sb)
        s = Float64(maximum(abs, cs))
        if s > 0 && isfinite(s)
            S = Rational{BigInt}(s)
            exact(t) = TruncatedSeries(
                SeriesDict(e => _narrow_coeff(Rational{BigInt}(c) / S) for (e, c) in t.coeffs),
                t.order
            )
            ea, eb = exact(sa), exact(sb)
            w = ea * ea + eb * eb
            c0 = _series_coeff_at(w, 0)
            g = _unit_tail(w, 0 // 1, c0, order)
            acc = _compose_exact(k -> _binom_coeff(1 // 2, k), g, order)
            r = BigFloat(s) * sqrt(BigFloat(c0))
            d = SeriesDict(e => Float64(r * c) for (e, c) in acc.coeffs)
            return TruncatedSeries(_ts_clean(d, order), order)
        end
    end
    return _nseries(sqrt(a^2 + b^2), x, order)
end

function _nseries_trig(op, arg, x, order::Rational{Int})
    c0, delta = _split_const(op, arg, x, order)
    if _iszero(c0)
        return _compose_exact(op === sin ? _sin_coeff : _cos_coeff, delta, order)
    end
    sd = _compose_exact(_sin_coeff, delta, order)
    cd = _compose_exact(_cos_coeff, delta, order)
    s0, k0 = _sym_call(sin, c0), _sym_call(cos, c0)
    return op === sin ? _series_scale(s0, cd) + _series_scale(k0, sd) :
        _series_scale(k0, cd) + _series_scale(-s0, sd)
end

function _nseries_log(arg, x, order::Rational{Int})
    arg_s = _nseries(arg, x, max(order, 1 // 1))
    e0 = _series_valuation(arg_s)
    e0 == 0 || throw(
        ArgumentError(
            "log of an expression with leading x^$e0 at $x = 0 has a log(x) term and is not a " *
                "Laurent/Puiseux series"
        )
    )
    c0 = _series_coeff_at(arg_s, 0)
    s = _certified_sign(c0)
    s == 0 && throw(
        ArgumentError(
            "log of an expression that vanishes at $x = 0 has no Laurent/Puiseux series"
        )
    )
    s == -1 && throw(
        ArgumentError(
            "series expansion is only supported for real expressions as of now"
        )
    )
    g = _unit_tail(arg_s, 0 // 1, c0, order)
    l0 = _iszero(c0 - 1) ? 0 : _sym_call(log, c0)
    return _compose_exact(k -> k == 0 ? l0 : _log1p_coeff(k), g, order)
end

# `log1p(c0 + d) = log1p(c0) + log1p(d / (1 + c0))`: the constant `c0` is not added to 1, so
# a small float such as `1e-20` is not rounded away
function _nseries_log1p(arg, x, order::Rational{Int})
    c0, delta = _split_const(log1p, arg, x, order)
    s = _certified_sign(wrap(c0) + 1)
    s == 0 && throw(
        ArgumentError(
            "log1p of an expression that is -1 at $x = 0 has no Laurent/Puiseux series"
        )
    )
    s == -1 && throw(
        ArgumentError(
            "series expansion is only supported for real expressions as of now"
        )
    )
    g = _unit_tail(delta, 0 // 1, _ts_add(1, c0), order)
    l0 = _iszero(c0) ? 0 : _sym_call(log1p, c0)
    return _compose_exact(k -> k == 0 ? l0 : _log1p_coeff(k), g, order)
end

function _nseries_diff(expr, x, order::Rational{Int})
    maxord = ceil(Int, order) - 1
    maxord < 0 && return _series_zero(order)
    cs = _taylor_coeffs(unwrap(expr), unwrap(x), 0, maxord)
    foreach(c -> _check_finite(c, expr, x), cs)
    d = SeriesDict(Rational{Int}(k - 1) => c for (k, c) in enumerate(cs))
    return TruncatedSeries(_ts_clean(d, order), order)
end

"""
    _taylor_coeffs(f, y, c0, K)

Exact Taylor coefficients `[f(c0), f'(c0), f''(c0)/2!, …]` of `f` in `y` about `y = c0`,
through order `K`. Values are kept symbolic unless exact (see `_fold_exact_numeric`).
"""
# `taylor_coeff` from taylor.jl is not used: it expands only about 0, its default `fold`
# approximates irrational values by rationals (#1299), and its `factorial(n)` overflows
# for n > 20.
function _taylor_coeffs(f, y, c0, K::Int)
    return _taylor_coeffs(_taylor_derivs(f, y, c0, K))
end
function _taylor_coeffs(ds)
    # a float in a symbolic `d` would make `f * d` a `BigFloat`; `d` is folded first, as
    # `Float64(f)` underflows for k > 170
    function scale(k, d)
        f = 1 // factorial(big(k))
        d isa Number || _has_float(d) && (d = _fold_exact_numeric(d))
        # a derivative that overflows `Float64` is left for the caller to reject or rewrite
        d isa Number || !_has_float(d) || _is_finite_coeff(d) || return d
        return d isa Number ? f * d : _ts_mul(f, d)
    end
    return SeriesCoeff[
        _ts_coeff(_fold_exact_numeric(scale(k, d)))
            for (k, d) in zip(0:(length(ds) - 1), ds)
    ]
end

# The derivatives `[f(c0), f'(c0), …, f^(K)(c0)]` of `f` in `y`
function _taylor_derivs(f, y, c0, K::Int)
    D = Differential(y)
    # an exact center in BigInt, so that high derivatives at `1//2` do not overflow `Int`;
    # not 0, as `1.0 + big(0)` is a `BigFloat`
    c0 = c0 isa _Exact && !iszero(c0) ? big(c0) : c0
    at_c0 = SymbolicUtils.Substituter{false}(y => c0, symdiff_substitute_filter)
    # `substitute` does not enter the limits of an integral, so integrals are handled apart
    integrals = _has_integral(unwrap(f))
    ds = Vector{Union{Number, SymbolicT}}(undef, K + 1)
    # in `Int`, the coefficients of high derivatives wrap around, as in the 22nd of `tan`; a
    # `BigInt` factor keeps them in `BigInt`, and is divided out exactly
    cur = expand_derivatives(unwrap(_DERIV_SEED * wrap(f)))
    for k in 0:K
        k > 0 && (cur = expand_derivatives(D(cur)))
        d = value(integrals ? _subst_integrals(cur, y, at_c0) : at_c0(cur))
        ds[k + 1] = _unseed(d)
    end
    return ds
end
const _DERIV_SEED = big(2)^64
# `d / _DERIV_SEED`, dividing the numeric factor of each term of a sum
function _unseed(d)
    d isa Number && return _narrow_coeff(_ts_div(d, _DERIV_SEED))
    op = d isa SymbolicT && iscall(d) ? operation(d) : nothing
    (op === (+) || op === (*)) || return _ts_mul(1 // _DERIV_SEED, d)
    args = SymbolicUtils.ArgsT{VartypeT}()
    seen = false
    for a in arguments(d)
        n = unwrap_const(a)
        # in a product, only its numeric factor is divided
        if op === (+) || (n isa Number && !seen)
            v = _unseed(n)
            seen = true
            push!(args, v isa SymbolicT ? v : SConst(v))
        else
            push!(args, a)
        end
    end
    op === (*) && !seen && return _ts_mul(1 // _DERIV_SEED, d)
    return op === (+) ? SymbolicUtils.add_worker(VartypeT, args) :
        SymbolicUtils.mul_worker(VartypeT, args)
end

"""
    _subst_integrals(ex, y, sub)

`ex` with `y` replaced by the substituter `sub`, also in the limits of an `Integral`, which
`substitute` does not enter. An integral over equal limits, or of `0`, is `0`, and an integral
of a number is evaluated by `Integral`'s method for numbers; its integrand is left unchanged
when `y` is the integration variable. Subtrees without an integral are substituted by `sub`.
Each shared subtree is visited once, and unchanged subtrees and limits are kept as they are, so
`Integral(t in (0, 1))(t)` keeps its `Int` limits and its hash.
"""
function _subst_integrals(ex, y, sub)
    return _subst_integrals(unwrap(ex), y, sub, IdDict{Any, Any}(), IdDict{Any, Bool}())
end
function _subst_integrals(u, y, sub, memo, integrals)
    u isa SymbolicT || return u
    haskey(memo, u) && return memo[u]
    rec(a) = _subst_integrals(unwrap(a), y, sub, memo, integrals)
    r = if !_has_integral(u, integrals)
        _series_has_var(u, y) ? unwrap(sub(u)) : u
    elseif operation(u) isa Integral && operation(u).domain.domain isa IntervalSets.AbstractInterval
        op = operation(u)
        v = op.domain.variables
        ends = map(unwrap, IntervalSets.endpoints(op.domain.domain))
        lo, hi = map(t -> _fold_exact_numeric(rec(t)), ends)
        arg0 = only(arguments(u))
        arg = isequal(v, y) ? arg0 : rec(arg0)
        n = unwrap_const(arg)
        same = isequal(ends[1], lo) && isequal(ends[2], hi)
        if _iszero(arg) || _certified_sign(wrap(hi) - wrap(lo)) === 0
            0
        elseif same && arg === arg0 && !(n isa Number)
            u
        else
            I = same ? op :
                Integral(VarDomainPairing(v, IntervalSets.ClosedInterval(wrap(lo), wrap(hi))))
            unwrap(n isa Number ? I(n) : I(wrap(arg)))
        end
    else
        args = arguments(u)
        new = map(rec, args)
        all(splat(===), zip(args, new)) ? u :
            maketerm(typeof(u), operation(u), map(b -> b isa Number ? SConst(b) : b, new), metadata(u))
    end
    memo[u] = r
    return r
end

# `_has_integral`, visiting each shared subtree once
function _has_integral(u, seen::IdDict{Any, Bool})
    u isa SymbolicT && iscall(u) || return false
    haskey(seen, u) && return seen[u]
    r = operation(u) isa Integral || any(a -> _has_integral(unwrap(a), seen), arguments(u))
    seen[u] = r
    return r
end

_is_finite_coeff(c::Number) = isfinite(c)
function _is_finite_coeff(c)
    u = unwrap(c)
    u isa Number && return _is_finite_coeff(u)
    SymbolicUtils.isconst(u) && return _is_finite_coeff(unwrap_const(u))
    iscall(u) || return true
    args = arguments(u)
    all(_is_finite_coeff, args) || return false
    _outside_domain(operation(u), args) && return false
    if all(a -> unwrap_const(unwrap(a)) isa Number, args)
        nums = map(a -> unwrap_const(unwrap(a)), args)
        r = try
            _exact_arith(operation(u), nums)
        catch err
            # as `trigamma(big(1))`; not narrowed first, as `cosh(big(1000))` is finite
            err isa MethodError || return false
            try
                narrow(a) = a isa Integer && _fits_int(a) ? Int(a) : Float64(a)
                operation(u)(map(narrow, nums)...)
            catch
                return false
            end
        end
        return !(r isa Number) || _is_finite_coeff(r)
    end
    return true
end

# `true` when the constant arguments are proven to lie outside the real domain of `op`, also
# when they are symbolic, as `log(sqrt(2)*sqrt(8) - 4)`
function _outside_domain(op, args)
    sgn(t = 0) = _certified_sign(wrap(args[1]) - t)
    if op === (/) || op === (^)
        e = unwrap_const(unwrap(args[2]))
        op === (/) && return _certified_sign(e) === 0
        e isa Real || return false
        return (e < 0 && sgn() === 0) || (!isinteger(e) && sgn() === -1)
    end
    length(args) == 1 || return false
    op in (log, log2, log10) && return sgn() in (0, -1)
    op === log1p && return sgn(-1) in (0, -1)
    op === sqrt && return sgn() === -1
    op in (asin, acos) && return sgn(1) === 1 || sgn(-1) === -1
    op in (asec, acsc) && return sgn(1) === -1 && sgn(-1) === 1
    op === acosh && return sgn(1) === -1
    op === atanh && return sgn(1) in (0, 1) || sgn(-1) in (0, -1)
    op === acoth && return sgn(1) in (0, -1) && sgn(-1) in (0, 1)
    return false
end

function _check_finite(c, expr, x)
    _is_finite_coeff(c) && return nothing
    throw(
        ArgumentError(
            lazy"$expr is not analytic at $x = 0 (a Taylor coefficient is $c); its series expansion is not supported"
        )
    )
end

# Signs of `d` just right and just left of `x = 0`, from its leading term `c*x^e`; the left
# side is omitted where `x^e` is not real. `nothing` if the sign of `c` cannot be certified.
function _side_signs(d, x, e::Rational{Int})
    s = _certified_sign(_series_coeff_at(_nseries(d, x, e + 1), e))
    (s === nothing || s == 0) && return nothing
    iseven(denominator(e)) && return (s,)
    return (s, isodd(numerator(e)) ? -s : s)
end

function _exact_float_increments(s::TruncatedSeries)
    d = SeriesDict(e => _exact_number(c) for (e, c) in s.coeffs)
    return TruncatedSeries(d, s.order, s.var, s.x0)
end

function _atan_scale(w, c)
    if w isa _Exact && c isa AbstractFloat && isfinite(c)
        return Float64(w * Rational{BigInt}(c))
    end
    return _ts_mul(w, c)
end

function _nseries_atan2(u, x, order)
    y, z = arguments(u)
    y0, dy = _split_const(atan, y, x, order)
    z0, dz = _split_const(atan, z, x, order)
    sy, sz = _certified_sign(y0), _certified_sign(z0)
    if !(sy in (-1, 1)) && sz !== 1
        (sy === 0 && sz === -1) || throw(_not_smooth(u, x))
        if _series_has_var(y, x)
            lead = _lead_exp(y, x; exact = true)
            signs = _side_signs(y, x, lead.exponent)
            (signs !== nothing && all(>(0), signs)) || throw(_not_smooth(u, x))
        end
    end
    angle0 = _fold_exact_numeric(Symbolics.term(atan, y0, z0))
    floating = y0 isa AbstractFloat || z0 isa AbstractFloat
    # exact only when both are numbers; else the weights stay symbolic
    if y0 isa _Real && z0 isa _Real
        floating && ((dy, dz) = (_exact_float_increments(dy), _exact_float_increments(dz)))
        y0, z0 = Rational{BigInt}(y0), Rational{BigInt}(z0)
    end
    norm2 = y0^2 + z0^2
    wy, wz = _ts_div(y0, norm2), _ts_div(z0, norm2)
    # with a symbolic increment the weights are not composed exactly, so they are rounded
    real_coeffs(s) = all(v -> v isa _Real, values(s.coeffs))
    if floating && !(real_coeffs(dy) && real_coeffs(dz))
        wy, wz = _float_coeff(wy), _float_coeff(wz)
    end
    cross = _series_scale(wz, dy, _atan_scale) + _series_scale(-wy, dz, _atan_scale)
    dot = _series_scale(wy, dy, _atan_scale) + _series_scale(wz, dz, _atan_scale)
    # The normalized dot product is 1 + dot, positive near the center.
    tangent = _series_mul(cross, _compose(k -> (-1)^k, dot, order), order)
    change = _compose(k -> isodd(k) ? (-1)^(k ÷ 2) // k : 0, tangent, order)
    return _series_monomial(angle0, 0, order) + (floating ? _series_float(change) : change)
end

function _predicate_sides(cond, x)
    if !iscall(cond)
        truth = value(cond)
        return ntuple(_ -> truth isa Bool ? truth : missing, 3)
    end
    cmp = operation(cond)
    if cmp === (&) || cmp === (|)
        lhs, rhs = arguments(cond)
        sides = zip(_predicate_sides(lhs, x), _predicate_sides(rhs, x))
        return Tuple(cmp(a, b) for (a, b) in sides)
    elseif cmp === (!)
        return map(!, _predicate_sides(only(arguments(cond)), x))
    end
    cmp in (<, <=, >, >=, ==, !=) || return (missing, missing, missing)
    lhs, rhs = arguments(cond)
    d = wrap(lhs) - wrap(rhs)
    center = _certified_sign(first(_split_const(cmp, d, x, 1 // 1)))
    center === nothing && return (missing, missing, missing)
    chosen = cmp(center, 0)
    if iszero(center) && !_iszero(d)
        lead = _lead_exp(d, x)
        # `d` is identically zero, so the comparison has the same value on both sides
        !lead.found && lead.sign === 0 && return (chosen, chosen, chosen)
        signs = lead.found ? _side_signs(d, x, lead.exponent) : nothing
        signs === nothing && return (chosen, missing, missing)
        return (chosen, map(s -> cmp(s, 0), signs)...)
    end
    return (chosen, chosen, chosen)
end

function _nseries_ifelse(u, x, order)
    cond, yes, no = arguments(u)
    center, nearby... = _predicate_sides(cond, x)
    chosen = first(nearby)
    if chosen isa Bool && all(t -> t === chosen, nearby)
        if center !== chosen
            gap = wrap(yes) - wrap(no)
            gap0 = first(_split_const(ifelse, gap, x, 1 // 1))
            _certified_sign(gap0) === 0 || throw(_not_smooth(u, x))
        end
        return _nseries(chosen ? yes : no, x, order)
    end
    _series_has_var(cond, x) && throw(_not_smooth(u, x))
    # an undecided condition free of `x`, as `a > 0`, is applied to each coefficient
    sy, sn = _nseries(yes, x, order), _nseries(no, x, order)
    d = SeriesDict()
    for e in union(keys(sy.coeffs), keys(sn.coeffs))
        cy, cn = _series_coeff_at(sy, e), _series_coeff_at(sn, e)
        d[e] = isequal(cy, cn) ? cy : Symbolics.term(operation(u), cond, cy, cn)
    end
    return TruncatedSeries(_ts_clean(d, order), order)
end

function _not_smooth(ex, x)
    return ArgumentError(lazy"$(ex) is not smooth at $x = 0 and has no series expansion there")
end

# The arguments of `op` (`max` or `min`) whose constant terms `cs` are extreme, or `nothing`
# if some constant has free parameters or two constants cannot be ordered with certainty.
# Constants that are not numbers are ordered by the certified sign of their differences.
function _extreme_args(op, args, cs)
    if all(c -> c isa Real, cs)
        best = op === max ? maximum(cs) : minimum(cs)
        return [a for (a, c) in zip(args, cs) if c == best]
    end
    all(c -> isequal(c, first(cs)), cs) && return args
    all(c -> c isa Real || isempty(get_variables(wrap(c))), cs) || return nothing
    sg = [
        i == j ? 0 : _certified_sign(wrap(cs[i]) - wrap(cs[j]))
            for i in eachindex(cs), j in eachindex(cs)
    ]
    any(isnothing, sg) && return nothing
    dir = op === max ? 1 : -1
    return [a for (i, a) in enumerate(args) if all(>=(0), dir .* sg[i, :])]
end

"""
    _nseries_extremum(op, u, x, order)

Series of `u = max(args...)` or `min(args...)`: the series of the argument that is the
extremum near `x = 0`. Arguments tied at `x = 0` are ordered by the leading term of their
difference, and `u` is rejected if that ordering changes at `x = 0`.
"""
function _nseries_extremum(op, u, x, order::Rational{Int})
    args = arguments(u)
    cs = [value(first(_split_const(op, a, x, order))) for a in args]
    tied = _extreme_args(op, args, cs)
    tied === nothing && return _nseries_diff(u, x, order)
    for w in tied
        all(v -> v === w || _dominates(op, w, v, x, order), tied) &&
            return _nseries(w, x, order)
    end
    throw(_not_smooth(u, x))
end

# `true` if `op(w, v)` is `w` near `x = 0`, up to terms of order `order`
function _dominates(op, w, v, x, order::Rational{Int})
    d = op === max ? wrap(w) - wrap(v) : wrap(v) - wrap(w)
    lead = _lead_exp(d, x; cap = max(256 // 1, order))
    lead.exponent >= order && return true
    e = lead.found ? lead.exponent : _series_valuation(_nseries(d, x, order))
    e >= order && return true
    signs = _side_signs(d, x, e)
    return signs !== nothing && all(==(1), signs)
end

# `true` if the piecewise function `g` has a kink or a jump at the number `c`
function _on_boundary(g, c)
    c isa Real || return false
    g in (abs, sign, signbit) && return iszero(c)
    g in (floor, ceil, trunc) && return isinteger(c)
    return false
end

"""
    _nseries_piecewise(g, arg, c, center, x, order)

Series of `g(arg)` for a function `g` with a kink or a jump at `c = arg(0)`. The sign of
`arg - c` on each side of `x = 0` selects the piece of `g` there; `g(arg)` is rejected
unless the piece is the same on both sides and, for a jump, agrees with the value at `x = 0`.
"""
function _nseries_piecewise(g, arg, c, center, x, order::Rational{Int})
    g === trunc && iszero(center) && return _series_monomial(g(center), 0, order)
    d = wrap(arg) - c
    # `abs` at a zero of its argument that has no term below the cutoff is itself below it;
    # a jump depends on the sign of `d` however small, so it needs a nonzero term
    if g === abs
        lead = _lead_exp(d, x; cap = max(256 // 1, order))
        lead.exponent >= order && return _series_zero(order)
        e = lead.found ? lead.exponent : _lead_exp(d, x; exact = true).exponent
    else
        e = _lead_exp(d, x; exact = true).exponent
    end
    signs = _side_signs(d, x, e)
    signs === nothing && throw(_not_smooth("$(g)($(arg))", x))
    if g === abs
        all(==(signs[1]), signs) && return _series_scale(signs[1], _nseries(arg, x, order))
    elseif g !== sign
        at_center = g(center)
        side = if g === floor || g === signbit
            1
        elseif g === ceil
            -1
        elseif g === trunc
            sign(center)
        else
            sign(at_center - center)
        end
        at_center isa Bool && (at_center = Int(at_center))
        all(==(side), signs) && return _series_monomial(at_center, 0, order)
    end
    throw(_not_smooth("$(g)($(arg))", x))
end

"""
    _pole_rewrites

Functions with a pole where their argument vanishes, mapped to an equivalent quotient of
functions that are analytic there. Used only when the Taylor coefficients of the function
are not finite, so results at other points are unchanged.
"""
const _pole_rewrites = Dict{Any, Function}(
    tan => y -> sin(y) / cos(y),
    sec => y -> 1 / cos(y),
    cot => y -> cos(y) / sin(y),
    csc => y -> 1 / sin(y),
    coth => y -> cosh(y) / sinh(y),
    csch => y -> 1 / sinh(y)
)

"""
    _branch_rewrites

Inverse functions with a square-root branch point at `c = ±1`, mapped to a function of the
argument `y` and the constant term `c` that gives an equivalent expression in a square root
vanishing there (`nothing` away from the branch points). Tried before the Taylor
coefficients, which are not finite at a branch point. Outside the real domain the square
root has a negative leading coefficient and is rejected.
"""
const _branch_rewrites = Dict{Any, Function}(
    acosh => (y, c) -> c == 1 ? 2asinh(sqrt((y - c) / 2c)) : nothing,
    # written in `c`, so a float center, as in `acos(1.0 - x)`, keeps the series in floats
    acos =>
        (y, c) -> c == 1 ? 2asin(sqrt((c - y) / 2c)) :
        c == -1 ? Num(π) * -c - 2asin(sqrt((y - c) / -2c)) : nothing,
    asin =>
        (y, c) -> c == 1 ? Num(π) * c / 2 - 2asin(sqrt((c - y) / 2c)) :
        c == -1 ? 2asin(sqrt((y - c) / -2c)) - Num(π) * -c / 2 : nothing
)

# `true` if `ex` still contains a `Differential`, i.e. a derivative that has no rule
function _has_differential(ex)
    return SymbolicUtils.query(t -> iscall(t) && operation(t) isa Differential, unwrap(ex))
end

"""
    _real_roots

Real `k`-th root functions (odd `k`), mapped to `k`. Expanded as
`sign(c) * (sign(c) * a)^(1//k)` when the argument `a` vanishes or has a pole, where `c`
is its leading coefficient.
"""
const _real_roots = Dict{Any, Int}(cbrt => 3)

function _nseries_unary(g, arg, x, order::Rational{Int})
    k = get(_real_roots, g, nothing)
    if k !== nothing
        lead = _lead_exp(arg, x)
        (!lead.found || !iszero(lead.exponent)) &&
            return _nseries_pow(arg, 1 // k, x, order; real_root = true)
    end
    c0, delta = _split_const(g, arg, x, order)
    _outside_domain(g, (c0,)) &&
        throw(ArgumentError(lazy"$(g)($(arg)) has no finite real value at $x = 0"))
    if g in (abs, sign, signbit, floor, ceil, trunc)
        center = _fold_exact_numeric(c0)
        center = something(_exact_rational(center), center)
        _on_boundary(g, center) &&
            return _nseries_piecewise(g, arg, value(c0), center, x, order)
        # away from a kink or a jump, `g` is constant, or `±arg` for `abs`
        if center isa Real
            g === abs && return _series_scale(center > 0 ? 1 : -1, _nseries(arg, x, order))
            v = g(center)
            return _series_monomial(v isa Bool ? Int(v) : v, 0, order)
        end
        sc = _certified_sign(wrap(center))
        if sc in (-1, 1)
            g === abs && return _series_scale(sc, _nseries(arg, x, order))
            g === sign && return _series_monomial(sc, 0, order)
            g === signbit && return _series_monomial(sc == -1 ? 1 : 0, 0, order)
            g === trunc && return _nseries((sc == 1 ? floor : ceil)(wrap(arg)), x, order)
        end
        g === trunc && throw(_not_smooth("$(g)($(arg))", x))
    end
    b = get(_branch_rewrites, g, nothing)
    if b !== nothing
        # the branch points ±1, also when only certified, as for `sqrt(2)*sqrt(8)/4`
        c = value(c0)
        if !(c isa Real)
            i = findfirst(t -> _certified_sign(wrap(c0) - t) === 0, (1, -1))
            c = i === nothing ? nothing : (1, -1)[i]
        end
        e = c === nothing ? nothing : b(wrap(arg), c)
        e === nothing || return _nseries(e, x, order)
    end
    y = Symbolics.variable(:__series_y)
    K = _compose_terms(delta, order)
    # When the variable part of `arg` lies beyond `order`, the first derivative of `g` is still
    # checked: at a branch point such as `acos(1 - x)` the series has a term below `x`
    K == 0 && !_has_differential(expand_derivatives(Differential(y)(g(y)))) && (K = 1)
    cs = _integrated_coeffs(g, y, c0, K)
    if cs !== nothing && all(_is_finite_coeff, cs)
        return _compose_exact(k -> cs[k + 1], delta, order)
    end
    ds = _taylor_derivs(g(y), unwrap(y), c0, K)
    cs = _taylor_coeffs(ds)
    if !all(_is_finite_coeff, cs)
        r = get(_pole_rewrites, g, nothing)
        r === nothing || return _nseries(r(arg), x, order)
        foreach(c -> _check_finite(c, "$(g)($(arg))", x), cs)
    end
    all(c -> c isa _Real, cs) || return _compose_exact(k -> cs[k + 1], delta, order)
    # a float derivative is divided by `k!` exactly, as `cosh(0.5)/180!` underflows `Float64`
    isfloat(k) = cs[k + 1] isa AbstractFloat
    folded = [isfloat(k) ? _fold_exact_numeric(ds[k + 1]) : nothing for k in 0:K]
    function exact(k)
        d = folded[k + 1]
        return d isa AbstractFloat ? Rational{BigInt}(d) // factorial(big(k)) : cs[k + 1]
    end
    return _compose_exact(exact, delta, order; isfloat)
end

_fits_int(n) = typemin(Int) <= n <= typemax(Int)

# The operations that `_nseries` expands by composition, without derivatives
const _COMPOSED_OPS = (+, *, /, ^, sqrt, exp, log, sin, cos)

# The Taylor coefficients `[g(c0), g'(c0), g''(c0)/2!, …]` through order `K`, from the series of
# `g'` at `c0`, integrated term by term, when `g'` is built from `_COMPOSED_OPS` only, as
# `atan'(y) = 1/(1 + y^2)`. Unlike repeated differentiation, whose expressions grow with each
# order, composition is fast at high orders. `nothing` for other `g`, and when the series of
# `g'` has a pole or a fractional power, as `acos'` at 1.
function _integrated_coeffs(g, y, c0, K::Int)
    K >= 1 || return nothing
    yu = unwrap(y)
    dg = unwrap(expand_derivatives(Differential(y)(g(y))))
    SymbolicUtils.query(dg) do t
        iscall(t) && !(operation(t) in _COMPOSED_OPS) && _series_has_var(t, yu)
    end && return nothing
    # a fresh name, as a user variable named like a fixed one would be expanded in
    t = only(@variables $(gensym(:series_t)))
    s = try
        _nseries(substitute(dg, Dict(yu => wrap(c0) + t)), t, Rational{Int}(K))
    catch err
        err isa ArgumentError || rethrow()
        return nothing
    end
    all(e -> e >= 0 && denominator(e) == 1, keys(s.coeffs)) || return nothing
    return SeriesCoeff[
        k == 0 ? _ts_coeff(_sym_call(g, c0)) : _ts_div(_series_coeff_at(s, k - 1), k)
            for k in 0:K
    ]
end
function _narrow_coeff(@nospecialize(c))
    if c isa Integer
        return _fits_int(c) ? Int(c) : c
    elseif c isa Rational
        n, d = numerator(c), denominator(c)
        d == 1 && return _fits_int(n) ? Int(n) : big(n)
        return (_fits_int(n) && _fits_int(d)) ? Rational{Int}(c) : c
    end
    return c
end

# `op(nums...)` for arithmetic on exact numbers, computed in `BigInt` so that a held `10^20`
# does not wrap. Division of exact numbers is exact. Fractional powers and powers whose result
# would have more than 2^20 bits stay symbolic (`nothing`). Other operations are evaluated as
# they are.
function _exact_arith(op, nums)
    exact = op in (+, -, *, /, ^) &&
        all(a -> a isa Union{Integer, Rational} && !(a isa Bool), nums)
    exact || return op(nums...)
    wide = map(a -> a isa Integer ? big(a) : Rational{BigInt}(a), nums)
    op === (/) && return _narrow_coeff(wide[1] // wide[2])
    if op === (^)
        b, n = wide
        ((iszero(b) && n < 0) || (b < 0 && !isinteger(n))) &&
            throw(DomainError(b, "$b^$n is not a finite real number"))
        bits = abs(n) * max(ndigits.((numerator(b), denominator(b)); base = 2)...)
        isinteger(n) && bits <= 2^20 || return nothing
        n = Int(n)
        return _narrow_coeff(n < 0 ? 1 // b^(-n) : b^n)
    end
    return _narrow_coeff(op(wide...))
end

# Integer-valued floats known to be exact: elementary functions at 0, `atan(0, y)` for `y > 0`,
# `hypot(0, 0)`, and roots whose power gives back their argument (`cbrt(-8)`)
const _exact_at_zero = (
    sin, cos, tan, sec, sinh, cosh, tanh, sech, asin,
    atan, asinh, atanh, exp, expm1, log1p, sqrt, cbrt, exp2, exp10, sind, cosd, tand, secd,
    asind, atand, deg2rad, rad2deg, SpecialFunctions.erf, SpecialFunctions.erfc,
)
function _exact_float(op, nums, r)
    if length(nums) == 2
        op === hypot && return iszero(nums[1]) && iszero(nums[2])
        return op === atan && iszero(nums[1]) && nums[2] > 0
    end
    length(nums) == 1 || return false
    n = only(nums)
    return (op in _exact_at_zero && iszero(n)) || (op === sqrt && BigInt(r)^2 == n) ||
        (op === cbrt && BigInt(r)^3 == n)
end

"""
    _pi_multiple(a)

The rational `k` with `a == k*π` for exact rational multiples of `π` and sums of such
multiples, else `nothing`. Symbolics keeps `π` as `identity(π)` to preserve its exact value.
"""
function _pi_multiple(a)
    a === π && return 1 // big(1)
    a isa SymbolicT && iscall(a) || return nothing
    op, args = operation(a), arguments(a)
    op === identity && return _pi_multiple(unwrap_const(only(args)))
    vals = map(t -> unwrap_const(unwrap(t)), args)
    if op === /
        d = vals[2]
        d isa _Exact && isfinite(d) && !iszero(d) || return nothing
        k = _pi_multiple(vals[1])
        return k === nothing ? nothing : k / d
    elseif op === *
        i = findall(v -> !(v isa _Exact), vals)
        length(i) == 1 || return nothing
        k = _pi_multiple(vals[only(i)])
        k === nothing && return nothing
        f = prod(v for v in vals if v isa _Exact; init = 1 // big(1))
        return isfinite(f) ? k * f : nothing
    elseif op === +
        total = 0 // big(1)
        for v in vals
            k = _pi_multiple(v)
            (k === nothing || !isfinite(k)) && return nothing
            total += k
        end
        return total
    end
    return nothing
end

# `sin(m*π/6)` for `m = 0, …, 11`, `nothing` where it is irrational
const _sin_sixths = (0, 1 // 2, nothing, 1, nothing, 1 // 2, 0, -1 // 2, nothing, -1, nothing, -1 // 2)

# Exact values of trigonometric functions at `k*π`, where they are rational; poles are
# `±1//0`, so they are seen as non-finite. By Niven's theorem `sin` and `cos` are rational
# only at multiples of `π/6`, and `tan` and `cot` only at multiples of `π/4`.
function _trig_at_pi_multiple(op, k)
    if op in (tan, cot) && isinteger(4k) && !isinteger(2k)
        return mod(numerator(4k), 4) == 1 ? 1 // 1 : -1 // 1
    end
    isinteger(6k) || return nothing
    m = Int(mod(numerator(6k), 12))
    sn, cs = _sin_sixths[m + 1], _sin_sixths[mod(m + 3, 12) + 1]
    op === sin && return sn === nothing ? nothing : sn // 1
    op === cos && return cs === nothing ? nothing : cs // 1
    op === sec && return cs === nothing ? nothing : 1 // cs
    op === csc && return sn === nothing ? nothing : 1 // sn
    (sn === nothing || cs === nothing) && return nothing
    op === tan && return sn // cs
    op === cot && return cs // sn
    return nothing
end

"""
    _certified_sign(c)

The sign (`-1`, `0` or `1`) of the constant `c` when it follows from its structure
or from exact rational arithmetic, else `nothing`.
"""
_certified_sign(c) = _structural_sign(c)

function _exact_square(c)
    u = unwrap_const(unwrap(c))
    u isa _Exact && return isfinite(u) ? Rational{BigInt}(u)^2 : nothing
    u isa SymbolicT && iscall(u) || return nothing
    op, args = operation(u), arguments(u)
    if op === sqrt
        # `sqrt(a)^2 == |a|` for `a >= 0`, exact when `a^2` has a rational root
        _structural_sign(only(args)) in (0, 1) || return nothing
        a2 = _exact_square(only(args))
        r = a2 === nothing ? nothing : _pow_const(a2, 1 // 2)
        return r isa _Exact ? Rational{BigInt}(r) : nothing
    elseif op === *
        square = one(Rational{BigInt})
        for arg in args
            a2 = _exact_square(arg)
            a2 === nothing && return nothing
            square *= a2
        end
        return square
    elseif op === /
        n2, d2 = map(_exact_square, args)
        (n2 === nothing || d2 === nothing || iszero(d2)) && return nothing
        return n2 / d2
    elseif op === ^
        # `(b^e)^2 == (b^2)^e`, exact when `_pow_const` finds the root, as for `4^(1//2)`
        b2, e = _exact_square(args[1]), unwrap_const(unwrap(args[2]))
        (b2 === nothing || !(e isa _Exact) || iszero(b2)) && return nothing
        # a fractional power of a negative base is not real, as `(-4)^(1//2)`
        isinteger(e) || _structural_sign(args[1]) === 1 && _fits_int(numerator(e)) &&
            _fits_int(denominator(e)) || return nothing
        # integer powers go through `_exact_arith`, which keeps huge powers symbolic
        r = isinteger(e) ? _exact_arith(^, (b2, e)) : _pow_const(b2, Rational{Int}(e))
        return r isa _Exact ? Rational{BigInt}(r) : nothing
    end
    return nothing
end

# The exact rational value of the constant `c`, as `2` for `4^(1//2)` or `4` for
# `sqrt(2)*sqrt(8)`, from its sign and exact square; `nothing` if none is found
function _exact_rational(c)
    u = unwrap_const(unwrap(c))
    u isa _Exact && return isfinite(u) ? _narrow_coeff(u) : nothing
    u isa SymbolicT && iscall(u) || return nothing
    op = operation(u)
    if op in (+, *, /)
        vs = map(
            v -> (r = _exact_rational(v); r === nothing ? r : Rational{BigInt}(r)),
            arguments(u)
        )
        if !any(isnothing, vs) && !(op === (/) && iszero(vs[2]))
            r = op === (+) ? sum(vs) : op === (*) ? prod(vs) : vs[1] / vs[2]
            return _narrow_coeff(r)
        end
        # a sum of terms that are not all rational, as `sqrt(2) + 1`, is not rational
        op === (+) && return nothing
    end
    s = _structural_sign(u)
    s === nothing && return nothing
    s == 0 && return 0
    a2 = _exact_square(u)
    r = a2 === nothing ? nothing : _pow_const(a2, 1 // 2)
    return r isa _Exact ? _narrow_coeff(s * Rational{BigInt}(r)) : nothing
end

function _structural_sign(c)
    u = unwrap_const(unwrap(c))
    u isa Real && return u > 0 ? 1 : u < 0 ? -1 : iszero(u) ? 0 : nothing
    k = _pi_multiple(u)
    k === nothing || return Int(sign(k))
    u isa SymbolicT && iscall(u) || return nothing
    op, args = operation(u), arguments(u)
    if op === exp
        return 1
    elseif op in (log, log2, log10)
        # `log(u)` has the sign of `u - 1` for `u > 0`
        _structural_sign(only(args)) == 1 || return nothing
        return _structural_sign(wrap(only(args)) - 1)
    elseif op === log1p
        # `log1p(u)` has the sign of `u` for `u > -1`
        _structural_sign(wrap(only(args)) + 1) == 1 || return nothing
        return _structural_sign(only(args))
    elseif op === sqrt || op === cbrt
        sa = _structural_sign(only(args))
        return op === sqrt && sa == -1 ? nothing : sa
    end
    ss = map(_structural_sign, args)
    any(isnothing, ss) && return nothing
    if op === *
        return prod(ss)
    elseif op === /
        return ss[2] == 0 ? nothing : ss[1] * ss[2]
    elseif op === +
        all(>=(0), ss) && return maximum(ss)
        all(<=(0), ss) && return minimum(ss)
        # exact rational terms, as `(sqrt(2)*sqrt(8) + 1)/5 - 1`
        vs = map(_exact_rational, args)
        any(isnothing, vs) || return Int(sign(sum(Rational{BigInt}, vs)))
        sq = map(_exact_square, args)
        any(isnothing, sq) && return nothing
        # the terms are exact when their squares have rational roots, as for `4^(1//2)`
        roots = map(a2 -> _pow_const(a2, 1 // 2), sq)
        all(r -> r isa _Exact, roots) &&
            return Int(sign(sum(s * Rational{BigInt}(r) for (s, r) in zip(ss, roots))))
        length(args) == 2 && return Int(sign(ss[1] * (sq[1] - sq[2])))
    elseif op === ^
        e = unwrap_const(unwrap(args[2]))
        e isa Real || return nothing
        ss[1] == 1 && return 1
        ss[1] == 0 && return e > 0 ? 0 : nothing
        isinteger(e) && return isodd(e) ? -1 : 1
    end
    return nothing
end

function _fold_exact_numeric(ex)
    u = unwrap(ex)
    u isa Number && return u
    SymbolicUtils.isconst(u) && return unwrap_const(u)
    iscall(u) || return u
    op = operation(u)
    folded = map(_fold_exact_numeric, arguments(u))
    nums = map(
        a -> a isa Number ? a :
            (SymbolicUtils.isconst(unwrap(a)) ? unwrap_const(unwrap(a)) : a),
        folded
    )
    if length(nums) == 1 && op in (sin, cos, tan, cot, sec, csc, sinpi, cospi)
        a = only(nums)
        # `sinpi(k)` is `sin(k*π)`
        pi_arg = op in (sinpi, cospi)
        k = pi_arg ? (a isa _Exact ? Rational{BigInt}(a) : nothing) : _pi_multiple(a)
        t = k === nothing ? nothing :
            _trig_at_pi_multiple(op === sinpi ? sin : op === cospi ? cos : op, k)
        t === nothing || return t
    end
    any(a -> a isa Number && !isfinite(a), nums) && return Symbolics.term(op, nums...)
    if !isempty(nums) && all(a -> a isa Number, nums)
        r = try
            _exact_arith(op, nums)
        catch
            nothing
        end
        # held, since `maketerm` would evaluate it in Float64 or wrapping Int arithmetic
        if r === nothing && op === (^)
            return Symbolics.term(op, nums...)
        elseif r isa Integer || r isa Rational
            return r
        elseif r isa AbstractFloat && isfinite(r) && any(a -> a isa AbstractFloat, nums)
            return Float64(r)
        elseif r isa AbstractFloat && isfinite(r) && isinteger(r) &&
                _exact_float(op, nums, r)
            return _narrow_coeff(BigInt(r))
        end
    end
    sym_args = map(a -> a isa Number ? SConst(a) : a, folded)
    return maketerm(typeof(u), op, sym_args, metadata(u))
end

"""
    expand_series(expr, x, order; x0 = 0)

Expand `expr` as a truncated series in `x` about `x = x0`, up to (but not including) the
exponent `order`, returning a `TruncatedSeries` `Σ cₑ·(x - x0)^e + O((x-x0)^order)`.

Unlike [`taylor`](@ref)/[`taylor_coeff`](@ref), which compute Taylor coefficients by
differentiation at the expansion point, so that singular expressions give nonfinite
coefficients or raise an error, `expand_series` returns the full expansion:

  * a **Taylor** series when `expr` is analytic at `x0` (non-negative integer exponents),
  * a **Laurent** series when `expr` has a pole (negative integer exponents), and
  * a **Puiseux** series when `expr` has a branch point (fractional exponents, e.g. `sqrt`).

Coefficients are kept **exact**, including irrational ones (`sqrt(2)`, `sin(1)` stay
symbolic rather than being approximated as floats). Float inputs give `Float64`
coefficients wherever a float enters the computation; a float exponent is converted with
`rationalize` (`x^0.5` is expanded as `x^(1//2)`). Complex-valued expressions are not
supported and raise an `ArgumentError`.

The coefficient dictionary of the result is mutable. Expansion and arithmetic return fresh
dictionaries.

Examples
========

```jldoctest
julia> using Symbolics

julia> @variables x
1-element Vector{Num}:
 x

julia> expand_series(exp(x)/x, x, 3)      # Laurent: simple pole at 0
x^-1 + 1 + (1//2)*x + (1//6)*x^2 + O(x^3)

julia> expand_series(sqrt(x), x, 2)       # Puiseux: branch point at 0
x^(1//2) + O(x^2)

julia> expand_series(sin(x), x, 6)        # ordinary Taylor series
x + (-1//6)*x^3 + (1//120)*x^5 + O(x^6)
```
"""
function expand_series(expr, x, order; x0 = 0)
    e = unwrap(expr)
    xu = unwrap(x)
    xu isa SymbolicT && (issym(xu) || iscall(xu) && !(operation(xu) in (+, *, /, ^))) ||
        throw(ArgumentError(lazy"the expansion variable must be a variable, got $x"))
    v0 = value(x0)
    # a center such as a ForwardDiff dual number, through which the series is not differentiated
    v0 isa Number && (v0 isa Bool || !(v0 isa Union{_Real, AbstractIrrational, Complex})) &&
        throw(ArgumentError(lazy"the expansion point must be a real number or a symbolic constant, got a $(typeof(v0))"))
    order isa Real && !(order isa Bool) && isfinite(order) ||
        throw(ArgumentError(lazy"the cutoff must be a finite real number, got $order"))
    _series_has_var(x0, xu) && throw(ArgumentError(lazy"the expansion point $x0 depends on $x"))
    _has_differential(e) && (e = expand_derivatives(e))
    # also for `0im`, which is rejected as complex; a center proven zero, as `log(1)`, is 0
    c0 = _closed_const(unwrap(x0))
    c0 = _iszero(c0) ? 0 : unwrap(x0)
    if !_iszero(c0)
        # subtrees without `x` are kept; rebuilding them evaluates a held `10^20` in `Int`
        shift = SymbolicUtils.Substituter{false}(
            xu => xu + c0, t -> symdiff_substitute_filter(t) && _series_has_var(t, xu)
        )
        e = _subst_integrals(e, xu, shift)
    end
    tls = task_local_storage()
    own = !haskey(tls, _SERIES_CACHE)
    own && (tls[_SERIES_CACHE] = IdDict{Tuple{Any, Any}, TruncatedSeries}())
    s = try
        _drop_exact_zeros!(_nseries(e, x, Rational{Int}(order)); leading_only = false)
    catch err
        # the error names the shifted expression at `x = 0`
        err isa ArgumentError && !_iszero(c0) &&
            throw(ArgumentError(lazy"$(err.msg), where $x stands for $(_shifted_var(xu, c0))"))
        rethrow()
    finally
        own && delete!(tls, _SERIES_CACHE)
    end
    for (k, c) in s.coeffs
        _has_float(c) && !_is_finite_coeff(c) &&
            throw(ArgumentError(lazy"the coefficient of $(_shifted_var(xu, c0))^$(_fmt_exp(k)) in the series of $expr is not finite in Float64: $c"))
    end
    return TruncatedSeries(s.coeffs, s.order, xu, unwrap_const(c0))
end

function _shifted_var(x, x0)
    _iszero(x0) && return string(x)
    c = value(x0)
    c isa Real && c < 0 && return string("(", x, " + ", -c, ")")
    return string("(", x, " - ", c isa Number ? c : _fmt_coeff(c), ")")
end
