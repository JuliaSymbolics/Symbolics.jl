# Tempered distributions (generalized functions). They are `public` but not exported: names
# such as `rect` and `tri` would clash with user code.

"""
    heaviside(t)

Heaviside step function: `0` for `t < 0`, `1/2` at `t = 0`, and `1` for `t > 0`.
Its distributional derivative is [`dirac`](@ref Symbolics.dirac).
"""
heaviside(t::Real) = (1 + sign(t)) / 2

# Integers and rationals wrap or overflow, so only compare them, never do arithmetic first.
const ExactReal = Union{Integer, Rational}

# Unsigned and `Bool` arguments cannot hold a negative slope, and Base cannot compare a
# `Rational{Bool}` with a float.
_signed(x) = x
_signed(x::Bool) = Int(x)
_signed(x::Rational{Bool}) = Rational{Int}(x)
_signed(x::T) where {T <: Unsigned} = signed(widen(T))(x)
_signed(x::Rational{T}) where {T <: Unsigned} = Rational{signed(widen(T))}(x)

# A rational stays exact: a float would round a later subtraction onto a discontinuity or corner.
_value_type(::Type{T}) where {T} = float(T)
_value_type(::Type{T}) where {T <: Rational} = T
# signed, because these zeros get negative factors in derivatives
_value_type(::Type{Rational{T}}) where {T <: Union{Bool, Unsigned}} = typeof(_signed(zero(Rational{T})))

# For polynomials, which would overflow a machine integer.
_widen(x) = x
_widen(x::Integer) = big(x)
_widen(x::Rational) = Rational{BigInt}(x)

"""
    rect(t)

Rectangular (normalized boxcar) function: `1` for `|t| < 1/2`, `1/2` at `|t| = 1/2`, and
`0` for `|t| > 1/2`.
Its distributional derivative is `dirac(t + 1/2) - dirac(t - 1/2)`.
"""
rect(t::Real) = heaviside(-_rect_root(t))
function rect(t::ExactReal)
    t = _signed(t)
    value = one(_value_type(typeof(t)))
    -0.5 < t < 0.5 && return value
    return t == 0.5 || t == -0.5 ? value / 2 : zero(value)
end

"""
    tri(t)

Triangular function `max(1 - |t|, 0)`, the convolution of [`rect`](@ref Symbolics.rect)
with itself.
"""
function tri(t::Real)
    # Subtract only inside the support: unsigned and `typemin` arguments would wrap.
    isnan(t) || -1 < t < 1 || return zero(t)
    return t < 0 ? one(t) + t : one(t) - t
end

# `Bool` arithmetic gives `Int` on one branch and `Bool` on another.
tri(t::Union{Bool, Rational{Bool}}) = tri(_signed(t))

# Root and side functions of the discontinuities. The `ExactReal` root methods widen first,
# and the sides subtract only where the result cannot wrap or overflow. The generic
# methods add or subtract the boundary first: `abs`, `-` or `^` alone would round a `BigFloat`
# wider than the current precision onto it.
_rect_root(t) = t < 0 ? -1 // 2 - t : t - 1 // 2
_rect_root(t::ExactReal) = abs(_widen(t)) - 1 // 2
# changes sign at each point of non-differentiability: -1, 0 and 1
_tri_root(t) = (t - 1) * t * (t + 1)
function _tri_root(t::ExactReal)
    w = _widen(t)
    return (w - 1) * w * (w + 1)
end
_tri_left(t) = ifelse(t < 0, zero(t), 1 - t)
_tri_left(t::ExactReal) = 0 <= t < 1 ? one(t) - t : zero(t)
_tri_right(t) = ifelse(t <= 0, 1 + t, zero(t))
_tri_right(t::ExactReal) = -1 < t <= 0 ? one(t) + t : zero(t)
_tri_left(t::Union{Bool, Rational{Bool}}) = _tri_left(_signed(t))
_tri_right(t::Union{Bool, Rational{Bool}}) = _tri_right(_signed(t))

# Weak derivative of `tri`. Only compares, so nothing is rounded away or wraps.
function dtri(t::Real)
    isnan(t) && return float(t)
    twice = (-1 <= t < 0) + (-1 < t < 0) - (0 < t <= 1) - (0 < t < 1)
    # exact for rationals, so that a `ForwardDiff` slope does not round the value of `tri`
    t isa Rational && return twice // 2
    return oftype(float(t), twice / 2)
end

# Strips dual numbers, whose perturbations must not shift evaluation onto the support of a
# singular distribution.
_primal(x) = x

const _SINGULAR_DISTRIBUTION_MESSAGE = "a singular distribution has no pointwise value on its support"

# Pointwise evaluation of a singular distribution supported where `r == 0`.
function _singular_eval(r::Real, t::Real)
    iszero(_primal(r)) && throw(DomainError(t, _SINGULAR_DISTRIBUTION_MESSAGE))
    return isnan(r) ? float(r) : zero(_value_type(typeof(r)))
end

# `dirac(t - a, n)`. Compares `t` with `a` instead of subtracting, which can wrap or overflow
# for exact arguments.
function _dirac_at(t::Real, a::Real, n::Integer)
    _signed(_primal(t)) == a && throw(DomainError(t, _SINGULAR_DISTRIBUTION_MESSAGE))
    return isnan(t) ? float(t) : zero(_value_type(typeof(t)))
end

"""
    dirac(t)
    dirac(t, n)

Dirac delta distribution, or its `n`-th distributional derivative for an integer `n >= 0`.

As a singular distribution supported at `t = 0`, pointwise evaluation returns `0` for
`t != 0` and throws a `DomainError` at `t = 0`, so that generated code never silently
produces `Inf`.
"""
dirac(t::Real) = _singular_eval(t, t)
function dirac(t::Real, n::Integer)
    _check_order(n)
    return dirac(t)
end

function _check_order(n::Integer)
    n >= 0 || throw(DomainError(n, "the derivative order of dirac must be non-negative"))
    return n
end

"""
    diraccomb(t, T)

Dirac comb (Shah distribution) with period `T > 0`, the tempered distribution given by
the sum of `dirac(t - k * T)` over all integers `k`.

Pointwise evaluation returns `0` away from its support (integer multiples of `T`) and
throws a `DomainError` on it. That test is exact: a floating-point `t` within rounding
error of a multiple of `T` can evaluate to `0`. Two different irrational constants, such
as `π` and `ℯ`, throw an `ArgumentError`, because divisibility cannot be decided for them.
"""
function diraccomb(t::Real, T::Real)
    _primal(T) > 0 || throw(DomainError(T, "the period of diraccomb must be positive"))
    # an exact remainder needs the plain values, not duals
    value = _singular_eval(_comb_remainder(_primal(t), _primal(T)), t)
    R = promote_type(typeof(t), typeof(T))
    # an exact type has no `NaN`, which only an infinite rational produces
    return convert(isnan(value) ? float(R) : _value_type(R), value)
end

# `(n, d, e)` with `x == n // d * 2^e` for a nonzero `x`, where `n` and `d` are odd.
function _odd_parts(x::Real)
    q = Rational{BigInt}(x)
    n, d = trailing_zeros(numerator(q)), trailing_zeros(denominator(q))
    return numerator(q) >> n, denominator(q) >> d, n - d
end
# Converting a `BigFloat` would round it to the current precision, and expand a huge exponent.
function _odd_parts(x::BigFloat)
    num, pow, den = Base.decompose(x)  # `x == num * 2^pow / den`, where `den` is the sign
    zeros = trailing_zeros(num)
    return den * (num >> zeros), big(1), pow + zeros
end

# Zero exactly when `t` is a multiple of `T`.
function _comb_remainder(t::Real, T::Real)
    t, T = _signed(t), _signed(T)
    # Integers, rationals and floats are all rationals, so decide exactly. `rem` of `Float64`s is
    # exact; other types could overflow, or round at a lower precision.
    rational = Union{ExactReal, AbstractFloat}
    t isa AbstractIrrational && T isa rational && return float(t)  # never a multiple of a rational
    if t isa AbstractIrrational && T isa AbstractIrrational
        t === T && return 0.0
        # rounding either one could miss a point in the support
        throw(ArgumentError("diraccomb cannot decide whether $t is a multiple of $T"))
    end
    if t isa rational && isfinite(t)
        T isa AbstractIrrational && return float(t)  # only `0` is a multiple of an irrational
        if T isa rational && isfinite(T)
            Float64(t) == t && Float64(T) == T && return rem(Float64(t), Float64(T))
            iszero(t) && return 0.0
            (n, d, e), (N, D, E) = _odd_parts(t), _odd_parts(T)
            return e >= E && iszero(rem(n * D, d * N)) ? 0.0 : 1.0
        end
    end
    return rem(float(t), float(T))
end

@register_symbolic heaviside(t)
@register_symbolic rect(t)
@register_symbolic tri(t)
@register_symbolic dirac(t)
# The derivative order is a literal integer, so only `t` may be symbolic. Written out because
# `@register_symbolic` would build the term without checking the order.
function dirac(t::SymbolicT, n::Integer)
    return term(dirac, t, _check_order(n); type = Real)
end
dirac(t::Num, n::Integer) = Num(dirac(unwrap(t), n))
# `substitute` rebuilds the term through these
SymbolicUtils.promote_symtype(::typeof(dirac), ::Type{<:Number}, ::Type{<:Integer}) = Real
function SymbolicUtils.promote_shape(::typeof(dirac), ::SymbolicUtils.ShapeT, ::SymbolicUtils.ShapeT)
    return SymbolicUtils.ShapeVecT()
end
@register_symbolic diraccomb(t, T)
@register_symbolic dtri(t)
@register_symbolic _dirac_at(t, a, n::Integer)

@register_derivative heaviside(t) 1 dirac(t)
# not `1 // 2`: comparing a `BigFloat` with a rational rounds, with a `Float64` it is exact
@register_derivative rect(t) 1 _dirac_at(t, -0.5, 0) - _dirac_at(t, 0.5, 0)
@register_derivative tri(t) 1 dtri(t)
@register_derivative dtri(t) 1 _dirac_at(t, -1, 0) - 2 * dirac(t) + _dirac_at(t, 1, 0)
@register_derivative dirac(t) 1 dirac(t, 1)
@register_derivative dirac(t, n) 1 dirac(t, Base.Checked.checked_add(unwrap_const(n), 1))
@register_derivative _dirac_at(t, a, n) 1 _dirac_at(t, a, Base.Checked.checked_add(unwrap_const(n), 1))

# Registered so that generated code dispatches on the runtime type: tracing them would inline
# the generic arithmetic, which overflows for exact arguments.
@register_symbolic _rect_root(t)
@register_symbolic _tri_root(t)
@register_symbolic _tri_left(t)
@register_symbolic _tri_right(t)
@register_symbolic _widen(t)
@register_derivative _widen(t) 1 COMMON_ONE
@register_derivative _rect_root(t) 1 sign(t)
@register_derivative _tri_root(t) 1 3 * _widen(t)^2 - 1
@register_derivative _tri_left(t) 1 ifelse(t < 0, 0, -1)
@register_derivative _tri_right(t) 1 ifelse(t <= 0, 1, 0)

# `dirac` and `diraccomb` are deliberately not registered: as singular distributions they
# vanish on both sides of every point in their support, so rewriting them as piecewise
# functions would silently replace them by zero.
@register_discontinuity heaviside(t) t 0 1
@register_discontinuity rect(t) _rect_root(t) 1 0
@register_discontinuity tri(t) _tri_root(t) _tri_left(t) _tri_right(t)

@public heaviside, dirac, rect, tri, diraccomb
