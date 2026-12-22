# Signal primitives. They are `public` but not exported: names such as `rect` and `tri`
# would clash with user code.

"""
    heaviside(t)

Heaviside step function: `0` for `t < 0`, `1/2` at `t = 0` and `1` for `t > 0`.
Its derivative is [`dirac`](@ref Symbolics.dirac).
"""
heaviside(t::Real) = (1 + sign(t)) / 2

# Integers and rationals wrap or overflow, so only compare them, never do arithmetic first.
const ExactReal = Union{Integer, Rational}

"""
    rect(t)

Rectangular pulse: `1` for `|t| < 1/2`, `1/2` at `|t| = 1/2` and `0` otherwise.
"""
rect(t::Real) = heaviside(one(t) / 2 - abs(t))
function rect(t::ExactReal)
    value = one(float(t))
    -0.5 < t < 0.5 && return value
    return t == 0.5 || t == -0.5 ? value / 2 : zero(value)
end

"""
    tri(t)

Triangular pulse `max(1 - |t|, 0)`.
"""
function tri(t::Real)
    # Subtract only inside the pulse: unsigned and `typemin` arguments would wrap.
    return isnan(t) || -1 < t < 1 ? one(t) - abs(t) : zero(t)
end

# Root and side functions of the discontinuities. The `ExactReal` methods only need the
# sign of the root, and subtract only where the result cannot wrap or overflow.
_rect_root(t) = abs(t) - 1 // 2
_rect_root(t::ExactReal) = (t < -0.5 || t > 0.5) - (-0.5 < t < 0.5)
# changes sign at each of the kinks -1, 0 and 1
_tri_root(t) = t * (t^2 - 1)
_tri_root(t::ExactReal) = (t > 1) - (t < -1) + (-1 < t < 0) - (0 < t < 1)
_tri_left(t) = ifelse(t < 0, 0, 1 - t)
_tri_left(t::ExactReal) = 0 <= t < 1 ? one(t) - t : zero(t)
_tri_right(t) = ifelse(t <= 0, 1 + t, 0)
_tri_right(t::ExactReal) = -1 < t <= 0 ? one(t) + t : zero(t)

# `(sinpi(x), cospi(x))`, without rounding an exact `x` first.
_exact_sincospi(x) = (sinpi(x), cospi(x))
function _exact_sincospi(x::Integer)
    unit = one(float(x))
    return (zero(unit), isodd(x) ? -unit : unit)
end
function _exact_sincospi(x::Rational)
    # `sinpi` rounds a rational before reducing it, so subtract the nearest multiple of 1/2 first
    q = round(BigInt, 2 * big(x))
    r = big(x) - q // 2
    F = typeof(float(x))
    s, c = _exact_sincospi(F(numerator(r)) / F(denominator(r)))
    return ((s, c), (c, -s), (-s, -c), (-c, s))[Int(mod(q, 4)) + 1]
end

# `(s, c, h)` with `sinpi(x) = s * h^4` and `cospi(x) = c * h^4`, where `s` and `c` are at most 1:
# for complex `x` the sine and cosine overflow before the derivatives of `sinc` do.
_scaled_sincospi(x::Real) = (_exact_sincospi(x)..., one(float(x)))
function _scaled_sincospi(x::Complex)
    s, c = _exact_sincospi(real(x))
    b = float(imag(x))
    πb = oftype(b, π) * abs(b)
    ch, sh = (1 + exp(-2 * πb)) / 2, copysign(expm1(-2 * πb), b) / 2
    # clamped so that a zero times `h` stays zero; past the clamp every other result overflows
    h = min(exp(πb / 4) * (1 + _πb_error(abs(b), πb) / 4), isfinite(b) ? floatmax(πb) : πb)
    return (complex(s * ch, c * sh), complex(c * ch, -s * sh), h)
end
# Rounding error of `πb`, which the exponential would magnify by `πb`.
_πb_error(b, πb) = zero(πb)
_πb_error(b::Float64, πb::Float64) = isfinite(πb) ? fma(Float64(π), b, -πb) + 1.2246467991473532e-16 * b : 0.0

# `n`-th derivative of `sinc`.
function dsinc(x::Number, n::Integer)
    y = float(x)
    isinf(real(y)) && return isfinite(imag(y)) ? zero(y) : oftype(y, NaN)
    # narrow floats cannot hold the intermediates
    if real(y) isa Union{Float16, Float32}
        return oftype(y, dsinc(convert(promote_type(typeof(y), Float64), y), n))
    end
    # `-π` or `π^2` alone would be a `Float64`, whatever the type of `y`
    πy = oftype(real(y), π)
    # `π^n` and the size `h^4` of the sine and cosine overflow before the result does. The
    # `n`-th derivative is at most `π^n h^4 / (n + 1)`, so compute it with only a part of `π^n`
    # that fits, and apply the other factors last: all are at least 1, so nothing overflows
    # on the way unless the result does.
    partial = min(n, 619)
    r = n > partial ? min(πy^((n - partial) / 2), floatmax(πy)) : one(πy)  # `π^n = πy^partial * r^2`
    # The closed form cancels near the origin, so sum the Taylor series there.
    if abs(y) < 0.5  # false for NaN, on which the series would not terminate
        u = πy * y
        m = Int(isodd(n))  # power of `u` in the leading term
        # its factor `y^m` is applied last, so that a tiny `y` does not underflow the sum
        lead = isodd(n) ? y : one(y)
        power = isodd((n + m) ÷ 2) ? -πy^m : πy^m
        total = power / (n + m + 1)
        while true
            power *= -u^2 / ((m + 1) * (m + 2))
            m += 2
            next = total + power / (n + m + 1)
            isequal(next, total) && return πy^partial * total * lead * r * r  # also stops on NaN
            total = next
        end
    end
    s, c, h = _scaled_sincospi(x)
    # `sinc(y)` is the mean of `exp(±iπyσ)` over `σ` in `[0, 1]`. Up to the factor `π^n / (n + 1)`
    # its `n`-th derivative is the mean of `(±i)^n exp(±iπy) M(1, n + 2, ∓iπy)`, whose series
    # does not cancel while `|πy| < n + 1`, where the recurrence below is unstable. The real
    # first derivative does not need it: both terms of its closed form have the same sign there.
    if abs(πy * y) < n + 1 && !(n == 1 && y isa Real)
        u = im * πy * y
        a = im^n * (c + im * s) * _kummer(u, n)
        mean = y isa Real ? real(a) : (a + (-im)^n * (c - im * s) * _kummer(-u, n)) / 2
        return πy^partial * (mean / (n + 1)) * r * r * h * h * h * h
    end
    # differentiate `π * y * sinc(y) = sinpi(y)` repeatedly, with `π^(k - 1)` factored out of
    # the `k`-th derivative and `scale` put back in, with as many `h` as fit, so that small
    # terms do not underflow
    scale, left = πy^(partial - 1), y isa Real ? 0 : 4
    while left > 0 && isfinite(8 * scale * h)
        scale *= h
        left -= 1
    end
    s, c = scale * s, scale * c
    value, invπ = s / y, inv(πy)
    for k in 1:n
        value = ((c, -s, -c, s)[mod1(k, 4)] - k * value * invπ) / y
    end
    value = value * r * r
    for _ in 1:left
        value *= h
    end
    return value
end

# Kummer's `M(1, n + 2, -z) = Σ (-z)^k / ((n + 2) ⋯ (n + k + 1))`, whose terms shrink from
# the first one on for `|z| < n + 1`.
function _kummer(z, n::Integer)
    term = total = one(z)
    k = 0
    while true
        k += 1
        term *= -z / (n + k + 1)
        next = total + term
        isequal(next, total) && return total
        total = next
    end
end

# Derivative of `tri`. Only compares, so nothing is rounded away or wraps.
function dtri(t::Real)
    isnan(t) && return float(t)
    twice = (-1 <= t < 0) + (-1 < t < 0) - (0 < t <= 1) - (0 < t < 1)
    return oftype(float(t), twice / 2)
end

# Strips dual numbers, whose perturbations must not decide where an impulse sits.
_primal(x) = x

const _IMPULSE_MESSAGE = "a Dirac impulse is a distribution and has no value here"

# Value of an impulse located where `r == 0`.
function _impulse(r::Real, t::Real)
    iszero(_primal(r)) && throw(DomainError(t, _IMPULSE_MESSAGE))
    return isnan(r) ? float(r) : zero(float(r))
end

# `dirac(t - a, n)`. Compares `t` with `a` instead of subtracting, which can wrap or overflow
# for exact arguments.
function _dirac_at(t::Real, a::Real, n::Integer)
    _primal(t) == a && throw(DomainError(t, _IMPULSE_MESSAGE))
    return isnan(t) ? float(t) : zero(float(t))
end

"""
    dirac(t)
    dirac(t, n)

Dirac delta distribution, or its `n`-th derivative for an integer `n >= 0`.

Numerically it is `0` for `t != 0` and throws a `DomainError` at `t = 0`, so that generated
code never silently produces `Inf`.
"""
dirac(t::Real) = _impulse(t, t)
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

Dirac comb with period `T > 0`, the sum of `dirac(t - k * T)` over all integers `k`.

Numerically it is `0` away from the impulses and throws a `DomainError` where `t` is a
multiple of `T`. That test is exact: a floating-point `t` within rounding error of a
multiple of `T` can evaluate to `0`.
"""
function diraccomb(t::Real, T::Real)
    _primal(T) > 0 || throw(DomainError(T, "the period of diraccomb must be positive"))
    # an exact remainder needs the plain values, not duals
    value = _impulse(_comb_remainder(_primal(t), _primal(T)), t)
    return convert(float(promote_type(typeof(t), typeof(T))), value)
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
    # Integers, rationals and floats are all rationals, so decide exactly. `rem` of `Float64`s is
    # exact; other types could overflow, or round at a lower precision.
    rational = Union{ExactReal, AbstractFloat}
    t isa AbstractIrrational && T isa rational && return float(t)  # never a multiple of a rational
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
@register_symbolic diraccomb(t, T)
# `sinc` of a `Num` would otherwise be traced into `sinpi(t) / (π * t)`, which is `NaN` at 0.
@register_symbolic Base.sinc(x)
@register_symbolic Base.cosc(x)
@register_symbolic dsinc(x, n::Integer) false true begin
    signatures = [(Num, Integer), (SymbolicT, Integer)]
end
@register_symbolic dtri(t)
@register_symbolic _dirac_at(t, a, n::Integer)

@register_derivative heaviside(t) 1 dirac(t)
@register_derivative rect(t) 1 _dirac_at(t, -1 // 2, 0) - _dirac_at(t, 1 // 2, 0)
@register_derivative tri(t) 1 dtri(t)
@register_derivative dtri(t) 1 _dirac_at(t, -1, 0) - 2 * dirac(t) + _dirac_at(t, 1, 0)
@register_derivative dirac(t) 1 dirac(t, 1)
@register_derivative dirac(t, n) 1 dirac(t, Base.Checked.checked_add(unwrap_const(n), 1))
@register_derivative _dirac_at(t, a, n) 1 _dirac_at(t, a, Base.Checked.checked_add(unwrap_const(n), 1))
# Not Base's `cosc`, the DiffRules derivative: it overflows for large imaginary parts.
@register_derivative Base.sinc(x) 1 dsinc(x, 1)
@register_derivative Base.cosc(x) 1 dsinc(x, 2)
@register_derivative dsinc(x, n) 1 dsinc(x, Base.Checked.checked_add(unwrap_const(n), 1))

# Registered so that generated code dispatches on the runtime type: tracing them would inline
# the generic arithmetic, which overflows for exact arguments.
@register_symbolic _rect_root(t)
@register_symbolic _tri_root(t)
@register_symbolic _tri_left(t)
@register_symbolic _tri_right(t)
@register_derivative _rect_root(t) 1 sign(t)
@register_derivative _tri_root(t) 1 3 * t^2 - 1
@register_derivative _tri_left(t) 1 ifelse(t < 0, 0, -1)
@register_derivative _tri_right(t) 1 ifelse(t <= 0, 1, 0)

# `dirac` and `diraccomb` are deliberately not registered: they are zero on both sides of an
# impulse, so rewriting them as piecewise functions would silently replace them by zero.
@register_discontinuity heaviside(t) t 0 1
@register_discontinuity rect(t) _rect_root(t) 1 0
@register_discontinuity tri(t) _tri_root(t) _tri_left(t) _tri_right(t)

@public heaviside, dirac, rect, tri, diraccomb
