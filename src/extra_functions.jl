for (T1, T2) in Iterators.product([Number, BasicSymbolic{VartypeT}, Num], [Integer, BasicSymbolic{VartypeT}, Num])
    if T1 != Num && T2 != Num
        continue
    end
    @eval function Base.binomial(a::$T1, b::$T2)
        return binomial(unwrap(a), unwrap(b))
    end
end

@register_derivative sign(x) 1 (symtype(x) <: Real ? COMMON_ZERO : nothing)
@register_derivative signbit(x) 1 COMMON_ZERO
@register_derivative abs(x) 1 (symtype(x) <: Real ? ifelse(signbit(x), -one(x), one(x)) : nothing)
@register_derivative min(x, y) 1 ifelse(x < y, one(x), zero(x))
@register_derivative min(x, y) 2 ifelse(x < y, zero(y), one(y))
@register_derivative max(x, y) 1 ifelse(x > y, one(x), zero(x))
@register_derivative max(x, y) 2 ifelse(x > y, zero(y), one(y))
# `mod` and `rem` jump wherever the result is zero, so the derivative is NaN there
@register_derivative mod(x, y) 1 ifelse(iszero(mod(x, y)), NaN, one(x))
@register_derivative mod(x, y) 2 ifelse(iszero(mod(x, y)), NaN, -floor(x / y))
@register_derivative rem(x, y) 1 ifelse(iszero(rem(x, y)), NaN, one(x))
@register_derivative rem(x, y) 2 ifelse(iszero(rem(x, y)), NaN, -ifelse(x / y < 0, ceil(x / y), floor(x / y)))
@register_derivative ceil(x) 1 COMMON_ZERO
@register_derivative floor(x) 1 COMMON_ZERO
@register_derivative factorial(x) 1 COMMON_ZERO

@register_symbolic Base.rand(x)
@register_symbolic Base.randn(x)

function SymbolicUtils.promote_symtype(::typeof(fma), ::Type{<:Real}, ::Type{<:Real}, ::Type{<:Real})
    return Real
end
function SymbolicUtils.promote_shape(
        ::typeof(fma), ::SymbolicUtils.ShapeT,
        ::SymbolicUtils.ShapeT, ::SymbolicUtils.ShapeT
    )
    return SymbolicUtils.ShapeVecT()
end

function Base.fma(a::Num, b::Num, c::Num)
    args = map(x -> unwrap_const(unwrap(x)), (a, b, c))
    if any(x -> x isa BasicSymbolic, args)
        return Num(SymbolicUtils.term(fma, args...; vartype = VartypeT))
    end
    return Num(fma(args...))
end

@register_derivative fma(x, y, z) 1 y
@register_derivative fma(x, y, z) 2 x
@register_derivative fma(x, y, z) 3 COMMON_ONE

for (T1, T2, T3) in Iterators.product(Iterators.repeated((Num, BasicSymbolic{VartypeT}, Number), 3)...)
    if T1 != Num && T2 != Num && T3 != Num
        continue
    end
    @eval function Base.clamp(a::$T1, b::$T2, c::$T3)
        return wrap(clamp(unwrap(a), unwrap(b), unwrap(c)))
    end
end

@register_derivative clamp(x, l, h) 1 ifelse(x < l, COMMON_ZERO, ifelse(x > h, COMMON_ZERO, COMMON_ONE))

for T1 in [Real, Num, BasicSymbolic{VartypeT}], T2 in [AbstractArray, Arr, BasicSymbolic{VartypeT}]
    if T1 != Num && T2 != Arr
        continue
    end
    T1 == Num && T2 == AbstractArray && continue
    @eval function Base.in(x::$T1, y::$T2)
        return in(unwrap(x), unwrap(y))
    end
end
Base.in(x::Num, y::AbstractArray) = SymbolicUtils.term(in, unwrap(x), y)
Base.in(x::Num, y::Array) = SymbolicUtils.term(in, unwrap(x), y)
Base.in(x::Num, y::Base.ReshapedArray) = SymbolicUtils.term(in, unwrap(x), y)
Base.in(x::Num, y::SparseArrays.AbstractSparseArray) = SymbolicUtils.term(in, unwrap(x), y)
Base.in(x::Num, y::AbstractRange{Num}) = SymbolicUtils.term(in, unwrap(x), y)
Base.in(x::Num, y::AbstractRange{<:Real}) = SymbolicUtils.term(in, unwrap(x), y)
Base.in(x::Num, y::AbstractRange{<:Integer}) = SymbolicUtils.term(in, unwrap(x), y)
function Base.in(x::Num, y::AbstractRange{T}) where {T >: Num}
    return SymbolicUtils.term(in, unwrap(x), y)
end
Base.in(x::Num, y::_StaticArray) = SymbolicUtils.term(in, unwrap(x), y)
Base.in(x::CNum, y::Arr) = in(unwrap(x), unwrap(y))
Base.in(x::CNum, y::BasicSymbolic{VartypeT}) = in(unwrap(x), y)
Base.in(x::CNum, y::AbstractArray) = SymbolicUtils.term(in, unwrap(x), y)
Base.in(x::CNum, y::Array) = SymbolicUtils.term(in, unwrap(x), y)
Base.in(x::CNum, y::Base.ReshapedArray) = SymbolicUtils.term(in, unwrap(x), y)
Base.in(x::CNum, y::SparseArrays.AbstractSparseArray) = SymbolicUtils.term(in, unwrap(x), y)
Base.in(x::CNum, y::AbstractRange{CNum}) = SymbolicUtils.term(in, unwrap(x), y)
Base.in(x::CNum, y::AbstractRange{<:Real}) = SymbolicUtils.term(in, unwrap(x), y)
Base.in(x::CNum, y::AbstractRange{<:Integer}) = SymbolicUtils.term(in, unwrap(x), y)
function Base.in(x::CNum, y::AbstractRange{T}) where {T >: CNum}
    return SymbolicUtils.term(in, unwrap(x), y)
end
Base.in(x::CNum, y::_StaticArray) = SymbolicUtils.term(in, unwrap(x), y)
for (T1, T2) in Iterators.product(Iterators.repeated([AbstractArray, Arr, BasicSymbolic{VartypeT}], 2)...)
    if T1 != Arr && T2 != Arr
        continue
    end
    @eval function Base.union(a::$T1, b::$T2)
        return union(unwrap(a), unwrap(b))
    end
    @eval function Base.intersect(a::$T1, b::$T2)
        return intersect(unwrap(a), unwrap(b))
    end
    @eval function Base.issubset(a::$T1, b::$T2)
        return issubset(unwrap(a), unwrap(b))
    end
end
Base.intersect(a::AbstractRange, b::Arr{<:Any, 1}) = intersect(a, unwrap(b))
Base.intersect(a::Arr{<:Any, 1}, b::AbstractRange) = intersect(unwrap(a), b)

LinearAlgebra.norm(x::Num, p::Real) = abs(x)

for f in (
        SpecialFunctions.besseli, SpecialFunctions.besselj,
        SpecialFunctions.besselk, SpecialFunctions.bessely,
    )
    @eval (f::$(typeof(f)))(a::Num, b::AbstractFloat) = invoke(f, Tuple{Num, Real}, a, b)
end
# Hankel functions are complex-valued even for real arguments, so they return `CNum`
# directly rather than wrapping a complex-valued term in `Num`.
for f in (SpecialFunctions.hankelh1, SpecialFunctions.hankelh2)
    for (T1, T2) in (
            (Num, Num), (Num, Real), (Real, Num),
            (Num, Complex), (Complex, Num),
            (Num, SymbolicT), (SymbolicT, Num),
        )
        @eval (::$(typeof(f)))(a::$T1, b::$T2) = CNum($f(unwrap(a), unwrap(b)), Val(false))
    end
end
# Complex-capable diadic SpecialFunctions widen `(Num, Complex)` / `(Complex, Num)` to `CNum`
# instead of falling into `Num`'s `(Num, Number)` `@number_methods` wrapper.
for f in (
        SpecialFunctions.besseli, SpecialFunctions.besselj,
        SpecialFunctions.besselk, SpecialFunctions.bessely,
        SpecialFunctions.polygamma, SpecialFunctions.beta,
        SpecialFunctions.logbeta, SpecialFunctions.expint,
    )
    @eval begin
        (f::$(typeof(f)))(a::Num, b::Complex) = CNum(f(unwrap(a), unwrap(b)), Val(false))
        (f::$(typeof(f)))(a::Complex, b::Num) = CNum(f(unwrap(a), unwrap(b)), Val(false))
    end
end
# Real-only diadic ops must not silently accept `CNum` or `Complex` via `Num`'s `(Num, Number)` fallback.
for f in (max, min, atan, mod, rem, copysign, NaNMath.pow, NaNMath.atanh)
    for T in (CNum, Complex)
        @eval begin
            (::$(typeof(f)))(a::Num, b::$T) = throw(MethodError($f, (a, b)))
            (::$(typeof(f)))(a::$T, b::Num) = throw(MethodError($f, (a, b)))
        end
    end
end
for T in (Signed, Rational, Float32, Float64)
    @eval Base.copysign(a::$T, b::Num) = invoke(copysign, Tuple{Real, Num}, a, b)
end
SpecialFunctions.polygamma(a::Integer, b::Num) =
    invoke(SpecialFunctions.polygamma, Tuple{Real, Num}, a, b)

# `Base.sincospi(::Real)` explicitly throws a `MethodError` so that subtypes of
# `Real` (like `Num`) have to opt in. Fall back to a tuple of `sinpi`/`cospi`,
# both of which are already registered.
Base.sincospi(x::Num) = (sinpi(x), cospi(x))

# `Base.sinpi(::Complex)` and `Base.cospi(::Complex)` branch on `isinteger` of
# the real/imaginary parts, so we need `isinteger(::Num)`. For a wrapped
# constant we can answer exactly; for a symbolic variable whose `symtype` is an
# `Integer` we know the value must be an integer; otherwise we conservatively
# return `false` (an unknown real is not assumed to be an integer).
function Base.isinteger(x::Num)
    val = unwrap(x)
    if SymbolicUtils.isconst(val)
        return isinteger(SymbolicUtils.unwrap_const(val))
    end
    return symtype(val) <: Integer
end

@register_derivative <(x, y) I COMMON_ZERO
@register_derivative <=(x, y) I COMMON_ZERO
@register_derivative >(x, y) I COMMON_ZERO
@register_derivative >=(x, y) I COMMON_ZERO
@register_derivative ==(x, y) I COMMON_ZERO
@register_derivative !=(x, y) I COMMON_ZERO
@register_derivative expinti(x) 1 exp(x) / x
