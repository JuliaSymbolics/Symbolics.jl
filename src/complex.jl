include("cnum.jl")

"""
    SymbolicScalar

Type union `Union{Num, CNum}` covering both built-in atomic symbolic scalar wrappers:
[`Num`](@ref) (`<: Real`) and [`CNum`](@ref) (`<: Number`).
"""
const SymbolicScalar = Union{Num, CNum}
is_symbolic_wrapped(x) = iswrapped(x) || x isa Complex{Num}

wrapper_types(::Type{Number}) = (Num, CNum, Complex{Num})
wrapper_types(::Type{<:Complex}) = (CNum, Complex{Num})
_is_symbolic_arg_type(::Type{Complex{Num}}) = true

const ConcreteReal = Union{AbstractFloat, Integer, Rational, AbstractIrrational}

Base.promote_rule(::Type{Complex{T}}, ::Type{Num}) where {T <: ConcreteReal} = CNum
Base.promote_rule(::Type{Num}, ::Type{Complex{T}}) where {T <: ConcreteReal} = CNum
Base.promote_rule(::Type{Complex{Num}}, ::Type{CNum}) = CNum
Base.promote_rule(::Type{CNum}, ::Type{Complex{Num}}) = CNum

# Concrete Julia Complex values combined with `Num` widen to atomic `CNum`.
# `Complex{Num}` mixed with `Num` stays Cartesian `Complex{Num}` via `promote_rule`.
for C in (Complex{<:ConcreteReal}, Complex{Bool})
    @eval begin
        Base.:+(x::Num, z::$C) = CNum(unwrap(x) + z)
        Base.:+(z::$C, x::Num) = CNum(z + unwrap(x))
        Base.:-(x::Num, z::$C) = CNum(unwrap(x) - z)
        Base.:-(z::$C, x::Num) = CNum(z - unwrap(x))
        Base.:*(x::Num, z::$C) = CNum(unwrap(x) * z)
        Base.:*(z::$C, x::Num) = CNum(z * unwrap(x))
        Base.:/(x::Num, z::$C) = CNum(unwrap(x) / z)
        Base.:/(z::$C, x::Num) = CNum(z / unwrap(x))
        Base.:^(x::Num, z::$C) = CNum(unwrap(x)^z)
        Base.:^(z::$C, x::Num) = CNum(z^unwrap(x))
    end
end

Base.:/(x::Num, z::Complex{Num}) = Complex{Num}(term(/, unwrap(x), unwrap(z); type = Complex{Real}))
Base.:^(x::Num, z::Complex{Num}) = Complex{Num}(term(^, unwrap(x), unwrap(z); type = Complex{Real}))

for f in (:+, :-, :*, :/, :\, :^)
    @eval begin
        Base.$f(a::CNum, b::Complex{Num}) = $f(a, CNum(b))
        Base.$f(a::Complex{Num}, b::CNum) = $f(CNum(a), b)
    end
end

# Explicit conversions between atomic `CNum` and Cartesian `Complex{Num}`.
Base.Complex(z::CNum) = Complex(reim(z)...)
Base.Complex{Num}(z::CNum) = Complex{Num}(reim(z)...)
function CNum(z::Complex{<:Num})
    re, img = unwrap(real(z)), unwrap(imag(z))
    if SymbolicUtils.isconst(re) && SymbolicUtils.isconst(img)
        return CNum(Const{VartypeT}(complex(unwrap_const(re), unwrap_const(img))))
    end
    if iscall(re) && operation(re) === real && iscall(img) && operation(img) === imag && isequal(arguments(re)[1], arguments(img)[1])
        return CNum(arguments(re)[1])
    end
    return CNum(re + im * img)
end

function SymbolicUtils.unwrap(a::Complex{<:Num})
    re, img = unwrap(real(a)), unwrap(imag(a))
    if SymbolicUtils.isconst(re) && SymbolicUtils.isconst(img)
        return Const{VartypeT}(complex(unwrap_const(re), unwrap_const(img)))
    end
    if iscall(re) && operation(re) === real && iscall(img) && operation(img) === imag && isequal(arguments(re)[1], arguments(img)[1])
        return arguments(re)[1]
    end
    sT = promote_type(symtype(re), symtype(img))
    return Term{VartypeT}(complex, SymbolicUtils.ArgsT{vartype(re)}((re, img)); type = Complex{sT}, shape = SymbolicUtils.ShapeVecT())
end

SymbolicUtils.infer_vartype(::Type{Complex{Num}}) = VartypeT

function Base.Complex{Num}(x::BasicSymbolic{VartypeT})
    return Complex{Num}(Num(real(x)), Num(imag(x)))
end

function Base.show(io::IO, a::Complex{Num})
    rr = unwrap(real(a))
    ii = unwrap(imag(a))

    if iscall(rr) && (operation(rr) === real) &&
            iscall(ii) && (operation(ii) === imag) &&
            isequal(arguments(rr)[1], arguments(ii)[1])
        return print(io, arguments(rr)[1])
    end

    warn_load_latexify()
    return show(io, real(a) + im * imag(a))
end

function (s::SymbolicUtils.Substituter)(x::Complex{Num})
    re_s = s(real(x))
    im_s = s(imag(x))
    if symtype(re_s) <: Real && symtype(im_s) <: Real
        return Complex{Num}(re_s, im_s)
    end
    return re_s + im * im_s
end

# Base's `Complex` methods branch on component values or square components directly,
# which symbolic parts cannot branch on and which overflow/underflow or produce axis NaNs.
# Route them through `_cartesian_call` so generated code invokes Base's complex methods.
function _cartesian_call(f::F, z::Complex{Num}, args...)::Complex{Num} where {F}
    raw = unwrap(z)
    if SymbolicUtils.isconst(raw) && all(a -> !(a isa BasicSymbolic) || SymbolicUtils.isconst(a), args)
        result = f(unwrap_const(raw), map(unwrap_const, args)...)
        return Complex{Num}(result)
    end
    return Complex{Num}(term(f, raw, args...; type = Complex{Real}))
end

for f in (:exp, :sin, :cos, :tan, :sinh, :cosh, :tanh, :asin, :acos, :atan, :asinh, :acosh, :atanh, :log, :sqrt, :inv)
    @eval Base.$f(z::Complex{Num}) = _cartesian_call($f, z)
end
Base.:/(x::Complex{Num}, y::Complex{Num}) = _cartesian_call(/, x, unwrap(y))
Base.:^(z::Complex{Num}, p::AbstractFloat) = _cartesian_call(^, z, unwrap(p))
Base.:^(z::Complex{Num}, p::Rational) = _cartesian_call(^, z, unwrap(p))
Base.:^(z::Complex{Num}, p::Num) = _cartesian_call(^, z, unwrap(p))
