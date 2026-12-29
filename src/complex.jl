include("cnum.jl")

"""
    SymbolicScalar

Type union `Union{Num, CNum}` covering both built-in atomic symbolic scalar wrappers:
[`Num`](@ref) (`<: Real`) and [`CNum`](@ref) (`<: Number`).
"""
const SymbolicScalar = Union{Num, CNum}
is_symbolic_wrapped(x) = iswrapped(x) || x isa Complex{Num}

@inline function _is_real_symtype(x)
    T = symtype(x)
    return T === Real || T <: Real
end

function wrap(x::SymbolicT)
    T = SymbolicUtils.symtype(x)
    T === Real && return Num(x, Val(false))
    (T === Complex{Real} || T === Number) && return CNum(x, Val(false))
    return Symbolics.has_symwrapper(T) ?
        Symbolics.wrapper_type(T)(x) : x
end
wrap(x::Complex{Num}) = x

function promote_array_eltype(res::AbstractArray)
    (isempty(res) || isconcretetype(eltype(res))) && return res
    T = mapreduce(typeof, promote_type, res)
    isconcretetype(T) || return res
    out = similar(res, T)
    for i in eachindex(res, out)
        out[i] = convert(T, res[i])
    end
    return out
end

function wrap_symbolic_array(xs::AbstractArray{SymbolicT})
    if all(_is_real_symtype, xs)
        out = similar(xs, Num)
        for i in eachindex(xs, out)
            out[i] = Num(xs[i], Val(false))
        end
        return out
    elseif all(x -> symtype(x) <: Number, xs)
        out = similar(xs, CNum)
        for i in eachindex(xs, out)
            out[i] = CNum(xs[i], Val(false))
        end
        return out
    end
    return promote_array_eltype(map(wrap, xs))
end

wrapper_types(::Type{Number}) = (Num, CNum)
wrapper_types(::Type{<:Complex}) = (CNum,)

const ConcreteReal = Union{AbstractFloat, Integer, Rational, AbstractIrrational}

Base.promote_rule(::Type{Complex{T}}, ::Type{Num}) where {T <: ConcreteReal} = CNum
Base.promote_rule(::Type{Num}, ::Type{Complex{T}}) where {T <: ConcreteReal} = CNum

# Concrete Julia Complex values combined with `Num` widen to atomic `CNum`.
# `Complex{Num}` mixed with `Num` stays Cartesian `Complex{Num}` via `promote_rule`.
# `Complex{Bool}` is listed alongside `Complex{<:ConcreteReal}` to disambiguate Base's specialized methods.
for C in (Complex{<:ConcreteReal}, Complex{Bool})
    @eval begin
        Base.:+(x::Num, z::$C) = CNum(unwrap(x) + z, Val(false))
        Base.:+(z::$C, x::Num) = CNum(z + unwrap(x), Val(false))
        Base.:-(x::Num, z::$C) = CNum(unwrap(x) - z, Val(false))
        Base.:-(z::$C, x::Num) = CNum(z - unwrap(x), Val(false))
        Base.:*(x::Num, z::$C) = CNum(unwrap(x) * z, Val(false))
        Base.:*(z::$C, x::Num) = CNum(z * unwrap(x), Val(false))
        Base.:/(x::Num, z::$C) = CNum(unwrap(x) / z, Val(false))
        Base.:/(z::$C, x::Num) = CNum(z / unwrap(x), Val(false))
        Base.:^(x::Num, z::$C) = CNum(unwrap(x)^z, Val(false))
        Base.:^(z::$C, x::Num) = CNum(z^unwrap(x), Val(false))
    end
end

for f in (:+, :-, :*, :/, :\, :^)
    @eval begin
        Base.$f(a::CNum, b::Complex{Num}) = $f(a, CNum(b))
        Base.$f(a::Complex{Num}, b::CNum) = $f(CNum(a), b)
    end
end

@inline function _unwrap_reim_pair(re::SymbolicT, img::SymbolicT)
    if iscall(re) && operation(re) === real && iscall(img) && operation(img) === imag
        arg = arguments(re)[1]
        isequal(arg, arguments(img)[1]) && return arg
    end
    return nothing
end

# Explicit conversions between atomic `CNum` and Cartesian `Complex{Num}`.
Base.Complex(z::CNum) = Complex(reim(z)...)
Base.Complex{Num}(z::CNum) = Complex{Num}(reim(z)...)
function CNum(z::Complex{<:Num})
    re, img = unwrap(real(z)), unwrap(imag(z))
    if SymbolicUtils.isconst(re) && SymbolicUtils.isconst(img)
        return CNum(Const{VartypeT}(complex(unwrap_const(re), unwrap_const(img))), Val(false))
    end
    orig = _unwrap_reim_pair(re, img)
    orig !== nothing && return CNum(orig, Val(false))
    return CNum(re + im * img, Val(false))
end

function SymbolicUtils.unwrap(a::Complex{<:Num})
    re, img = unwrap(real(a)), unwrap(imag(a))
    if SymbolicUtils.isconst(re) && SymbolicUtils.isconst(img)
        return Const{VartypeT}(complex(unwrap_const(re), unwrap_const(img)))
    end
    orig = _unwrap_reim_pair(re, img)
    orig !== nothing && return orig
    rT, iT = symtype(re), symtype(img)
    sT = rT === iT ? rT : promote_type(rT, iT)
    return Term{VartypeT}(complex, SArgsT((re, img)); type = Complex{sT}, shape = SymbolicUtils.ShapeVecT())
end

SymbolicUtils.infer_vartype(::Type{Complex{Num}}) = VartypeT
SymbolicUtils.symtype(x::Complex{Num}) = symtype(unwrap(x))

function Base.Complex{Num}(x::BasicSymbolic{VartypeT})
    return Complex{Num}(Num(real(x), Val(false)), Num(imag(x), Val(false)))
end

function Base.show(io::IO, a::Complex{Num})
    orig = _unwrap_reim_pair(unwrap(real(a)), unwrap(imag(a)))
    orig !== nothing && return print(io, orig)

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
function _cartesian_call(f::F, z::Complex{Num})::Complex{Num} where {F}
    raw = unwrap(z)
    if SymbolicUtils.isconst(raw)
        return Complex{Num}(f(unwrap_const(raw)))
    end
    return Complex{Num}(Term{VartypeT}(f, SArgsT((raw,)); type = Complex{Real}, shape = SymbolicUtils.ShapeVecT()))
end
function _cartesian_call(f::F, a, b)::Complex{Num} where {F}
    ra, rb = unwrap(a), unwrap(b)
    if (!(ra isa BasicSymbolic) || SymbolicUtils.isconst(ra)) &&
            (!(rb isa BasicSymbolic) || SymbolicUtils.isconst(rb))
        return Complex{Num}(f(unwrap_const(ra), unwrap_const(rb)))
    end
    ca = ra isa SymbolicT ? ra : Const{VartypeT}(ra)
    cb = rb isa SymbolicT ? rb : Const{VartypeT}(rb)
    return Complex{Num}(Term{VartypeT}(f, SArgsT((ca, cb)); type = Complex{Real}, shape = SymbolicUtils.ShapeVecT()))
end

for f in (
        :exp, :expm1, :sin, :cos, :tan, :sinpi, :cospi, :sinh, :cosh, :tanh,
        :asin, :acos, :atan, :asinh, :acosh, :atanh, :log, :log1p, :sqrt, :inv,
    )
    @eval Base.$f(z::Complex{Num}) = _cartesian_call($f, z)
end
Base.sincospi(z::Complex{Num}) = (sinpi(z), cospi(z))
Base.:/(x::Num, y::Complex{Num}) = _cartesian_call(/, x, y)
Base.:/(x::Complex{Num}, y::Complex{Num}) = _cartesian_call(/, x, y)
Base.:^(x::Num, y::Complex{Num}) = _cartesian_call(^, x, y)
Base.:^(z::Complex{Num}, p::AbstractFloat) = _cartesian_call(^, z, p)
Base.:^(z::Complex{Num}, p::Rational) = _cartesian_call(^, z, p)
Base.:^(z::Complex{Num}, p::Num) = _cartesian_call(^, z, p)
Base.:^(z::Complex{Num}, p::Complex{Num}) = _cartesian_call(^, z, p)
