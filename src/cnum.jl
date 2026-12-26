import NaNMath
import SpecialFunctions: polygamma

@symbolic_wrap struct CNum <: Number
    val::BasicSymbolic{VartypeT}

    # NOTE: The `check` optional argument is strictly INTERNAL
    function CNum(ex::BasicSymbolic{VartypeT}, ::Val{check} = Val(true)) where {check}
        check && @assert symtype(ex) <: Number
        return new(ex)
    end

    function CNum(ex::Number)
        return new(Const{VartypeT}(unwrap(ex)))
    end
end

"""
    CNum(ex)

Wrap a symbolic scalar whose numeric domain is not known to be real, such as a variable
declared with `@variables z::Complex`, `@variables w::Number`, or the expression `im * x`.
`CNum` subtypes `Number`, while [`Num`](@ref) subtypes `Real`.

The wrapped expression is atomic: it is not eagerly split into real and imaginary parts.
Algebraic and analytic operations on `CNum` return `CNum` for type stability, while
real-valued projections (`real`, `imag`, `abs`, `abs2`, `angle`, `hypot`, `norm`) return
`Num`. Semantic transformations (`wrap`, `substitute`, `simplify`, `expand`,
`expand_derivatives`, differentiation, and solvers) narrow back to `Num` when the result
is known to be real.

`Complex{Num}` remains available as an explicit Cartesian container via `Complex(x, y)` or
`Complex(z)`. Mixing `Complex{Num}` with `CNum` promotes to `CNum`, and `CNum(c)` converts
a `Complex{Num}` to atomic form. See [Complex numbers](@ref complex_numbers).
"""
CNum

CNum(x::CNum) = x
CNum(x::DomainSets.Point{<:Number}) = CNum(x.x)::CNum
(z::CNum)(args...) = CNum(value(z)(map(value, args)...))

function Num(x::CNum)
    raw = unwrap(x)
    if symtype(raw) <: Real
        return Num(raw)
    elseif SymbolicUtils.isconst(raw)
        v = unwrap_const(raw)
        isreal(v) && return Num(real(v))
    end
    throw(InexactError(:Num, Num, x))
end

SymbolicUtils.unwrap(x::CNum) = x.val
SU.infer_vartype(::Type{CNum}) = VartypeT
SymbolicUtils.symtype(x::CNum) = symtype(unwrap(x))
Base.nameof(x::CNum) = nameof(value(x))

# Exclude real-only ordered/discontinuous ops, NaNMath (real-only), `//` (Rational ctor),
# 2-arg `atan` (1-arg `atan` defined below), real-only SpecialFunctions, and real-valued
# projections (defined concretely below).
SymbolicUtils.@number_methods(
    CNum,
    CNum(f(unwrap(a)), Val(false)),
    CNum(f(unwrap(a), unwrap(b)), Val(false)),
    [
        +, -, *, ^, /, \, abs, abs2, angle, hypot, cis, cispi, //, isfinite,
        cbrt, atan, max, min, mod, rem, copysign, signbit, ceil, floor, factorial,
        SpecialFunctions.erfinv, SpecialFunctions.erfcinv,
        NaNMath.sin, NaNMath.cos, NaNMath.tan, NaNMath.asin, NaNMath.acos,
        NaNMath.acosh, NaNMath.atanh, NaNMath.log, NaNMath.log2,
        NaNMath.log10, NaNMath.lgamma, NaNMath.log1p, NaNMath.sqrt, NaNMath.pow,
    ],
)

Base.:+(x::CNum) = x
Base.:-(x::CNum) = CNum(-(unwrap(x)), Val(false))
for f in (+, -, *, /, \, ^)
    for (T1, T2) in (
            (CNum, CNum), (CNum, Num), (Num, CNum),
            (CNum, Real), (Real, CNum), (CNum, Number), (Number, CNum),
            (CNum, BasicSymbolic{SymReal}), (BasicSymbolic{SymReal}, CNum),
            (CNum, BasicSymbolic{TreeReal}), (BasicSymbolic{TreeReal}, CNum),
        )
        @eval function (::$(typeof(f)))(x1::$T1, x2::$T2)
            return CNum($f(unwrap(x1), unwrap(x2)), Val(false))
        end
    end
end

Base.atan(x::CNum) = CNum(atan(unwrap(x)), Val(false))

Base.conj(x::CNum) = CNum(conj(unwrap(x)), Val(false))
Base.real(x::CNum) = Num(real(unwrap(x)), Val(false))
Base.imag(x::CNum) = Num(imag(unwrap(x)), Val(false))
Base.reim(x::CNum) = (real(x), imag(x))
Base.transpose(x::CNum) = CNum(transpose(unwrap(x)), Val(false))
Base.adjoint(x::CNum) = CNum(adjoint(unwrap(x)), Val(false))
Base.complex(x::CNum) = x
Base.complex(::Type{CNum}) = CNum
Base.float(x::CNum) = x

for f in (abs, abs2, angle, hypot)
    @eval Base.$(nameof(f))(x::CNum) = Num($f(unwrap(x)), Val(false))
end
Base.hypot(x::CNum, y::CNum) = Num(hypot(unwrap(x), unwrap(y)), Val(false))
Base.hypot(x::CNum, y::Num) = Num(hypot(unwrap(x), unwrap(y)), Val(false))
Base.hypot(x::Num, y::CNum) = Num(hypot(unwrap(x), unwrap(y)), Val(false))
Base.hypot(x::CNum, y::Number) = Num(hypot(unwrap(x), y), Val(false))
Base.hypot(x::Number, y::CNum) = Num(hypot(x, unwrap(y)), Val(false))
LinearAlgebra.norm(x::CNum) = abs(x)
LinearAlgebra.norm(x::CNum, p::Real) = abs(x)
LinearAlgebra.norm(x::CNum, p::Num) = abs(x)

Base.sincospi(x::CNum) = (sinpi(x), cospi(x))
Base.numerator(x::CNum) = CNum(unwrap(numerator(unwrap(x))), Val(false))
Base.denominator(x::CNum) = CNum(unwrap(denominator(unwrap(x))), Val(false))
# Resolve ambiguities with Base's integer and rational powers.
Base.:^(x::CNum, p::Integer) = CNum(unwrap(x)^p, Val(false))
Base.:^(x::CNum, p::Rational) = CNum(unwrap(x)^p, Val(false))
# Resolve an ambiguity with Base's `ℯ^x`.
Base.:^(::Irrational{:ℯ}, x::CNum) = CNum(exp(unwrap(x)), Val(false))

# Resolve an ambiguity with `polygamma(::Integer, ::Number)` from SpecialFunctions.
polygamma(m::Integer, x::CNum) = CNum(polygamma(m, unwrap(x)), Val(false))

# Base builds `cis`/`cispi` from `sincos`, which would split the result into Cartesian parts.
Base.cis(x::Num) = CNum(exp(im * unwrap(x)), Val(false))
Base.cis(x::CNum) = CNum(exp(im * unwrap(x)), Val(false))
Base.cispi(x::Num) = CNum(cispi(unwrap(x)), Val(false))
Base.cispi(x::CNum) = CNum(cispi(unwrap(x)), Val(false))

Base.iszero(x::CNum) = SymbolicUtils._iszero(unwrap(x))
Base.isone(x::CNum) = SymbolicUtils._isone(unwrap(x))
function Base.isreal(x::CNum)
    raw = unwrap(x)
    symtype(raw) <: Real && return true
    SymbolicUtils.isconst(raw) && return isreal(unwrap_const(raw))
    return false
end
Base.isinf(x::CNum) =
    SymbolicUtils.isconst(unwrap(x)) && isinf(unwrap_const(unwrap(x)))
Base.isnan(x::CNum) =
    SymbolicUtils.isconst(unwrap(x)) && isnan(unwrap_const(unwrap(x)))
Base.isfinite(x::CNum) =
    !SymbolicUtils.isconst(unwrap(x)) || isfinite(unwrap_const(unwrap(x)))
function Base.isinteger(x::CNum)
    raw = unwrap(x)
    symtype(raw) <: Integer && return true
    return SymbolicUtils.isconst(raw) && isinteger(unwrap_const(raw))
end

function Base.isapprox(a::CNum, b::CNum; kw...)
    va, vb = value(a), value(b)
    if !(va isa BasicSymbolic{VartypeT}) && !(vb isa BasicSymbolic{VartypeT})
        return isapprox(va, vb; kw...)
    end
    err = value(a - b)
    err isa BasicSymbolic{VartypeT} && return false
    return isapprox(err, 0.0; kw...)
end
Base.isapprox(a::CNum, b::Number; kw...) = isapprox(a, CNum(b); kw...)
Base.isapprox(a::Number, b::CNum; kw...) = isapprox(CNum(a), b; kw...)

const COMMON_ZERO_CNUM = CNum(COMMON_ZERO)
const COMMON_ONE_CNUM = CNum(COMMON_ONE)
Base.zero(::CNum) = COMMON_ZERO_CNUM
Base.zero(::Type{CNum}) = COMMON_ZERO_CNUM
Base.one(::CNum) = COMMON_ONE_CNUM
Base.one(::Type{CNum}) = COMMON_ONE_CNUM
Base.eps(::Type{CNum}) = COMMON_ZERO_CNUM

Base.promote_rule(::Type{CNum}, ::Type{CNum}) = CNum
Base.promote_rule(::Type{T}, ::Type{CNum}) where {T <: Number} = CNum
Base.promote_rule(::Type{CNum}, ::Type{T}) where {T <: Number} = CNum
# Resolve ambiguities with Base promotion rules.
Base.promote_rule(::Type{Bool}, ::Type{CNum}) = CNum
Base.promote_rule(::Type{T}, ::Type{CNum}) where {T <: AbstractIrrational} = CNum
Base.promote_rule(::Type{Num}, ::Type{CNum}) = CNum
Base.promote_rule(::Type{CNum}, ::Type{Num}) = CNum
Base.promote_rule(::Type{Complex{T}}, ::Type{CNum}) where {T <: Real} = CNum
Base.promote_rule(::Type{CNum}, ::Type{Complex{T}}) where {T <: Real} = CNum
Base.convert(::Type{CNum}, x::Number) = CNum(x)
function Base.convert(::Type{CNum}, x::BasicSymbolic{VartypeT})
    symtype(x) <: Number || error("`symtype` must be `<:Number`")
    return CNum(x)
end

# Symbolic equality (mirrors `Num` without defining ordering `<`, `<=`, etc.).
for f in (:(==), :(!=))
    @eval Base.$f(a::CNum, b::CNum) = (val = $f(value(a), value(b)); val isa Bool ? val : Num(val))
    for T in (Number, AbstractFloat, Complex, AbstractIrrational, Num, BasicSymbolic)
        @eval begin
            Base.$f(a::CNum, b::$T) = (val = $f(value(a), value(b)); val isa Bool ? val : Num(val))
            Base.$f(a::$T, b::CNum) = (val = $f(value(a), value(b)); val isa Bool ? val : Num(val))
        end
    end
end

# Match `Num`'s hash/isequal contract so `CNum` keys interoperate with `Dict{BasicSymbolic}`.
Base.hash(x::CNum, h::UInt) = hash(unwrap(x), h)::UInt
Base.isequal(a::CNum, b::CNum) = isequal(value(a), value(b))::Bool
Base.isequal(a::CNum, b::Num) = isequal(value(a), value(b))::Bool
Base.isequal(a::Num, b::CNum) = isequal(value(a), value(b))::Bool
Base.isequal(::CNum, ::Complex{Num}) = false
Base.isequal(::Complex{Num}, ::CNum) = false
for T in (Number, AbstractFloat, Complex, AbstractIrrational, BasicSymbolic)
    @eval begin
        Base.isequal(a::CNum, b::$T) = isequal(value(a), value(b))::Bool
        Base.isequal(a::$T, b::CNum) = isequal(value(a), value(b))::Bool
    end
end

<ₑ(s::CNum, x) = value(s) <ₑ value(x)
<ₑ(s, x::CNum) = value(s) <ₑ value(x)
<ₑ(s::CNum, x::CNum) = value(s) <ₑ value(x)
for T in (Real, Complex, BasicSymbolic, Num)
    @eval begin
        <ₑ(s::CNum, x::$T) = value(s) <ₑ value(x)
        <ₑ(s::$T, x::CNum) = value(s) <ₑ value(x)
    end
end

# Scalar conditionals with CNum and Complex{Num} branches.
Base.ifelse(x::Num, y::CNum, z) = CNum(ifelse(unwrap(x), unwrap(y), unwrap(z)))
Base.ifelse(x::Num, y, z::CNum) = CNum(ifelse(unwrap(x), unwrap(y), unwrap(z)))
Base.ifelse(x::Num, y::CNum, z::CNum) = CNum(ifelse(unwrap(x), unwrap(y), unwrap(z)))
Base.ifelse(x::Num, y::CNum, z::Num) = CNum(ifelse(unwrap(x), unwrap(y), unwrap(z)))
Base.ifelse(x::Num, y::Num, z::CNum) = CNum(ifelse(unwrap(x), unwrap(y), unwrap(z)))
Base.ifelse(x::Num, y::CNum, z::Complex{Num}) = ifelse(x, y, CNum(z))
Base.ifelse(x::Num, y::Complex{Num}, z::CNum) = ifelse(x, CNum(y), z)
Base.ifelse(x::Num, y::Complex{Num}, z::Complex{Num}) =
    Complex{Num}(ifelse(x, real(y), real(z)), ifelse(x, imag(y), imag(z)))

function Base.show(io::IO, x::CNum)
    warn_load_latexify()
    return show(io, unwrap_const(unwrap(x)))
end

function Base.alignment(io::IO, x::CNum)
    s = sprint(show, x, context = Base.nocolor(io), sizehint = 0)
    return textwidth(s), 0
end

function Base.Docs.getdoc(x::CNum)
    x = unwrap(x)
    strings = [
        "A variable of type Symbolics.CNum (CNum wraps symbolic expressions with numeric symtype)";
        "# Metadata"
    ]
    for (key, val) in collect(pairs(x.metadata))
        push!(strings, string(string(key), ": ", string(val)))
    end
    return Markdown.parse(join(strings, "\n\n  "))
end

function SymbolicUtils.simplify(x::CNum; expand = false, kw...)
    return wrap(SymbolicUtils.simplify(unwrap(x); expand, kw...))
end
SymbolicUtils.simplify_fractions(x::CNum; kw...) = wrap(SymbolicUtils.simplify_fractions(unwrap(x); kw...))
SymbolicUtils.expand(x::CNum) = wrap(SymbolicUtils.expand(unwrap(x)))
SymbolicUtils.Code.toexpr(x::CNum) = SymbolicUtils.Code.toexpr(unwrap(x))
Code.cse(x::CNum) = Code.cse(unwrap(x))
SymbolicUtils.setmetadata(x::CNum, t, v) = CNum(SymbolicUtils.setmetadata(unwrap(x), t, v))
SymbolicUtils.getmetadata(x::CNum, t) = SymbolicUtils.getmetadata(unwrap(x), t)
SymbolicUtils.hasmetadata(x::CNum, t) = SymbolicUtils.hasmetadata(unwrap(x), t)
Broadcast.broadcastable(x::CNum) = x
SymbolicUtils.scalarize(x::CNum) = wrap(SymbolicUtils.scalarize(unwrap(x)))

function SymbolicUtils.search_variables!(buffer, expr::CNum; kw...)
    return SymbolicUtils.search_variables!(buffer, unwrap(expr); kw...)
end

SymbolicIndexingInterface.symbolic_type(::Type{CNum}) = ScalarSymbolic()
SymbolicIndexingInterface.hasname(x::CNum) = hasname(unwrap(x))
SymbolicIndexingInterface.getname(x::CNum) = getname(unwrap(x))
function SymbolicIndexingInterface.symbolic_evaluate(x::CNum, d::Dict; kw...)
    return SymbolicIndexingInterface.symbolic_evaluate(unwrap(x), d; kw...)
end

function (s::SymbolicUtils.Substituter)(x::CNum)
    return wrap(s(unwrap(x)))
end

# Restricting the storage types avoids ambiguities with LinearAlgebra's strided `lu`.
function LinearAlgebra.lu(
        A::Union{
            Adjoint{<:CNum}, Transpose{<:CNum},
            Array{<:CNum},
        }; check = true, kw...
    )
    return sym_lu(A; check = check)
end

Base.exp(A::Matrix{CNum}) = wrap(exp(SConst(A)))

function linear_expansion(t, x::CNum)
    a, b, islinear = linear_expansion(t, unwrap(x))
    return wrap(a), wrap(b), islinear
end
