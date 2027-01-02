import SparseArrays
import StaticArraysCore

# StaticArrays dispatches on this non-public abstract storage type, so exact
# intersections with its scalar arithmetic cannot use the public concrete aliases.
const _StaticArray = StaticArraysCore.StaticArray

@symbolic_wrap struct Num <: Real
    val::BasicSymbolic{VartypeT}

    # NOTE: The `check` optional argument is strictly INTERNAL
    function Num(ex::BasicSymbolic{VartypeT}, ::Val{check} = Val(true)) where {check}
        # need `<: Number` instead of `<: Real` to allow the primitive `@number_methods`
        # methods below to infer. They could be made to infer `Union{Complex{Num}, Num}`
        # by manually checking the `symtype` of the result and branching instead of using
        # `wrap`. However, this causes issues with LinearAlgebra methods because it
        # preallocates a buffer using the inferred result type, and then tries to
        # e.g. set an integer into it, which fails because `convert(::Type{Union{..}}, ::T)`
        # doesn't work.
        check && @assert symtype(ex) <: Number
        return new(ex)
    end
    function Num(ex::Number)
        return new(Const{VartypeT}(unwrap(ex)))
    end
end

const RCNum = Union{Num, Complex{Num}}

SymbolicUtils.unwrap(x::Num) = x.val
SU.infer_vartype(::Type{Num}) = VartypeT

"""
    Num(val)

Wrap anything in a type that is a subtype of Real
"""
Num

const show_numwrap = Ref(false)

Num(x::Num) = x # ideally this should never be called
function Num(x::Complex)
    iszero(imag(x)) || throw(InexactError(:Num, Num, x))
    return Num(real(x))
end
(n::Num)(args...) = Num(value(n)(map(value, args)...))
# Fixes an inference issue with https://github.com/JuliaApproximation/DomainSets.jl/blob/b68ee034ebcd2e3fc10dd334792cee17a8d5c633/src/domains/point.jl#L13
# causing `Num(::Any)` to infer as `::Any`
Num(x::DomainSets.Point{<:Number}) = Num(x.x)::Num

SymbolicUtils.@number_methods(
    Num,
    Num(f(unwrap(a)), Val(false)),
    Num(f(unwrap(a), unwrap(b)), Val(false)),
    [conj, real, transpose, +, -, *, ^, //, /, \, isfinite]
)

Base.:+(x::Num) = x
function Base.:+(x1::Num, xs::Real...)
    return Num(+(unwrap(x1), unwrap.(xs)...))
end
function Base.:*(x1::Num, xs::Real...)
    return Num(*(unwrap(x1), unwrap.(xs)...))
end

Base.:-(x::Num) = Num(-(unwrap(x)))
for f in [-, ^, /, \]
    for (T1, T2) in Iterators.product([Num, Real], [Num, Real])
        T1 === Num || T2 === Num || continue
        @eval function (::$(typeof(f)))(x1::$T1, x2::$T2)
            return Num($f(unwrap(x1), unwrap(x2)))
        end
    end
end
for (T1, T2) in Iterators.product([Num, Integer], [Num, Integer])
    T1 === Num || T2 === Num || continue
    @eval function Base.://(x1::$T1, x2::$T2)
        return Num(//(unwrap(x1), unwrap(x2)))
    end
end

for f in [^]
    @eval function (::$(typeof(f)))(x1::AbstractArray{<:Real}, x2::Num)
        return $f(x1, unwrap(x2))
    end

    @eval function (::$(typeof(f)))(x1::Num, x2::AbstractArray{<:Real})
        return $f(unwrap(x1), x2)
    end
end

function Base.:(\)(x1::AbstractArray{<:Real}, x2::Num)
    return \(x1, unwrap(x2))
end
function Base.:(\)(x1::Num, x2::AbstractArray{<:Real})
    return \(unwrap(x1), x2)
end

function Base.:(/)(x1::AbstractArray{<:Real}, x2::Num)
    return /(unwrap(x1), unwrap(x2))
end

function Base.:(/)(x1::Num, x2::AbstractVector{<:Real})
    return /(unwrap(x1), unwrap(x2))
end
function Base.:(/)(x1::BitArray, x2::Num)
    return SymbolicUtils.term(/, x1, unwrap(x2))
end
function Base.:(/)(x1::Num, x2::BitArray)
    return SymbolicUtils.term(/, unwrap(x1), x2)
end
function Base.:(/)(x1::SparseArrays.SparseVector{<:Real}, x2::Num)
    return SymbolicUtils.term(/, x1, unwrap(x2))
end
function Base.:(/)(
        x1::SparseArrays.AbstractCompressedVector{<:Real}, x2::Num
    )
    return SymbolicUtils.term(/, x1, unwrap(x2))
end
function Base.:(/)(
        x1::SubArray{
            T, 1, <:SparseArrays.AbstractSparseMatrixCSC{T, Ti},
            Tuple{Base.Slice{Base.OneTo{Int}}, Int}, false,
        }, x2::Num
    ) where {T <: Real, Ti}
    return SymbolicUtils.term(/, x1, unwrap(x2))
end
function Base.:(/)(
        x1::Union{
            SparseArrays.AbstractCompressedVector{T, Ti},
            SubArray{
                T, 1, <:SparseArrays.AbstractSparseMatrixCSC{T, Ti},
                Tuple{Base.Slice{Base.OneTo{Int}}, Int}, false,
            },
            SubArray{
                T, 1, <:SparseArrays.AbstractSparseVector{T, Ti},
                <:Tuple{Base.Slice{<:Base.OneTo}}, false,
            },
        }, x2::Num
    ) where {T <: Real, Ti}
    # Keep the generic symbolic division used for views with non-Int axes.
    return invoke(/, Tuple{AbstractArray{<:Real}, Num}, x1, x2)
end
function Base.:(/)(
        x1::SubArray{
            T, 1, <:SparseArrays.AbstractSparseVector{T, Ti},
            Tuple{Base.Slice{Base.OneTo{Int}}}, false,
        }, x2::Num
    ) where {T <: Real, Ti}
    return SymbolicUtils.term(/, x1, unwrap(x2))
end
function Base.:(/)(
        x1::StepRangeLen{<:Real, <:Base.TwicePrecision}, x2::Num
    )
    return SymbolicUtils.term(/, x1, unwrap(x2))
end
function Base.:(/)(x1::_StaticArray{S, T, N}, x2::Num) where {S <: Tuple, T <: Real, N}
    return SymbolicUtils.term(/, x1, unwrap(x2))
end
function Base.:(\)(x1::Num, x2::_StaticArray{S, T, N}) where {S <: Tuple, T <: Real, N}
    return SymbolicUtils.term(\, unwrap(x1), x2)
end

for T in (
        LinearAlgebra.Bidiagonal,
        LinearAlgebra.Diagonal,
        LinearAlgebra.Hermitian,
        LinearAlgebra.LowerTriangular,
        LinearAlgebra.Symmetric,
        LinearAlgebra.SymTridiagonal,
        LinearAlgebra.Tridiagonal,
        LinearAlgebra.UnitLowerTriangular,
        LinearAlgebra.UnitUpperTriangular,
        LinearAlgebra.UpperHessenberg,
        LinearAlgebra.UpperTriangular,
    )
    @eval begin
        function Base.:(/)(x1::$T{S}, x2::Num) where {S <: Real}
            return SymbolicUtils.term(/, x1, unwrap(x2))
        end
        function Base.:(\)(x1::Num, x2::$T{S}) where {S <: Real}
            return SymbolicUtils.term(\, unwrap(x1), x2)
        end
    end
end

const _StridedMatrixStorage = Union{
    Base.StridedMatrix,
    LinearAlgebra.Adjoint{<:Any, <:Base.StridedMatrix},
    LinearAlgebra.Transpose{<:Any, <:Base.StridedMatrix},
}
# SparseArrays specializes scalar division on CSC matrices and their column-range views.
const _SparseMatrixCSCStorage = Union{
    SparseArrays.AbstractSparseMatrixCSC{T, Ti},
    SubArray{
        T, 2, <:SparseArrays.AbstractSparseMatrixCSC{T, Ti},
        Tuple{Base.Slice{Base.OneTo{Int}}, ColumnRange},
    } where {ColumnRange <: AbstractUnitRange{<:Integer}},
} where {T, Ti}
for (T, Storage) in (
        (LinearAlgebra.LowerTriangular, _StridedMatrixStorage),
        (LinearAlgebra.UpperTriangular, _StridedMatrixStorage),
        (LinearAlgebra.UnitLowerTriangular, _SparseMatrixCSCStorage),
        (LinearAlgebra.UnitUpperTriangular, _SparseMatrixCSCStorage),
    )
    @eval begin
        function Base.:(/)(
                x1::$T{S, A}, x2::Num
            ) where {S <: Real, A <: $Storage}
            return SymbolicUtils.term(/, x1, unwrap(x2))
        end
        function Base.:(\)(
                x1::Num, x2::$T{S, A}
            ) where {S <: Real, A <: $Storage}
            return SymbolicUtils.term(\, unwrap(x1), x2)
        end
    end
end

function Base.:(^)(x1::AbstractMatrix{T}, x2::Num) where {T <: Real}
    return invoke(^, Tuple{AbstractArray{<:Real}, Num}, x1, x2)
end
function Base.:(^)(
        x1::Union{
            LinearAlgebra.Hermitian{<:Real}, LinearAlgebra.Symmetric{<:Real},
            LinearAlgebra.SymTridiagonal{<:Real},
        }, x2::Num
    )
    return invoke(^, Tuple{AbstractArray{<:Real}, Num}, x1, x2)
end
function Base.:(^)(x1::Num, x2::AbstractMatrix{<:Real})
    return invoke(^, Tuple{Num, AbstractArray{<:Real}}, x1, x2)
end
for T in (
        LinearAlgebra.Diagonal,
        LinearAlgebra.Hermitian,
        LinearAlgebra.Symmetric,
        LinearAlgebra.SymTridiagonal,
    )
    @eval function Base.:(^)(x1::$T{S}, x2::Num) where {S <: Real}
        return SymbolicUtils.term(^, x1, unwrap(x2))
    end
end

Base.conj(x::Num) = x
Base.transpose(x::Num) = x

Base.eps(::Type{Num}) = Num(0)
Base.typemin(::Type{Num}) = Num(-Inf)
Base.typemax(::Type{Num}) = Num(Inf)
Base.float(x::Num) = x
function Base.isapprox(a::Num, b::Num; kw...)
    err = value(a - b)
    err isa BasicSymbolic{VartypeT} && return false
    return isapprox(err, 0.0; kw...)
end

function SymbolicUtils.search_variables!(buffer, expr::Num; kw...)
    return SymbolicUtils.search_variables!(buffer, unwrap(expr); kw...)
end

"""
    ifelse(cond::Num, x, y)

Symbolic conditional expression. Returns `x` if `cond` evaluates to true, and `y` if `cond`
evaluates to false. This allows encoding conditional logic in symbolic expressions.

# Examples
```julia
@variables a b c
ifelse(a > b, c, 0)  # Returns c if a > b, otherwise 0
```
"""
Base.ifelse(x::Num, y, z) = ifelse(unwrap(x), unwrap(y), unwrap(z))
Base.ifelse(x::Num, y::Num, z) = Num(ifelse(unwrap(x), unwrap(y), unwrap(z)))
Base.ifelse(x::Num, y, z::Num) = Num(ifelse(unwrap(x), unwrap(y), unwrap(z)))
Base.ifelse(x::Num, y::Num, z::Num) = Num(ifelse(unwrap(x), unwrap(y), unwrap(z)))

Base.promote_rule(::Type{Bool}, ::Type{Num}) = Num
Base.promote_rule(::Type{T}, ::Type{Num}) where {T <: AbstractIrrational} = Num
Base.promote_rule(::Type{Complex{Num}}, ::Type{Num}) = Complex{Num}
for C in [Complex, Complex{Bool}]
    @eval begin
        function Base.:*(x::Num, z::$C)
            x = unwrap(x)
            rx = real(x)
            ix = imag(x)
            rz = real(z)
            iz = imag(z)
            return Complex(Num(rx * rz - ix * iz), Num(rx * iz + ix * rz))
        end
        function Base.:*(z::$C, x::Num)
            x = unwrap(x)
            rx = real(x)
            ix = imag(x)
            rz = real(z)
            iz = imag(z)
            return Complex(Num(rx * rz - ix * iz), Num(rx * iz + ix * rz))
        end
        function Base.:/(x::Num, z::$C)
            x = unwrap(x)
            rz, iz = reim(z)
            den = rz^2 + iz^2
            rx = real(x)
            ix = imag(x)
            return Complex(Num((rx * rz + ix * iz) / den), Num((ix * rz - rx * iz) / den))
        end
        function Base.:/(z::$C, x::Num)
            x = unwrap(x)
            rz, iz = reim(z)
            rx = real(x)
            ix = imag(x)
            den = rx^2 + ix^2
            return Complex(Num((rx * rz + ix * iz) / den), Num((rx * iz - ix * rz) / den))
        end
        function Base.:+(x::Num, z::$C)
            x = unwrap(x)
            rx = real(x)
            ix = imag(x)
            rz, iz = reim(z)
            return Complex(Num(rx + rz), Num(ix + iz))
        end
        function Base.:+(z::$C, x::Num)
            x = unwrap(x)
            rx = real(x)
            ix = imag(x)
            rz, iz = reim(z)
            return Complex(Num(rx + rz), Num(ix + iz))
        end
        function Base.:-(x::Num, z::$C)
            x = unwrap(x)
            rx = real(x)
            ix = imag(x)
            rz, iz = reim(z)
            return Complex(Num(rx - rz), Num(ix - iz))
        end
        function Base.:-(z::$C, x::Num)
            x = unwrap(x)
            rx = real(x)
            ix = imag(x)
            rz, iz = reim(z)
            return Complex(Num(rz - rx), Num(iz - ix))
        end
    end
end

function Base.inv(z::Complex{Num})
    a, b = reim(z)
    den = a^2 + b^2
    return Complex(a / den, -b / den)
end
function Base.:/(x::Complex{Num}, y::Complex{Num})
    a, b = reim(x)
    c, d = reim(y)
    den = c^2 + d^2
    return Complex((a * c + b * d) / den, (b * c - a * d) / den)
end
Base.:^(z::Complex{Num}, n::Integer) = Base.power_by_squaring(z, n)
Base.:^(z::Complex{Num}, n::Bool) = invoke(^, Tuple{Complex{Num}, Integer}, z, n)
Base.:^(::Irrational{:ℯ}, x::Num) = exp(x)

function Base.show(io::IO, z::Complex{<:Num})
    warn_load_latexify()
    r, i = reim(z)
    compact = get(io, :compact, false)
    show(io, r)
    print(io, (compact ? "+" : " + ") * "(")
    show(io, i)
    return print(io, ")*im")
end

SymbolicUtils.symtype(n::Num) = symtype(value(n))
Base.nameof(n::Num) = nameof(value(n))

Base.iszero(x::Num) = SymbolicUtils._iszero(unwrap(x))
Base.isone(x::Num) = SymbolicUtils._isone(unwrap(x))
Base.isinf(x::Num) =
    SymbolicUtils.isconst(unwrap(x)) && isinf(unwrap_const(unwrap(x)))
Base.isnan(x::Num) =
    SymbolicUtils.isconst(unwrap(x)) && isnan(unwrap_const(unwrap(x)))
Base.isfinite(x::Num) =
    !SymbolicUtils.isconst(unwrap(x)) || isfinite(unwrap_const(unwrap(x)))

const COMMON_ZERO_NUM = Num(COMMON_ZERO)
const COMMON_ONE_NUM = Num(COMMON_ONE)
Base.zero(::Num) = COMMON_ZERO_NUM
Base.zero(::Type{Num}) = COMMON_ZERO_NUM
Base.one(::Num) = COMMON_ONE_NUM
Base.one(::Type{Num}) = COMMON_ONE_NUM

import SymbolicUtils: <ₑ, Term, operation, arguments

function Base.show(io::IO, n::Num)
    warn_load_latexify()
    return show_numwrap[] ? print(io, :(Num($(value(n))))) : Base.show(io, value(n))
end

Base.promote_rule(::Type{T}, ::Type{Num}) where {T <: Number} = Num
Base.promote_rule(::Type{BigFloat}, ::Type{Num}) = Num
<ₑ(s::Num, x) = value(s) <ₑ value(x)
<ₑ(s, x::Num) = value(s) <ₑ value(x)
<ₑ(s::Num, x::Num) = value(s) <ₑ value(x)
for T in (Real, Complex, BasicSymbolic)
    @eval begin
        <ₑ(s::Num, x::$T) = value(s) <ₑ value(x)
        <ₑ(s::$T, x::Num) = value(s) <ₑ value(x)
    end
end

function Num(q::AbstractIrrational)
    args = SymbolicUtils.ArgsT{VartypeT}((q,))
    return Num(Term{VartypeT}(identity, args; type = Real, shape = SymbolicUtils.ShapeVecT()))
end

for T in (Integer, Rational)
    @eval Base.:(^)(n::Num, i::$T) = Num(unwrap(n)^i)
end

macro num_method(f, expr, Ts = nothing)
    if Ts === nothing
        Ts = [Any]
    else
        @assert Ts.head == :tuple
        # e.g. a tuple or vector
        Ts = Ts.args
    end

    ms = [
        quote
            $f(a::$T, b::$Num) = $expr
            $f(a::$Num, b::$T) = $expr
        end
            for T in Ts
    ]
    return quote
        $f(a::$Num, b::$Num) = $expr
        $(ms...)
    end |> esc
end

# Boolean operations
for (f, Domain) in
    [
        :(==) => :((AbstractFloat, Number)), :(!=) => :((AbstractFloat, Number)),
        :(<=) => :((Real,)), :(>=) => :((Real,)),
        :(isless) => :((Real, AbstractFloat)),
        :(<) => :((Real,)), :(>) => :((Real,)),
        :(&) => :((Bool,)), :(|) => :((Bool,)),
        :xor => :((Bool,)),
    ]
    @eval @num_method Base.$f (val = $f(value(a), value(b)); val isa Bool ? val : Num(val)) $Domain
end

for f in [:!, :~]
    @eval Base.$f(x::Num) = (val = $f(value(x)); val isa Bool ? val : Num(val))
end
@num_method Base.isequal begin
    va = value(a)
    vb = value(b)
    isequal(va, vb)::Bool
end (AbstractFloat, Number, BasicSymbolic)

for f in (:(==), :isequal)
    @eval begin
        Base.$f(a::Complex, b::Num) = invoke(Base.$f, Tuple{Number, Num}, a, b)
        Base.$f(a::Num, b::Complex) = invoke(Base.$f, Tuple{Num, Number}, a, b)
    end
end
Base.:(==)(a::AbstractIrrational, b::Num) = invoke(==, Tuple{Number, Num}, a, b)
Base.:(==)(a::Num, b::AbstractIrrational) = invoke(==, Tuple{Num, Number}, a, b)

Base.to_index(x::Num) = Base.to_index(value(x))

Base.hash(x::Num, h::UInt) = hash(unwrap(x), h)::UInt

function Base.convert(::Type{Num}, x::BasicSymbolic{VartypeT})
    symtype(x) <: Real || error("`symtype` must be `<:Real`")
    return Num(x)
end

# Adding terms to a symbolic sum one at a time copies the sum each time, which is quadratic
# in its length, so reductions over dense arrays add all their terms at once. Where that could
# give another result they call the generic method instead, as they do for up to two terms,
# which also decides the type and sign of a zero result. The generic `dot` and matrix products
# start from zero, so their terms do too.
_add_all(terms) = _order_matters(terms) ? nothing : Num(SymbolicUtils.add_worker(VartypeT, terms))

# Whether adding `terms` one at a time, in whatever order the generic method uses, can give
# another result than adding them at once. It cannot if there are no quotients, which combine
# differently, and coefficients of like terms are `Int`s that never cancel: other sums can
# depend on the order or throw, and a coefficient that reaches zero, or an inexact one, loses
# its number type part of the way through.
function _order_matters(terms)
    coeffs = Dict{Any, Number}()
    for term in terms
        if SymbolicUtils.isdiv(term)
            return true
        elseif SymbolicUtils.isconst(term)
            constant = unwrap_const(term)
            constant !== 0 && _order_matters!(coeffs, nothing, constant) && return true
        elseif SymbolicUtils.isadd(term)
            term.coeff !== 0 && _order_matters!(coeffs, nothing, term.coeff) && return true
            for (monomial, coeff) in term.dict
                SymbolicUtils.isdiv(monomial) && return true
                _is_inexact_one(coeff) && return true
                _order_matters!(coeffs, _like_term_key(monomial), coeff) && return true
            end
        else
            coeff = SymbolicUtils.ismul(term) ? term.coeff : 1
            _is_inexact_one(coeff) && return true
            _order_matters!(coeffs, _like_term_key(term), coeff) && return true
        end
    end
    return false
end

function _order_matters!(coeffs, key, coeff)
    previous = get(coeffs, key, nothing)
    if previous === nothing
        coeffs[key] = coeff
        return iszero(coeff)
    end
    previous isa Int && coeff isa Int || return true
    total = coeffs[key] = previous + coeff
    return iszero(total)
end

_is_inexact_one(coeff) = !(coeff isa Int) && isone(coeff)

# Equal for two terms that differ only in their numeric coefficient.
function _like_term_key(term)
    SymbolicUtils.ismul(term) || return term
    factors = term.dict
    length(factors) == 1 && isone(first(values(factors))) && return first(keys(factors))
    return factors
end

function Base.sum(xs::StridedArray{Num}; dims = :, kw...)
    if dims isa Colon && isempty(kw) && length(xs) > 2
        total = _add_all(SymbolicT[unwrap(x) for x in xs])
        total === nothing || return total
    end
    return sum(identity, xs; dims, kw...)
end

function _dot(x, y)
    if length(x) == length(y) > 2
        terms = SymbolicT[COMMON_ZERO]
        for (a, b) in zip(x, y)
            push!(terms, unwrap(a * b))
        end
        total = _add_all(terms)
        total === nothing || return total
    end
    return invoke(LinearAlgebra.dot, Tuple{AbstractArray, AbstractArray}, x, y)
end
LinearAlgebra.dot(x::StridedVector{Num}, y::StridedVector{Num}) = _dot(x, y)
LinearAlgebra.dot(x::StridedVector{Num}, y::StridedVector{<:Real}) = _dot(x, y)
LinearAlgebra.dot(x::StridedVector{<:Real}, y::StridedVector{Num}) = _dot(x, y)

const _MaybeAdjStridedMatrix = Union{
    StridedMatrix{<:Real}, LinearAlgebra.Adjoint{<:Real, <:StridedMatrix},
    LinearAlgebra.Transpose{<:Real, <:StridedMatrix},
}
_root(x) = parent(x) === x ? x : _root(parent(x))
# Numeric products, which have their own arithmetic, empty destinations, wrong sizes and a
# destination that shares storage with an input are left to the generic methods.
function _can_add_all(C, A, B)
    return (eltype(A) === Num || eltype(B) === Num) && !isempty(C) && size(A, 2) > 2 &&
        size(A, 2) == size(B, 1) && size(C, 1) == size(A, 1) && size(C, 2) == size(B, 2) &&
        _root(C) !== _root(A) && _root(C) !== _root(B)
end
function _mul_num!(C, A, B)
    terms = fill(COMMON_ZERO, size(A, 2) + 1)
    for k in axes(B, 2), i in axes(A, 1)
        for j in axes(A, 2)
            terms[j + 1] = unwrap(A[i, j] * B[j, k])
        end
        total = _add_all(terms)
        total === nothing && return false
        C[i, k] = total
    end
    return true
end
function LinearAlgebra.mul!(
        y::StridedVector{Num}, A::_MaybeAdjStridedMatrix, x::StridedVector{<:Real},
        α::Number, β::Number
    )
    isone(α) && iszero(β) && _can_add_all(y, A, x) && _mul_num!(y, A, x) && return y
    return invoke(LinearAlgebra.mul!, Tuple{AbstractVector, AbstractVecOrMat, AbstractVector, Number, Number}, y, A, x, α, β)
end
function LinearAlgebra.mul!(
        C::StridedMatrix{Num}, A::_MaybeAdjStridedMatrix, B::_MaybeAdjStridedMatrix,
        α::Number, β::Number
    )
    isone(α) && iszero(β) && _can_add_all(C, A, B) && _mul_num!(C, A, B) && return C
    return invoke(LinearAlgebra.mul!, Tuple{AbstractMatrix, AbstractVecOrMat, AbstractVecOrMat, Number, Number}, C, A, B, α, β)
end

function LinearAlgebra.lu(
        x::Union{Adjoint{<:RCNum}, Transpose{<:RCNum}, Array{<:RCNum}}; check = true, kw...
    )
    return sym_lu(x; check = check)
end

Code.cse(x::Num) = Code.cse(unwrap(x))

## Documentation
# This method makes the docstring show all entries in the metadata dict associated with an instance of Num
function Base.Docs.getdoc(x::Num)
    x = unwrap(x)
    strings = [
        "A variable of type Symbolics.Num (Num wraps anything in a type that is a subtype of Real)";
        "# Metadata"
    ]
    for (key, val) in collect(pairs(x.metadata))
        push!(strings, string(string(key), ": ", string(val)))
    end
    return Markdown.parse(join(strings, "\n\n  "))
end

# https://github.com/JuliaSymbolics/Symbolics.jl/issues/1206#issuecomment-2271847091
"""
$(TYPEDSIGNATURES)

Return the alignment of printing `x` of type `Num`.

The alignment is a tuple `(left, right)` showing how many characters are needed
on either side of an alignment feature. This function returns the text width
of `x` and `0` to avoid matching special characters, such as `e`and `f`, with
the alignment algorithm in Julia Base, which leads to extra white spaces on the
left of the characters when displaying array of symbolic variables.
"""
function Base.alignment(io::IO, x::Num)
    s = sprint(show, x, context = Base.nocolor(io), sizehint = 0)
    return textwidth(s), 0
end
