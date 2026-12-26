import Base: getindex
inner_unwrap(x) = x isa AbstractArray ? unwrap.(x) : x

##### getindex #####
@inline _indexed_ndims(idx, idxs...) = SymbolicUtils._indexed_ndims(typeof(idx)) + _indexed_ndims(idxs...)
@inline _indexed_ndims() = 0

function wrapper_fn_from_idxs(x::Arr{T, N}, idxs...) where {T, N}
    any(i -> i isa Union{Num, BasicSymbolic{VartypeT}, Arr}, idxs) && return identity

    nd = _indexed_ndims(idxs...)
    return nd == 0 ? is_wrapper_type(T) ? T : identity : Arr{T, nd}
end
wrapper_fn_from_idxs(x::Arr{T, N}, idx::SymbolicUtils.StableIndex{Int}) where {T, N} = T
# Wrapped array should wrap the elements too
function Base.getindex(x::Arr{T, N}, idx::CartesianIndex{N}) where {T, N}
    return if is_wrapper_type(T)
        T(unwrap(x)[idx])
    else
        unwrap(x)[idx]
    end
end
function Base.getindex(x::Arr, idx...)
    return wrapper_fn_from_idxs(x, idx...)(unwrap(x)[unwrap.(idx)...])
end
const SymIdxT = Union{Num, BasicSymbolic{VartypeT}}
function Base.getindex(x::Arr, idx::SymIdxT, idxs...)
    return wrapper_fn_from_idxs(x, unwrap(idx), idxs...)(unwrap(x)[unwrap(idx), unwrap.(idxs)...])
end
function Base.getindex(x::Arr, i1, idx::SymIdxT, idxs...)
    return wrapper_fn_from_idxs(x, i1, unwrap(idx), idxs...)(unwrap(x)[(i1), unwrap(idx), unwrap.(idxs)...])
end
function Base.getindex(x::Arr, i1::SymIdxT, idx::SymIdxT, idxs...)
    return wrapper_fn_from_idxs(x, unwrap(i1), unwrap(idx), idxs...)(unwrap(x)[unwrap(i1), unwrap(idx), unwrap.(idxs)...])
end
function Base.getindex(x::Arr, i1, i2, idx::SymIdxT, idxs...)
    return wrapper_fn_from_idxs(x, i1, i2, unwrap(idx), idxs...)(unwrap(x)[unwrap(i1), unwrap(i2), unwrap(idx), unwrap.(idxs)...])
end
function Base.getindex(x::Arr, i1::SymIdxT, i2, idx::SymIdxT, idxs...)
    return wrapper_fn_from_idxs(x, unwrap(i1), i2, unwrap(idx), idxs...)(unwrap(x)[unwrap(i1), unwrap(i2), unwrap(idx), unwrap.(idxs)...])
end
function Base.getindex(x::Arr, i1, i2::SymIdxT, idx::SymIdxT, idxs...)
    return wrapper_fn_from_idxs(x, i1, unwrap(i2), unwrap(idx), idxs...)(unwrap(x)[unwrap(i1), unwrap(i2), unwrap(idx), unwrap.(idxs)...])
end
function Base.getindex(x::Arr, i1::SymIdxT, i2::SymIdxT, idx::SymIdxT, idxs...)
    return wrapper_fn_from_idxs(x, unwrap(i1), unwrap(i2), unwrap(idx), idxs...)(unwrap(x)[unwrap(i1), unwrap(i2), unwrap(idx), unwrap.(idxs)...])
end

import Base: +, -, *

#### Broadcast ####

# On wrapper:
struct SymWrapBroadcast <: Broadcast.BroadcastStyle end

Broadcast.BroadcastStyle(::Type{T}) where {T <: Arr} = SymWrapBroadcast()

Broadcast.BroadcastStyle(
    ::SymWrapBroadcast,
    ::Broadcast.BroadcastStyle
) = SymWrapBroadcast()
Broadcast.BroadcastStyle(::SymWrapBroadcast, ::Broadcast.Unknown) = SymWrapBroadcast()
Broadcast.BroadcastStyle(
    ::SymbolicUtils.SymBroadcast,
    ::SymWrapBroadcast
) = Broadcast.Unknown()

unwrap_broadcasts(head, args...) = (unwrap_broadcast(head), unwrap_broadcasts(args...)...)
unwrap_broadcasts() = ()
unwrap_broadcast(x) = unwrap(x)
function unwrap_broadcast(bc::Broadcast.Broadcasted{SymWrapBroadcast})
    return Broadcast.Broadcasted{SymbolicUtils.SymBroadcast{VartypeT}}(bc.f, unwrap_broadcasts(bc.args...), bc.axes)
end

function Base.copy(bc::Broadcast.Broadcasted{SymWrapBroadcast})
    return wrap(copy(unwrap_broadcast(bc)))
end

#################### POLYADIC ################

*(x::Arr, y::Number) = *(unwrap(x), unwrap(y))
*(x::Number, y::Arr) = *(unwrap(x), unwrap(y))
*(x::Arr, y::BasicSymbolic{VartypeT}) = *(unwrap(x), y)
*(x::Arr, y::Arr) = *(unwrap(x), unwrap(y))
*(x::Arr, y::AbstractMatrix) = *(unwrap(x), y)
for T in (LinearAlgebra.Adjoint, LinearAlgebra.Transpose)
    @eval *(x::Arr{<:Any, 1}, y::$T{<:Any, <:AbstractMatrix}) = *(unwrap(x), y)
end
*(x::Arr, y::AbstractVector) = *(unwrap(x), y)
*(x::AbstractMatrix, y::Arr) = *(x, unwrap(y))
*(x::LinearAlgebra.Diagonal, y::Arr) = *(x, unwrap(y))
*(x::Arr{<:Any, 2}, y::LinearAlgebra.Diagonal) = *(unwrap(x), y)
const _Triangular = Union{
    LinearAlgebra.LowerTriangular, LinearAlgebra.UnitLowerTriangular,
    LinearAlgebra.UnitUpperTriangular, LinearAlgebra.UpperTriangular,
}
# Julia 1.10's LinearAlgebra dispatches on the non-public abstract `AbstractTriangular`;
# later versions use the concrete union, which needs the second set of methods.
for T in (LinearAlgebra.AbstractTriangular, _Triangular), N in (1, 2)
    @eval *(x::$T, y::Arr{<:Any, $N}) = *(x, unwrap(y))
end
for T in (LinearAlgebra.AbstractTriangular, _Triangular)
    @eval *(x::Arr{<:Any, 2}, y::$T) = *(unwrap(x), y)
end
for T in (LinearAlgebra.Adjoint, LinearAlgebra.Transpose), N in (1, 2)
    @eval *(
        x::$T{<:Any, <:AbstractVector}, y::Arr{<:Any, $N}
    ) = *(x, unwrap(y))
end
# The combined signature resolves the intersection with LinearAlgebra's union method.
function *(
        x::Union{
            LinearAlgebra.Adjoint{<:Any, <:AbstractVector},
            LinearAlgebra.Transpose{<:Any, <:AbstractVector},
        }, y::Arr{<:Any, 1}
    )
    return *(x, unwrap(y))
end
function *(x::LinearAlgebra.Adjoint{T, <:AbstractVector}, y::Arr{S, 1}) where {
        T <: Number, S <: Number,
    }
    return *(x, unwrap(y))
end
function *(x::LinearAlgebra.Transpose{T, <:AbstractVector}, y::Arr{T, 1}) where {T <: Real}
    return *(x, unwrap(y))
end
function *(
        x::_StaticArray{Tuple{N, M}, T, 2}, y::Arr{S, 1}
    ) where {N, M, T, S}
    return *(x, unwrap(y))
end
function *(
        x::Arr, y::Union{
            LinearAlgebra.Adjoint{<:Any, <:AbstractVector},
            LinearAlgebra.Transpose{<:Any, <:AbstractVector},
        }
    )
    return *(unwrap(x), y)
end
function *(
        x::LinearAlgebra.Adjoint{<:Number, <:AbstractVector}, y::Arr,
        z::AbstractVector{<:Number}
    )
    return *(x, unwrap(y), unwrap(z))
end
function *(
        x::LinearAlgebra.Transpose{<:Real, <:AbstractVector}, y::Arr,
        z::AbstractVector{<:Real}
    )
    return *(x, unwrap(y), unwrap(z))
end
function *(
        x::Union{Real, Complex}, y::Arr{T, 2}, z::Arr{S, 1}
    ) where {T <: Number, S <: Number}
    return *(unwrap(x), unwrap(y), unwrap(z))
end
*(x::Arr, y::Arr, z::Number) = *(unwrap(x), unwrap(y), unwrap(z))

function +(x::Arr, args::AbstractArray...)
    return +(unwrap(x), args...)
end
function +(x::Arr, y::AbstractArray, args::AbstractArray...)
    return +(unwrap(x), y, args...)
end
function +(x1::Arr, x2::Arr, args::AbstractArray...)
    return +(unwrap(x1), unwrap(x2), args...)
end
function +(x::Arr, y::_StaticArray)
    return +(unwrap(x), y)
end

_div_scalar(::Type{Num}, ::Type{Num}) = Num
_div_scalar(::Type{<:SymbolicScalar}, ::Type{<:SymbolicScalar}) = CNum

for T1 in (Arr, AbstractArray), T2 in (Arr, AbstractArray)
    T1 == T2 == AbstractArray && continue
    @eval function Base.:(\)(
            x1::$T1{S1, 1}, x2::$T2{S2, 1}
        ) where {S1 <: SymbolicScalar, S2 <: SymbolicScalar}
        return _div_scalar(S1, S2)(_unwrap_divarg(x1) \ _unwrap_divarg(x2))
    end
    @eval function Base.:(\)(
            x1::$T1{S1, 1}, x2::$T2{S2, 2}
        ) where {S1 <: SymbolicScalar, S2 <: SymbolicScalar}
        return Arr{_div_scalar(S1, S2), 2}(_unwrap_divarg(x1) \ _unwrap_divarg(x2))
    end
    if T1 == Arr
        @eval function Base.:(\)(
                x1::$T1{S1, 2}, x2::$T2{S2, 1}
            ) where {S1 <: SymbolicScalar, S2 <: SymbolicScalar}
            return Arr{_div_scalar(S1, S2), 1}(_unwrap_divarg(x1) \ _unwrap_divarg(x2))
        end
        @eval function Base.:(\)(
                x1::$T1{S1, 2}, x2::$T2{S2, 2}
            ) where {S1 <: SymbolicScalar, S2 <: SymbolicScalar}
            return Arr{_div_scalar(S1, S2), 2}(_unwrap_divarg(x1) \ _unwrap_divarg(x2))
        end
    end

    @eval function Base.:(/)(
            x1::$T1{S1, 1}, x2::$T2{S2, 1}
        ) where {S1 <: SymbolicScalar, S2 <: SymbolicScalar}
        return Arr{_div_scalar(S1, S2), 2}(_unwrap_divarg(x1) / _unwrap_divarg(x2))
    end
    @eval function Base.:(/)(
            x1::$T1{S1, 1}, x2::$T2{S2, 2}
        ) where {S1 <: SymbolicScalar, S2 <: SymbolicScalar}
        return Arr{_div_scalar(S1, S2), 2}(_unwrap_divarg(x1) / _unwrap_divarg(x2))
    end
    @eval function Base.:(/)(
            x1::$T1{S1, 2}, x2::$T2{S2, 2}
        ) where {S1 <: SymbolicScalar, S2 <: SymbolicScalar}
        return Arr{_div_scalar(S1, S2), 2}(_unwrap_divarg(x1) / _unwrap_divarg(x2))
    end
end

for S1 in (Num, CNum), S2 in (Num, CNum)
    @eval function Base.:(/)(x1::$S1, x2::Arr{$S2, 1})
        return Arr{$(_div_scalar(S1, S2)), 2}(unwrap(x1) / unwrap(x2))
    end
end

const _TriangularSym = Union{
    LinearAlgebra.LowerTriangular{<:SymbolicScalar},
    LinearAlgebra.UpperTriangular{<:SymbolicScalar},
}
const _UnitTriangularSym = Union{
    LinearAlgebra.UnitLowerTriangular{<:SymbolicScalar},
    LinearAlgebra.UnitUpperTriangular{<:SymbolicScalar},
}
# The vector cases are dispatch bridges that preserve the underlying dimension error.
for T in (LinearAlgebra.Diagonal{<:SymbolicScalar}, _TriangularSym, _UnitTriangularSym), N in (1, 2)
    @eval function Base.:(/)(A::Arr{S, $N}, B::$T) where {S <: SymbolicScalar}
        return Arr{_div_scalar(S, eltype(B)), 2}(_unwrap_divarg(A) / _unwrap_divarg(B))
    end
end
for T in (
        LinearAlgebra.Bidiagonal{<:SymbolicScalar},
        LinearAlgebra.Adjoint{<:SymbolicScalar, <:LinearAlgebra.Bidiagonal},
        LinearAlgebra.Transpose{<:SymbolicScalar, <:LinearAlgebra.Bidiagonal},
    )
    @eval function Base.:(/)(A::Arr{S, 2}, B::$T) where {S <: SymbolicScalar}
        return Arr{_div_scalar(S, eltype(B)), 2}(_unwrap_divarg(A) / _unwrap_divarg(B))
    end
end
if isdefined(LinearAlgebra, :UpperHessenberg)
    for T in (
            LinearAlgebra.UpperHessenberg{<:SymbolicScalar},
            LinearAlgebra.Adjoint{S2, <:LinearAlgebra.UpperHessenberg{S2}} where {S2 <: SymbolicScalar},
            LinearAlgebra.Transpose{S2, <:LinearAlgebra.UpperHessenberg{S2}} where {S2 <: SymbolicScalar},
        )
        @eval function Base.:(/)(A::Arr{S1, 2}, B::$T) where {S1 <: SymbolicScalar}
            return Arr{_div_scalar(S1, eltype(B)), 2}(_unwrap_divarg(A) / _unwrap_divarg(B))
        end
    end
end
for T in (LinearAlgebra.Adjoint, LinearAlgebra.Transpose)
    @eval function Base.:(/)(
            A::$T{S1, <:AbstractVector}, B::Arr{S2, 2}
        ) where {S1 <: SymbolicScalar, S2 <: SymbolicScalar}
        return Arr{_div_scalar(S1, S2), 2}(_unwrap_divarg(A) / _unwrap_divarg(B))
    end
end

function Base.exp(m::Matrix{T}) where {T <: SymbolicScalar}
    return Arr{_div_scalar(T, T), 2}(exp(SConst(m)))
end
Base.exp(m::Matrix{Complex{Num}}) = wrap(exp(SConst(m)))

function Base.transpose(x::Arr{T, N}) where {T, N}
    return Arr{T, 2}(Base.transpose(unwrap(x)))
end

#################### MAP-REDUCE ################

for Tf in (BasicSymbolic, Any)
    @eval begin
        function Base.map(f::$Tf, x::Arr)
            return wrap(map(f, unwrap(x)))
        end
        function Base.map(f::$Tf, x::Arr, xs::Arr...)
            return wrap(map(f, unwrap(x), unwrap.(xs)...))
        end
        function Base.map(f::$Tf, x::Arr, y::BasicSymbolic, ys...)
            return wrap(map(f, unwrap(x), y, unwrap.(ys)...))
        end
        function Base.map(f::$Tf, x::Arr, y::AbstractArray, ys::AbstractArray...)
            return wrap(map(f, unwrap(x), y, unwrap.(ys)...))
        end
        function Base.map(f::$Tf, x::Arr, y::_StaticArray, ys::AbstractArray...)
            return wrap(map(f, unwrap(x), y, unwrap.(ys)...))
        end
        function Base.map(f::$Tf, x::AbstractArray, y::Arr, ys::Arr...)
            return wrap(map(f, x, unwrap(y), unwrap.(ys)...))
        end
        function Base.map(f::$Tf, x::_StaticArray, y::Arr, ys::Arr...)
            return wrap(map(f, x, unwrap(y), unwrap.(ys)...))
        end
        function Base.map(f::$Tf, x::BasicSymbolic, y::Arr, ys::Arr...)
            return wrap(map(f, x, unwrap(y), unwrap.(ys)...))
        end
    end
end

for Tf in (BasicSymbolic, Any)
    @eval Base.map(f::$Tf, R::Base.ReshapedArray{T, N, <:Arr}) where {T, N} = map(f, collect(R))
end

for Tf in (BasicSymbolic, Any), Tr in (BasicSymbolic, Any)
    @eval begin
        function Base.mapreduce(f::$Tf, op::$Tr, x::Arr; kw...)
            return wrap(mapreduce(f, op, unwrap(x); kw...))
        end
        function Base.mapreduce(f::$Tf, op::$Tr, x::Arr, xs::Arr...; kw...)
            return wrap(mapreduce(f, op, unwrap(x), unwrap.(xs)...; kw...))
        end
        function Base.mapreduce(
                f::$Tf, op::$Tr, x::Arr, y::AbstractArray,
                ys::AbstractArray...; kw...
            )
            return wrap(mapreduce(f, op, unwrap(x), y, unwrap.(ys)...; kw...))
        end
        function Base.mapreduce(
                f::$Tf, op::$Tr, x::AbstractArray, y::Arr, ys::Arr...; kw...
            )
            return wrap(mapreduce(f, op, x, unwrap(y), unwrap.(ys)...; kw...))
        end
        function Base.mapreduce(
                f::$Tf, op::$Tr, x::BasicSymbolic, y::Arr, ys::Arr...; kw...
            )
            return wrap(mapreduce(f, op, x, unwrap(y), unwrap.(ys)...; kw...))
        end
    end
end

function LinearAlgebra.dot(x::Arr{T}, y::Arr{S}) where {T, S}
    return promote_type(T, S)(LinearAlgebra.dot(unwrap(x), unwrap(y)))
end
function LinearAlgebra.dot(
        x::Arr{T, 1}, y::Vector{S}
    ) where {T <: SymbolicScalar, S <: Union{Real, Complex, SymbolicScalar}}
    R = promote_type(T, S)
    return (R <: Complex ? CNum : R)(LinearAlgebra.dot(unwrap(x), y))
end
function LinearAlgebra.dot(
        x::Vector{T}, y::Arr{S, 1}
    ) where {T <: Union{Real, Complex, SymbolicScalar}, S <: SymbolicScalar}
    R = promote_type(T, S)
    return (R <: Complex ? CNum : R)(LinearAlgebra.dot(x, unwrap(y)))
end

#################### REGISTRATION ################

@register_array_symbolic LinearAlgebra.triu(x::AbstractArray) begin
    size = size(x)
    eltype = eltype(x)
    ndims = ndims(x)
end

@register_array_symbolic LinearAlgebra.tril(x::AbstractArray) begin
    size = size(x)
    eltype = eltype(x)
    ndims = ndims(x)
end

@register_array_symbolic LinearAlgebra.normalize(x::AbstractArray) begin
    size = size(x)
    eltype = eltype(x)
    ndims = ndims(x)
end

@register_array_symbolic LinearAlgebra.normalize(x::AbstractArray, p::Real) begin
    size = size(x)
    eltype = eltype(x)
    ndims = ndims(x)
    signatures = [
        (SymbolicT, Real), (Arr, Real),
        (AbstractArray{<:SymbolicT}, Real), (AbstractArray{<:Num}, Real),
        (AbstractArray{<:CNum}, Real),
        (SymbolicT, Num), (Arr, Num),
    ]
end

@inline function _array_eltype(T::Type)::SU.TypeT
    return T <: AbstractArray ? eltype(T)::SU.TypeT : T::SU.TypeT
end

# `tr` and `logdet` of a symbolic matrix have no closed form; without this they
# reach numeric routines and error. `logdet` is kept as an atom rather than
# `log(det(x))` because the two differ for a negative determinant.
for fname in (:tr, :logdet)
    @eval @wrapped function LinearAlgebra.$fname(x::AbstractMatrix)
        return if x isa Union{BasicSymbolic{VartypeT}, AbstractArray{BasicSymbolic{VartypeT}}}
            cx = Const{VartypeT}(x)
            retT = promote_symtype(LinearAlgebra.$fname, symtype(cx))
            Term{VartypeT}(LinearAlgebra.$fname, SArgsT((cx,)); type = retT, shape = SymbolicUtils.ShapeVecT())
        else
            LinearAlgebra.$fname(x)
        end
    end
    @eval SymbolicUtils.promote_shape(::typeof(LinearAlgebra.$fname), @nospecialize(sh::SymbolicUtils.ShapeT)) = SymbolicUtils.ShapeVecT()
end
function SymbolicUtils.promote_symtype(::typeof(LinearAlgebra.tr), T::SU.TypeT)::SU.TypeT
    return T <: AbstractArray ? _array_eltype(T) : Number
end
function SymbolicUtils.promote_symtype(::typeof(LinearAlgebra.logdet), T::SU.TypeT)::SU.TypeT
    if T <: AbstractArray
        E = _array_eltype(T)
        (E === Real || E <: Real) && return Real
    end
    return Number
end

# Eigenvalues of a symbolic matrix have no closed form, so `eigmax`/`eigmin`
# build unevaluated symbolic terms (like `tr`) rather than computing numerically;
# without this they fall through to `eigvals!`, which errors on a symbolic matrix.
@register_symbolic LinearAlgebra.eigmax(x::AbstractMatrix)
@register_symbolic LinearAlgebra.eigmin(x::AbstractMatrix)

# The default (p = 2) operator norm is the largest singular value, which has no closed
# form; without this it reaches `svdvals!` and errors on a symbolic matrix.
@register_symbolic LinearAlgebra.opnorm(x::AbstractMatrix)
