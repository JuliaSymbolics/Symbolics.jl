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
    ) where {T <: Union{Real, Complex}, S <: Union{Real, Complex}}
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

for T1 in [Arr, AbstractArray], T2 in [Arr, AbstractArray]
    T1 == T2 == AbstractArray && continue
    @eval Base.:(\)(x1::$T1{Num, 1}, x2::$T2{Num, 1}) = Num(unwrap(x1) \ unwrap(x2))
    @eval Base.:(\)(x1::$T1{Num, 1}, x2::$T2{Num, 2}) = Arr{Num, 2}(unwrap(x1) \ unwrap(x2))
    if T1 == Arr
        @eval Base.:(\)(x1::$T1{Num, 2}, x2::$T2{Num, 1}) = Arr{Num, 1}(unwrap(x1) \ unwrap(x2))
        @eval Base.:(\)(x1::$T1{Num, 2}, x2::$T2{Num, 2}) = Arr{Num, 2}(unwrap(x1) \ unwrap(x2))
    end

    @eval Base.:(/)(x1::$T1{Num, 1}, x2::$T2{Num, 1}) = Arr{Num, 2}(unwrap(x1) / unwrap(x2))
    @eval Base.:(/)(x1::$T1{Num, 1}, x2::$T2{Num, 2}) = Arr{Num, 2}(unwrap(x1) / unwrap(x2))
    @eval Base.:(/)(x1::$T1{Num, 2}, x2::$T2{Num, 2}) = Arr{Num, 2}(unwrap(x1) / unwrap(x2))
end

Base.:(/)(x1::Num, x2::Arr{Num, 1}) = Arr{Num, 2}(unwrap(x1) / unwrap(x2))

const _TriangularNum = Union{
    LinearAlgebra.LowerTriangular{Num}, LinearAlgebra.UpperTriangular{Num},
}
const _UnitTriangularNum = Union{
    LinearAlgebra.UnitLowerTriangular{Num}, LinearAlgebra.UnitUpperTriangular{Num},
}
# The vector cases are dispatch bridges that preserve the underlying dimension error.
for T in (LinearAlgebra.Diagonal{Num}, _TriangularNum, _UnitTriangularNum), N in (1, 2)
    @eval Base.:(/)(A::Arr{Num, $N}, B::$T) = Arr{Num, 2}(unwrap(A) / unwrap(B))
end
for T in (
        LinearAlgebra.Bidiagonal{Num},
        LinearAlgebra.Adjoint{Num, <:LinearAlgebra.Bidiagonal},
        LinearAlgebra.Transpose{Num, <:LinearAlgebra.Bidiagonal},
    )
    @eval Base.:(/)(A::Arr{Num, 2}, B::$T) = Arr{Num, 2}(unwrap(A) / unwrap(B))
end
if isdefined(LinearAlgebra, :UpperHessenberg)
    for T in (
            LinearAlgebra.UpperHessenberg{Num},
            LinearAlgebra.Adjoint{Num, <:LinearAlgebra.UpperHessenberg{Num}},
            LinearAlgebra.Transpose{Num, <:LinearAlgebra.UpperHessenberg{Num}},
        )
        @eval Base.:(/)(A::Arr{Num, 2}, B::$T) = Arr{Num, 2}(unwrap(A) / unwrap(B))
    end
end
for T in (LinearAlgebra.Adjoint, LinearAlgebra.Transpose)
    @eval function Base.:(/)(
            A::$T{Num, <:AbstractVector}, B::Arr{Num, 2}
        )
        return Arr{Num, 2}(unwrap(A) / unwrap(B))
    end
end

Base.exp(m::Matrix{Num}) = Arr{Num, 2}(exp(SConst(m)))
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

function LinearAlgebra.dot(x::Arr{T}, y::Arr{T}) where {T}
    return T(LinearAlgebra.dot(unwrap(x), unwrap(y)))
end
function LinearAlgebra.dot(x::Arr{T}, y::Arr{S}) where {T, S}
    return promote_type(T, S)(LinearAlgebra.dot(unwrap(x), unwrap(y)))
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
        (SymbolicT, Num), (Arr, Num),
    ]
end

@wrapped function LinearAlgebra.tr(x::AbstractMatrix)
    return if x isa Union{BasicSymbolic{VartypeT}, AbstractArray{BasicSymbolic{VartypeT}}}
        cx = Const{VartypeT}(x)
        retT = promote_symtype(LinearAlgebra.tr, symtype(cx))
        Term{VartypeT}(LinearAlgebra.tr, SArgsT((cx,)); type = retT, shape = SymbolicUtils.ShapeVecT())
    else
        LinearAlgebra.tr(x)
    end
end
function SymbolicUtils.promote_symtype(::typeof(LinearAlgebra.tr), T::SU.TypeT)
    return T <: AbstractArray ? SU.safe_eltype(T) : Number
end
SymbolicUtils.promote_shape(::typeof(LinearAlgebra.tr), @nospecialize(sh::SymbolicUtils.ShapeT)) = SymbolicUtils.ShapeVecT()

# Eigenvalues of a symbolic matrix have no closed form, so `eigmax`/`eigmin`
# build unevaluated symbolic terms (like `tr`) rather than computing numerically;
# without this they fall through to `eigvals!`, which errors on a symbolic matrix.
@register_symbolic LinearAlgebra.eigmax(x::AbstractMatrix)
@register_symbolic LinearAlgebra.eigmin(x::AbstractMatrix)

# `logdet` of a symbolic matrix likewise has no closed form; without this it
# reaches a numeric factorization and errors. `logdet` rather than `log(det(x))`
# because the two differ for a negative determinant, and callers that analyse the
# expression need the atom preserved.
@wrapped function LinearAlgebra.logdet(x::AbstractMatrix)
    return if x isa Union{BasicSymbolic{VartypeT}, AbstractArray{BasicSymbolic{VartypeT}}}
        cx = Const{VartypeT}(x)
        retT = promote_symtype(LinearAlgebra.logdet, symtype(cx))
        Term{VartypeT}(LinearAlgebra.logdet, SArgsT((cx,)); type = retT, shape = SymbolicUtils.ShapeVecT())
    else
        LinearAlgebra.logdet(x)
    end
end
function SymbolicUtils.promote_symtype(::typeof(LinearAlgebra.logdet), T::SU.TypeT)
    return (T <: AbstractArray && SU.safe_eltype(T) <: Real) ? Real : Number
end
SymbolicUtils.promote_shape(::typeof(LinearAlgebra.logdet), @nospecialize(sh::SymbolicUtils.ShapeT)) = SymbolicUtils.ShapeVecT()

# The default (p = 2) operator norm is the largest singular value, which has no closed
# form; without this it reaches `svdvals!` and errors on a symbolic matrix.
@register_symbolic LinearAlgebra.opnorm(x::AbstractMatrix)
