import StaticArraysCore
import SparseArrays
using StaticArraysCore: SArray
import Base: eltype, length, ndims, size, axes, eachindex

### Wrapper type for dispatch

"""
    Arr{T, N}(expr)

Array wrapper used by Symbolics to dispatch array-valued symbolic expressions as
`AbstractArray{T, N}`.

# Fields

- `value::BasicSymbolic`: the unwrapped symbolic expression represented by the
  array.

# Arguments

- `expr`: an array-valued symbolic expression whose symbolic type is compatible
  with `Array{T, N}`.

The one-argument constructor `Arr(expr)` infers `T` and `N` from `expr`. In
ordinary user code, array variables are created with [`@variables`](@ref), and
`Arr` is primarily useful when defining dispatch for array-valued symbolic
operations.

# Examples

```julia
julia> using Symbolics

julia> @variables A[1:2, 1:3]

julia> A isa Symbolics.Arr{<:Any, 2}
true
```
"""
struct Arr{T, N} <: AbstractArray{T, N}
    value::BasicSymbolic{VartypeT}

    function Arr{T, N}(ex) where {T, N}
        if is_wrapper_type(T)
            @assert symtype(ex) <: AbstractArray{<:wraps_type(T), N}
        else
            @assert !(T <: BasicSymbolic)
            @assert symtype(ex) <: AbstractArray{T, N}
        end
        return new{T, N}(Const{VartypeT}(ex))
    end
end

has_symwrapper(::Type{T}) where {T <: AbstractArray} = true
has_symwrapper(::Type{T}) where {S <: BasicSymbolic, T <: AbstractArray{S}} = false
wrapper_type(::Type{T}) where {S, N, T <: AbstractArray{S, N}} = Arr{maybewrap(S), N}
wrapper_type(::Type{T}) where {T <: AbstractArray} = Arr
is_wrapper_type(::Type{T}) where {T <: Arr} = true # used in `@register`
wraps_type(::Type{T}) where {S, N, T <: Arr{S, N}} = Array{is_wrapper_type(S) ? wraps_type(S) : S, N}
iswrapped(::Arr) = true

Base.hash(x::Arr, u::UInt) = hash(unwrap(x), u)
Base.isequal(a::Arr, b::Arr) = isequal(unwrap(a), unwrap(b))
Base.isequal(a::Arr, b::BasicSymbolic) = isequal(unwrap(a), b)
Base.isequal(a::BasicSymbolic, b::Arr) = isequal(b, a)

function Arr(x)
    A = symtype(x)
    @assert A <: AbstractArray
    return Arr{maybewrap(eltype(A)), ndims(A)}(x)
end

SymbolicUtils.unwrap(x::Arr) = x.value
SymbolicUtils.symtype(x::Arr) = symtype(unwrap(x))
SymbolicUtils.setmetadata(x::Arr{T, N}, t, v) where {T, N} = Arr{T, N}(SymbolicUtils.setmetadata(unwrap(x), t, v))
SymbolicUtils.getmetadata(x::Arr, t) = SymbolicUtils.getmetadata(unwrap(x), t)
SymbolicUtils.hasmetadata(x::Arr, t) = SymbolicUtils.hasmetadata(unwrap(x), t)
SymbolicUtils.infer_vartype(::Type{Arr{T, N}}) where {T, N} = VartypeT

function (s::SymbolicUtils.Substituter)(x::Arr{T, N}) where {T, N}
    return Arr{T, N}(s(unwrap(x)))
end

maybewrap(T) = has_symwrapper(T) ? wrapper_type(T) : T
# These methods allow @wrapped methods to be more specific and not overwrite
# each other when defined both for matrix and vector
# wrapper_type(::Type{<:AbstractMatrix{T}}) where {T} = Arr{maybewrap(T), 2}

# wrapper_type(::Type{<:AbstractVector}) = Arr{<:Any, 1}
# wrapper_type(::Type{<:AbstractVector{T}}) where {T} = Arr{maybewrap(T), 1}

function Base.show(io::IO, arr::Arr)
    warn_load_latexify()
    x = unwrap(arr)
    iscall(x) && print(io, "(")
    print(io, unwrap(arr))
    iscall(x) && print(io, ")")
    print(io, "[")
    if shape(x) isa SymbolicUtils.Unknown
        print(io, shape(x))
    else
        print(io, join(string.(axes(arr)), ","))
    end
    return print(io, "]")
end
Base.show(io::IO, ::MIME"text/plain", arr::Arr) = show(io, arr)

################# Base array functions
Base.IndexStyle(::Type{<:Arr}) = Base.IndexStyle(BasicSymbolic{VartypeT})
Base.length(A::Arr) = length(unwrap(A))
Base.size(A::Arr) = size(unwrap(A))
Base.axes(A::Arr) = axes(unwrap(A))
Base.eachindex(A::Arr) = eachindex(unwrap(A))

function SymbolicUtils.search_variables!(buffer, expr::Arr; kw...)
    return SymbolicUtils.search_variables!(buffer, unwrap(expr); kw...)
end

# cannot use `@wrapped` since it will define `\(::BasicSymbolic, ::BasicSymbolic)`
# and because `\(::Arr, ::BasicSymbolic)` will be ambiguous.
for (T1, T2) in [
        (Arr{<:Any, 2}, Arr{<:Any, 1}),
        (Arr{<:Any, 2}, Arr{<:Any, 2}),
        (AbstractArray{<:Any, 2}, Arr{<:Any, 1}),
        (AbstractArray{<:Any, 2}, Arr{<:Any, 2}),
        (Arr{<:Any, 2}, AbstractArray{<:Any, 1}),
        (Arr{<:Any, 2}, AbstractArray{<:Any, 2}),
        (Arr{<:Any, 2}, BasicSymbolic{SymReal}),
        (Arr{<:Any, 2}, BasicSymbolic{SafeReal}),
        (Arr{<:Any, 2}, BasicSymbolic{TreeReal}),
        (BasicSymbolic{SymReal}, Arr{<:Any, 1}),
        (BasicSymbolic{SafeReal}, Arr{<:Any, 1}),
        (BasicSymbolic{TreeReal}, Arr{<:Any, 1}),
        (BasicSymbolic{SymReal}, Arr{<:Any, 2}),
        (BasicSymbolic{SafeReal}, Arr{<:Any, 2}),
        (BasicSymbolic{TreeReal}, Arr{<:Any, 2}),
    ]
    @eval function Base.:(\)(A::$T1, b::$T2)
        return wrap(unwrap(A) \ unwrap(b))
    end
end

const _HermitianOrSymmetric = Union{
    LinearAlgebra.Hermitian{T, S}, LinearAlgebra.Symmetric{T, S},
} where {T, S}
# SparseArrays dispatches `\` on this non-public abstract storage type, so exact
# intersections with its methods cannot be expressed through `SparseMatrixCSC`.
for T in (
            LinearAlgebra.Bidiagonal,
            LinearAlgebra.Diagonal,
            LinearAlgebra.SymTridiagonal,
            _HermitianOrSymmetric,
            Union{LinearAlgebra.LowerTriangular, LinearAlgebra.UpperTriangular},
            Union{LinearAlgebra.UnitLowerTriangular, LinearAlgebra.UnitUpperTriangular},
            Union{
                LinearAlgebra.Adjoint{<:Any, <:LinearAlgebra.Bidiagonal},
                LinearAlgebra.Transpose{<:Any, <:LinearAlgebra.Bidiagonal},
            },
            SparseArrays.AbstractSparseMatrixCSC,
            LinearAlgebra.Adjoint{<:Any, <:SparseArrays.AbstractSparseMatrixCSC},
            LinearAlgebra.Transpose{<:Any, <:SparseArrays.AbstractSparseMatrixCSC},
        ), N in (1, 2)
    @eval Base.:(\)(A::$T, b::Arr{<:Any, $N}) = wrap(unwrap(A) \ unwrap(b))
end
if isdefined(LinearAlgebra, :UpperHessenberg)
    for N in (1, 2)
        @eval function Base.:(\)(
                A::Union{
                    LinearAlgebra.UpperHessenberg,
                    LinearAlgebra.Adjoint{T, S} where {
                        T, S <: (LinearAlgebra.UpperHessenberg{T, S2} where {S2 <: AbstractMatrix{T}}),
                    },
                    LinearAlgebra.Transpose{T, S} where {
                        T, S <: (LinearAlgebra.UpperHessenberg{T, S2} where {S2 <: AbstractMatrix{T}}),
                    },
                }, b::Arr{<:Any, $N}
            )
            return wrap(unwrap(A) \ unwrap(b))
        end
    end
end
function Base.:(\)(
        A::LinearAlgebra.Diagonal{T, StaticArraysCore.SVector{N, T}}, b::Arr{<:Any, 1}
    ) where {T, N}
    return wrap(unwrap(A) \ unwrap(b))
end
function Base.:(\)(
        A::LinearAlgebra.Diagonal{Num, StaticArraysCore.SVector{N, Num}},
        b::Arr{Num, 1}
    ) where {N}
    return wrap(unwrap(A) \ unwrap(b))
end

Base.ifelse(x::Num, y::Arr{T, N}, z) where {T, N} = Arr{T, N}(ifelse(unwrap(x), unwrap(y), unwrap(z)))
Base.ifelse(x::Num, y, z::Arr{T, N}) where {T, N} = Arr{T, N}(ifelse(unwrap(x), unwrap(y), unwrap(z)))
function Base.ifelse(x::Num, y::Arr, z::Arr)
    size(y) == size(z) || error("Both branches of `ifelse` must have the same shape.")
    return Arr(ifelse(unwrap(x), unwrap(y), unwrap(z)))
end
Base.ifelse(x::Num, y::Arr{T, N}, z::Num) where {T, N} = Arr{T, N}(ifelse(unwrap(x), unwrap(y), unwrap(z)))
Base.ifelse(x::Num, y::Num, z::Arr{T, N}) where {T, N} = Arr{T, N}(ifelse(unwrap(x), unwrap(y), unwrap(z)))

Base.exp(A::Arr{T, 2}) where {T} = Arr{T, 2}(exp(unwrap(A)))
Base.:^(A::Arr{<:Any, 2}, x::Num) = wrap(unwrap(A)^unwrap(x))
# `Arr` has no `similar`; Base generics that `copy` an intermediate (e.g. `/`) need this.
Base.copy(x::Arr) = wrap(copy(unwrap(x)))
Base.inv(A::Arr{T, 2}) where {T} = Arr{T, 2}(inv(unwrap(A)))
LinearAlgebra.det(A::Arr{T, 2}) where {T} = T(det(unwrap(A)))
Base.adjoint(A::Arr{T, 2}) where {T} = Arr{T, 2}(adjoint(unwrap(A)))
Base.adjoint(A::Arr{T, 1}) where {T} = Arr{T, 2}(adjoint(unwrap(A)))
function LinearAlgebra.norm(A::Arr{T}) where {T}
    return if is_wrapper_type(T)
        T(norm(unwrap(A)))
    else
        norm(unwrap(A))
    end
end
function LinearAlgebra.norm(A::Arr{T}, p::Num) where {T}
    return if is_wrapper_type(T)
        T(norm(unwrap(A), unwrap(p)))
    else
        norm(unwrap(A), unwrap(p))
    end
end
function LinearAlgebra.norm(A::Arr{T}, p::Real) where {T}
    return if is_wrapper_type(T)
        T(norm(unwrap(A), unwrap(p)))
    else
        norm(unwrap(A), unwrap(p))
    end
end

# A scalarized vector is an ordinary `AbstractVector{<:Num}`, not an `Arr`, so it
# missed the methods above and fell into the generic implementation, which expands
# to `sqrt(sum(abs2, v))`. That is a different expression: the `norm` atom is gone,
# which matters to anything analysing the result rather than evaluating it.
function LinearAlgebra.norm(v::AbstractVector{<:Num}, p::Real = 2)
    return wrap(Symbolics.term(norm, map(unwrap, v), p; type = Real))
end

function SymbolicUtils.scalarize(x::Arr{T, N}, ::Val{toplevel}) where {toplevel, T, N}
    scal = SymbolicUtils.scalarize(unwrap(x), Val{toplevel}())::(AbstractArray{_T, N} where {_T})
    if is_wrapper_type(T)
        scal = map(T, scal)
    end
    return scal
end

Base.isempty(x::Arr) = isempty(unwrap(x))
Base.collect(x::Arr) = wrap.(collect(unwrap(x)))
isarraysymbolic(x) = false
# this should be validated in the constructor
isarraysymbolic(x::Arr) = true
isarraysymbolic(x::BasicSymbolic) = symtype(x) <: AbstractArray

Base.convert(::Type{<:Array{<:Any, N}}, arr::Arr{<:Any, N}) where {N} = scalarize(arr)

function SymbolicUtils.Code.toexpr(x::Arr, st)
    return toexpr(unwrap(x), st)
end

"""
    $(TYPEDSIGNATURES)

Utility to represent `dst .= src` as a function call.
"""
function broadcast_assign!(dst, src)
    return dst .= src
end

const BlasEltype = Union{Float32, Float64, ComplexF32, ComplexF64}
const DenseOrView{T, N} = Union{Array{T, N}, SubArray{T, N, <:Array{T}}}

# `A * B` is `mul!` into a new column-major array, so only these layouts are sure to
# reach the same kernel, and give bitwise equal results, when writing into `out`.
_is_column_major(x::Array) = true
function _is_column_major(x::SubArray)
    return x isa StridedArray && stride(x, 1) == 1 &&
        (ndims(x) == 1 || stride(x, 2) >= size(x, 1))
end

# Compares the parents' whole address ranges: `Base.mightalias` misses distinct arrays
# made by `unsafe_wrap` over the same memory.
function _shares_memory(x, y)
    x === y && return true  # `mul!` rejects this even when empty, with no addresses to overlap
    px, py = parent(x), parent(y)
    return pointer(px) < pointer(py) + sizeof(py) && pointer(py) < pointer(px) + sizeof(px)
end

"""
    $(TYPEDSIGNATURES)

Equivalent to `copyfn(out, A * B)`, but does not allocate the product when it can safely be
computed directly into `out` with `mul!`.
"""
function mul_into!(
        copyfn::F, out::DenseOrView{T, N}, A::DenseOrView{T, 2}, B::DenseOrView{T, N}
    ) where {F, T <: BlasEltype, N}
    if isconcretetype(T) && # `T` can be a union of the BLAS types
            size(A, 2) == size(B, 1) && size(out) == (size(A, 1), Base.tail(size(B))...) &&
            !Base.has_offset_axes(out, A, B) &&
            _is_column_major(out) && _is_column_major(A) && _is_column_major(B) &&
            !_shares_memory(out, A) && !_shares_memory(out, B)
        return mul!(out, A, B)
    end
    return copyfn(out, A * B)
end
mul_into!(copyfn::F, out, A, B) where {F} = copyfn(out, A * B)

# a splatted argument stands for any number of operands
_is_binary_call(ex, f) = Meta.isexpr(ex, :call, 3) && ex.args[1] === f &&
    !any(arg -> Meta.isexpr(arg, :...), ex.args)

# `name = value`, with or without `local`
function _assignment(ex)
    Meta.isexpr(ex, :local, 1) && (ex = ex.args[1])
    return Meta.isexpr(ex, :(=), 2) ? ex : nothing
end

_count_uses(ex, name) = ex === name ? 1 :
    ex isa Expr ? sum(arg -> _count_uses(arg, name), ex.args; init = 0) : 0

"""
    $(TYPEDSIGNATURES)

Rewrite `copyfn(out, a * b)` in generated code to `mul_into!(copyfn, out, a, b)`, including
when the product is first assigned to a temporary used nowhere else.

This runs on the final code, where a symbolic product that the caller bound to a name (an
argument, an assignment, a rewrite rule) already appears as that name and is left alone.
"""
function use_mul_into!(code, copyfn, root = code)
    code isa Expr || return code
    if _is_binary_call(code, copyfn) && _is_binary_call(code.args[3], *)
        code.args = Any[mul_into!, copyfn, code.args[2], code.args[3].args[2:3]...]
    elseif code.head === :block
        for i in (length(code.args) - 1):-1:1
            product = _assignment(code.args[i])
            product === nothing && continue
            name, value = product.args
            name isa Symbol && _is_binary_call(value, *) || continue
            next = _assignment(code.args[i + 1])
            call = next === nothing ? code.args[i + 1] : next.args[2]
            _is_binary_call(call, copyfn) && call.args[2] isa Symbol &&
                call.args[3] === name && _count_uses(root, name) == 2 || continue
            call.args = Any[mul_into!, copyfn, call.args[2], value.args[2:3]...]
            deleteat!(code.args, i)
        end
    end
    foreach(arg -> use_mul_into!(arg, copyfn, root), code.args)
    return code
end

function inplace_expr(x, out_array, intermediates = nothing)
    x = unwrap(x)
    if SymbolicUtils.isarrayop(x) && x.term === nothing
        return x
    elseif symtype(x) <: Number
        return term(broadcast_assign!, out_array, x)
    else
        return term(copy!, out_array, x)
    end
end

function inplace_expr(x::AbstractArray, out, intermediates = nothing)
    expr = SetArray(false, out, x, true)
    if intermediates !== nothing
        expr = Let(map(k -> Assignment(intermediates[k], k), collect(keys(intermediates))), expr, false)
    end
    return expr
end

function inplace_builtin(term, outsym)
    isarr(n) = x -> symtype(x) <: AbstractArray{<:Any, n}
    if iscall(term) && operation(term) == (*) && length(arguments(term)) == 2
        A, B = arguments(term)
        isarr(2)(A) && (isarr(1)(B) || isarr(2)(B)) && return term(mul!, outsym, A, B)
    end
    return nothing
end

hasnode(r::Function, y::Arr) = _hasnode(r, y)
hasnode(r::Union{Num, Arr}, y::Arr) = SymbolicUtils.query(isequal(unwrap(r)), unwrap(y))
hasnode(r::Arr, y::BasicSymbolic) = SymbolicUtils.query(isequal(unwrap(r)), unwrap(y))

#=
"""
Find any inputs to ArrayOp that are ArrayMaker, and return
how to split all the inputs simultaneously so that the blocks
can now interact.
"""
function get_simultaneous_ranges(ex::ArrayOp)
    rs = ranges(ex)
    combine_together = []
    for (i, arrs) in rs
        together = unique(map(a->(a.A, a.dim), arrs))
        if length(together) > 1
            push!(combine_together, together)
        end
    end

    splits = map(combine_together) do group
        map(group) do a
            (A, dim) = a
            if A isa ArrayMaker
                sort(map(x->x[dim], map(first, A.sequence)), by=first)
            else
                [axes(A, dim)]
            end
        end
    end

    combined_splits = map(splits) do rs
        new_starts = sort!(unique!(reduce(vcat, map(x->first.(x), rs))))
        lst = maximum(map(maximum, map(x->last.(x), rs)))
        UnitRange.(new_starts, vcat((new_starts .- 1)[2:end], lst))
    end

    collected = Dict(A => Any[[1:size(A, dim)] for dim in 1:ndims(A)]
                     for A in unique(reduce(vcat, map(x->map(a->a.A, x),
                                                      collect(values(rs))))))

    for (dims, rs) in zip(combine_together, combined_splits)
        for d in dims
            collected[d[1]][d[2]] = rs
        end
    end
    collected
end
=#
