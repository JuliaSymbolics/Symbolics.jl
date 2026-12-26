"""
Maximum number of fields for which `@symstruct` generates symbolic constructor methods.
The number of methods is `2^nfields - 1`, so this bounds the cost of registering a struct.
Wider structs use [`record_literal`](@ref) explicitly.
"""
const RECORD_LITERAL_MAX_FIELDS = 8

"""
Argument types which mark a constructor call as symbolic, causing it to build a
[`RecordLiteral`](@ref) rather than calling the struct's own constructor.
"""
const RecordLiteralArg = Union{
    Num, CNum, Arr, SymStruct, SymbolicT,
    # An array of symbolics is a symbolic argument too, the same way `@register_symbolic`
    # treats one. Without this a field written as `[1.0, q]` is taken for a concrete
    # vector and the struct's own constructor tries to convert `q` to the field's type.
    AbstractArray{<:Union{Num, CNum, SymbolicT, SymStruct}},
}

"""
    $TYPEDEF

Operation used to represent a symbolic struct literal of type `T`. A term using this
operation carries symtype `T` and takes one argument per field of `T`, in `fieldnames(T)`
order.

This is the record counterpart of
[SymbolicUtils.array_literal](https://docs.sciml.ai/SymbolicUtils/stable/api/#SymbolicUtils.array_literal).
An array whose
elements are symbolic is still an array, so `[p, q]` needs no special representation. A
struct is nominal and its fields are usually concretely typed, so `T(p, q)` cannot be
built as a value of `T` at all. A literal term stands in for that value: it names the
struct and its field expressions without ever calling `T`'s constructor, so fields may be
symbolic, and the constructor only runs during code generation, once the fields have
values.

Because the constructor is not called, any validation it performs is *not* applied to a
literal. Construction with fully concrete arguments is unaffected and still runs the real
constructor, including its validation.

Use [`record_literal`](@ref) to build these terms rather than constructing them directly.
"""
struct RecordLiteral{T} end

"""
    $TYPEDSIGNATURES

Return the struct type `f` is a literal of.
"""
record_type(::RecordLiteral{T}) where {T} = T

"""
    $TYPEDSIGNATURES

Return `true` if `x` is a symbolic struct literal (see [`RecordLiteral`](@ref)).
"""
is_record_literal(x) = false
is_record_literal(x::SymStruct) = is_record_literal(unwrap(x))
function is_record_literal(x::SymbolicT)
    return @match x begin
        BSImpl.Term(; f) => f isa RecordLiteral
        _ => false
    end
end

# Applying the operation to fully concrete fields gives the value itself. With a symbolic
# field it gives back a literal - which the constructor methods `@symstruct` registers
# would also do, but only for structs narrow enough to have been given them.
function (::RecordLiteral{T})(args...) where {T}
    any(a -> unwrap(a) isa SymbolicT, args) && return record_literal_term(T, args)
    return T(args...)
end

SymbolicUtils.promote_symtype(::RecordLiteral{T}, args::SymbolicUtils.TypeT...) where {T} = T
function SymbolicUtils.promote_shape(::RecordLiteral, @nospecialize(args::SU.ShapeT...))
    return SU.ShapeVecT()
end

"""
    $TYPEDSIGNATURES

Build the symbolic struct literal of type `T` with field values `args`, given in
`fieldnames(T)` order. Returns a term of symtype `T`.

Prefer calling `T` directly - `@symstruct` registers constructor methods which produce a
literal when any argument is symbolic. This function is the explicit spelling, and is the
only one available for structs with more than `$(RECORD_LITERAL_MAX_FIELDS)` fields, where
generating those methods would be prohibitive.
"""
function record_literal(::Type{T}, args::Tuple) where {T}
    term = record_literal_term(T, args)
    # Wrapped like any other symbolic of a registered struct type, so that `T(p, q).x`
    # reaches `getproperty` on `SymStruct` and folds, as it does for a struct variable.
    has_symwrapper(T) || return term
    return wrapper_type(T)(term)
end

"""
    $TYPEDSIGNATURES

The unwrapped term behind [`record_literal`](@ref), for the operation itself and anything
else working at the level of terms rather than of wrapped symbolics.

`check` governs whether the field types are checked against what is given for them. It is
on for anything a user writes, and off for a caller assembling a record out of values it
produced itself - those carry sentinels for fields not yet filled, which say nothing about
the type the field will eventually hold.
"""
function record_literal_term(::Type{T}, args; check::Bool = true) where {T}
    nf = fieldcount(T)
    if length(args) != nf
        throw(
            ArgumentError(
                LazyString(
                    "Cannot build a symbolic literal of `", T, "`: it has ", nf,
                    " fields but ", length(args), " arguments were given."
                )
            )
        )
    end
    cargs = ArgsT{VartypeT}()
    sizehint!(cargs, nf)
    for (i, a) in enumerate(args)
        # `nested_unwrap` rather than `unwrap`: an array argument holds wrapped symbolics
        # which have to be unwrapped individually, as the wrapper is not what the term
        # should carry.
        ua = nested_unwrap(a)
        check && check_record_field_symtype(T, i, symtype(ua))
        push!(cargs, BSImpl.Const{VartypeT}(ua))
    end
    return BSImpl.Term{VartypeT}(
        RecordLiteral{T}(), cargs; type = T, shape = SU.ShapeVecT()
    )
end

function _type_without(@nospecialize(a), @nospecialize(b))
    a <: b && return Union{}
    if a isa Union
        return Union{_type_without(a.a, b), _type_without(a.b, b)}
    end
    return a
end

"""
    $TYPEDSIGNATURES

`T` with `Nothing` and `Missing` removed, or `Union{}` if that is all it was. These mark a
field, or an element of one, that has not been filled in, and say nothing about the type
it will hold.
"""
without_sentinels(@nospecialize(T)) = _type_without(_type_without(T, Nothing), Missing)

"""
    $TYPEDSIGNATURES

Check that a value of symtype `aT` can stand for field `i` of `T`, and throw otherwise.

`nothing` and `missing` are accepted for any field: they mark one that has not been
filled in yet, as they do for an element of a partially written array.

Otherwise the two types must be related in one direction or the other, rather than `aT`
being a subtype of the field. A symbolic variable is usually declared more loosely than the field
it fills - `@variables q` has symtype `Real`, which no `Float64` field would admit under a
plain subtype test - while a value of an unrelated type is wrong in either direction.

Without this the mismatch surfaces much later and somewhere else: a record-typed symbolic
in a `Float64` field builds without complaint, and only fails on field access, as an
assertion inside `getproperty` that names neither the field nor the type.
"""
function check_record_field_symtype(::Type{T}, i::Int, aT) where {T}
    # A field, or an element of an array field, may be unfilled. `nothing` and `missing`
    # mark that and stand for a value of any type, so they are set aside before comparing
    # - a partially written array widens its element type to include them.
    aT = without_sentinels(aT)
    aT === Union{} && return nothing
    fT = fieldtype(T, i)
    # Array types are invariant, so `Vector{Real}` and `Vector{Float64}` are unrelated
    # even though either can hold the other's elements. Compare what they hold instead.
    if aT <: AbstractArray && fT <: AbstractArray
        ae, fe = without_sentinels(eltype(aT)), eltype(fT)
        ae === Union{} && return nothing
        # A container of symbolics says nothing about what its elements stand for - the
        # symtype lives on each element, not on the container - so there is nothing to
        # check against the field. Containers of ordinary values still are checked.
        ae <: Union{Num, CNum, SymbolicT, SymStruct} && return nothing
        ae <: fe || fe <: ae || throw(
            ArgumentError(
                LazyString(
                    "Cannot build a symbolic literal of `", T, "`: field `", fieldname(T, i),
                    "` holds `", fe, "`, which is unrelated to the `", ae,
                    "` held by the argument given for it."
                )
            )
        )
        return nothing
    end
    aT <: fT || fT <: aT || throw(
        ArgumentError(
            LazyString(
                "Cannot build a symbolic literal of `", T, "`: field `", fieldname(T, i),
                "` has type `", fT, "`, which is unrelated to the symtype `", aT,
                "` of the argument given for it."
            )
        )
    )
    return nothing
end

record_literal(::Type{T}, args...) where {T} = record_literal(T, args)

function SymbolicUtils.show_call(io::IO, @nospecialize(f::RecordLiteral), x::SymbolicT)
    print(io, nameof(record_type(f)), "(")
    @match x begin
        BSImpl.Term(; args) => join(io, args, ", ")
    end
    return print(io, ")")
end

function SymbolicUtils.Code.function_to_expr(
        @nospecialize(f::RecordLiteral), x::SymbolicT, st
    )
    out = get(st.rewrites, x, nothing)
    out === nothing || return out
    expr = Expr(:call, record_type(f))
    @match x begin
        BSImpl.Term(; args) => for a in args
            push!(expr.args, SymbolicUtils.Code.toexpr(a, st))
        end
    end
    return expr
end

"""
    $TYPEDSIGNATURES

The `codegen_function!` counterpart of the `function_to_expr` method above. A literal
lowers to an ordinary call to the struct's constructor, with each field's generated value
as an argument.
"""
function SymbolicUtils.Code.codegen_function!(
        @nospecialize(f::RecordLiteral), cs::SymbolicUtils.Code.CodegenState{T},
        expr::BasicSymbolic{T}, expr_idx::Integer
    ) where {T}
    result = Expr(:call, record_type(f))
    for arg in arguments(expr)
        push!(result.args, cs(arg))
    end
    return SymbolicUtils.Code.codegen!(cs, expr_idx, result)
end
