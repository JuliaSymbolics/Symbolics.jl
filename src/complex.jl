SymbolicUtils.promote_symtype(::typeof(imag), ::Type{Complex{T}}) where {T} = T
Base.promote_rule(::Type{Complex{T}}, ::Type{S}) where {T<:Real, S<:Num} =  Complex{S} # 283
Base.promote_rule(::Type{Complex{T}}, ::Type{Num}) where {T <: Real} = Complex{Num}

is_wrapper_type(::Type{Complex{Num}}) = true
has_symwrapper(::Type{<:Complex{T}}) where {T<:Real} = true
wraps_type(::Type{Complex{Num}}) = Complex{Real}
iswrapped(::Complex{Num}) = true
function wrapper_type(::Type{Complex{T}}) where T
    Symbolics.has_symwrapper(T) ? Complex{wrapper_type(T)} : Complex{T}
end

const BuiltinComplexInteger = Union{
    Bool, Int8, Int16, Int32, Int64, Int128, UInt8, UInt16, UInt32, UInt64, UInt128, BigInt,
}
const BuiltinComplexComponent = Union{
    BuiltinComplexInteger, Rational{<:BuiltinComplexInteger}, Float16, Float32, Float64, BigFloat,
}

# Cross-type equality for a custom Real may promote both values and hide rounding.
exact_complex(r::Real, i::Real) = Complex{typejoin(typeof(r), typeof(i))}(r, i)

function exact_complex(r::BuiltinComplexComponent, i::BuiltinComplexComponent)
    T = promote_type(typeof(r), typeof(i))
    z = try
        Complex{T}(r, i)
    catch err
        err isa InexactError || rethrow()
        return Complex{Real}(r, i)
    end
    return isequal(real(z), r) && isequal(imag(z), i) ? z : Complex{Real}(r, i)
end

SymbolicUtils.promote_symtype(::typeof(exact_complex), ::Type, ::Type) = Number
SymbolicUtils.promote_shape(::typeof(exact_complex), ::SymbolicUtils.ShapeT, ::SymbolicUtils.ShapeT) =
    SymbolicUtils.ShapeVecT()
SymbolicUtils.show_call(io::IO, ::typeof(exact_complex), x::BasicSymbolic) =
    SymbolicUtils.show_call(io, complex, x)

is_exact_complex(x) = x isa BasicSymbolic && iscall(x) && operation(x) === exact_complex

function complex_parts(x)
    if is_exact_complex(x)
        r, i = arguments(x)
        return r, i
    end
    return real(x), imag(x)
end

function SymbolicUtils.unwrap(a::Complex{<:Num})
    return unwrap_complex(unwrap(real(a)), unwrap(imag(a)), complex)
end

function unwrap_complex(re, img, combine)
    if SymbolicUtils.isconst(re) && SymbolicUtils.isconst(img)
        return Const{VartypeT}(combine(unwrap_const(re), unwrap_const(img)))
    end
    if iscall(re) && operation(re) === real && iscall(img) && operation(img) === imag && isequal(arguments(re)[1], arguments(img)[1])
        return arguments(re)[1]
    end
    sT = promote_type(symtype(re), symtype(img))
    return Term{VartypeT}(complex, SymbolicUtils.ArgsT{vartype(re)}((re, img)); type = Complex{sT}, shape = SymbolicUtils.ShapeVecT())
end

SymbolicUtils.infer_vartype(::Type{Complex{Num}}) = VartypeT

function Base.Complex{Num}(x::BasicSymbolic{VartypeT})
    r, i = complex_parts(x)
    return Complex{Num}(wrap(r), wrap(i))
end

const IM = Sym{VartypeT}(:im; type = Number)

function Base.show(io::IO, a::Complex{Num})
    rr = unwrap(real(a))
    ii = unwrap(imag(a))

    if iscall(rr) && (operation(rr) === real) &&
        iscall(ii) && (operation(ii) === imag) &&
        isequal(arguments(rr)[1], arguments(ii)[1])

        return print(io, arguments(rr)[1])
    end

    show(io, real(a) + IM * imag(a))
end

function (s::SymbolicUtils.Substituter)(x::Complex{Num})
    Complex{Num}(s(real(x)), s(imag(x)))
end
