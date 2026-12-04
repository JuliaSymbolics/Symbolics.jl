"""
    NAMESPACE_SEPARATOR

Character used to separate nested symbolic names when Symbolics displays a
namespace-qualified variable.

The separator is `₊` and is used by variable construction and display code.
"""
const NAMESPACE_SEPARATOR = '₊'

hide_lhs(_) = false

unwrap_equation_side(side) = unwrap(side)
function unwrap_equation_side(side::Complex{Num})
    r = real(unwrap(real(side)))
    i = real(unwrap(imag(side)))
    return unwrap_complex(r, i, exact_complex)
end

function pack_complex_source(source, meta; type = Number)
    packed = Term{VartypeT}(exact_complex, arguments(source); type, shape = SymbolicUtils.ShapeVecT(), metadata = meta)
    return SymbolicUtils.setmetadata(packed, typeof(exact_complex), source)
end

is_cartesian_call(side) = side isa BasicSymbolic && iscall(side) && operation(side) === complex && length(arguments(side)) == 2
function exact_complex_side(side)
    if is_cartesian_call(side)
        return pack_complex_source(side, metadata(side))
    end
    return side
end

function maketerm(::Type{BasicSymbolic{VartypeT}}, ::typeof(exact_complex), args, meta; type = Number)
    prior = meta === nothing ? nothing : get(meta, typeof(exact_complex), nothing)
    source = maketerm(BasicSymbolic{VartypeT}, complex, args, prior === nothing ? meta : metadata(prior))
    return pack_complex_source(source, meta; type)
end

"""
$(TYPEDEF)

An equality relationship between two expressions.

# Fields
$(FIELDS)
"""
struct Equation
    """The expression on the left-hand side of the equation."""
    lhs::BasicSymbolic{VartypeT}
    """The expression on the right-hand side of the equation."""
    rhs::BasicSymbolic{VartypeT}
    function Equation(lhs, rhs)
        return new(unwrap(lhs), unwrap(rhs))
    end
end
function source_side(side::SymbolicT)
    is_exact_complex(side) || return side
    args = arguments(side)
    source = SymbolicUtils.getmetadata(side, typeof(exact_complex), nothing)::Union{Nothing, SymbolicT}
    if source !== nothing
        r, i = arguments(source)
        args[1] === r && args[2] === i && return source
    end
    return maketerm(typeof(side), complex, args, metadata(source === nothing ? side : source))::SymbolicT
end
equal_equation_side(a, b) = isequal(a, b) && (!is_exact_complex(a) || isequal(source_side(a), source_side(b)))
hash_equation_side(a, salt) = is_exact_complex(a) ? hash(source_side(a), hash(a, salt)) : hash(a, salt)
Base.:(==)(a::Equation, b::Equation) = equal_equation_side(a.lhs, b.lhs) && equal_equation_side(a.rhs, b.rhs)
Base.hash(a::Equation, salt::UInt) = hash_equation_side(a.lhs, hash_equation_side(a.rhs, salt))

function Base.show(io::IO, eq::Equation)
    warn_load_latexify()
    if hide_lhs(unwrap_const(eq.lhs))::Bool
        show(io, unwrap_const(eq.rhs))
    else
        print(io, eq.lhs, " ~ ", eq.rhs)
    end
end

SymbolicUtils.scalarize(eq::Equation, args...) = scalarize(eq.lhs, args...) .~ scalarize(eq.rhs, args...)
SymbolicUtils.simplify(x::Equation; kw...) = simplify(x.lhs; kw...) ~ simplify(x.rhs; kw...)
function (s::SymbolicUtils.Substituter)(eq::Equation)
    function replace_side(side)
        source = source_side(side)
        if source !== side
            d = SymbolicUtils.get_substitution_dict(s)
            !haskey(d, side) && haskey(d, source) && return s(source)
        end
        return s(side)
    end
    return replace_side(eq.lhs) ~ replace_side(eq.rhs)
end

lhss(xs) = map(x->x.lhs, xs)
rhss(xs) = map(x->x.rhs, xs)

"""
$(TYPEDEF)

The real-part and imaginary-part [`Equation`](@ref)s of a complex-valued
equation, as produced by [`split_complex_equation`](@ref).

Unlike the plain `Vector{Equation}` returned by a complex [`~`](@ref), a
`SplitComplexEquation` records that its two equations came from splitting one
complex equation, so it can be told apart from a user-written pair of real
equations with `x isa SplitComplexEquation`. `eqs.original` recovers the
unsplit complex equation. Substitution and scalar compilation of the stored
`.lhs` and `.rhs` preserve their Cartesian component values. The stored
equation and an equation using Julia's
promoting `complex` operation form distinct dictionary keys when their
operations differ. For packed sides, the source expression used for substitution
also participates in equation equality and hashing.
Substitution into the stored equation accepts whole source sides as keys. For
substitution into a single raw stored side, use that side as the key.

It is a read-only two-element `AbstractVector{Equation}` with `eqs[1] ==
eqs.real_eq` and `eqs[2] == eqs.imag_eq`. The pair supports iteration and
indexing. `copy(eqs)` preserves the marker. `collect(eqs)`, `vcat(eqs)` and
`reduce(vcat, pairs)` for a vector of split pairs return ordinary
`Vector{Equation}` values. Attempts to mutate the pair with `push!` or
`setindex!` raise an error.
Equality, `isequal` and `hash` compare only the two component equations, not
`.original`.

A variable declared without `::Complex` is real, so `conj`, `real`, `imag` and
`abs` of it simplify before the split: with `@variables ψ(..)`, the `original`
of `im * conj(ψ(t))` is the same as that of `im * ψ(t)`. Declare `ψ(..)::Complex`
when the equation is not holomorphic in it.

# Fields
$(FIELDS)
"""
struct SplitComplexEquation <: AbstractVector{Equation}
    """The equation between the real parts of the two sides."""
    real_eq::Equation
    """The equation between the imaginary parts of the two sides."""
    imag_eq::Equation
    """The unsplit equation between the original complex-valued sides."""
    original::Equation
end

Base.size(::SplitComplexEquation) = (2,)

function Base.getindex(eqs::SplitComplexEquation, i::Int)
    i == 1 && return eqs.real_eq
    i == 2 && return eqs.imag_eq
    throw(BoundsError(eqs, i))
end

Base.iterate(eqs::SplitComplexEquation, state::Int = 1) =
    state > 2 ? nothing : (eqs[state], state + 1)

Base.copy(eqs::SplitComplexEquation) = eqs

function numeric_parts_equal(x, y)
    if typeof(x) !== typeof(y) && !(x isa BuiltinComplexComponent && y isa BuiltinComplexComponent)
        throw(ArgumentError("Cannot verify equality of numeric components of types $(typeof(x)) and $(typeof(y))"))
    end
    return x == y || (isnan(x) && isnan(y))
end
part_to_show(x) = x isa Bool ? Int(x) : x

function complex_equation_components(a, b; check_constants)
    ar, ai = complex_parts(a)
    br, bi = complex_parts(b)
    ar, br = value(ar), value(br)
    ai, bi = value(ai), value(bi)
    real_numeric = ar isa Number && br isa Number
    imag_numeric = ai isa Number && bi isa Number
    return if real_numeric && imag_numeric
        error("Equation $a ~ $b does not contain any symbols")
    elseif real_numeric
        check_constants && !numeric_parts_equal(ar, br) &&
            throw(ArgumentError("Unequal numeric real parts in equation: $(part_to_show(ar)) and $(part_to_show(br))"))
        ai ~ bi
    elseif imag_numeric
        check_constants && !numeric_parts_equal(ai, bi) &&
            throw(ArgumentError("Unequal numeric imaginary parts in equation: $(part_to_show(ai)) and $(part_to_show(bi))"))
        ar ~ br
    else
        (ar ~ br, ai ~ bi)
    end
end

"""
    split_complex_equation(lhs, rhs)
    split_complex_equation(eq::Equation)

Equate the real and imaginary parts of scalar `lhs` and `rhs`. When both component
equations contain symbols, return a [`SplitComplexEquation`](@ref) that also
stores the original equation.

When one component equation is purely numeric, return the symbolic
[`Equation`](@ref) if the numeric parts are equal, counting two `NaN`s as
equal. Numeric parts can be compared when they have the same concrete type, or
when both are built-in integers, rationals of built-in integers, or built-in
floating-point numbers (`Float16`, `Float32`, `Float64`, or `BigFloat`).
Unequal parts and other mixed numeric types raise an `ArgumentError`.
Throws an error when neither side contains symbols.

Pass numbers, wrapped symbolic expressions such as `Num` and `Complex{Num}`,
or the unwrapped symbolic expressions that an [`Equation`](@ref) stores.
For a `Complex{Num}` operand, components whose symbolic types are broader than
`Real` are projected with `real` in both the stored original and the component
equations.
`split_complex_equation(eq)` uses the sides already stored in `eq`, including
any numeric promotion from constructing the equation.
Array operands raise an `ArgumentError`.

# Examples

```jldoctest
julia> using Symbolics

julia> @variables x y;

julia> eqs = split_complex_equation(x + im * y, 1 + 2im)
2-element SplitComplexEquation:
 x ~ 1
 y ~ 2

julia> eqs isa SplitComplexEquation
true

julia> split_complex_equation(x, 1 + 0im)
x ~ 1

julia> split_complex_equation(Equation(x + im * y, 1 + 2im)) isa SplitComplexEquation
true
```
"""
function split_complex_equation(a::Union{Number, BasicSymbolic, AbstractArray}, b::Union{Number, BasicSymbolic, AbstractArray})
    a, b = unwrap_equation_side(a), unwrap_equation_side(b)
    if a isa AbstractArray || b isa AbstractArray || isarraysymbolic(a) || isarraysymbolic(b)
        throw(ArgumentError("split_complex_equation requires scalar operands"))
    end
    parts = complex_equation_components(a, b; check_constants = true)
    parts isa Tuple || return parts
    original = Equation(exact_complex_side(a), exact_complex_side(b))
    return SplitComplexEquation(parts..., original)
end

split_complex_equation(eq::Equation) = split_complex_equation(eq.lhs, eq.rhs)

"""
$(TYPEDSIGNATURES)

Create an [`Equation`](@ref) out of two [`Num`](@ref) instances, or an
`Num` and a `Number`.

When either side is complex-valued and both the real and imaginary parts
contain symbols, `~` returns a `Vector{Equation}` holding the real-part and
imaginary-part equations. Use [`split_complex_equation`](@ref) to get a
[`SplitComplexEquation`](@ref) with the original equation.

# Examples

```jldoctest
julia> using Symbolics

julia> @variables x y;

julia> @variables A[1:3, 1:3] B[1:3, 1:3];

julia> x ~ y
x ~ y

julia> x - y ~ 0
x - y ~ 0

julia> A ~ B
A ~ B

julia> A .~ 3x
(broadcast(~, A, 3x))[1:3,1:3]
```
"""
function Base.:~(lhs, rhs)
    if (isarraysymbolic(lhs) || isarraysymbolic(rhs)) && ((sl = size(lhs)) != (sr = size(rhs)))
        throw(ArgumentError("Cannot equate an array of different sizes. Got $sl and $sr."))
    else
        Equation(lhs, rhs)
    end
end
for T in [:Num, :Complex, :Number], S in [:Num, :Complex, :Number]
    (T != :Complex && S != :Complex) && continue
    @eval function Base.:~(a::$T, b::$S)
        parts = complex_equation_components(a, b; check_constants = false)
        return parts isa Tuple ? Equation[parts...] : parts
    end
end

canonical_form(eq::Equation) = eq.lhs - eq.rhs ~ 0

function SymbolicUtils.search_variables!(buffer, eq::Equation; kw...)
    SymbolicUtils.search_variables!(buffer, eq.lhs; kw...)
    SymbolicUtils.search_variables!(buffer, eq.rhs; kw...)
end

function expand_derivatives(eq::Equation, simplify=false)
    return Equation(expand_derivatives(eq.lhs, simplify), expand_derivatives(eq.rhs, simplify))
end
