# general helpers
function ssubs(expr, dict)
    if haskey(dict, expr)
        return dict[expr]
    end
    expr = unwrap(expr)
    if iscall(expr)
        op = ssubs(operation(expr), dict)
        args = map(arguments(expr)) do x
            ssubs(x, dict)
        end
        op(wrap.(args)...)
    else
        return expr
    end
end

# In the solver we might want to return Symbolics.term(sqrt, x)
# as a root. If x is a negative real number, the evaluation of such
# a root will fail since sqrt is not defined for Real n < 0.
# Thus we use Symbolics.term(Symbolics.ssqrt, x) that handles negative numbers.
# Similarly, scbrt and slog handle such similar cases.
function ssqrt(n)
    n = unwrap(n)

    if n isa Real
        isnan(n) && return n
        n > 0 && return sqrt(n)
        return sqrt(complex(n))
    end

    if n isa Complex
        return sqrt(n)
    end

    if symtype(n) === Real
        return term(ssqrt, n)
    end
end

SymbolicUtils.promote_symtype(::typeof(ssqrt), ::Type{T}) where {T} = T
SymbolicUtils.promote_shape(::typeof(ssqrt), @nospecialize(sh::SymbolicUtils.ShapeT)) = sh

@register_derivative ssqrt(x) I begin
    substitute(@derivative_rule(sqrt(x), I), sqrt => ssqrt)
end

function scbrt(n)
    n = unwrap(n)

    if n isa Real
    isnan(n) && return n
        return cbrt(n)
    end

    if n isa Complex
        return (n)^(1 / 3)
    end

    if symtype(n) === Real
        return term(scbrt, n)
    end
end

SymbolicUtils.promote_symtype(::typeof(scbrt), ::Type{T}) where {T} = T
SymbolicUtils.promote_shape(::typeof(scbrt), @nospecialize(sh::SymbolicUtils.ShapeT)) = sh
@register_derivative scbrt(x) I begin
    substitute(@derivative_rule(cbrt(x), I), cbrt => scbrt)
end

"""
    cardano_cbrt(Q, R, k, D = Q^3 + R^2)

The cube roots `S` (`k = 1`) and `T` (`k = 2`) in Cardano's formula for the depressed
cubic, with `S^3 = R + √(Q^3 + R^2)`, `T^3 = R - √(Q^3 + R^2)` and `S * T = -Q`.

For real `Q` and `R`, a negative discriminant gives a complex conjugate pair. A
nonnegative discriminant gives real cube roots, with the smaller recovered from
`S * T = -Q`. For complex coefficients, `S` is the principal cube root of
`U = R + √(Q^3 + R^2)`. Recover `U` from `U * V = -Q^3` when direct evaluation
cancels, where `V = R - √(Q^3 + R^2)`. Then `T = -Q / S` when `S` is nonzero,
and `T` is the principal cube root of `V` when `S` is zero.
Returns a symbolic term unless `Q` and `R` are both numbers.

`D` is an expression for the discriminant `Q^3 + R^2` that generated C code may evaluate
in place of `Q^3 + R^2`; numeric evaluation and derivatives do not use it.
"""
function cardano_cbrt(Q, R, k, D = Q^3 + R^2)
    Q, R = unwrap(Q), unwrap(R)
    if !(Q isa Number && R isa Number)
        return term(cardano_cbrt, Q, R, k, unwrap(D))
    end
    D = Q^3 + R^2
    real_coefficients = Q isa Real && R isa Real
    sqrtD = real_coefficients && D >= 0 ? sqrt(D) : ssqrt(D)
    U, V = R + sqrtD, R - sqrtD
    if real_coefficients
        if D < 0
            S = scbrt(U)
            return k == 1 ? S : conj(S)
        end
        swap = abs(V) > abs(U)
        larger = scbrt(swap ? V : U)
        smaller = iszero(larger) ? zero(larger) : -Q / larger
        S, T = swap ? (smaller, larger) : (larger, smaller)
        return k == 1 ? S : T
    end

    S = if iszero(Q) || abs(U) >= abs(V) / 2
        scbrt(U)
    else
        # Keep the magnitude outside the cube root so Q^3 cannot underflow here.
        q, v = abs(Q), abs(V)
        (q / cbrt(v)) * scbrt((-Q / q)^3 / (V / v))
    end
    T = iszero(S) ? scbrt(V) : -Q / S
    return k == 1 ? S : T
end

function SymbolicUtils.promote_symtype(::typeof(cardano_cbrt), ::Type{A}, ::Type{B}, ::Type...) where {
        A, B,
    }
    return promote_type(A, B)
end
function SymbolicUtils.promote_shape(::typeof(cardano_cbrt), @nospecialize(shapes::SymbolicUtils.ShapeT...))
    return shapes[1]
end

# With s = √(Q^3 + R^2), S^3 = R + s and T^3 = R - s on either branch, so implicit
# differentiation gives ∂S/∂R = S / 3s, ∂S/∂Q = Q^2 / (2s S^2) and the same with
# the sign flipped for T; 3 - 2k is that sign.
@register_derivative cardano_cbrt(Q, R, k, D) I begin
    C = cardano_cbrt(Q, R, k, D)
    s = term(ssqrt, Q^3 + R^2)
    if I == 1
        (3 - 2k) * Q^2 / (2 * s * C^2)
    elseif I == 2
        (3 - 2k) * C / (3 * s)
    else
        SConst(0)
    end
end

"""
    cardano_root(Q, R, D = Q^3 + R^2)

The root `y = S + T` of the depressed cubic `y^3 + 3Q*y - 2R = 0`, with `S` and `T`
given by [`cardano_cbrt`](@ref), which also describes `D`. Returns a symbolic term
unless `Q` and `R` are both numbers.
"""
function cardano_root(Q, R, D = Q^3 + R^2)
    Q, R = unwrap(Q), unwrap(R)
    if !(Q isa Number && R isa Number)
        return term(cardano_root, Q, R, unwrap(D))
    end
    return cardano_cbrt(Q, R, 1) + cardano_cbrt(Q, R, 2)
end

function SymbolicUtils.promote_symtype(::typeof(cardano_root), ::Type{A}, ::Type{B}, ::Type...) where {
        A, B,
    }
    return promote_type(A, B)
end
function SymbolicUtils.promote_shape(::typeof(cardano_root), @nospecialize(shapes::SymbolicUtils.ShapeT...))
    return shapes[1]
end

# Differentiating the cubic itself stays finite on a simple root where `∂S` and `∂T`
# are both singular (`Q^3 + R^2 = 0`).
@register_derivative cardano_root(Q, R, D) I begin
    y = cardano_root(Q, R, D)
    if I == 1
        -y / (y^2 + Q)
    elseif I == 2
        2 / (3 * (y^2 + Q))
    else
        SConst(0)
    end
end

is_expanded_polynomial(y) = !isdiv(y) && isequal(expand(y), y)

# Expanded in independent coefficients, the discriminant of a repeated root cancels
# exactly; after a compound is substituted for a coefficient, it can cancel
# catastrophically instead, so `expand_cardano_for_c` regroups it then.
function cardano_discriminant(Q, R)
    D = Q^3 + R^2
    return all(is_expanded_polynomial, (Q, R)) ? expand(D) : D
end

function slog(n)
    n = unwrap(n)

    if n isa Real
        isnan(n) && return n
        return n > 0 ? log(n) : log(complex(n))
    end

    if n isa Complex
        return log(n)
    end

    return term(slog, n)
end

SymbolicUtils.promote_symtype(::typeof(slog), ::Type{T}) where {T} = T
SymbolicUtils.promote_shape(::typeof(slog), @nospecialize(sh::SymbolicUtils.ShapeT)) = sh

@register_derivative slog(x) I begin
    substitute(@derivative_rule(log(x), I), log => slog)
end

const RootsOf = (SymbolicUtils.@syms roots_of(poly,var))[1]

Base.show(io::IO, f::typeof(ssqrt)) = print(io, "√")
Base.show(io::IO, r::typeof(scbrt)) = print(io, "∛")
Base.show(io::IO, ::typeof(cardano_cbrt)) = print(io, "cardano_cbrt")
Base.show(io::IO, ::typeof(cardano_root)) = print(io, "cardano_root")
Base.show(io::IO, r::typeof(slog)) = print(io, "slog")

function check_expr_validity(expr)
    type_expr = typeof(expr)
    valid_type = false
    st = symtype(expr)
    if type_expr <: Number || type_expr == Num || st <: Real ||
       type_expr == Complex{Num} || st <: Complex{Real}
        valid_type = true
    end
    iscall(unwrap(expr)) && @assert !hasderiv(unwrap(expr)) "Differential equations are not currently supported"
    @assert valid_type "Invalid input of type $type_expr (symtype $st)"
    return valid_type && return nothing
end
function check_x(x)
    iscall(unwrap(x)) && @assert !hasderiv(unwrap(x)) "Differential equations are not currently supported"
    @assert is_singleton(unwrap(x)) "Expected a variable, got $x"
end


function check_poly_inunivar(poly, var)
    subs, filtered = filter_poly(poly, var)
    coeffs, constant = polynomial_coeffs(filtered, var isa Array ? var : [var])
    return SymbolicUtils._iszero(constant)
end

# converts everything to BIG
"""
    exact_div(x, y)

Exact division that also accepts symbolic operands.

`//` has no method for `BasicSymbolic`, so a parametric coefficient makes the
closed-form root formulas in `univar.jl` throw a `MethodError`. Dividing two
symbolic expressions is exact already, since it builds a `Div`, so this routes
through `/` unless both operands are integers or rationals — where `/` would
return a float and lose the exactness those formulas rely on.
"""
exact_div(x, y) = x / y
exact_div(x::Union{Integer, Rational}, y::Union{Integer, Rational}) = x // y

function bigify(n)
    n = value(n)
    if n isa Float64 || n isa Irrational
        return n
    end

    if n isa SymbolicUtils.BasicSymbolic
        !iscall(n) && return n
        args = copy(parent(arguments(n)))
        for i in eachindex(args)
            args[i] = Const{VartypeT}(bigify(args[i]))
        end
        n = maketerm(typeof(n), operation(n), args, metadata(n))
        return n
    end

    if n isa Integer
        n = BigInt(n)
        return n
    end

    if n isa Complex
        real_part = bigify(n.re)
        im_part = bigify(n.im)
        return real_part + im_part * im
    end

    if n isa Rational && n isa Real
        n = big(n)
        return n
    end

    return n
end

function comp_rational(x, y)
    x, y = bigify(unwrap(x)), bigify(unwrap(y))
    if !(unwrap(x) isa AbstractFloat || x isa Complex) &&
       !(unwrap(y) isa AbstractFloat || y isa Complex)
        r = x // y
        return r
    end

    x, y = unwrap(x), unwrap(y)
    r = nothing
    if x isa ComplexF64
        real_p = real(x)
        imag_p = imag(x)
        r = Rational(real_p) // y
        if !isequal(imag_p, 0)
            r += (Rational(imag_p) // y) * im
        end
    elseif x isa Float64
        r = Rational{BigInt}(x) // y
    end

    return isequal(r, nothing) ? x / y : r
end

### multivar stuff ###
function contains_var(var, vars)
    for variable in vars
        if isequal(var, variable)
            return true
        end
    end
    return false
end
