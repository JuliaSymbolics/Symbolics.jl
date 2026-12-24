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

    return term(ssqrt, n)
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

    return term(scbrt, n)
end

SymbolicUtils.promote_symtype(::typeof(scbrt), ::Type{T}) where {T} = T
SymbolicUtils.promote_shape(::typeof(scbrt), @nospecialize(sh::SymbolicUtils.ShapeT)) = sh
@register_derivative scbrt(x) I begin
    substitute(@derivative_rule(cbrt(x), I), cbrt => scbrt)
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

const RootsOf = (SymbolicUtils.@syms roots_of(poly, var))[1]

Base.show(io::IO, f::typeof(ssqrt)) = print(io, "√")
Base.show(io::IO, r::typeof(scbrt)) = print(io, "∛")
Base.show(io::IO, r::typeof(slog)) = print(io, "slog")

function check_expr_validity(expr)
    type_expr = typeof(expr)
    valid_type = false
    st = symtype(expr)
    if type_expr <: Number || type_expr == Num || st <: Real ||
            type_expr == Complex{Num} || st <: Complex
        valid_type = true
    end
    iscall(unwrap(expr)) && @assert !hasderiv(unwrap(expr)) "Differential equations are not currently supported"
    @assert valid_type "Invalid input of type $type_expr (symtype $st)"
    return valid_type && return nothing
end
function check_x(x)
    iscall(unwrap(x)) && @assert !hasderiv(unwrap(x)) "Differential equations are not currently supported"
    return @assert is_singleton(unwrap(x)) "Expected a variable, got $x"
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

const _ExactRationalOperand = Union{Integer, Rational, Complex{<:Union{Integer, Rational}}}

function sdiv(x, y)
    vx, vy = value(x), value(y)
    if vx isa _ExactRationalOperand && vy isa _ExactRationalOperand
        return vx // vy
    end
    return unwrap(x) / unwrap(y)
end

function comp_rational(x, y)
    x, y = bigify(unwrap(x)), bigify(unwrap(y))
    if x isa Complex && y isa Real
        return complex(comp_rational(real(x), y), comp_rational(imag(x), y))
    elseif x isa AbstractFloat && y isa Union{Integer, Rational}
        return Rational{BigInt}(x) // y
    elseif x isa Union{Integer, Rational, BasicSymbolic} && y isa Union{Integer, Rational, BasicSymbolic}
        return sdiv(x, y)
    end
    return x / y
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
