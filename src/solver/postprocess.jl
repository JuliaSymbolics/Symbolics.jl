# SymbolicsNemoExt adds a `BigInt` method, as `Primes.factor` is slow on large integers.
_factor_integer(n::Integer) = Primes.factor(n)

# Alex: make sure `Num`s are not processed here as they'd break it.
_postprocess_root(x) = x

function _postprocess_root(x::Number)
    # N // 1 => N
    if x isa Rational
        if isone(denominator(x))
            return numerator(x)
        end
    end

    # N//1 + M//1*im => N + M*im
    if x isa Complex{Rational{T}} where {T <: Integer}
        if isone(denominator(real(x))) && isone(denominator(imag(x)))
            return numerator(real(x)) + numerator(imag(x)) * im
        end
    end

    # A + im*0 => A
    if x isa Complex
        if iszero(imag(x))
            # Alex: maybe return _postprocess_root(real(x))
            return real(x)
        end
    end

    return x
end

function _postprocess_root(x::SymbolicUtils.BasicSymbolic)
    !iscall(x) && return x

    oper = operation(x)
    new_args = map(_postprocess_root, arguments(x))
    # Avoid maketerm folding π/e constants into Float64 (e.g. π/3 → 1.047…).
    has_math_const_arg = any(new_args) do a
        v = value(Symbolics.unwrap(a))
        v === Base.MathConstants.pi || v === Base.MathConstants.e
    end
    if has_math_const_arg
        x = Symbolics.term(oper, new_args...; type = SymbolicUtils.symtype(x))
    else
        x = maketerm(BasicSymbolic{VartypeT}, oper, new_args, nothing)
    end
    iscall(x) || return x
    oper = operation(x)

    # sqrt(0), cbrt(0) => 0
    # sqrt(1), cbrt(1) => 1
    if (
            oper === sqrt || oper === cbrt || oper === ssqrt ||
                oper === scbrt
        )
        arg = arguments(x)[1]
        if SymbolicUtils._iszero(arg) || SymbolicUtils._isone(arg)
            return arg
        end
    end

    args = arguments(x)

    # (X)^0 => 1
    if oper === (^) && SymbolicUtils._iszero(args[2]) && !SymbolicUtils._iszero(args[1])
        return 1
    end

    # (X)^1 => X
    if oper === (^) && SymbolicUtils._isone(args[2])
        return args[1]
    end

    # (0)^X => 0
    if oper === (^) && SymbolicUtils._iszero(args[1]) && !SymbolicUtils._iszero(args[2])
        return 0
    end

    # y / 0 => Inf
    if oper === (/) && !SymbolicUtils._iszero(numerator(x)) && SymbolicUtils._iszero(denominator(x))
        return Inf
    end

    # sqrt((N / D)^2 * M) => N / D * sqrt(M)
    if (oper === sqrt || oper === ssqrt)
        function squarefree_decomp(x::Integer)
            square, squarefree = big(1), big(1)
            for (p, d) in collect(_factor_integer(abs(x)))
                q, r = divrem(d, 2)
                square *= p^q
                squarefree *= p^r
            end
            return square, squarefree
        end
        arg = value(arguments(x)[1])
        if arg isa Integer
            square, squarefree = squarefree_decomp(arg)
            if arg < 0
                square = im * square
            end
            if !isone(square)
                if isone(squarefree)
                    return square
                else
                    return square * Symbolics.term(Symbolics.operation(x), squarefree; type = symtype(x), shape = shape(x))
                end
            end
        elseif arg isa Rational
            n, d = numerator(arg), denominator(arg)
            n_square, n_squarefree = squarefree_decomp(n)
            if n < 0
                n_square = im * n_square
            end
            d_square, d_squarefree = squarefree_decomp(d)
            nd_square = n_square // d_square
            nd_squarefree = n_squarefree // d_squarefree
            if !isone(nd_square)
                if isone(nd_squarefree)
                    return nd_square
                else
                    return nd_square * Symbolics.term(Symbolics.operation(x), nd_squarefree; type = symtype(x), shape = shape(x))
                end
            end
        end
    end

    # (sqrt(N))^M => N^div(M, 2)*sqrt(N)^(mod(M, 2))
    if oper === (^)
        arg1, arg2 = arguments(x)
        arg2 = unwrap_const(arg2)
        if iscall(arg1) && (operation(arg1) === sqrt || operation(arg1) === ssqrt)
            if arg2 isa Integer
                isequal(arg2, 2) && return arguments(arg1)[1]
                q, r = divrem(arg2, 2)
                if isequal(r, 1)
                    return arguments(arg1)[1]^q * arg1
                else
                    return arguments(arg1)[1]^q
                end
            end
        end
    end

    x = convert_consts(x)

    if oper === (+)
        args = arguments(x)
        for arg in args
            if SymbolicUtils.isconst(arg) && isequal(value(arg), 0)
                after_removing = setdiff(args, arg)
                isone(length(after_removing)) && return after_removing[1]
                return Symbolics.term(+, after_removing; type = symtype(x), shape = shape(x))
            end
        end
    end

    return x
end

function postprocess_root(x)
    math_consts = Set(Any[Base.MathConstants.pi, Base.MathConstants.e])
    while true
        old_x = x
        x isa Union{Num, BasicSymbolic{VartypeT}} || return x
        x = unwrap(x)
        contains_math_const = SymbolicUtils.query(in(math_consts) ∘ value, x)
        # contains_math_const = any([Symbolics.n_occurrences(x, c) > 0 for c in math_consts])
        if contains_math_const
            x = _postprocess_root(x)
        else
            x = x |> expand |> _postprocess_root |> expand
        end
        isequal(typeof(old_x), typeof(x)) && isequal(old_x, x) && return x
    end
    return x # unreachable
end


# Canonical angles keyed by `v * abs(v)` of the input `v`, which is rational for each of them.
const CANONICAL_ANGLES = let
    frac(n, d) = Symbolics.term(/, n == 1 ? pi : Symbolics.term(*, n, pi), d)
    sixth, quarter, third, half = frac(1, 6), frac(1, 4), frac(1, 3), frac(1, 2)
    odd(angles...) = Dict{Rational{Int}, Any}(
        0 => 0, angles..., (-k => -angle for (k, angle) in angles)...
    )
    Dict(
        asin => odd(1 // 4 => sixth, 1 // 2 => quarter, 3 // 4 => third, 1 // 1 => half),
        atan => odd(1 // 3 => sixth, 1 // 1 => quarter, 3 // 1 => third),
        acos => Dict{Rational{Int}, Any}(
            1 => 0, 3 // 4 => sixth, 1 // 2 => quarter, 1 // 4 => third, 0 => half,
            -1 // 4 => frac(2, 3), -1 // 2 => frac(3, 4), -3 // 4 => frac(5, 6),
            -1 => Symbolics.term(*, pi)
        )
    )
end

# `v * abs(v)` as an exact rational, or `nothing` if `v` is not provably of that form.
function exact_signed_square(v)
    v = value(v)
    if v isa Union{Integer, Rational}
        b = Rational{BigInt}(v)
        return b * abs(b)
    end
    iscall(v) || return nothing
    op, args = operation(v), arguments(v)
    if op === sqrt || op === ssqrt
        r = value(args[1])
        return r isa Union{Integer, Rational} && r >= 0 ? Rational{BigInt}(r) : nothing
    elseif op === (^)
        base, power = exact_signed_square(args[1]), value(args[2])
        (base === nothing || !(power isa Integer) || (iszero(base) && power < 0)) && return nothing
        return base^power
    elseif op === (*) || op === (/)
        squares = map(exact_signed_square, args)
        any(isnothing, squares) && return nothing
        op === (*) && return prod(squares)
        return iszero(squares[2]) ? nothing : squares[1] / squares[2]
    end
    return nothing
end

# Exact rational value of a finite float, independent of ambient `BigFloat` precision.
exact_float_rational(x::BigFloat) = setprecision(() -> Rational{BigInt}(x), BigFloat, precision(x))
exact_float_rational(x::AbstractFloat) = Rational{BigInt}(x)

# A float matches a representable canonical input exactly, and an irrational one to within
# one ulp of its correctly rounded value in the input's own precision.
function canonical_angle(table, v::AbstractFloat)
    isfinite(v) || return nothing
    av = abs(v)
    r = exact_float_rational(av)
    r2 = r^2
    p = prevfloat(av)
    n = nextfloat(av)
    pp = prevfloat(p)
    nn = nextfloat(n)
    bounds = if isfinite(pp) && isfinite(p) && isfinite(n) && isfinite(nn) && pp >= 0
        lo = (exact_float_rational(pp) + exact_float_rational(p)) // 2
        hi = (exact_float_rational(n) + exact_float_rational(nn)) // 2
        (lo^2, hi^2)
    else
        nothing
    end
    for (key, angle) in table
        if iszero(key)
            iszero(v) && return angle
            continue
        end
        (iszero(av) || sign(v) != sign(key)) && continue
        k = abs(key)
        r2 == k && return angle
        kn, kd = numerator(k), denominator(k)
        (isqrt(kn)^2 == kn && isqrt(kd)^2 == kd) && continue
        bounds !== nothing && bounds[1] < k < bounds[2] && return angle
    end
    return nothing
end

# Only treat a complex float as real when its imaginary part is exactly zero.
function canonical_angle(table, v::Complex{<:AbstractFloat})
    iszero(imag(v)) || return nothing
    return canonical_angle(table, real(v))
end

function canonical_angle(table, v)
    square = exact_signed_square(v)
    return square === nothing ? nothing : get(table, square, nothing)
end

"""
    function convert_consts(x)
This function takes BasicSymbolic terms as input (x) and attempts
to simplify these basic symbolic terms using known values.
Currently, this function only supports inverse trigonometric functions.
An `asin`, `acos` or `atan` term is replaced by a multiple of `π` only if its
argument is exactly a canonical value, or is a floating-point number equal to
that value rounded to the argument's type (within one ulp for irrational values).

## Examples
```jldoctest
julia> Symbolics.convert_consts(Symbolics.term(acos, 0))
π / 2

julia> Symbolics.convert_consts(Symbolics.term(atan, 0))
0

julia> Symbolics.convert_consts(Symbolics.term(atan, 1))
π / 4
```
"""
function convert_consts(x)
    !iscall(x) && return x

    table = get(CANONICAL_ANGLES, operation(x), nothing)
    if table !== nothing && length(arguments(x)) == 1 && isempty(Symbolics.get_variables(x))
        Symbolics.symbolic_to_float(x) # throws `DomainError` for out-of-domain inputs
        angle = canonical_angle(table, value(only(arguments(x))))
        angle === nothing || return angle
    end

    # add [sin, cos, tan] simplifications in the future?
    return x
end
