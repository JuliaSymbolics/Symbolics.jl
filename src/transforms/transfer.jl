"""
    transfer_function(A, B, C, D, s; simplify = false)

Return the transfer function matrix `G(s) = C (sI - A)⁻¹ B + D` of the state-space system
`x' = Ax + Bu`, `y = Cx + Du` as a `Matrix{Num}` of size `(ny, nu)`.

`A` is an `(nx, nx)` matrix, `B` an `(nx, nu)` matrix, or a vector of length `nx` for a
single input, and `C` an `(ny, nx)` matrix, or a vector of length `nx` for a single
output. `D` is an `(ny, nu)` matrix, or a number if `ny == nu == 1`. Other sizes throw a
`DimensionMismatch`. A system without states (`A` of size `(0, 0)`) returns `D`.

`s` must be a variable, such as `s`, `x(t)` or `a[1]`, not a constant or an expression
such as `1/t` or `sin(t)`, or an `ArgumentError` is thrown. It may appear in `B` and `D`, as in `B = B1 + s*B2` and `D = D1 + s*D2` for a system
driven by `u` and its derivative `u'`. The formula is applied as written, also if `A` or
`C` contain `s`; an `ArgumentError` is thrown if `sI - A` is then identically singular.
For a linearized nonlinear model, the entries contain states and inputs, which must be
substituted by their values at the operating point before calling
[`frequency_response`](@ref).

Each entry is a fraction of two expanded polynomials, after clearing the denominators of
the entries of `A`, `B`, `C` and `D`, also those nested in sums, products and integer
powers. Common factors of numerator and denominator, such as
uncontrollable or unobservable modes, are only cancelled with `simplify = true`, which
calls `simplify_fractions` on each entry and can be slow. The determinants are expanded
without division. The cost is polynomial in `nx` if `sI - A`, after multiplying each row by
the common denominator of that row of `A` and `B`, contains at most one variable besides `s`,
as for numeric `A` and `B`. Otherwise, for example for a dense symbolic `A` or for several
different symbolic denominators in `B`, the cost and the size of the result can grow
exponentially with `nx`. Denominators shared by the two sides of a nested division are
cancelled.

Arithmetic on constants is exact, with floating-point constants taken as the rationals they
represent, so `0.1` becomes `3602879701896397//36028797018963968`. Coefficients are never
rounded, because rounding the expanded polynomials can move or create poles and zeros.
They are returned as `Int` or `Rational{Int}` if they fit, and as `BigInt` or
`Rational{BigInt}` otherwise. An `ArgumentError` is thrown for infinite and `NaN`
constants, including rational ones such as `1//0`, and for denominators which expand to
zero, such as `(s + 1)^2 - s^2 - 2s - 1`. Constants inside other functions, such as `sin`, are left as given.
Integer powers must have exponents and resulting polynomial degrees that fit in `Int`.

Irrational constants, such as `π`, stay symbolic, and entries containing them are not
evaluated exactly by [`frequency_response`](@ref).

Other function calls, such as `sqrt(s)` or `exp(a)`, are treated as independent unknowns. The
tests for a singular `sI - A` and for zero denominators apply only the simplifications made
when the expression is rebuilt, such as `sqrt(s)^2 == s`. A system which is singular only by
another identity, such as `exp(s) * exp(-s) == 1`, is not detected, and its result is
meaningless.

Only the explicit form above is supported, not the descriptor form `Ex' = Ax + Bu`. If the
matrices come from symbolic differentiation (as with ModelingToolkit's
`linearize_symbolic`), the model must consist of operations that can be differentiated
symbolically.

# Examples

```jldoctest
julia> using Symbolics

julia> @variables s m c k;

julia> transfer_function([0 1; -k/m -c/m], [0, 1/m], [1, 0], 0, s)
1×1 Matrix{Num}:
 1 / (k + c*s + m*(s^2))
```

See also [`frequency_response`](@ref).
"""
function transfer_function(
        A::AbstractMatrix{<:Real}, B::AbstractVecOrMat{<:Real},
        C::AbstractVecOrMat{<:Real}, D::Union{Real, AbstractVecOrMat{<:Real}}, s::Num;
        simplify::Bool = false
    )
    nx = size(A, 1)
    # positional copies, as symbolic arrays and views with other axes cannot be sliced alike
    Bm = B isa AbstractVector ? reshape(collect(B), :, 1) : collect(B)
    Cm = C isa AbstractVector ? permutedims(collect(C)) : collect(C)
    Dm = D isa Real ? fill(D, 1, 1) : collect(D)
    ny, nu = size(Cm, 1), size(Bm, 2)
    size(A, 2) == nx ||
        throw(DimensionMismatch(lazy"`A` must be square, got size $(size(A))"))
    size(B, 1) == nx ||
        throw(DimensionMismatch(lazy"`B` must have $nx rows, got size $(size(B))"))
    size(Cm, 2) == nx ||
        throw(DimensionMismatch(lazy"`C` must have $nx columns, got size $(size(C))"))
    size(Dm) == (ny, nu) ||
        throw(DimensionMismatch(lazy"`D` must have size $((ny, nu)), got $(size(D))"))

    # All arithmetic is done on polynomials with `BigInt`-based coefficients, because
    # `expand` computes in machine integers, which wrap around silently.
    atoms = _Atoms()
    fraction(x) = _fraction!(atoms, unwrap(convert(Num, x)))

    # Row `i` of `[A B[:, j]]` and of `[C[i, :] D[i, j]]` is multiplied by its common denominator,
    # not that of the other columns, which would add poles to `G[i, j]` that cancel only
    # symbolically. Then `M = s*diagm(E) - A` and
    # `G[i, j] = det([M B[:, j]; -C[i, :]' D[i, j]]) / (F det(M))`.
    _check_variable(s)
    sp, o = first(fraction(s)), _expand(_Factors())
    # lowered once for all columns, and before any concatenation, which would promote
    # rationals to floats
    Af, Bf, Cf, Df = map(X -> map(fraction, X), (collect(A), Bm, Cm, Dm))
    function denominator_matrix(cols)
        E, AB = _clear_denominators([Af Bf[:, cols]])
        M = _Polynomial[(i == j ? _times(E[i], sp) : zero(o)) - AB[i, j] for i in 1:nx, j in 1:nx]
        return M, AB, _determinant(M, o)
    end
    _vanishes(atoms, denominator_matrix(1:0)[3]) &&
        throw(ArgumentError(lazy"`sI - A` is singular for every `$s`"))
    # Rebuilding can apply simplifications which add coefficients, as in
    # `m * sqrt(s)^2 + s == (m + 1) * s`, so they are applied before narrowing
    narrowed = IdDict{SymbolicT, SymbolicT}()
    expressions = Dict{SymbolicUtils.PolyVarT, SymbolicT}()
    function lower(p)
        for (var, x) in atoms.expressions
            expressions[var] = _map_constants(_narrow_constant, x, narrowed)
        end
        coefficients = SymbolicUtils.PolyCoeffT[_narrow(c) for c in MP.coefficients(p)]
        return Num(SymbolicUtils.from_poly(expressions, MP.polynomial(coefficients, MP.monomials(p))))
    end
    G = Matrix{Num}(undef, ny, nu)
    for j in 1:nu
        M, AB, detM = denominator_matrix(j:j)
        for i in 1:ny
            F, CD = _clear_denominators([Cf[i:i, :] Df[i:i, j:j]])
            bordered = _Polynomial[M AB[:, nx + 1]; -CD[:, 1:nx] CD[1, nx + 1]]
            num = _determinant(bordered, o)
            num, den = _reduce(atoms, num, _times(F[1], detM))
            # `/` divides the coefficients of a monomial denominator and of the numerator in the
            # arithmetic of their types, which could overflow `Int` after narrowing
            lead = MP.nterms(den) == 1 ? 1 // MP.leading_coefficient(den) : big(1) // 1
            G[i, j] = iszero(num) ? zero(Num) : lower(num * lead) / lower(den * lead)
        end
    end
    return simplify ? map(simplify_fractions, G) : G
end

# A variable, a dependent variable such as `x(t)` or an element of a symbolic array, not a
# constant or an expression
function _is_variable(x::SymbolicT)
    SymbolicUtils.issym(x) && return true
    iscall(x) || return false
    op = operation(x)
    return op === getindex ? _is_variable(first(arguments(x))) : SymbolicUtils.issym(op)
end

function _check_variable(s::Num)
    return _is_variable(unwrap(s)) || throw(ArgumentError(lazy"`s` must be a variable, got `$s`"))
end

# `x` exactly. Neither conversion depends on the ambient precision of `BigFloat`.
_rational(x::Real) = Rational{BigInt}(x)
function _rational(x::BigFloat)
    # `x == m * 2^e / sign`
    m, e, sign = Base.decompose(x)
    return ((sign * big(m)) << max(e, 0)) // (big(1) << max(-e, 0))
end

# `q` rounded to the nearest `Float64`, ties to even
function _float64(q::Rational{BigInt})
    n, d = abs(numerator(q)), denominator(q)
    iszero(n) && return 0.0
    iszero(d) && return copysign(Inf, sign(numerator(q)))
    scaled(e) = (n << max(-e, 0), d << max(e, 0))
    # `2^e` is the spacing of the `Float64` values next to `q`
    e = ndigits(n; base = 2) - ndigits(d; base = 2) - 53
    num, den = scaled(e)
    num >= den << 53 && (e += 1)
    e = max(e, -1074)
    x = ldexp(Float64(div(scaled(e)..., RoundNearest)), e)
    return numerator(q) < 0 ? -x : x
end

_complexf64(z::Complex{Rational{BigInt}}) = ComplexF64(_float64(real(z)), _float64(imag(z)))

# The type of the stored polynomials, derived from SymbolicUtils' variables: in DynamicPolynomials
# 0.7 it is not a `DynamicPolynomials.Polynomial`, which is for another variable order
const _Polynomial = MP.polynomial_type(SymbolicUtils.PolyVarT, Rational{BigInt})

# The factors of a denominator, as `polynomial => multiplicity`
const _Factors = Dict{_Polynomial, Int}

# The variables of the polynomials and the subexpressions they stand for, in both directions,
# the fractions of the subexpressions lowered so far, as they can be shared, and their copies
# with exact constants
struct _Atoms
    expressions::Dict{SymbolicUtils.PolyVarT, SymbolicT}
    variables::Dict{SymbolicT, SymbolicUtils.PolyVarT}
    fractions::IdDict{SymbolicT, Tuple{_Polynomial, _Factors}}
    exact::IdDict{SymbolicT, SymbolicT}
end
_Atoms() = _Atoms(Dict(), Dict(), IdDict(), IdDict())

function _atom!(atoms::_Atoms, x::SymbolicT)
    var = SymbolicUtils.basicsymbolic_to_polyvar(atoms.variables, x)
    atoms.expressions[var] = x
    return var
end

# `x` as `(numerator, factors of the denominator)`, with exact coefficients. Anything but
# `+`, `*`, `/` and integer powers becomes a variable of its own, recorded in `atoms`.
function _fraction!(atoms, x::SymbolicT)
    return get!(() -> _node_fraction!(atoms, x), atoms.fractions, x)
end

function _node_fraction!(atoms, x::SymbolicT)
    if SymbolicUtils.isconst(x)
        v = unwrap_const(x)
        v isa Union{AbstractFloat, Rational} && !isfinite(v) &&
            throw(ArgumentError(lazy"the constant $v is not finite"))
        # irrational constants stay symbolic, in the form of `Num(π)`
        v isa AbstractIrrational &&
            return MP.polynomial(big(1) * _atom!(atoms, unwrap(Num(v)))), _Factors()
        c = v isa Integer ? BigInt(v) :
            v isa Union{Rational, AbstractFloat} ? _rational(v) : nothing
        c === nothing && throw(
            ArgumentError(lazy"the constant `$v` of type $(typeof(v)) is not supported")
        )
        return MP.polynomial(c * one(SymbolicUtils.PolyVarT)), _Factors()
    elseif iscall(x)
        op, args = operation(x), arguments(x)
        if op === (+)
            terms = map(a -> _fraction!(atoms, a), args)
            common = mergewith(max, _Factors(), map(last, terms)...)
            return sum(((num, den),) -> _times(num, _expand(common, den)), terms), common
        end
        op === (*) && return _product(map(a -> _fraction!(atoms, a), args))
        op === (/) && return _quotient!(atoms, args[1], args[2])
        if op === (^)
            n = _integer_exponent(args[2])
            n isa Integer && n >= 0 && return _power(_fraction!(atoms, args[1]), n)
            n isa Integer && return _power(_inverse!(atoms, args[1]), -n)
        end
    end
    # putting the variable back can multiply out the constants in `x`, as in
    # `sqrt(c * k)^4 == c^2 * k^2`, which must not round, underflow or wrap around
    y = _map_constants(_exact_constant, x, atoms.exact)
    return MP.polynomial(big(1) * _atom!(atoms, y)), _Factors()
end

# `x` with `f` applied to the constants in its arithmetic and roots, which are what rebuilding
# can multiply out. The arguments of other functions are kept, as they could select a method.
function _map_constants(f, x::SymbolicT, cache::IdDict{SymbolicT, SymbolicT})::SymbolicT
    return get!(() -> _map_node(f, x, cache), cache, x)
end

function _map_node(f, x::SymbolicT, cache)
    if SymbolicUtils.isconst(x)
        v = unwrap_const(x)
        w = f(v)
        return w === v ? x : SymbolicUtils.Const{SymbolicUtils.SymReal}(w)
    end
    iscall(x) || return x
    op, args = operation(x), arguments(x)
    op in (+, -, *, /, ^, inv, abs, sqrt, cbrt, NaNMath.sqrt) || return x
    mapped = SymbolicT[
        op === (^) && i == 2 && SymbolicUtils.isconst(a) ? _exponent(a) :
            _map_constants(f, a, cache) for (i, a) in enumerate(args)
    ]
    all(i -> args[i] === mapped[i], eachindex(mapped)) && return x
    # other operations could evaluate constant arguments in floating point
    op in (+, *, /) || op === (^) && !SymbolicUtils.isconst(mapped[1]) ||
        return SymbolicUtils.term(op, mapped...; type = SymbolicUtils.symtype(x))
    # applying the operation gives the usual form of sums and products
    y = op(mapped...)
    return y isa SymbolicT ? y : SymbolicUtils.Const{SymbolicUtils.SymReal}(y)
end

function _exact_constant(v)
    v isa Integer && return BigInt(v)
    if v isa Union{Rational, AbstractFloat}
        isfinite(v) || throw(ArgumentError(lazy"the constant $v is not finite"))
        return _rational(v)
    end
    v isa Number && !(v isa AbstractIrrational) &&
        throw(ArgumentError(lazy"the constant `$v` of type $(typeof(v)) is not supported"))
    return v
end

_narrow_constant(v) = v isa Union{BigInt, Rational{BigInt}} ? _narrow(v) : v

# Exponents stay small: an integer is an `Int`, and a fraction a `Rational{Int}` if it fits
function _exponent(x::SymbolicT)
    n = _integer_exponent(x)
    v = n === nothing ? _narrow_constant(_exact_constant(unwrap_const(x))) : n
    return SymbolicUtils.Const{SymbolicUtils.SymReal}(v)
end

# If `x` is built from `s` and real constants by `+`, `*`, `/` and integer powers, that is
# if `_fraction!` gives a fraction of polynomials in `s`, bounds on the degrees of its
# numerator and denominator as `(num, den)`, without computing it; otherwise `nothing`.
# Subexpressions can be shared, so each is visited once.
const _Degrees = Union{Nothing, NTuple{2, BigInt}}
function _degrees(x::SymbolicT, s::SymbolicT, cache = IdDict{SymbolicT, _Degrees}())::_Degrees
    return get!(() -> _node_degrees(x, s, cache), cache, x)
end

function _node_degrees(x::SymbolicT, s::SymbolicT, cache)
    isequal(x, s) && return (big(1), big(0))
    SymbolicUtils.isconst(x) &&
        return unwrap_const(x) isa Union{Integer, Rational, AbstractFloat} ? (big(0), big(0)) :
        nothing
    iscall(x) || return nothing
    op, args = operation(x), arguments(x)
    if op === (^)
        # not converted to `Int`: `exact = false` also takes exponents too large for it
        n = unwrap_const(args[2])
        _is_integer(n) || return nothing
        base = _degrees(args[1], s, cache)
        base === nothing && return nothing
        return n >= 0 ? BigInt(n) .* base : -BigInt(n) .* reverse(base)
    end
    op === (+) || op === (*) || op === (/) || return nothing
    terms = map(a -> _degrees(a, s, cache), args)
    any(isnothing, terms) && return nothing
    op === (/) && return terms[1] .+ reverse(terms[2])
    den = sum(last, terms)
    op === (*) && return sum(first, terms), den
    # each numerator of a sum is multiplied by the denominators of the other terms
    return den + maximum(((n, d),) -> n - d, terms), den
end

# Entries whose degree in `s` can exceed this are not evaluated exactly: expanding and
# evaluating them could exhaust time and memory, and exponents beyond `Int` do not fit
const _EXACT_DEGREE_LIMIT = 1000

# `1 / x` as in `_fraction!`, keeping the factors of a product apart so that they can be
# shared with other denominators
function _inverse!(atoms, x::SymbolicT)
    if iscall(x)
        op, args = operation(x), arguments(x)
        op === (*) && return _product(map(a -> _inverse!(atoms, a), args))
        if op === (/)
            _denominator_fraction!(atoms, args[2])
            return _quotient!(atoms, args[2], args[1])
        end
        if op === (^)
            n = _integer_exponent(args[2])
            n isa Integer && n >= 0 && return _power(_inverse!(atoms, args[1]), n)
            n isa Integer && return _power(_denominator_fraction!(atoms, args[1]), -n)
        end
    end
    return _reciprocal(_denominator_fraction!(atoms, x))
end

# `1 / (num / den)`, for `num` not zero
function _reciprocal((num, den))
    MP.isconstant(num) &&
        return _expand(den) * (1 // MP.leading_coefficient(num)), _Factors()
    return _expand(den), _Factors(num => 1)
end

# `x / y`. Denominators which both have, as in `(h + 1) / (h + 2)` for a fraction `h`, are
# cancelled, or nesting such divisions would double the degree each time.
function _quotient!(atoms, x::SymbolicT, y::SymbolicT)
    num, den = _fraction!(atoms, x)
    divisor, divisor_den = _denominator_fraction!(atoms, y)
    shared = intersect(keys(den), keys(divisor_den))
    # also keeps the factors of a product in `y` apart
    isempty(shared) && return _product([(num, den), _inverse!(atoms, y)])
    den, divisor_den = copy(den), copy(divisor_den)
    for p in shared
        k = min(den[p], divisor_den[p])
        for factors in (den, divisor_den)
            factors[p] == k ? delete!(factors, p) : (factors[p] -= k)
        end
    end
    return _product([(num, den), _reciprocal((divisor, divisor_den))])
end

function _denominator_fraction!(atoms, x)
    num, den = _fraction!(atoms, x)
    _vanishes(atoms, num) &&
        throw(ArgumentError(lazy"the denominator `$x` is identically zero"))
    return num, den
end

# The fraction `num / den` after putting back the expressions its variables stand for, which
# can simplify, as in `sqrt(s)^2 == s`, repeated until nothing changes. Identities that
# rebuilding does not apply, such as `exp(s) * exp(-s) == 1`, are not found: no test can
# decide all of them.
function _reduce(atoms, num, den)
    # each pass can expose further terms to cancel, such as one level of nested `sqrt`;
    # nothing guarantees that this ends, so it is bounded
    for _ in 1:_REDUCTION_LIMIT
        (n, nf), (d, df) = map(p -> _fraction!(atoms, SymbolicUtils.from_poly(atoms.expressions, p)), (num, den))
        n, d = _times(n, _expand(df)), _times(d, _expand(nf))
        n == num && d == den && return num, den
        num, den = n, d
    end
    throw(
        ArgumentError(
            "the expressions could not be simplified in $_REDUCTION_LIMIT passes, so it is \
            unknown whether a denominator is identically zero"
        )
    )
end

const _REDUCTION_LIMIT = 100

_vanishes(atoms, p) = iszero(p) || iszero(first(_reduce(atoms, p, one(p))))

_is_integer(n) = n isa Real && isfinite(n) && isinteger(n)

# An integer-valued constant exponent, such as `2//1`, as an `Integer`
function _integer_exponent(x)
    n = unwrap_const(x)
    n isa Union{AbstractFloat, Rational} && !isfinite(n) &&
        throw(ArgumentError(lazy"the constant $n is not finite"))
    _is_integer(n) || return nothing
    -typemax(Int) <= n <= typemax(Int) ||
        throw(ArgumentError(lazy"the exponent `$n` exceeds the polynomial exponent range"))
    return Int(n)
end

function _product(fractions)
    return mapfoldl(first, _times, fractions), mergewith(Base.Checked.checked_add, _Factors(), map(last, fractions)...)
end

function _power((num, den), n)
    return _polynomial_power(num, n), _Factors(p => Base.Checked.checked_mul(n, k) for (p, k) in den)
end

# Exponents are machine integers, which wrap around silently or crash, so their range is checked
# before every product and power
function _times(p, q)
    MP.maxdegree(p) <= typemax(Int) - MP.maxdegree(q) ||
        throw(ArgumentError("the polynomial degree of a product exceeds the exponent range"))
    return p * q
end

function _polynomial_power(p, n)
    if n > 1 && MP.maxdegree(p) > typemax(Int) ÷ n
        throw(ArgumentError(lazy"the polynomial degree exceeds the exponent range for power `$n`"))
    end
    return p^n
end

# The product of the factors in `common` which are not in `den`
function _expand(common, den = _Factors())
    return mapfoldl(
        ((p, k),) -> _polynomial_power(p, k - get(den, p, 0)), _times, common;
        init = MP.polynomial(one(Rational{BigInt}) * one(SymbolicUtils.PolyVarT))
    )
end

# Coefficients are converted back to machine numbers if they fit
function _narrow(v)
    q = isone(denominator(v)) ? numerator(v) : v
    fits = abs(numerator(q)) <= typemax(Int) && denominator(q) <= typemax(Int)
    return fits ? (q isa BigInt ? Int(q) : Rational{Int}(q)) : q
end

# Returns `(d, P)` with `P == d .* X` row-wise, for `X` a matrix of `_fraction!` results, and
# no fractions left in `P`, so that like terms cancel in the determinants.
function _clear_denominators(X::AbstractMatrix)
    d = Vector{_Polynomial}(undef, size(X, 1))
    P = Matrix{_Polynomial}(undef, size(X))
    for i in axes(X, 1)
        fractions = X[i, :]
        common = mergewith(max, _Factors(), map(last, fractions)...)
        d[i] = _expand(common)
        for j in axes(X, 2)
            num, den = fractions[j]
            P[i, j] = _times(num, _expand(common, den))
        end
    end
    return d, P
end

# Neither algorithm divides. Laplace expansion visits up to `2^n` sets of columns, which suits
# symbolic matrices, whose determinants can have as many terms. With at most two variables in
# the leading block, such as `s` and a parameter in an input denominator, determinants have
# polynomially many terms, and Berkowitz's algorithm takes polynomial time.
function _determinant(M::Matrix{_Polynomial}, unit)
    n = size(M, 1)
    variables = Set{SymbolicUtils.PolyVarT}()
    for p in view(M, 1:(n - 1), 1:(n - 1)), term in MP.terms(p)
        for (v, d) in MP.powers(MP.monomial(term))
            d > 0 && push!(variables, v)
        end
    end
    return length(variables) <= 2 ? _berkowitz(M, unit) : _laplace(M, unit)
end

# Zero entries are skipped, so sparse matrices stay cheap.
function _laplace(M::Matrix{_Polynomial}, unit)
    n = size(M, 1)
    memo = Dict{BitSet, _Polynomial}()
    function minor_det(row, cols)
        row > n && return unit
        return get!(memo, cols) do
            total = zero(unit)
            for (k, j) in enumerate(cols)
                iszero(M[row, j]) && continue
                term = _times(M[row, j], minor_det(row + 1, setdiff(cols, j)))
                total += isodd(k) ? term : -term
            end
            total
        end
    end
    return minor_det(1, BitSet(1:n))
end

# The coefficients `c` of the characteristic polynomial of each leading block follow from
# those of the previous one
function _berkowitz(M::Matrix{_Polynomial}, unit)
    total(terms) = foldl(+, terms; init = zero(unit))
    dot(a, b) = total(_times(x, y) for (x, y) in zip(a, b) if !iszero(x) && !iszero(y))
    c = [unit]
    for k in axes(M, 1)
        r = 1:(k - 1)
        v = M[r, k]
        t = [unit, -M[k, k]]
        for i in r
            push!(t, -dot(view(M, k, r), v))
            i < k - 1 && (v = _Polynomial[dot(view(M, j, r), v) for j in r])
        end
        c = _Polynomial[total(_times(t[i - j + 1], c[j]) for j in 1:min(i, k)) for i in 1:(k + 1)]
    end
    return isodd(size(M, 1)) ? -c[end] : c[end]
end

"""
    frequency_response(G, s, ωs; exact = true)

Evaluate the transfer function matrix `G` (see [`transfer_function`](@ref)) at `s = im*ω`
for every angular frequency `ω` in `ωs`. Returns an `Array{ComplexF64, 3}` of size
`(ny, nu, length(ωs))`.

Each entry of `G` which is a fraction of polynomials in `s`, as those of the result of
`transfer_function` are for numeric parameters, is evaluated in exact rational arithmetic,
with `ω` and the constants in the entry taken as the rationals they represent, and rounded
to `ComplexF64` once. An irrational `ω`, such as `π`, is rounded to `Float64` first. Such an
entry is built from `s` and integer, rational and floating-point constants by `+`, `*`, `/`
and integer powers. The expanded polynomials can cancel to far fewer digits than `Float64`
holds, for example near a lightly damped resonance. This takes tens of microseconds per
entry and frequency for a system with six states. An `ArgumentError` is thrown for an entry
whose degree in `s` can exceed 1000, counting the exponents as written, such as `s^1e30`, and
multiplying together the denominators of the terms of a sum, also equal ones.

The other entries, for example a delay `exp(-s)`, are evaluated in floating-point arithmetic,
with a function generated once by [`build_function`](@ref) and called with
`ComplexF64(0, ω)`, where `ω` is rounded to the nearest `Float64`. With `exact = false` all
entries are evaluated this way, as written, without expanding them.

With `exact = true`, the constants of these entries keep their types: `BigInt`,
`Rational{BigInt}` and `BigFloat` constants make the arithmetic around them `BigFloat`, with a
precision of at least 256 bits, and other constants, such as a `Rational{Int}`, are rounded by
Julia's promotion to `Float64`. With `exact = false`, `BigInt`, rational and `BigFloat`
constants are rounded to `Float64`, except in exponents and in the arguments of other
functions. Before Julia 1.12, the precision is not raised: an `ArgumentError` is thrown
instead if it is below 256 bits and such constants remain. Neither is exact, and rounding can leave no correct digits, or give `NaN`, close to
a pole.

For a grid of many frequencies, `exact = false` is tens of times faster than the exact
evaluation; for a few frequencies, generating the function dominates and the exact evaluation
can be as fast or faster. With `exact = false`, expanded coefficients can also overflow or
underflow Float64 away from resonance.

`s` must be a variable, as for `transfer_function`, and the only variable in `G`: substitute
numeric values for all parameters first, otherwise an `ArgumentError` is thrown. `substitute` folds the constants in the arithmetic
of the values, so machine integers can wrap around and floating-point numbers round. To
keep the exact evaluation, substitute `Rational{BigInt}` values, such as
`Rational{BigInt}(0.1)`. With `exact = true`, an `ArgumentError` is thrown for an infinite
or `NaN` frequency, and for an infinite or `NaN` constant or a denominator which expands to
zero in an entry which is evaluated exactly. At a pole on the grid the entry is not finite (it contains `Inf`
or `NaN`). A common factor of numerator and denominator which vanishes on the grid also
gives `NaN`.

# Examples

```jldoctest
julia> using Symbolics

julia> @variables s T;

julia> G = transfer_function(fill(-1/T, 1, 1), [1/T], [1], 0, s);

julia> frequency_response(substitute(G, Dict(T => 2)), s, [0.5, 1.0])
1×1×2 Array{ComplexF64, 3}:
[:, :, 1] =
 0.5 - 0.5im

[:, :, 2] =
 0.2 - 0.4im
```
"""
function frequency_response(
        G::AbstractMatrix{Num}, s::Num, ωs::AbstractVector{<:Real}; exact::Bool = true
    )
    _check_variable(s)
    free = Set{SymbolicT}()
    # numbered from 1, whatever the axes and the type of `G`
    entries = Num[]
    for g in G
        get_variables!(free, g)
        push!(entries, g)
    end
    delete!(free, unwrap(s))
    isempty(free) || throw(
        ArgumentError(
            "`G` contains variables other than `$s`: $(join(free, ", ")). \
            `substitute` their values first."
        )
    )
    exact && !all(ω -> isfinite(_number(ω)), ωs) &&
        throw(ArgumentError("`exact = true` needs finite frequencies, got $ωs"))
    cache = IdDict{SymbolicT, _Degrees}()
    degrees = map(g -> _degrees(unwrap(g), unwrap(s), cache), entries)
    rational = map(!isnothing, degrees)
    response = Array{ComplexF64}(undef, size(G)..., length(ωs))
    columns = reshape(response, length(entries), length(ωs))

    exactly = findall(r -> exact && r, rational)
    for i in exactly
        # the entry is not printed, which takes space exponential in the depth of shared terms
        maximum(degrees[i]) <= _EXACT_DEGREE_LIMIT || throw(
            ArgumentError(
                "the entry `G[$(join(Tuple(CartesianIndices(G)[i]), ", "))]` can have a degree \
                up to $(maximum(degrees[i])) in `$s`, above the $_EXACT_DEGREE_LIMIT of the exact \
                evaluation; pass `exact = false`"
            )
        )
    end
    if !isempty(exactly)
        # Cancellation in the expanded polynomials can leave far fewer correct digits than
        # `ComplexF64` has.
        atoms = _Atoms()
        x = _atom!(atoms, unwrap(s))
        coefficients = map(entries[exactly]) do g
            num, den = _fraction!(atoms, unwrap(g))
            map(p -> _coefficients(p, x), (num, _expand(den)))
        end
        for (k, grid_value) in enumerate(ωs)
            ω = _number(grid_value)
            # an irrational frequency, such as `π`, has no exact rational value
            q = _rational(ω isa AbstractIrrational ? Float64(ω) : ω)
            for (i, fraction) in zip(exactly, coefficients)
                num, den = map(c -> _horner(c, q), fraction)
                columns[i, k] = iszero(den) ? _complexf64(num) / 0 : _complexf64(num / den)
            end
        end
    end

    generated = findall(r -> !(exact && r), rational)
    if !isempty(generated)
        fs = entries[generated]
        if !exact
            # `BigInt`, rational and `BigFloat` constants would make the generated function
            # compute in `BigFloat`, which is slow
            converted = IdDict{SymbolicT, SymbolicT}()
            fs = map(g -> Num(_float_constants(unwrap(g), unwrap(s), converted)), fs)
        end
        # NaNMath functions do not accept complex arguments. Without `cse`, the size of the
        # code can be exponential in the depth of shared subexpressions.
        _, evaluate! = build_function(
            fs, s; expression = Val{false}, nanmath = false, cse = true
        )
        function evaluate()
            for (k, ω) in enumerate(ωs)
                # `ComplexF64(0, ω)` would round a rational `ω` with the ambient precision of
                # `BigFloat`
                evaluate!(view(columns, generated, k), ComplexF64(0, _frequency(_number(ω))))
            end
            return
        end
        # With `exact = true` the constants are not rounded before they are used, which could
        # cancel a genuine pole. `BigInt`, rational and `BigFloat` constants make the arithmetic
        # around them `BigFloat`, whose precision is only raised, so the default is left alone.
        # Before Julia 1.12, `setprecision` changes it for all tasks, so it is not called.
        if precision(BigFloat) >= 256
            evaluate()
        elseif VERSION >= v"1.12"
            setprecision(evaluate, BigFloat, 256)
        else
            seen = Base.IdSet{SymbolicT}()
            any(g -> _has_wide_constant(unwrap(g), seen), fs) && throw(
                ArgumentError(
                    "the constants of `G` need a `BigFloat` precision of at least 256 bits \
                    before Julia 1.12"
                )
            )
            evaluate()
        end
    end
    return response
end

# `substitute` leaves a grid of numbers as a `Vector{Num}`
_number(ω::Real) = ω
function _number(ω::Num)
    x = unwrap(ω)
    # the form of `Num(π)`
    iscall(x) && operation(x) === identity && (x = only(arguments(x)))
    v = unwrap_const(x)
    v isa Real && !(v isa SymbolicT) ||
        throw(ArgumentError(lazy"the frequency `$ω` is not a number"))
    return v
end

# Whether `x` contains a constant which makes arithmetic with a `ComplexF64` use `BigFloat`
function _has_wide_constant(x::SymbolicT, seen)
    SymbolicUtils.isconst(x) &&
        return unwrap_const(x) isa Union{BigInt, Rational{BigInt}, BigFloat}
    (!iscall(x) || x in seen) && return false
    push!(seen, x)
    return any(a -> _has_wide_constant(a, seen), arguments(x))
end

# `ω` rounded to `Float64`, independently of the precision of `BigFloat`
function _frequency(ω::Real)
    # also keeps the sign of zero and non-finite values
    ω isa Union{Float16, Float32, Float64, AbstractIrrational, BigFloat} && return Float64(ω)
    return isfinite(ω) ? _float64(_rational(ω)) : Float64(ω)
end

# `x` with the `BigInt`, rational and `BigFloat` constants of its arithmetic as `Float64`.
# Exponents, where the type selects the power operation and rounding changes the value, and
# arguments of other functions, where it could change the method called, are kept.
# Subexpressions can be shared, so each is visited once.
function _float_constants(x::SymbolicT, s::SymbolicT, cache = IdDict{SymbolicT, SymbolicT}())::SymbolicT
    return get!(() -> _convert_node(x, s, cache), cache, x)
end

function _convert_node(x::SymbolicT, s::SymbolicT, cache)
    isequal(x, s) && return x
    if SymbolicUtils.isconst(x)
        v = unwrap_const(x)
        v isa Union{BigInt, Rational, BigFloat} || return x
        y = v isa Rational ? _float64(Rational{BigInt}(v)) : Float64(v)
        return SymbolicUtils.Const{SymbolicUtils.SymReal}(y)
    end
    iscall(x) || return x
    op, args = operation(x), arguments(x)
    op === (+) || op === (*) || op === (/) || op === (^) || return x
    converted = SymbolicT[
        op === (^) && i == 2 ? a : _float_constants(a, s, cache) for (i, a) in enumerate(args)
    ]
    all(i -> args[i] === converted[i], eachindex(converted)) && return x
    # not `maketerm`, which simplifies: `(y - a) / (y - b)` would become 1 if `a` and `b` round
    # to the same number, also where `y - a` is zero
    return SymbolicUtils.term(op, converted...; type = SymbolicUtils.symtype(x))
end

# The coefficients of `p`, a polynomial in `x` alone, in increasing degree
function _coefficients(p, x)
    c = zeros(Rational{BigInt}, MP.maxdegree(p) + 1)
    for term in MP.terms(p)
        c[MP.degree(MP.monomial(term), x) + 1] = MP.coefficient(term)
    end
    return c
end

# The polynomial with coefficients `c` at `s = im*ω`, by Horner's rule
function _horner(c, ω)
    re, im = zero(ω), zero(ω)
    for k in reverse(eachindex(c))
        re, im = c[k] - im * ω, re * ω
    end
    return complex(re, im)
end
