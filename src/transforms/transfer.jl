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
without division, so the cost and the size of the result can grow exponentially with `nx`
for dense symbolic `A`.

Arithmetic on constants is exact, with floating-point constants taken as the rationals they
represent, so `0.1` becomes `3602879701896397//36028797018963968`. Coefficients are never
rounded, because rounding the expanded polynomials can move or create poles and zeros.
They are returned as `Int` or `Rational{Int}` if they fit, and as `BigInt` or
`Rational{BigInt}` otherwise. An `ArgumentError` is thrown for infinite and `NaN`
constants, including rational ones such as `1//0`, and for denominators which expand to
zero, such as `(s + 1)^2 - s^2 - 2s - 1`. Constants inside other functions, such as `sin`, are left as given.
Integer powers must have exponents and resulting polynomial degrees that fit in `Int`.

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
    atoms = Bijections.Bijection{SymbolicUtils.PolyVarT, SymbolicT}()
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
    narrow(p) = Num(
        SymbolicUtils.from_poly(
            atoms,
            MP.polynomial(
                SymbolicUtils.PolyCoeffT[_narrow(c) for c in MP.coefficients(p)],
                MP.monomials(p)
            )
        )
    )
    G = Matrix{Num}(undef, ny, nu)
    for j in 1:nu
        M, AB, detM = denominator_matrix(j:j)
        for i in 1:ny
            F, CD = _clear_denominators([Cf[i:i, :] Df[i:i, j:j]])
            bordered = _Polynomial[M AB[:, nx + 1]; -CD[:, 1:nx] CD[1, nx + 1]]
            num = _determinant(bordered, o)
            den = _times(F[1], detM)
            # `/` divides the coefficients of a monomial denominator and of the numerator in the
            # arithmetic of their types, which could overflow `Int` after narrowing
            lead = MP.nterms(den) == 1 ? 1 // MP.leading_coefficient(den) : big(1) // 1
            G[i, j] = iszero(num) ? zero(Num) : narrow(num * lead) / narrow(den * lead)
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

# `x` as `(numerator, factors of the denominator)`, with exact coefficients. Anything but
# `+`, `*`, `/` and integer powers becomes a variable of its own, recorded in `atoms`.
function _fraction!(atoms, x::SymbolicT)
    if SymbolicUtils.isconst(x)
        v = unwrap_const(x)
        v isa Union{AbstractFloat, Rational} && !isfinite(v) &&
            throw(ArgumentError(lazy"the constant $v is not finite"))
        c = v isa Integer ? BigInt(v) :
            v isa Union{Rational, AbstractFloat} ? _rational(v) : nothing
        c === nothing || return MP.polynomial(c * one(SymbolicUtils.PolyVarT)), _Factors()
    elseif iscall(x)
        op, args = operation(x), arguments(x)
        if op === (+)
            terms = map(a -> _fraction!(atoms, a), args)
            common = mergewith(max, _Factors(), map(last, terms)...)
            return sum(((num, den),) -> _times(num, _expand(common, den)), terms), common
        end
        op === (*) && return _product(map(a -> _fraction!(atoms, a), args))
        op === (/) && return _product([_fraction!(atoms, args[1]), _inverse!(atoms, args[2])])
        if op === (^)
            n = _integer_exponent(args[2])
            n isa Integer && n >= 0 && return _power(_fraction!(atoms, args[1]), n)
            n isa Integer && return _power(_inverse!(atoms, args[1]), -n)
        end
    end
    var = SymbolicUtils.basicsymbolic_to_polyvar(Bijections.active_inv(atoms), x)
    return MP.polynomial(big(1) * var), _Factors()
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
        op === (/) &&
            return _product([_denominator_fraction!(atoms, args[2]), _inverse!(atoms, args[1])])
        if op === (^)
            n = _integer_exponent(args[2])
            n isa Integer && n >= 0 && return _power(_inverse!(atoms, args[1]), n)
            n isa Integer && return _power(_denominator_fraction!(atoms, args[1]), -n)
        end
    end
    num, den = _denominator_fraction!(atoms, x)
    MP.isconstant(num) &&
        return _expand(den) * (1 // MP.leading_coefficient(num)), _Factors()
    return _expand(den), _Factors(num => 1)
end

function _denominator_fraction!(atoms, x)
    num, den = _fraction!(atoms, x)
    _vanishes(atoms, num) &&
        throw(ArgumentError(lazy"the denominator `$x` is identically zero"))
    return num, den
end

# Whether `p` is zero, also after putting back the expressions its variables stand for, which
# can simplify, as in `sqrt(s)^2 == s`. Identities that rebuilding does not apply, such as
# `exp(s) * exp(-s) == 1`, are not found: no test can decide all of them.
function _vanishes(atoms, p)
    # rebuilding and expanding can expose further terms to cancel; bounded in case it cycles
    for _ in 1:4
        iszero(p) && return true
        rebuilt = SymbolicUtils.from_poly(atoms, p)
        q = first(_fraction!(atoms, rebuilt))
        q == p && return false
        p = q
    end
    return iszero(p)
end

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

# Division-free Laplace expansion, memoised on the set of remaining columns. Zero entries
# are skipped, so sparse matrices stay cheap.
function _determinant(M::Matrix{_Polynomial}, unit)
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

The other entries, for example a delay `exp(-s)`, are evaluated in `ComplexF64` arithmetic,
with a function generated once by [`build_function`](@ref) and called with
`ComplexF64(0, ω)`. With `exact = false` all entries are evaluated this way, as written,
without expanding them. In the entries evaluated this way, `BigInt`, rational and `BigFloat`
constants are rounded to `Float64`, except in exponents and in the arguments of other
functions, whose types are kept and can promote the arithmetic around them: a `BigInt`,
rational or `BigFloat` constant there can make the result depend on the precision of
`BigFloat`. For a grid of many frequencies this is tens of times faster than the exact
evaluation; for a few frequencies, generating the function dominates and the exact evaluation
can be as fast or faster. The cancellation can leave no correct digits, or give `NaN`, close
to a resonance. With `exact = false`, expanded coefficients can also overflow or underflow
Float64 away from resonance.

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
    for g in G
        get_variables!(free, g)
    end
    delete!(free, unwrap(s))
    isempty(free) || throw(
        ArgumentError(
            "`G` contains variables other than `$s`: $(join(free, ", ")). \
            `substitute` their values first."
        )
    )
    exact && !all(isfinite, ωs) &&
        throw(ArgumentError("`exact = true` needs finite frequencies, got $ωs"))
    # `vec` numbers the entries from 1, whatever the axes of `G`
    entries = collect(Num, vec(G))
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
        atoms = Bijections.Bijection{SymbolicUtils.PolyVarT, SymbolicT}()
        x = SymbolicUtils.basicsymbolic_to_polyvar(Bijections.active_inv(atoms), unwrap(s))
        coefficients = map(entries[exactly]) do g
            num, den = _fraction!(atoms, unwrap(g))
            map(p -> _coefficients(p, x), (num, _expand(den)))
        end
        for (k, ω) in enumerate(ωs)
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
        # `BigInt`, rational and `BigFloat` constants would make the generated function
        # compute in `BigFloat`, rounded to the ambient precision
        converted = IdDict{SymbolicT, SymbolicT}()
        fs = map(i -> Num(_float_constants(unwrap(entries[i]), unwrap(s), converted)), generated)
        # NaNMath functions do not accept complex arguments
        _, evaluate! = build_function(fs, s; expression = Val{false}, nanmath = false)
        for (k, ω) in enumerate(ωs)
            evaluate!(view(columns, generated, k), ComplexF64(0, ω))
        end
    end
    return response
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
    return maketerm(SymbolicT, op, converted, metadata(x))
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
