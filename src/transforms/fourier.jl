"""
The convention of a [`FourierTransform`](@ref) and of its inverse:

  - `FourierConvention.Angular` (the default): ``F(ω) = ∫ f(t)\\, e^{-iωt}\\, dt``.
  - `FourierConvention.Ordinary`: ``F(ν) = ∫ f(t)\\, e^{-2πiνt}\\, dt``, with ``ν`` in cycles
    per unit of `t`.
  - `FourierConvention.Unitary`: ``F(ω) = (2π)^{-1/2} ∫ f(t)\\, e^{-iωt}\\, dt``.
"""
EnumX.@enumx FourierConvention Angular Ordinary Unitary

"""
$(TYPEDEF)

The Fourier transform with respect to `t`, evaluated at the frequency `ω`, as an unevaluated
operator. `FourierTransform(t => ω)(f)` builds the term ``\\mathcal{F}[f](ω)`` as a
`Complex{Num}`, in the same way that [`Differential`](@ref) builds a derivative term;
[`expand_transforms`](@ref) applies the transform rules to it, and [`fourier`](@ref) does
both in one call.

The `convention` keyword, a [`FourierConvention`](@ref), selects the definition; the default
is `FourierConvention.Angular`, ``F(ω) = ∫ f(t)\\, e^{-iωt}\\, dt``.

`t` must be a real symbolic variable. The evaluation point `ω` must be real, free of `t`
and free of operator terms such as derivatives, integrals and other transforms.

The term is opaque to `substitute`, as `Differential` is to plain `substitute`: substitution
replaces a whole transform term but does not enter it (use `Symbolics.unwrap(F(f))` as the
key). A derivative of a transform term stays
unevaluated.

# Fields
$(FIELDS)

# Examples

```julia
julia> @variables t ω;

julia> @syms f(t);

julia> FourierTransform(t => ω)(f(t))
FourierTransform(t => ω)(f(t))
```
"""
struct FourierTransform <: Operator
    """The integration (time) variable."""
    var::SymbolicT
    """The frequency at which the transform is evaluated."""
    point::SymbolicT
    """The [`FourierConvention`](@ref)."""
    convention::FourierConvention.T
end

"""
$(TYPEDEF)

The inverse Fourier transform with respect to `ω`, evaluated at `t`, as an unevaluated
operator: `InverseFourierTransform(ω => t)(F)`. For each [`FourierConvention`](@ref) it is the
inverse of the forward transform:

  - `FourierConvention.Angular`: ``f(t) = (2π)^{-1} ∫ F(ω)\\, e^{iωt}\\, dω``.
  - `FourierConvention.Ordinary`: ``f(t) = ∫ F(ν)\\, e^{2πiνt}\\, dν``.
  - `FourierConvention.Unitary`: ``f(t) = (2π)^{-1/2} ∫ F(ω)\\, e^{iωt}\\, dω``.

It follows the same rules and restrictions as `FourierTransform`, with `ω` the integration
variable and `t` the evaluation point. [`inverse_fourier`](@ref) applies and expands it.

# Fields
$(FIELDS)
"""
struct InverseFourierTransform <: Operator
    """The integration (frequency) variable."""
    var::SymbolicT
    """The time at which the inverse transform is evaluated."""
    point::SymbolicT
    """The [`FourierConvention`](@ref)."""
    convention::FourierConvention.T
end

const FourierOperator = Union{FourierTransform, InverseFourierTransform}

_isreal_symbolic(x::SymbolicT) = symtype(x) <: Real

# Whether `ex` may depend on `x`. Anything applied by an operation other than a function (a
# derivative, an integral, a transform) counts as depending on `x`, since its dependence is
# not tracked here. `TransformExpander` caches the same check across calls.
_depends_on(ex::SymbolicT, x::SymbolicT) = SU.query(Base.Fix2(_dependence_node, x), ex)
_dependence_node(z::SymbolicT, x::SymbolicT) = isequal(z, x) || iscall(z) && !(operation(z) isa Union{Function, SymbolicT})

function _fourier_operator(::Type{T}, (var, point)::Pair, convention::FourierConvention.T) where {T}
    var = unwrap(var)
    var isa SymbolicT && issym(var) && _isreal_symbolic(var) ||
        throw(ArgumentError(lazy"The integration variable of a Fourier transform must be a real symbolic variable, got `$var`."))
    point = unwrap(point)
    point isa SymbolicT || (point = Const{VartypeT}(point))
    _isreal_symbolic(point) && !_depends_on(point, var) ||
        throw(ArgumentError(lazy"The evaluation point `$point` of a Fourier transform must be real, and free of `$var` and of operator terms."))
    return T(var, point, convention)
end
FourierTransform(p::Pair; convention::FourierConvention.T = FourierConvention.Angular) = _fourier_operator(FourierTransform, p, convention)
InverseFourierTransform(p::Pair; convention::FourierConvention.T = FourierConvention.Angular) = _fourier_operator(InverseFourierTransform, p, convention)

SU.promote_symtype(::FourierOperator, ::SU.TypeT) = Complex{Real}
function SU.promote_shape(op::FourierOperator, @nospecialize(sh::SU.ShapeT))
    SU.is_array_shape(sh) && throw(ArgumentError(lazy"`$op` applies to scalars, got an expression of shape $sh."))
    return SU.ShapeVecT()
end

_transform_symbolic(op::FourierOperator, x::SymbolicT) =
    STerm(op, SArgsT((x,)); type = SU.promote_symtype(op, symtype(x)), shape = SU.promote_shape(op, SU.shape(x)))
_transform_term(op::FourierOperator, x::SymbolicT) = Complex{Num}(_transform_symbolic(op, x))
(op::FourierOperator)(x::Num) = _transform_term(op, unwrap(x))
# the transform is linear over the complex numbers, so the integrand is always real-typed
(op::FourierOperator)(x::Complex{Num}) = _iszero(unwrap(imag(x))) ? op(real(x)) : op(real(x)) + im * op(imag(x))
(op::FourierOperator)(x::SymbolicT) = op(_transform_input(x))
# rejecting numbers keeps generated code from returning a symbolic term for a numeric input
(op::FourierOperator)(x::Number) = throw(ArgumentError(lazy"`$op` applies to symbolic expressions; for a constant `c`, use `$op(Num(c))` or `fourier(c, ...)`."))
SymbolicUtils.isbinop(::FourierOperator) = false

for T in (:FourierTransform, :InverseFourierTransform)
    @eval function Base.show(io::IO, op::$T)
        print(io, $(string(T)), "(", op.var, " => ", op.point)
        op.convention === FourierConvention.Angular || print(io, "; convention = FourierConvention.", op.convention)
        return print(io, ")")
    end
    @eval Base.isequal(a::$T, b::$T) = isequal(a.var, b.var) && isequal(a.point, b.point) && a.convention === b.convention
    @eval Base.:(==)(a::$T, b::$T) = isequal(a, b)
    @eval Base.hash(op::$T, h::UInt) = hash(op.convention, hash(op.point, hash(op.var, hash($T, h))))
end

is_fourier_term(x) = x isa SymbolicT && iscall(x) && operation(x) isa FourierOperator

# The real and imaginary parts of a transform
const ComplexPartsT = Tuple{SymbolicT, SymbolicT}
# `(c, d)` with `u = c*x + d`, or `nothing`
const AffinePartsT = Union{Nothing, Tuple{SymbolicT, SymbolicT}}

"""
$(TYPEDEF)

The workhorse of [`expand_transforms`](@ref): `TransformExpander()(ex)` is
`expand_transforms(ex)`. It caches every intermediate result, so that each subexpression is
processed once however often it is shared, and the work is linear in the number of distinct
subexpressions. Several calls to the same expander share the caches, which helps when the
expressions share subexpressions, for example the transforms of many expressions in one
variable at one frequency:

```julia
te = Symbolics.TransformExpander()
F = FourierTransform(t => ω)
results = [te(F(ex)) for ex in exs]
```

It expands the terms of every transform operator, or with `TransformExpander(; operators = T)`
only those of operators of type `T`, such as `FourierTransform`; the others stay unevaluated.

The caches compare expressions by identity (`===`): `isequal(2.0t, big(2.0) * t)` holds, but
the rules treat the two differently.

# Fields
$(FIELDS)
"""
Base.@kwdef struct TransformExpander
    """The operator types to expand; terms of other operators stay unevaluated."""
    operators::Type = Any
    """Subexpressions with their transform terms expanded."""
    expanded::IdDict{SymbolicT, SymbolicT} = IdDict{SymbolicT, SymbolicT}()
    """The real and imaginary parts of `op(g)` with the rules applied, by `(op, g)`."""
    transformed::IdDict{Tuple{FourierOperator, SymbolicT}, ComplexPartsT} = IdDict{Tuple{FourierOperator, SymbolicT}, ComplexPartsT}()
    """The `query` cache of the dependence check, by `x`."""
    depends::IdDict{SymbolicT, SU.QueryCacheT{VartypeT}} = IdDict{SymbolicT, SU.QueryCacheT{VartypeT}}()
    """`(c, d)` with `u = c*x + d` and `c`, `d` free of `x`, or `nothing`, by `(u, x)`."""
    affine::IdDict{Tuple{SymbolicT, SymbolicT}, AffinePartsT} = IdDict{Tuple{SymbolicT, SymbolicT}, AffinePartsT}()
    """Whether a subexpression holds a `BigFloat` constant."""
    hasbigfloat::IdDict{SymbolicT, Bool} = IdDict{SymbolicT, Bool}()
    """Subexpressions with their numeric constants widened to `BigInt` and `BigFloat`."""
    widened::IdDict{SymbolicT, SymbolicT} = IdDict{SymbolicT, SymbolicT}()
    """Subexpressions with their numeric constants converted to exact rationals."""
    exact::IdDict{SymbolicT, SymbolicT} = IdDict{SymbolicT, SymbolicT}()
end

(te::TransformExpander)(ex::Num) = Num(_expand_transforms(te, unwrap(ex)))
(te::TransformExpander)(ex::Complex{Num}) = Complex{Num}(te(real(ex)), te(imag(ex)))
(te::TransformExpander)(ex::AbstractArray) = map(te, ex)
(te::TransformExpander)(ex) = ex

# `_depends_on(ex, x)`, with the answers for every subexpression cached per `x`: `query` would
# walk each subexpression again for every enclosing one the rules ask about.
function _depends_on(te::TransformExpander, ex::SymbolicT, x::SymbolicT)
    cache = get!(() -> SU.QueryCacheT{VartypeT}(), te.depends, x)
    return SU.query(Base.Fix2(_dependence_node, x), ex; cache)
end

# The index of the only element of `args` that depends on `x`, or 0
function _only_dependent(te::TransformExpander, args, x::SymbolicT)
    i = 0
    for (j, a) in enumerate(args)
        _depends_on(te, a, x) || continue
        i == 0 || return 0
        i = j
    end
    return i
end

# Only sums, products and quotients by factors free of `x` are accepted, so that `u` is affine
# by construction.
function _affine_parts(te::TransformExpander, u::SymbolicT, x::SymbolicT)::AffinePartsT
    isequal(u, x) && return COMMON_ONE, COMMON_ZERO
    _depends_on(te, u, x) || return COMMON_ZERO, u
    return get!(() -> _affine_parts_call(te, u, x), te.affine, (u, x))
end

function _affine_parts_call(te::TransformExpander, u::SymbolicT, x::SymbolicT)::AffinePartsT
    if isadd(u)
        cs, ds = SArgsT(), SArgsT()
        for a in arguments(u)
            cd = _affine_parts(te, a, x)
            cd === nothing && return nothing
            push!(cs, cd[1])
            push!(ds, cd[2])
        end
        return SU.add_worker(VartypeT, cs), SU.add_worker(VartypeT, ds)
    elseif ismul(u)
        args = arguments(u)
        i = _only_dependent(te, args, x)
        i == 0 && return nothing
        cd = _affine_parts(te, args[i], x)
        cd === nothing && return nothing
        factors = SArgsT()
        for j in eachindex(args)
            j == i || push!(factors, args[j])
        end
        coeff = SU.mul_worker(VartypeT, factors)
        return coeff * cd[1], coeff * cd[2]
    elseif isdiv(u)
        num, den = arguments(u)
        _depends_on(te, den, x) && return nothing
        cd = _affine_parts(te, num, x)
        cd === nothing && return nothing
        return cd[1] / den, cd[2] / den
    end
    return nothing
end

# The transform is ∝ ∫ g(x) exp(iβkx) dx, evaluated at k. This is β/π for `Ordinary`, whose
# phases are kept in units of π, and β otherwise.
function _kernel_beta(op::FourierOperator)
    β = op.convention === FourierConvention.Ordinary ? -2 : -1
    return op isa FourierTransform ? β : -β
end
_at(op::T, point::SymbolicT) where {T <: FourierOperator} = T(op.var, point, op.convention)

_term_parts(op::FourierOperator, g::SymbolicT) = (z = _transform_symbolic(op, g); (real(z), imag(z)))

function _transform(te::TransformExpander, op::FourierOperator, g::SymbolicT)::ComplexPartsT
    _iszero(g) && return COMMON_ZERO, COMMON_ZERO
    if !_depends_on(te, g, op.var)
        re, im = _term_parts(op, COMMON_ONE)
        return g * re, g * im
    end
    return get!(() -> _transform_call(te, op, g), te.transformed, (op, g))
end

function _transform_call(te::TransformExpander, op::FourierOperator, g::SymbolicT)::ComplexPartsT
    x = op.var
    if isadd(g)
        res, ims = SArgsT(), SArgsT()
        for a in arguments(g)
            re, im = _transform(te, op, a)
            push!(res, re)
            push!(ims, im)
        end
        return SU.add_worker(VartypeT, res), SU.add_worker(VartypeT, ims)
    elseif ismul(g)
        coeff, rest = SArgsT(), SArgsT()
        for a in arguments(g)
            push!(_depends_on(te, a, x) ? rest : coeff, a)
        end
        isempty(coeff) && return _term_parts(op, g)
        c = SU.mul_worker(VartypeT, coeff)
        re, im = _transform(te, op, length(rest) == 1 ? only(rest) : SU.mul_worker(VartypeT, rest))
        return c * re, c * im
    elseif isdiv(g)
        num, den = arguments(g)
        _depends_on(te, den, x) && return _term_parts(op, g)
        re, im = _transform(te, op, num)
        return re / den, im / den
    elseif iscall(g) && operation(g) isa SymbolicT
        return _transform_affine(te, op, g)
    end
    return _term_parts(op, g)
end

# Numeric constants are widened to `BigInt` and `BigFloat` while the shift rule computes, so
# that no fixed-width arithmetic wraps around or underflows. `_narrow` converts the results
# back: integers that fit become `Int`, and floats become `Float64` (unless the input had
# `BigFloat`s), or `NaN` if that would overflow, underflow or round a nonzero value to zero.
# Only the arithmetic is mapped: the arguments of any other call, such as the index of
# `arr[i]` or of a typed function, keep their type. Each shared subexpression is mapped once.
function _mapconsts(f::F, ex::SymbolicT, cache::IdDict{SymbolicT, SymbolicT}) where {F}
    SU.isconst(ex) && return Const{VartypeT}(f(unwrap_const(ex)))
    isadd(ex) || ismul(ex) || isdiv(ex) || ispow(ex) || return ex
    cached = get(cache, ex, nothing)
    cached === nothing || return cached
    args = arguments(ex)
    newargs = args
    for i in eachindex(args)
        a = _mapconsts(f, args[i], cache)
        a === args[i] && continue
        newargs === args && (newargs = copy(args))
        newargs[i] = a
    end
    return cache[ex] = newargs === args ? ex : maketerm(SymbolicT, operation(ex), newargs, metadata(ex))
end
function _widen_const(@nospecialize(v))
    v isa Int && return BigInt(v)
    v isa Float64 && return BigFloat(v)
    v isa Bool && return v
    return v isa Union{Rational, Integer, AbstractFloat} ? big(v) : v
end
function _narrow(@nospecialize(v), keepbig::Bool)
    if v isa BigInt
        return typemin(Int) <= v <= typemax(Int) ? Int(v) : v
    elseif v isa Rational{BigInt}
        fits = typemin(Int) <= numerator(v) <= typemax(Int) && denominator(v) <= typemax(Int)
        return fits ? Rational{Int}(v) : v
    elseif v isa BigFloat && !keepbig
        x = Float64(v)
        return isfinite(x) && !issubnormal(x) && iszero(x) == iszero(v) ? x : NaN
    end
    return v
end
# Like `_narrow`, but `NaN` if a `BigFloat` would be rounded
_narrow_exact(@nospecialize(v), keepbig::Bool) =
    v isa BigFloat && !keepbig && Float64(v) != v ? NaN : _narrow(v, keepbig)
# an exact number, which rounding would merge with its neighbours
_isexact(@nospecialize(v)) = v isa Union{Integer, Rational}
# `query` does not see the coefficients of sums and products, and `arguments` does
function _anyconst(pred::F, ex::SymbolicT, cache::IdDict{SymbolicT, Bool}) where {F}
    SU.isconst(ex) && return pred(unwrap_const(ex))
    iscall(ex) || return false
    cached = get(cache, ex, nothing)
    cached === nothing || return cached
    args = arguments(ex)
    found = false
    for i in (operation(ex) === getindex ? (1:1) : eachindex(args))
        found = _anyconst(pred, args[i], cache)
        found && break
    end
    return cache[ex] = found
end
_isbigfloat(@nospecialize(v)) = v isa BigFloat
_isnonfinite(@nospecialize(v)) = v isa Number && !isfinite(v)
_hasbigfloat(te::TransformExpander, ex::SymbolicT) = _anyconst(_isbigfloat, ex, te.hasbigfloat)
_nonfinite(ex::SymbolicT) = _anyconst(_isnonfinite, ex, IdDict{SymbolicT, Bool}())
# a finite float as the binary rational it represents
function _exact(@nospecialize(v))
    v isa Float64 && return isfinite(v) ? Rational{BigInt}(v) : _widen_const(v)
    return v isa AbstractFloat && isfinite(v) ? Rational{BigInt}(v) : _widen_const(v)
end
# `_cis_exact` crashes Julia on a rational infinity such as `1//0`
_finite_rational(@nospecialize(v)) = v isa Integer || v isa Rational && isfinite(v)
# e^{iθ} for a rational θ in radians, or, if `halfturns`, e^{iπθ} for θ in half turns (the
# units of the phases of `Ordinary`), in `BigFloat`, with each component accurate to far below
# a Float64 ulp of it. In half turns θ is reduced exactly, to a residual of at most a quarter
# turn about a multiple of a quarter turn, before `cispi`: `cispi` of θ itself would round a
# large θ first. In radians θ cannot be reduced exactly, so `cis` is evaluated with enough bits
# for the size of θ and for a component near zero (by the bound |θ - mπ/2| > (mq)^-8 for
# θ = p/q, from π's irrationality measure).
function _cis_exact(θ, halfturns::Bool)
    if halfturns
        n = round(BigInt, 2θ)
        return im^mod(n, 4) * setprecision(() -> cispi(BigFloat(θ - n // 2)), BigFloat, 256)
    end
    bits = 256 + 8 * (ndigits(numerator(θ); base = 2) + ndigits(denominator(θ); base = 2))
    return setprecision(() -> cis(BigFloat(θ)), BigFloat, bits)
end

# The multiplier e^{-iβkd/c} / |c| of the shift rule for `h(u)`, `u = c x + d`, where `scale`
# is 1/|c|, or `nothing` where it cannot be lowered. The product is formed before narrowing,
# so that it cannot underflow afterwards. `c` and `d` are recomputed from the exact values of the
# constants and must be rational, and the evaluation point `k` must be a number: the phase is
# then evaluated by `_cis_exact`. Generated code could round a symbolic phase by more than a
# turn, in a product such as `3k` or `τk`, or in `cos(k)` itself for a rational or large
# integer `k`.
function _shift_multiplier(te::TransformExpander, op::FourierOperator, u::SymbolicT, scale, narrow)
    cd = _affine_parts(te, _mapconsts(_exact, u, te.exact), op.var)
    cd === nothing && return nothing
    c, d = cd
    if _iszero(d)
        s = narrow(scale)
        return isfinite(s) ? s : nothing
    end
    c, d = unwrap_const(c), unwrap_const(d)
    _finite_rational(c) && _finite_rational(d) || return nothing
    coeff = -_kernel_beta(op) * d // c
    k = unwrap_const(_mapconsts(_exact, op.point, te.exact))
    _finite_rational(k) || return nothing
    z = _cis_exact(coeff * k, op.convention === FourierConvention.Ordinary) * scale
    zr, zi = narrow(real(z)), narrow(imag(z))
    return isnan(zr) || isnan(zi) ? nothing : Complex{Num}(zr, zi)
end

# h(c x + d) ↔ e^{-iβkd/c} H(k/c) / |c|, for a symbolic function `h` of one argument
# depending on `x`, with `c` a finite nonzero real number and `d` real.
function _transform_affine(te::TransformExpander, op::FourierOperator, g::SymbolicT)::ComplexPartsT
    x = op.var
    args = arguments(g)
    i = _only_dependent(te, args, x)
    i == 0 && return _term_parts(op, g)
    cd = _affine_parts(te, _mapconsts(_widen_const, args[i], te.widened), x)
    cd === nothing && return _term_parts(op, g)
    c, d = cd
    SU.isconst(c) && unwrap_const(c) isa Real && isfinite(unwrap_const(c)) &&
        !iszero(unwrap_const(c)) && _isreal_symbolic(d) || return _term_parts(op, g)
    (isone(unwrap_const(c)) && _iszero(d)) && return _term_parts(op, g)
    ic = (c = unwrap_const(c)) isa Integer ? 1 // c : inv(c)
    keepbig = _hasbigfloat(te, g) || _hasbigfloat(te, op.point)
    narrow = Base.Fix2(_narrow, keepbig)
    # rounding an exact frequency would merge it with others, so then the point must be exact
    narrow_point = _anyconst(_isexact, op.point, IdDict{SymbolicT, Bool}()) ?
        Base.Fix2(_narrow_exact, keepbig) : narrow
    point = _mapconsts(narrow_point, _mapconsts(_widen_const, op.point, te.widened) * ic, IdDict{SymbolicT, SymbolicT}())
    multiplier = _shift_multiplier(te, op, args[i], abs(ic), narrow)
    # a float that cannot represent the point or multiplier would make the result wrong
    (multiplier === nothing || _nonfinite(point)) && return _term_parts(op, g)
    newargs = copy(args)
    newargs[i] = x
    h = maketerm(SymbolicT, operation(g), newargs, metadata(g))
    z = multiplier * _transform_term(_at(op, point), h)
    return unwrap(real(z)), unwrap(imag(z))
end

function _expand_transforms(te::TransformExpander, ex::SymbolicT)::SymbolicT
    iscall(ex) || return ex
    return get!(() -> _expand_transforms_call(te, ex), te.expanded, ex)
end

function _expand_transforms_call(te::TransformExpander, ex::SymbolicT)::SymbolicT
    f = operation(ex)
    args = arguments(ex)
    if (f === real || f === imag) && is_fourier_term(only(args)) && operation(only(args)) isa te.operators
        z = only(args)
        re, im = _transform(te, operation(z), _expand_transforms(te, only(arguments(z))))
        return f === real ? re : im
    end
    newargs = args
    for (i, a) in enumerate(args)
        b = _expand_transforms(te, a)
        b === a && continue
        newargs === args && (newargs = copy(args))
        newargs[i] = b
    end
    return newargs === args ? ex : maketerm(SymbolicT, f, newargs, metadata(ex))
end

"""
    expand_transforms(ex; operators = Any)

Apply the Fourier transform rules to every [`FourierTransform`](@ref) and
[`Symbolics.InverseFourierTransform`](@ref) term in `ex`, innermost first. This is to
transforms what [`expand_derivatives`](@ref) is to `Differential`. The rules are:

  - linearity: sums, and factors that are provably free of the integration variable;
  - shift, scaling and reversal of a symbolic function, ``f(ct + d)``, with `c` a finite
    nonzero real number (not a symbol) and `d` real and free of `t`:
    ``e^{iωd/c} F(ω/c) / |c|`` in the angular convention. A shift (``d ≠ 0``) is applied only
    when its phase is exact: `c` and `d` rational (floats count as the binary rationals they
    are) and the evaluation point a number, so that the phase is evaluated exactly. At a
    symbolic frequency a shift such as ``f(t - 1)`` stays unevaluated, since generated code
    could round its phase by more than a turn (``cos(ω)`` of a rational or large integer ``ω``
    already does).

A term no rule applies to stays unevaluated, so the result is exact. Only the terms of
operators of type `operators` are expanded, for example `operators = FourierTransform` leaves
the inverse transforms unevaluated. `ex` may be a `Num`, a `Complex{Num}` or an array of them.
To share the work between calls, use a [`Symbolics.TransformExpander`](@ref).
"""
expand_transforms(ex; operators::Type = Any) = TransformExpander(; operators)(ex)

_transform_input(ex::Union{Num, Complex{Num}}) = ex
_transform_input(ex::Real) = Num(ex)
_transform_input(ex::Complex) = Complex{Num}(ex)
_transform_input(ex::SymbolicT) = symtype(ex) <: Complex ? Complex{Num}(ex) : Num(ex)

_apply_transform(op::FourierOperator, ex::AbstractArray, te) = map(x -> _apply_transform(op, x, te), ex)
_apply_transform(op::FourierOperator, ex, te) = te(op(_transform_input(ex)))

"""
    fourier(ex, t => ω; convention = FourierConvention.Angular)

The Fourier transform of `ex` with respect to `t`, as a function of `ω`:
`expand_transforms(FourierTransform(t => ω; convention)(ex))`, where a numeric `ex` is first
converted to `Num` (the operator itself takes only symbolic arguments). The result is a
`Complex{Num}` in which any part no rule applies to stays an unevaluated
[`FourierTransform`](@ref) term. An array is transformed elementwise.

# Examples

```julia
julia> @variables t ω;

julia> @syms f(t);

julia> fourier(3f(t), t => ω)
3real(FourierTransform(t => ω)(f(t))) + 3im*imag(FourierTransform(t => ω)(f(t)))

julia> fourier(f(2t), t => ω)
(1//2)*real(FourierTransform(t => (1//2)*ω)(f(t))) + (1//2)*im*imag(FourierTransform(t => (1//2)*ω)(f(t)))
```
"""
fourier(ex, p::Pair; convention::FourierConvention.T = FourierConvention.Angular) =
    _apply_transform(FourierTransform(p; convention), ex, TransformExpander())

"""
    inverse_fourier(F, ω => t; convention = FourierConvention.Angular)

The inverse Fourier transform of `F` with respect to `ω`, as a function of `t`, under the
same `convention` as [`fourier`](@ref):
`expand_transforms(Symbolics.InverseFourierTransform(ω => t; convention)(F))`, with a numeric
`F` first converted to `Num`.
"""
inverse_fourier(ex, p::Pair; convention::FourierConvention.T = FourierConvention.Angular) =
    _apply_transform(InverseFourierTransform(p; convention), ex, TransformExpander())
