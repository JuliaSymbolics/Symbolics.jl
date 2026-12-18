"""
$(TYPEDEF)

The Fourier transform with respect to `t`, evaluated at the frequency `ω`, as an unevaluated
operator. `FourierTransform(t => ω)(f)` builds the term ``\\mathcal{F}[f](ω)`` as a
`Complex{Num}`, in the same way that [`Differential`](@ref) builds a derivative term;
[`expand_transforms`](@ref) applies the transform rules to it, and [`fourier`](@ref) does
both in one call.

The `convention` keyword selects the definition:

  - `:angular` (the default): ``F(ω) = ∫ f(t)\\, e^{-iωt}\\, dt``.
  - `:ordinary`: ``F(ν) = ∫ f(t)\\, e^{-2πiνt}\\, dt``, with ``ν`` in cycles per unit of `t`.
  - `:unitary`: ``F(ω) = (2π)^{-1/2} ∫ f(t)\\, e^{-iωt}\\, dt``.

Each is the two-sided [`LaplaceTransform`](@ref) at ``s = iω`` (``s = 2πiν`` for `:ordinary`),
times ``(2π)^{-1/2}`` for `:unitary`, and the two share their rules.

`t` must be a real symbolic variable. The evaluation point `ω` must be real, free of `t`
and free of operator terms such as derivatives, integrals and other transforms.

The term is opaque to `substitute`, as `Differential` is to plain `substitute`: substitution
replaces a whole transform term but does not enter it. A derivative of a transform term stays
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
    """`:angular`, `:ordinary` or `:unitary`."""
    convention::Symbol
end

"""
$(TYPEDEF)

The inverse Fourier transform with respect to `ω`, evaluated at `t`, as an unevaluated
operator: `InverseFourierTransform(ω => t)(F)`. For each `convention` of
[`FourierTransform`](@ref) it is the inverse of the forward transform:

  - `:angular`: ``f(t) = (2π)^{-1} ∫ F(ω)\\, e^{iωt}\\, dω``.
  - `:ordinary`: ``f(t) = ∫ F(ν)\\, e^{2πiνt}\\, dν``.
  - `:unitary`: ``f(t) = (2π)^{-1/2} ∫ F(ω)\\, e^{iωt}\\, dω``.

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
    """`:angular`, `:ordinary` or `:unitary`."""
    convention::Symbol
end

const FourierOperator = Union{FourierTransform, InverseFourierTransform}

_isreal_symbolic(x::SymbolicT) = symtype(x) <: Real

function _fourier_operator(::Type{T}, (var, point)::Pair, convention) where {T}
    convention in (:angular, :ordinary, :unitary) ||
        throw(ArgumentError("Unknown Fourier convention `$(repr(convention))`. Use `:angular`, `:ordinary` or `:unitary`."))
    var = unwrap(var)
    var isa SymbolicT && issym(var) && _isreal_symbolic(var) ||
        throw(ArgumentError("The integration variable of a Fourier transform must be a real symbolic variable, got `$var`."))
    point = unwrap(point)
    point isa SymbolicT || (point = Const{VartypeT}(point))
    _isreal_symbolic(point) && !_depends_on(point, var) ||
        throw(ArgumentError("The evaluation point `$point` of a Fourier transform must be real, and free of `$var` and of operator terms."))
    return T(var, point, convention)
end
FourierTransform(p::Pair; convention = :angular) = _fourier_operator(FourierTransform, p, convention)
InverseFourierTransform(p::Pair; convention = :angular) = _fourier_operator(InverseFourierTransform, p, convention)

_transform_term(op::FourierOperator, x::SymbolicT) =
    Complex{Num}(Term{VartypeT}(op, SArgsT((x,)); type = Complex{Real}, shape = SymbolicUtils.ShapeVecT()))
(op::FourierOperator)(x::Num) = _transform_term(op, unwrap(x))
# the transform is linear over the complex numbers, so the integrand is always real-typed
(op::FourierOperator)(x::Complex{Num}) = _iszero(unwrap(imag(x))) ? op(real(x)) : op(real(x)) + im * op(imag(x))
(op::FourierOperator)(x::SymbolicT) = op(_transform_input(x))
# rejecting numbers keeps generated code from returning a symbolic term for a numeric input
(op::FourierOperator)(x::Number) = throw(ArgumentError("`$op` applies to symbolic expressions; for a constant `c`, use `$op(Num(c))` or `fourier(c, ...)`."))
SymbolicUtils.isbinop(::FourierOperator) = false

for T in (:FourierTransform, :InverseFourierTransform)
    @eval function Base.show(io::IO, op::$T)
        print(io, $(string(T)), "(", op.var, " => ", op.point)
        op.convention === :angular || print(io, "; convention = ", repr(op.convention))
        return print(io, ")")
    end
    @eval Base.isequal(a::$T, b::$T) = isequal(a.var, b.var) && isequal(a.point, b.point) && a.convention === b.convention
    @eval Base.:(==)(a::$T, b::$T) = isequal(a, b)
    @eval Base.hash(op::$T, h::UInt) = hash(op.convention, hash(op.point, hash(op.var, hash($T, h))))
end

is_fourier_term(x) = x isa SymbolicT && iscall(x) && operation(x) isa FourierOperator

# Whether `ex` may depend on `x`. Anything applied by an operation other than a function (a
# derivative, an integral, a transform) counts as depending on `x`, since its dependence is
# not tracked here.
function _depends_on(ex::SymbolicT, x::SymbolicT)
    isequal(ex, x) && return true
    return iscall(ex) && _depends_on(ex, x, Base.IdSet{SymbolicT}())
end
# `seen` holds the nodes already searched: one that depended on `x` would have ended the search
function _depends_on(ex::SymbolicT, x::SymbolicT, seen)
    isequal(ex, x) && return true
    iscall(ex) && !(ex in seen) || return false
    push!(seen, ex)
    f = operation(ex)
    f isa Function || f isa SymbolicT || return true
    return any(a -> _depends_on(a, x, seen), arguments(ex))
end

# `(c, d)` with `u = c*x + d` and `c`, `d` free of `x`, or `nothing`. Only sums, products and
# quotients by factors free of `x` are accepted, so that `u` is affine by construction.
function _affine_parts(u::SymbolicT, x::SymbolicT)
    isequal(u, x) && return Num(1), Num(0)
    _depends_on(u, x) || return Num(0), Num(u)
    if isadd(u)
        parts = map(a -> _affine_parts(a, x), arguments(u))
        any(isnothing, parts) && return nothing
        return sum(first, parts), sum(last, parts)
    elseif ismul(u)
        args = arguments(u)
        i = findall(a -> _depends_on(a, x), args)
        length(i) == 1 || return nothing
        cd = _affine_parts(args[only(i)], x)
        cd === nothing && return nothing
        coeff = prod(Num, args[j] for j in eachindex(args) if j != only(i))
        return coeff * cd[1], coeff * cd[2]
    elseif isdiv(u)
        num, den = arguments(u)
        _depends_on(den, x) && return nothing
        cd = _affine_parts(num, x)
        cd === nothing && return nothing
        return cd[1] / Num(den), cd[2] / Num(den)
    end
    return nothing
end

# The transform is ∝ ∫ g(x) exp(iβkx) dx, evaluated at k: the two-sided Laplace kernel
# e^{-κkx} at κ = -iβ. This is β/π for `:ordinary`, whose phases are kept in units of π, and
# β otherwise.
_kernel_beta(op::FourierOperator) = -_kernel_sign(op) * (op.convention === :ordinary ? 2 : 1)
_at(op::T, point) where {T <: FourierOperator} = T(op.var, unwrap(point), op.convention)

_transform_type(::FourierOperator) = Complex{Num}
# Beyond linearity there are the convolution theorem, the shift and scale rules of a symbolic
# function of an affine argument, and the table of pairs for everything else. The exponential
# shift of the Laplace rules, e^{at} g(t) ↔ G(s - a), would move ω to ω + ia, off the real
# axis, since the integrand is real.
function _rules(op::FourierOperator, g::SymbolicT, facts)
    if is_convolution_term(g) && isequal(operation(g).var, op.var)
        F, G = map(a -> _transform(op, a, facts), arguments(g))
        FG = _times(op, real(F), G) + im * _times(op, imag(F), G)
        return _times(op, _convolution_factor(op), FG)
    end
    iscall(g) && operation(g) isa SymbolicT && return _transform_affine(op, g, facts)
    return something(_transform_pair(op, g, facts), _transform_term(op, g))
end

# Numeric constants are widened to `BigInt` and `BigFloat` while the shift rule computes, so
# that no fixed-width arithmetic wraps around or underflows. `_narrow` converts the results
# back: integers that fit become `Int`, and floats become `Float64` (unless the input had
# `BigFloat`s), or `NaN` if that would overflow, round a nonzero value to zero or, unless
# `subnormal`, underflow.
# The indices of an element `arr[i]` are not arithmetic constants and keep their type. Each
# shared subexpression is mapped once.
function _mapconsts(f, ex, cache = IdDict{SymbolicT, SymbolicT}())
    walk(z::SymbolicT) = get!(cache, z) do
        SymbolicUtils.isconst(z) && return Const{VartypeT}(f(unwrap_const(z)))
        iscall(z) || return z
        args = arguments(z)
        keep = operation(z) === getindex ? 2 : lastindex(args) + 1
        newargs = SymbolicT[i < keep ? walk(a) : a for (i, a) in enumerate(args)]
        all(i -> newargs[i] === args[i], eachindex(args)) && return z
        return maketerm(SymbolicT, operation(z), newargs, metadata(z))
    end
    return walk(unwrap(ex))
end
_widen(v) = v isa Union{Rational, Integer, AbstractFloat} && !(v isa Bool) ? big(v) : v
function _narrow(v, keepbig = false, subnormal = false)
    v isa BigInt && typemin(Int) <= v <= typemax(Int) && return Int(v)
    v isa Rational{BigInt} && _narrow(numerator(v)) isa Int && _narrow(denominator(v)) isa Int && return Rational{Int}(v)
    (v isa BigFloat && !keepbig) || return v
    x = Float64(v)
    return isfinite(x) && (subnormal || !issubnormal(x)) && iszero(x) == iszero(v) ? x : NaN
end
# `query` does not see the coefficients of sums and products, and `_mapconsts` does
_anyconst(pred, ex) = (found = Ref(false); _mapconsts(v -> (found[] |= pred(v); v), ex); found[])
_hasbigfloat(ex) = _anyconst(v -> v isa BigFloat, ex)
_nonfinite(ex) = _anyconst(v -> v isa Number && !isfinite(v), ex)
# a finite float as the binary rational it represents
_exact(v) = v isa AbstractFloat && isfinite(v) ? Rational{BigInt}(v) : _widen(v)
# e^{iθ} for a rational θ, or e^{iπθ} if `halfturns`, in `BigFloat`, with each component
# accurate to far below a Float64 ulp of it. e^{iπθ} is reduced exactly to a residual of at most
# a quarter turn about a multiple of a quarter turn. e^{iθ} cannot be reduced exactly, so it is
# evaluated with enough bits for the size of θ and for a component near zero (by the bound
# |θ - mπ/2| > (mq)^-8 for θ = p/q, from π's irrationality measure).
function _cis_exact(θ, halfturns)
    if halfturns
        n = round(BigInt, 2θ)
        return im^mod(n, 4) * setprecision(() -> cis(big(π) * (θ - n // 2)), BigFloat, 256)
    end
    bits = 256 + 8 * (ndigits(numerator(θ); base = 2) + ndigits(denominator(θ); base = 2))
    return setprecision(() -> cis(BigFloat(θ)), BigFloat, bits)
end

# The multiplier e^{κkd/c} = e^{-iβkd/c} of the shift rule (see `_affine_rule`) for
# `h(u)`, `u = c x + d`, or `nothing` where it cannot be lowered exactly. `c` and `d` are
# recomputed from the exact values of the constants and must be rational, and the evaluation
# point `k` must be a number: the phase is then evaluated by `_cis_exact`. Generated code
# could round a symbolic phase by more than a turn, in a product such as `3k` or `τk`, or in
# `cos(k)` itself for a rational or large integer `k`.
function _shift_multiplier(op::FourierOperator, u, _, narrow)
    c, d = unwrap.(_affine_parts(_mapconsts(_exact, u), op.var))
    _iszero(d) && return 1
    c, d = unwrap_const(c), unwrap_const(d)
    c isa Union{Integer, Rational} && d isa Union{Integer, Rational} || return nothing
    coeff = -_kernel_beta(op) * d // c
    halfturns = op.convention === :ordinary
    k = unwrap_const(_mapconsts(_exact, op.point))
    k isa Union{Integer, Rational} || return nothing
    z = _cis_exact(coeff * k, halfturns)
    zr, zi = narrow(real(z)), narrow(imag(z))
    return isnan(zr) || isnan(zi) ? nothing : Complex{Num}(zr, zi)
end
# The table's results are closed forms evaluated in floating point anyway, so their shifts also
# apply at a symbolic frequency or shift, where the phase is left in `cos` and `sin`.
function _pair_multiplier(op::FourierOperator, u, dc, narrow)
    exact = _shift_multiplier(op, u, dc, narrow)
    exact === nothing || return exact
    β = _kernel_beta(op) * (op.convention === :ordinary ? Num(π) : 1)
    # a rounded phase constant this large would be off by more than about 1e-8 rad
    θ = _mapconsts(v -> (r = narrow(v); v isa BigFloat && r != v && abs(r) > 2^26 ? NaN : r), -β * Num(_mapconsts(_widen, op.point)) * dc)
    return _nonfinite(θ) ? nothing : Complex{Num}(cos(Num(θ)), sin(Num(θ)))
end

function _expand_transforms(ex::SymbolicT, facts, cache = IdDict{SymbolicT, SymbolicT}())::SymbolicT
    iscall(ex) || return ex
    return get!(() -> _expand_transforms_call(ex, facts, cache), cache, ex)
end

function _expand_transforms_call(ex::SymbolicT, facts, cache)::SymbolicT
    f = operation(ex)
    args = arguments(ex)
    f isa FourierOperator && return ex
    f isa LaplaceOperator && return unwrap(_transform(f, _expand_transforms(only(args), facts, cache), facts))
    if (f === real || f === imag) && is_fourier_term(only(args))
        z = only(args)
        return unwrap(f(_transform(operation(z), _expand_transforms(only(arguments(z)), facts, cache), facts)))
    end
    newargs = map(a -> _expand_transforms(a, facts, cache), args)
    f isa Convolution && return _convolve_exact(f, newargs...)
    all(i -> newargs[i] === args[i], eachindex(args)) && return ex
    return maketerm(SymbolicT, f, newargs, metadata(ex))
end

"""
    expand_transforms(ex; assume = [])

Apply the Fourier transform rules to every [`FourierTransform`](@ref) and
[`Symbolics.InverseFourierTransform`](@ref) term in `ex`, innermost first. This is to
transforms what [`expand_derivatives`](@ref) is to `Differential`. The rules are:

  - linearity: sums, and factors that are provably free of the integration variable;
  - shift, scaling and reversal of a symbolic function, ``f(ct + d)``, with `c` a finite
    nonzero real number, or a symbol whose sign is proven as described below, and `d` real
    and free of `t`: ``e^{iωd/c} F(ω/c) / |c|`` in the angular convention. A shift
    (``d ≠ 0``) of a symbolic function is applied only when its phase is exact: `c` and `d`
    rational (floats count as the binary rationals they are) and the evaluation point a
    number, so that the phase is evaluated exactly. At a symbolic frequency a shift such as
    ``f(t - 1)`` stays unevaluated, since generated code could round its phase by more than a
    turn (``cos(ω)`` of a rational or large integer ``ω`` already does);
  - the table of transform pairs of decaying signals listed in the manual, such as
    `rect(t / T)` and `exp(-a * t) * heaviside(t)`, and their shifts and scalings. Their
    results are closed forms evaluated in floating point, so a shift applies at a symbolic
    frequency too;
  - the convolution theorem, for a [`Symbolics.Convolution`](@ref) term in the integration
    variable, whose own closed forms (see [`convolve`](@ref)) are applied first.

`LaplaceTransform` and `InverseLaplaceTransform` terms follow the rules described under
[`laplace`](@ref) and [`inverse_laplace`](@ref).

A pair is used only when its condition, such as `a > 0`, is proven: `a` is a positive
number or `π`, or `assume` contains `a > 0` (or `a > c` for a number `c >= 0`), or `a` is a
product, quotient, power or square root of proven positive factors. Each `assume` entry must
have that form. A term no rule applies to, or whose condition is not proven, stays
unevaluated, so the result is exact. `ex` may be a `Num`, a `Complex{Num}` or an array of
them.
"""
expand_transforms(ex::Num; assume = []) = Num(_expand_transforms(unwrap(ex), _positive_facts(assume)))
expand_transforms(ex::Complex{Num}; assume = []) = Complex{Num}(expand_transforms(real(ex); assume), expand_transforms(imag(ex); assume))
expand_transforms(ex::AbstractArray; assume = []) = map(x -> expand_transforms(x; assume), ex)
expand_transforms(ex; assume = []) = ex

_transform_input(ex::Union{Num, Complex{Num}}) = ex
_transform_input(ex::Real) = Num(ex)
_transform_input(ex::Complex) = Complex{Num}(ex)
_transform_input(ex::SymbolicT) = symtype(ex) <: Complex ? Complex{Num}(ex) : Num(ex)

"""
    fourier(ex, t => ω; convention = :angular, assume = [])

The Fourier transform of `ex` with respect to `t`, as a function of `ω`:
`expand_transforms(FourierTransform(t => ω; convention)(ex); assume)`, where a numeric `ex` is first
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
function fourier(ex, p::Pair; convention = :angular, assume = [])
    ex isa AbstractArray && return map(x -> fourier(x, p; convention, assume), ex)
    return expand_transforms(FourierTransform(p; convention)(_transform_input(ex)); assume)
end

"""
    inverse_fourier(F, ω => t; convention = :angular, assume = [])

The inverse Fourier transform of `F` with respect to `ω`, as a function of `t`, under the
same `convention` as [`fourier`](@ref):
`expand_transforms(Symbolics.InverseFourierTransform(ω => t; convention)(F); assume)`, with a numeric
`F` first converted to `Num`.
"""
function inverse_fourier(ex, p::Pair; convention = :angular, assume = [])
    ex isa AbstractArray && return map(x -> inverse_fourier(x, p; convention, assume), ex)
    return expand_transforms(InverseFourierTransform(p; convention)(_transform_input(ex)); assume)
end
