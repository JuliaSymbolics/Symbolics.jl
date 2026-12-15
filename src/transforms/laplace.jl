"""
$(TYPEDEF)

The Laplace transform with respect to `t`, evaluated at `s`, as an unevaluated operator.
`LaplaceTransform(t => s)(f)` builds the term ``\\mathcal{L}[f](s)``, in the same way that
[`FourierTransform`](@ref) and [`Differential`](@ref) build theirs; [`expand_transforms`](@ref)
applies the transform rules to it, and `laplace(f, t => s)` does both in one call.

  - one-sided (the default): ``F(s) = ∫_0^∞ f(t)\\, e^{-st}\\, dt``, the transform
    `laplace(expr, f, t, F, s)` computes;
  - two-sided (`twosided = true`): ``F(s) = ∫_{-∞}^{∞} f(t)\\, e^{-st}\\, dt``. On the
    imaginary axis, ``s = iω``, it is the Fourier transform `FourierTransform(t => ω)`.

Results are transforms in their region of convergence, stated without its conditions, as for
`laplace`. `t` must be a real symbolic variable. The evaluation point `s` must be real, free of
`t` and free of operator terms such as derivatives, integrals and other transforms.

# Fields
$(FIELDS)

# Examples

```julia
julia> @variables t s;

julia> @syms f(t);

julia> LaplaceTransform(t => s)(f(t))
LaplaceTransform(t => s)(f(t))

julia> LaplaceTransform(t => s; twosided = true)(f(t))
LaplaceTransform(t => s; twosided = true)(f(t))
```
"""
struct LaplaceTransform <: Operator
    """The integration (time) variable."""
    var::SymbolicT
    """The point `s` at which the transform is evaluated."""
    point::SymbolicT
    """Whether the integral runs over the whole real line rather than from 0."""
    twosided::Bool
end

"""
$(TYPEDEF)

The inverse Laplace transform with respect to `s`, evaluated at `t`, as an unevaluated
operator: `InverseLaplaceTransform(s => t)(F)`. It is the inverse of
[`LaplaceTransform`](@ref) with the same `twosided` flag; the one-sided inverse gives ``f(t)``
for ``t > 0``, as `inverse_laplace` does. `inverse_laplace(F, s => t)` applies and expands it.

# Fields
$(FIELDS)
"""
struct InverseLaplaceTransform <: Operator
    """The integration (frequency) variable."""
    var::SymbolicT
    """The time at which the inverse transform is evaluated."""
    point::SymbolicT
    """Whether this inverts the two-sided transform."""
    twosided::Bool
end

const LaplaceOperator = Union{LaplaceTransform, InverseLaplaceTransform}
const TransformOperator = Union{FourierOperator, LaplaceOperator}
is_transform_term(x) = x isa SymbolicT && iscall(x) && operation(x) isa TransformOperator

function _laplace_operator(::Type{T}, (var, point)::Pair, twosided::Bool) where {T}
    var = unwrap(var)
    var isa SymbolicT && issym(var) && _isreal_symbolic(var) ||
        throw(ArgumentError("The integration variable of a Laplace transform must be a real symbolic variable, got `$var`."))
    point = unwrap(point)
    point isa SymbolicT || (point = Const{VartypeT}(point))
    _isreal_symbolic(point) && !_depends_on(point, var) ||
        throw(ArgumentError("The evaluation point `$point` of a Laplace transform must be real, and free of `$var` and of operator terms."))
    return T(var, point, twosided)
end
LaplaceTransform(p::Pair; twosided = false) = _laplace_operator(LaplaceTransform, p, twosided)
InverseLaplaceTransform(p::Pair; twosided = false) = _laplace_operator(InverseLaplaceTransform, p, twosided)

_transform_term(op::LaplaceOperator, x::SymbolicT) =
    Num(Term{VartypeT}(op, SArgsT((x,)); type = Real, shape = SymbolicUtils.ShapeVecT()))
(op::LaplaceOperator)(x::Num) = _transform_term(op, unwrap(x))
(op::LaplaceOperator)(x::Complex{Num}) = _iszero(unwrap(imag(x))) ? op(real(x)) : op(real(x)) + im * op(imag(x))
(op::LaplaceOperator)(x::SymbolicT) = op(_transform_input(x))
(op::LaplaceOperator)(x::Number) = throw(ArgumentError("`$op` applies to symbolic expressions; for a constant `c`, use `$op(Num(c))`."))
SymbolicUtils.isbinop(::LaplaceOperator) = false

for T in (:LaplaceTransform, :InverseLaplaceTransform)
    @eval function Base.show(io::IO, op::$T)
        print(io, $(string(T)), "(", op.var, " => ", op.point)
        op.twosided && print(io, "; twosided = true")
        return print(io, ")")
    end
    @eval Base.isequal(a::$T, b::$T) = isequal(a.var, b.var) && isequal(a.point, b.point) && a.twosided === b.twosided
    @eval Base.:(==)(a::$T, b::$T) = isequal(a, b)
    @eval Base.hash(op::$T, h::UInt) = hash(op.twosided, hash(op.point, hash(op.var, hash($T, h))))
end

_at(op::T, point) where {T <: LaplaceOperator} = T(op.var, unwrap(point), op.twosided)
# `exp(Num(0))` would be the float `1.0`
_exp(x::Num) = _iszero(unwrap(x)) ? 1 : exp(x)

# Whether `ex` contains an application of something other than a plain function, such as a
# symbolic function `f(t)`, a derivative or a transform, which the rule tables do not handle.
_has_opaque_call(ex::SymbolicT) = SU.query(z -> iscall(z) && !(operation(z) isa Function), ex)

# Every transform here is ∝ ∫ g(x) e^{-κkx} dx, evaluated at k, with κ = ±1 for the Laplace
# transform and its inverse. The Fourier transform is the two-sided Laplace transform at s = iω
# (s = 2πiν for `:ordinary`), so its κ is ±i (±2πi), and `:unitary` only adds a constant
# factor; the rules below are written once for all of them.
_kernel_sign(op::TransformOperator) = op isa Union{FourierTransform, LaplaceTransform} ? 1 : -1
_onesided(op::TransformOperator) = op isa LaplaceOperator && !op.twosided
_transform_type(::LaplaceOperator) = Num

# `f()` at no less than the default `BigFloat` precision, so that a lower ambient precision
# cannot change a result. `setprecision` is global before Julia 1.11, so it is entered only
# when the ambient precision is lower.
_at_default_precision(f) = precision(BigFloat) >= 256 ? f() : setprecision(f, BigFloat, 256)

# `f(xs...)` with integers and rationals widened, then narrowed, since arithmetic on narrowed
# constants such as a table's `n!` or a shifted evaluation point can wrap around in `Int`. A
# float outside the normal `Float64` range stays wide.
function _exactly(f, xs...)
    keepbig = any(_hasbigfloat, xs)
    narrow = v -> (w = _narrow(v, keepbig); w isa Float64 && isnan(w) ? v : w)
    return _at_default_precision() do
        y = f(map(x -> Num(_mapconsts(v -> v isa AbstractFloat ? v : _widen(v), x)), xs)...)
        Num(_mapconsts(narrow, y))
    end
end
# a constant factor times a transform
_times(::LaplaceOperator, c, F) = _exactly(*, c, F)
_times(::FourierOperator, c, F) = Complex{Num}(_exactly(*, c, real(F)), _exactly(*, c, imag(F)))

# linearity: sums, and factors free of the integration variable; `_rules` does the rest.
# `facts` are the expressions assumed positive, which only the table of pairs and the Fourier
# rules use.
function _transform(op::TransformOperator, g::SymbolicT, facts = ())
    x = op.var
    _iszero(g) && return zero(_transform_type(op))
    # one-sided, ∫_0^∞ e^{-st} dt = 1/s; otherwise 1 has no transform
    if !_depends_on(g, x)
        return op isa LaplaceTransform && _onesided(op) ? Num(g) / Num(op.point) : Num(g) * _transform_term(op, Const{VartypeT}(1))
    elseif isadd(g)
        return sum(a -> _transform(op, a, facts), arguments(g))
    elseif ismul(g)
        coeff = filter(a -> !_depends_on(a, x), arguments(g))
        isempty(coeff) || return _times(op, prod(Num, coeff), _transform(op, unwrap(prod(Num, filter(a -> _depends_on(a, x), arguments(g)))), facts))
    elseif isdiv(g)
        num, den = arguments(g)
        _depends_on(den, x) || return _transform(op, num, facts) / Num(den)
    end
    return _rules(op, g, facts)
end

# h(c x + d) ↔ e^{κkd/c} H(k/c) / |c|, for a symbolic function `h` of one argument depending
# on `x`, with `c` a finite nonzero real number, or for the Fourier transform a symbol whose
# sign `facts` prove (also for a Laplace entry of the table of pairs), and `d` real; `lower`
# gives e^{κkd/c}. One-sided, the forward rule needs c > 0 and d = 0, and the inverse rule
# c > 0.
function _transform_affine(op::TransformOperator, g::SymbolicT, facts = ())
    args = arguments(g)
    i = findall(a -> _depends_on(a, op.var), args)
    length(i) == 1 || return _transform_term(op, g)
    newargs = collect(SymbolicT, args)
    newargs[only(i)] = op.var
    h = maketerm(SymbolicT, operation(g), newargs, metadata(g))
    transformed = _affine_rule(op, g, args[only(i)], op′ -> _transform_term(op′, h), _shift_multiplier, facts)
    return something(transformed, _transform_term(op, g))
end

# The rule above for `g = h(u)`, where `base(op′)` is the transform `H` of `h` at the point of
# `op′` and `lower` lowers the multiplier, or `nothing` if the rule does not apply.
_affine_rule(op::TransformOperator, g, u, base, lower, facts) =
    _at_default_precision(() -> _scaled_shift(op, g, u, base, lower, facts))
function _scaled_shift(op::TransformOperator, g::SymbolicT, u::SymbolicT, base, lower, facts)
    x = op.var
    cd = _affine_parts(_mapconsts(_widen, u), x)
    cd === nothing && return nothing
    c, d = unwrap(cd[1]), unwrap(cd[2])
    _isreal_symbolic(d) || return nothing
    keepbig = _hasbigfloat(g) || _hasbigfloat(op.point)
    # Laplace keeps a subnormal scale such as 1/1e308; Fourier never has
    narrow = v -> _narrow(v, keepbig, op isa LaplaceOperator)
    if SymbolicUtils.isconst(c)
        c = unwrap_const(c)
        c isa Real && isfinite(c) && !iszero(c) || return nothing
        isone(c) && _iszero(d) && return base(op)
        _onesided(op) && !(c > 0 && (op isa InverseLaplaceTransform || _iszero(d))) && return nothing
        ic = c isa Integer ? 1 // c : inv(c)
        scale = narrow(abs(ic))
        isfinite(scale) || return nothing
    else
        (op isa FourierOperator || lower === _pair_multiplier) || return nothing
        sgn = _positive(c, facts) ? 1 : _positive(-c, facts) ? -1 : return nothing
        _onesided(op) && !(sgn > 0 && _iszero(d)) && return nothing
        ic = 1 / Num(c)
        scale = Num(_mapconsts(narrow, sgn * ic))
        _nonfinite(scale) && return nothing
    end
    point = _mapconsts(narrow, Num(_mapconsts(_widen, op.point)) * ic)
    multiplier = lower(op, u, Num(d) * ic, narrow)
    # a float that cannot represent the point would make the result wrong
    (multiplier === nothing || _nonfinite(point)) && return nothing
    transformed = base(_at(op, point))
    transformed === nothing && return nothing
    return multiplier * scale * transformed
end

# e^{κkd/c} with `dc` = d/c, or `nothing` if kd/c is not a finite float. The product is formed
# from widened values, since kd/c can overflow `Int` where k and d/c do not.
function _shift_multiplier(op::LaplaceOperator, _, dc, narrow)
    kdc = _mapconsts(narrow, _kernel_sign(op) * Num(_mapconsts(_widen, op.point)) * dc)
    return _nonfinite(kdc) ? nothing : _exp(Num(kdc))
end
# the table's Laplace entries take the same multiplier
_pair_multiplier(op::LaplaceOperator, u, dc, narrow) = _shift_multiplier(op, u, dc, narrow)

function _rules(op::LaplaceOperator, g::SymbolicT, facts)::Num
    x = op.var
    if isdiv(g)
        # split here, so that the tables only see terms without constant factors: the linearity
        # of `inverse_laplace` keeps only the first constant factor of a term
        num, den = arguments(g)
        isadd(num) && return sum(a -> _transform(op, unwrap(Num(a) / Num(den)), facts), arguments(num))
        if ismul(num)
            coeff = filter(a -> !_depends_on(a, x), arguments(num))
            rest = prod(Num, filter(a -> _depends_on(a, x), arguments(num)); init = Num(1))
            isempty(coeff) || return _times(op, prod(Num, coeff), _transform(op, unwrap(rest / Num(den)), facts))
        end
    end
    return _laplace_rules(op, g, facts)
end

function _laplace_rules(op::LaplaceTransform, g::SymbolicT, facts)::Num
    t, s = op.var, op.point
    pair = _transform_pair(op, g, facts)
    pair === nothing || return pair
    # e^{at + b} g(t) ↔ e^b G(s - a)
    numer, denom = isdiv(g) ? arguments(g) : (g, 1)
    factors = ismul(numer) ? arguments(numer) : (numer,)
    i = findfirst(z -> iscall(z) && operation(z) === exp && _affine_parts(only(arguments(z)), t) !== nothing, factors)
    if i !== nothing
        a, b = _affine_parts(only(arguments(factors[i])), t)
        rest = prod(Num, (factors[j] for j in eachindex(factors) if j != i); init = Num(1)) / Num(denom)
        return _exp(b) * _transform(_at(op, _exactly(-, s, a)), unwrap(rest), facts)
    end
    iscall(g) && operation(g) isa SymbolicT && return _transform_affine(op, g)
    (op.twosided || _has_opaque_call(g)) && return _transform_term(op, g)
    # t^n ↔ n!/s^(n+1), exact for every n: the table's `factorial(n)` overflows for n > 20
    n = _int_power(g, t)
    n !== nothing && n >= 0 && return _exactly(p -> _narrow(factorial(big(n))) / p^(n + 1), s)
    # the one-sided table of `laplace`, at a fresh variable since its rules differentiate in `s`
    σ = variable(gensym(:s))
    G = _table_or_nothing(() -> laplace(Num(g), _TABLE_F, Num(t), _TABLE_F, σ))
    (G === nothing || _has_integral(G) || _depends_on(unwrap(Num(G)), t)) && return _transform_term(op, g)
    return substitute(G, Dict(σ => Num(s)))
end
# never applied: the rules for the transformed function only fire on `f(t)` itself
const _TABLE_F = SymbolicUtils.Sym{VartypeT}(:_laplace_table_f; type = SymbolicUtils.FnType{Tuple{Real}, Real, Nothing})

function _laplace_rules(op::InverseLaplaceTransform, G::SymbolicT, _)::Num
    s, t = op.var, op.point
    iscall(G) && operation(G) isa SymbolicT && return _transform_affine(op, G)
    (op.twosided || _has_opaque_call(G)) && return _transform_term(op, G)
    # 1/s^n ↔ t^(n-1)/(n-1)!, exact for every n, as for t^n above
    if isdiv(G) && _isone(arguments(G)[1])
        n = _int_power(arguments(G)[2], s)
        n !== nothing && n >= 1 && return _exactly(p -> p^(n - 1) / _narrow(factorial(big(n - 1))), t)
    end
    rules = Chain(filter(r -> !occursin(_WRONG_INVERSE_RULE, string(r.expr)), inverse_transform_rules(_TABLE_F, Num(s), _TABLE_F, Num(t)).rws))
    g = _table_or_nothing(() -> inverse_laplace(Num(G), _TABLE_F, Num(s), _TABLE_F, Num(t); rules, warns = false))
    # the table's coefficient slots are not checked to be free of `s`: 1/(s + e^{-s}) would
    # match 1/(a + s) and give e^{-e^{-s} t}
    (g === nothing || _depends_on(unwrap(Num(g)), s)) && return _transform_term(op, G)
    return g
end

# `n` if `ex` is `x^n` with `n` an integer, else `nothing`
function _int_power(ex::SymbolicT, x::SymbolicT)
    isequal(ex, x) && return 1
    ispow(ex) && isequal(arguments(ex)[1], x) || return nothing
    n = unwrap_const(arguments(ex)[2])
    return n isa Integer ? n : nothing
end

# Partial fractions reject some inputs, such as symbolic coefficients, with a MethodError, and
# a rule whose result fails, such as an overflowing `factorial`, throws SymbolicUtils'
# RuleRewriteError, which is not public and so is matched by name.
function _table_or_nothing(f)
    return try
        f()
    catch err
        err isa MethodError || nameof(typeof(err)) === :RuleRewriteError || rethrow()
        nothing
    end
end
# (s sin b + a cos b)/(a + s²) is not the transform of sin(b + √a t) unless a = 1
const _WRONG_INVERSE_RULE = "sin(~b + processed_sqrt(~a) * t)"

"""
    laplace(ex, t => s; twosided = false, assume = [])

The Laplace transform of `ex` with respect to `t`, as a function of `s`:
`expand_transforms(LaplaceTransform(t => s; twosided)(ex); assume)`. The result is a `Num` (a
`Complex{Num}` for a complex `ex`) in which any part no rule applies to stays an unevaluated
[`LaplaceTransform`](@ref) term. An array is transformed elementwise.

The rules are linearity; constants; the frequency shift ``e^{at} f(t) ↔ F(s - a)``; for a
symbolic function, scaling ``f(ct) ↔ F(s/c)/c`` with `c` a positive number and, two-sided only,
time shift and reversal, ``f(ct + d) ↔ e^{sd/c} F(s/c)/|c|``; and, one-sided, the
elementary-function table of `laplace(expr, f, t, F, s)`.

Both also use the table of pairs shared with [`fourier`](@ref), listed in the manual, with
`assume` as for [`expand_transforms`](@ref). Two-sided these are `rect`, `tri`, the Gaussian,
`exp(-a * abs(t))` and `t^n * exp(-a * t) * heaviside(t)`; one-sided the last two. As for the
other rules, a symbolic result holds in its region of convergence; at a number outside it, a
term of the table stays unevaluated.

# Examples

```julia
julia> @variables t s;

julia> @syms f(t);

julia> laplace(t^2 + exp(-3t), t => s)
1 / (3 + s) + 2 / (s^3)

julia> laplace(exp(-t) * f(2t), t => s)
(1//2)*LaplaceTransform(t => (1//2)*(1 + s))(f(t))

julia> laplace(f(t - 1), t => s; twosided = true)
exp(-s)*LaplaceTransform(t => s; twosided = true)(f(t))
```
"""
function laplace(ex, p::Pair; twosided = false, assume = [])
    ex isa AbstractArray && return map(x -> laplace(x, p; twosided, assume), ex)
    return expand_transforms(LaplaceTransform(p; twosided)(_transform_input(ex)); assume)
end

"""
    inverse_laplace(F, s => t; twosided = false)

The inverse Laplace transform of `F` with respect to `s`, as a function of `t`:
`expand_transforms(InverseLaplaceTransform(s => t; twosided)(F))`. One-sided, a term free of
symbolic functions goes through `inverse_laplace(expr, F, s, f, t)` (partial fractions, which
need `using Nemo`, and its table); a term it cannot invert stays an unevaluated
[`InverseLaplaceTransform`](@ref) term. For a symbolic function the rule is
``G(cs + d) ↔ e^{-td/c} g(t/c)/|c|``, with `c` a positive number one-sided and a nonzero one
two-sided.
"""
function inverse_laplace(ex, p::Pair; twosided = false)
    ex isa AbstractArray && return map(x -> inverse_laplace(x, p; twosided), ex)
    return expand_transforms(InverseLaplaceTransform(p; twosided)(_transform_input(ex)))
end
