"""
$(TYPEDEF)

The convolution with respect to `t` as an unevaluated operator. `Convolution(t)(f, g)` builds
the term ``(f ∗ g)(t) = ∫ f(τ)\\, g(t - τ)\\, dτ``, in which `f` and `g` are real expressions
in `t` and the result is a function of `t`. [`expand_transforms`](@ref) evaluates the closed
forms listed under [`convolve`](@ref), which does both in one call.

`t` is free in the term, not bound: the term depends on `t` and on every other variable of
`f` and `g`. Like a [`FourierTransform`](@ref) term, it is opaque to `substitute`, which
replaces a whole term but does not enter one, and its derivatives stay unevaluated.

# Fields
$(FIELDS)
"""
struct Convolution <: Operator
    """The variable of the convolved functions and of the result."""
    var::SymbolicT
    function Convolution(t)
        t = unwrap(t)
        t isa SymbolicT && issym(t) && _isreal_symbolic(t) ||
            throw(ArgumentError("The variable of a convolution must be a real symbolic variable, got `$t`."))
        return new(t)
    end
end

_convolution_input(x::Num) = unwrap(x)
_convolution_input(x::Real) = Const{VartypeT}(x)
_convolution_input(x) = x isa SymbolicT && !(symtype(x) <: Complex) ? x :
    throw(ArgumentError("A convolution applies to real expressions, got `$x`."))

# rejecting two numbers keeps generated code from returning a symbolic term for numeric inputs
function (op::Convolution)(f, g)
    f isa Union{Num, SymbolicT} || g isa Union{Num, SymbolicT} ||
        throw(ArgumentError("`$op` applies to symbolic expressions; use `convolve(Num(f), g, t)` for constants."))
    args = SArgsT((_convolution_input(f), _convolution_input(g)))
    return Num(Term{VartypeT}(op, args; type = Real, shape = SymbolicUtils.ShapeVecT()))
end
SymbolicUtils.isbinop(::Convolution) = false
Base.show(io::IO, op::Convolution) = print(io, "Convolution(", op.var, ")")
Base.isequal(a::Convolution, b::Convolution) = isequal(a.var, b.var)
Base.:(==)(a::Convolution, b::Convolution) = isequal(a, b)
Base.hash(op::Convolution, h::UInt) = hash(op.var, hash(Convolution, h))

is_convolution_term(x) = x isa SymbolicT && iscall(x) && operation(x) isa Convolution

# The transform of `f ∗ g` is `F G / N`, where `N` is the transform's normalisation factor.
_convolution_factor(op::FourierOperator) = op.convention === :unitary ? sqrt(2 * Num(π)) :
    op.convention === :angular && op isa InverseFourierTransform ? 2 * Num(π) : Num(1)

# `(c, h)` with `ex = c * h` and `c` free of `t`
function _split_coefficient(ex::SymbolicT, t::SymbolicT)
    if ismul(ex)
        args = arguments(ex)
        free = filter(a -> !_depends_on(a, t), args)
        isempty(free) && return Num(1), ex
        return prod(Num, free), unwrap(prod(Num, filter(a -> _depends_on(a, t), args)))
    elseif isdiv(ex) && !_depends_on(arguments(ex)[2], t)
        c, h = _split_coefficient(arguments(ex)[1], t)
        return c / Num(arguments(ex)[2]), h
    end
    return Num(1), ex
end

_is_call(ex, f, t) = iscall(ex) && operation(ex) === f && length(arguments(ex)) == 1 && isequal(only(arguments(ex)), t)

# `a` for `exp(-a t^2)` with `a` a positive finite real number, or `nothing`
function _gaussian_rate(ex::SymbolicT, t::SymbolicT)
    iscall(ex) && operation(ex) === exp || return nothing
    q = unwrap(Num(only(arguments(ex))) / Num(t)^2)
    SymbolicUtils.isconst(q) || return nothing
    q = unwrap_const(q)
    return q isa Real && !(q isa Bool) && isfinite(q) && q < 0 ? -q : nothing
end

# Whether `ex` has only function calls, so that `substitute` replaces `t` everywhere in it.
_plain(ex) = !iscall(ex) || (operation(ex) isa Union{Function, SymbolicT} && all(_plain, arguments(ex)))

# The closed form of `f ∗ g` for the table entries, or `nothing`.
function _convolution_pair(t::SymbolicT, f::SymbolicT, g::SymbolicT)
    _is_call(f, rect, t) && _is_call(g, rect, t) && return tri(Num(t))
    _is_call(f, heaviside, t) && _is_call(g, heaviside, t) && return Num(t) * heaviside(Num(t))
    if iscall(f) && operation(f) === dirac && length(arguments(f)) == 1 && _plain(g)
        cd = _affine_parts(only(arguments(f)), t)
        cd !== nothing && _isone(unwrap(cd[1])) && _isreal_symbolic(unwrap(cd[2])) &&
            return Num(substitute(g, Dict(t => t + unwrap(cd[2])); filterer = Returns(true)))
    end
    a, b = _gaussian_rate(f, t), _gaussian_rate(g, t)
    (a === nothing || b === nothing) && return nothing
    # exact or extended-precision arithmetic, then a result a Float64 can hold or nothing
    keepbig = a isa BigFloat || b isa BigFloat
    A, B = _widen(a), _widen(b)
    s = _narrow(A + B, keepbig)
    r = _narrow(A isa AbstractFloat || B isa AbstractFloat ? A * B / (A + B) : A * B // (A + B), keepbig)
    isfinite(s) && isfinite(r) || return nothing
    return sqrt(Num(π) / s) * exp(-r * Num(t)^2)
end

function _convolve(op::Convolution, f::SymbolicT, g::SymbolicT)::SymbolicT
    t = op.var
    (_iszero(f) || _iszero(g)) && return Const{VartypeT}(0)
    isadd(f) && return unwrap(sum(a -> Num(_convolve(op, a, g)), arguments(f)))
    isadd(g) && return unwrap(sum(b -> Num(_convolve(op, f, b)), arguments(g)))
    (cf, f), (cg, g) = _split_coefficient(f, t), _split_coefficient(g, t)
    pair = _convolution_pair(t, f, g)
    pair === nothing && (pair = _convolution_pair(t, g, f))
    return unwrap(cf * cg * something(pair, op(f, g)))
end

"""
    convolve(f, g, t)

The convolution ``(f ∗ g)(t) = ∫ f(τ)\\, g(t - τ)\\, dτ`` of the real expressions `f` and `g`
in `t`: `expand_transforms(Convolution(t)(f, g))`. The rules are bilinearity over sums and
factors free of `t`, and the closed forms

  - `rect(t) ∗ rect(t) = tri(t)` and `heaviside(t) ∗ heaviside(t) = t * heaviside(t)`;
  - `exp(-a t^2) ∗ exp(-b t^2) = sqrt(π/(a + b)) exp(-a b t^2/(a + b))`, for positive real
    numbers `a` and `b` (not symbols);
  - `dirac(t - t₀) ∗ g(t) = g(t - t₀)`, for `t₀` free of `t` and `g` free of operator terms.

Every other convolution stays an unevaluated [`Symbolics.Convolution`](@ref) term. The
Fourier transform of such a term in the same variable is the product of the transforms, in
every convention.

# Examples

```julia
julia> @variables t;

julia> convolve(Symbolics.rect(t), Symbolics.rect(t), t)
Symbolics.tri(t)
```
"""
convolve(f, g, t) = expand_transforms(Convolution(t)(f, g))
