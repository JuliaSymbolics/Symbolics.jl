# Recognisers that rewrite elementary forms into the signal primitives. Each rewrite is an
# identity at every real point; `sinc` also fills the removable singularity of `sin(x)/x`.

_nonzero(v, facts) = _positive(v, facts) || _positive(-Num(v), facts)

# `(c₀, c₁, u)` with `e = c₀ + c₁ f(u)` and `c₀`, `c₁` (widened) numbers, or `nothing`.
function _linear_in(e, f)
    if SymbolicUtils.isconst(e)
        v = unwrap_const(e)
        return v isa Real && !(v isa Bool) ? (_widen(v), 0, nothing) : nothing
    end
    iscall(e) || return nothing
    g, args = operation(e), arguments(e)
    g === f && length(args) == 1 && return (0, 1, only(args))
    parts = map(a -> _linear_in(a, f), args)
    any(isnothing, parts) && return nothing
    us = [p[3] for p in parts if p[3] !== nothing]
    all(u -> isequal(u, first(us)), us) || return nothing
    u = isempty(us) ? nothing : first(us)
    if g === (+)
        return sum(first, parts), sum(p -> p[2], parts), u
    elseif g === (*) && length(us) <= 1
        c = prod(p -> p[1], filter(p -> p[3] === nothing, parts); init = 1)
        p = something(findfirst(p -> p[3] !== nothing, parts), 0)
        return p == 0 ? (c, 0, nothing) : (c * parts[p][1], c * parts[p][2], u)
    elseif g === (/) && parts[2][3] === nothing && !iszero(parts[2][1])
        d = parts[2][1]
        q(v) = v isa ExactReal && d isa ExactReal ? v // d : v / d
        return q(parts[1][1]), q(parts[1][2]), u
    end
    return nothing
end

# `tri(u)` if `e` is `1 - abs(u)`, else `nothing`
function _tri_of(e, t)
    cs = _linear_in(e, abs)
    (cs === nothing || cs[3] === nothing) && return nothing
    c₀, c₁, u = cs
    return c₀ == 1 && c₁ == -1 && _isreal_symbolic(u) && _depends_on(u, t) ? tri(Num(u)) : nothing
end

# `c sin(x) / d` with `x = k d` affine in `t`, both slopes nonzero: `c k sinc(x/π)`.
function _sinc_of(ex, t, facts)
    num, den = arguments(ex)
    factors = ismul(num) ? arguments(num) : (num,)
    i = findall(a -> _depends_on(a, t), factors)
    (length(i) == 1 && _iscall(factors[only(i)], sin) && _depends_on(den, t)) || return nothing
    x = only(arguments(factors[only(i)]))
    _isreal_symbolic(x) || return nothing
    px, pd = _affine_parts(_mapconsts(_widen, x), t), _affine_parts(_mapconsts(_widen, den), t)
    (px === nothing || pd === nothing) && return nothing
    (_nonzero(px[1], facts) && _nonzero(pd[1], facts)) || return nothing
    k = px[1] / pd[1]
    _iszero(unwrap(px[2] - k * pd[2])) || return nothing
    c = prod(Num, (factors[j] for j in eachindex(factors) if j != only(i)); init = Num(1))
    # the product is formed from widened constants, so that it cannot wrap or overflow
    ck = Num(_mapconsts(v -> _narrow(v, _hasbigfloat(ex)), Num(_mapconsts(_widen, c)) * k))
    _nonfinite(ck) && return nothing
    return ck * sinc(Num(x) / Num(π))
end

function _recognise(ex, t, facts)
    f, args = operation(ex), arguments(ex)
    if f === max && length(args) == 2
        _iszero(args[2]) && return _tri_of(args[1], t)
        _iszero(args[1]) && return _tri_of(args[2], t)
    elseif f === ifelse && _iszero(args[3]) && iscall(args[1]) && operation(args[1]) in (<, <=)
        # both sides are zero at |u| = 1
        lhs, rhs = arguments(args[1])
        y = _tri_of(args[2], t)
        y !== nothing && _iscall(lhs, abs) && _isconstval(rhs, 1) &&
            isequal(only(arguments(lhs)), only(arguments(unwrap(y)))) && return y
    end
    isdiv(ex) && (y = _sinc_of(ex, t, facts)) !== nothing && return y
    cs = (isadd(ex) || ismul(ex) || isdiv(ex)) ? _linear_in(ex, sign) : nothing
    if cs !== nothing && cs[3] !== nothing && _isreal_symbolic(cs[3]) && _depends_on(cs[3], t)
        c₀, c₁, u = cs
        c₀ == 1 // 2 && abs(c₁) == 1 // 2 && return heaviside(c₁ > 0 ? Num(u) : -Num(u))
    end
    return nothing
end

_has_convolution(ex) = is_convolution_term(ex) || iscall(ex) && any(_has_convolution, arguments(ex))

function _fourier_simplify(ex::SymbolicT, t, facts)::SymbolicT
    iscall(ex) || return ex
    f, args = operation(ex), arguments(ex)
    # other operators bind or transform variables, so their arguments are left alone
    f isa Union{Function, SymbolicT, Convolution} || return ex
    newargs = map(a -> _fourier_simplify(a, t, facts), args)
    if f isa Convolution
        closed = _convolve_exact(f, newargs...)
        _has_convolution(closed) || return closed
    end
    all(i -> newargs[i] === args[i], eachindex(args)) || (ex = maketerm(SymbolicT, f, newargs, metadata(ex)))
    # rebuilding can collapse to a constant, as when two equal signals cancel
    (f isa Convolution || !iscall(ex)) && return ex
    return something(unwrap(_recognise(ex, t, facts)), ex)
end

"""
    fourier_simplify(ex, t; assume = [])

Rewrite the elementary forms in `ex` that equal a signal primitive of `t`, in one bottom-up
pass:

  - `(1 + sign(u))/2` becomes `heaviside(u)` and `(1 - sign(u))/2` becomes `heaviside(-u)`;
  - `max(1 - abs(u), 0)` and `ifelse(abs(u) < 1, 1 - abs(u), 0)` (also with `<=`) become
    `tri(u)`;
  - `c sin(x)/d`, with `x = k d` affine in `t` and the slopes of `x` and `d` proven nonzero,
    becomes `c k sinc(x/π)`: `sin(π*t)/(π*t)` is `sinc(t)` and `sin(a*t)/t` is
    `a sinc(a t/π)` when `assume` proves `a > 0` (or `-a > 0`). This also fills the removable
    singularity at `x = 0` with its limit;
  - a [`Symbolics.Convolution`](@ref) term becomes its closed form from [`convolve`](@ref)
    when every convolution in it closes.

Here `u` is any real expression in `t`, and `assume` takes the same facts as
[`fourier`](@ref). The rewrites hold at every real point, including `heaviside(0) = 1/2` and
the kinks of `tri`. Forms whose values differ at a jump, such as `ifelse(t > 0, 1, 0)`, are
left alone, as is everything inside derivatives, integrals and transforms. An expression with
no match is returned unchanged. A search for simpler forms through transforming and inverse
transforming is not attempted.
"""
fourier_simplify(ex::Num, t; assume = []) = Num(_fourier_simplify(unwrap(ex), unwrap(t), _positive_facts(assume)))
fourier_simplify(ex::Complex{Num}, t; assume = []) = Complex{Num}(fourier_simplify(real(ex), t; assume), fourier_simplify(imag(ex), t; assume))
fourier_simplify(ex::AbstractArray, t; assume = []) = map(x -> fourier_simplify(x, t; assume), ex)
fourier_simplify(ex, t; assume = []) = ex
