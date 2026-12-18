# The table of transform pairs of decaying signals, shared by the Fourier and Laplace
# transforms. Each entry matches `h(u)` with `u` affine in the integration variable and gives
# the transform of `h(t)`; the affine rule supplies the shift and scaling of `u`. The Fourier
# transform is the two-sided Laplace transform at s = iω, so it has the two-sided entries whose
# region of convergence strictly contains the imaginary axis, plus `sinc`, `sinc^2` and
# `1/(a^2 + t^2)`, which converge nowhere off it. One-sided, only causal entries apply.

# The `x` with `x > 0` stated by each fact, which must read `x > c` for a number `c >= 0`.
function _positive_facts(assume)
    return map(collect(assume)) do fact
        ex = unwrap(fact)
        if ex isa SymbolicT && iscall(ex) && operation(ex) in (<, >)
            lo, hi = operation(ex) === (<) ? arguments(ex) : reverse(arguments(ex))
            lo = unwrap_const(lo)
            lo isa Real && lo >= 0 && hi isa SymbolicT && _isreal_symbolic(hi) && return _mapconsts(_widen, hi)
        end
        throw(ArgumentError("Each `assume` entry must state that an expression is positive, as `a > 0` does; got `$fact`."))
    end
end

# Whether `x` is provably positive, without an assumptions engine.
function _positive(x, facts)
    x = unwrap(x)
    if SymbolicUtils.isconst(x)
        v = unwrap_const(x)
        return v isa Real && isfinite(v) && v > 0
    end
    x isa SymbolicT || return x isa Real && isfinite(x) && x > 0
    (isequal(x, unwrap(Num(π))) || any(f -> isequal(f, x), facts)) && return true
    iscall(x) || return false
    f, args = operation(x), arguments(x)
    (f === (*) || f === (/)) && return all(a -> _positive(a, facts), args)
    f === sqrt && return _positive(only(args), facts)
    f === (^) && return _positive(args[1], facts) && _isreal_symbolic(args[2])
    return false
end

_isconstval(x, v) = SymbolicUtils.isconst(x) && isequal(unwrap_const(x), v)
_iscall(x, f) = iscall(x) && operation(x) === f

# `(m, s)` with `e = m * s`, `m` free of `x` and `s` a single factor depending on `x`.
function _split_factor(e, x)
    if ismul(e)
        args = arguments(e)
        i = findall(a -> _depends_on(a, x), args)
        length(i) == 1 || return nothing
        return prod(Num, args[j] for j in eachindex(args) if j != only(i)), args[only(i)]
    elseif isdiv(e)
        num, den = arguments(e)
        _depends_on(den, x) && return nothing
        ms = _split_factor(num, x)
        return ms === nothing ? nothing : (ms[1] / Num(den), ms[2])
    end
    return Num(1), e
end

# K / (a + iw)^m = K e^{-imθ} / hypot(a, w)^m with θ = atan(w, a), for `a > 0` and an integer
# `m >= 1`. Nothing squares `w`, which could overflow. Where |w| > a, θ is written as
# sign(w) (π/2 - φ) with φ = atan(a, |w|) and the quarter turns are expanded exactly: θ itself
# would be rounded near ±π/2 by more than the small component of the result.
function _invpow(K, a, w, m)
    θ, φ = m * atan(w, a), m * atan(a, abs(w))
    c, s = (1, 0, -1, 0)[mod(m, 4) + 1], (0, 1, 0, -1)[mod(m, 4) + 1]  # cos and sin of mπ/2
    small = abs(w) <= a
    re = ifelse(small, cos(θ), c * cos(φ) + s * sin(φ))
    im_ = ifelse(small, sin(θ), sign(w) * (s * cos(φ) - c * sin(φ)))
    return Complex{Num}(K * re / hypot(a, w)^m, -K * im_ / hypot(a, w)^m)
end

# K/(s + a)^m, the transform of K t^(m-1) e^{-at} heaviside(t)/(m-1)!, which converges for
# s > -a; `nothing` at a number outside that region.
_pole(::FourierOperator, K, a, w, m) = _invpow(K, a, w, m)
function _pole(::LaplaceOperator, K, a, s, m)
    d = a + s
    v = unwrap(d)
    SymbolicUtils.isconst(v) && !(unwrap_const(v) > 0) && return nothing
    # a power of 1/d cannot wrap around, as a power of an integer d would
    return K * (1 / d)^m
end

# e^{-a|t|}: the pole and its reflection. One-sided it is e^{-at}.
_abs_exp(::FourierOperator, a, w) = 2 * real(_invpow(1, a, w, 1))
function _abs_exp(op::LaplaceOperator, a, s)
    F = _pole(op, 1, a, s, 1)
    (F === nothing || _onesided(op)) && return F
    G = _pole(op, 1, a, -s, 1)
    return G === nothing ? nothing : F + G
end

# e^{-a t^2}
_gaussian(op, a, x) = sqrt(Num(π) / a) * exp(op isa FourierOperator ? -(x / (2 * sqrt(a)))^2 : (x / (2 * sqrt(a)))^2)

# `rect` (p = 1) and `tri` (p = 2): sinh(s/2)/(s/2), which at s = 2πiν is sinc(ν)
_box(::FourierOperator, w, ν, p) = sinc(ν)^p
function _box(::LaplaceOperator, s, _, p)
    h = s / 2
    _iszero(unwrap(h)) && return Num(1)
    return ifelse(h == 0, 1, sinh(h) / h)^p
end

# `t^n exp(p t + q) heaviside(±t + d)`, which is `K h(u)` for `h(s) = s^n exp(-a s) heaviside(s)`.
function _match_onesided(op, args, x, facts)
    hs = findall(a -> _iscall(a, heaviside), args)
    es = findall(a -> _iscall(a, exp), args)
    length(hs) == length(es) == 1 || return nothing
    rest = [args[j] for j in eachindex(args) if j != only(hs) && j != only(es)]
    n = 0
    if length(rest) == 1
        r = only(rest)
        n = isequal(r, x) ? 1 : _iscall(r, ^) && isequal(arguments(r)[1], x) ? unwrap_const(arguments(r)[2]) : nothing
        n isa Integer && 1 <= n <= typemax(Int) || return nothing
        n = Int(n)
    elseif !isempty(rest)
        return nothing
    end
    u = only(arguments(args[only(hs)]))
    cd, pq = _affine_parts(u, x), _affine_parts(only(arguments(args[only(es)])), x)
    (cd === nothing || pq === nothing) && return nothing
    (c, d), (p, q) = cd, pq
    # with c = ±1, t = c (u - d)
    SymbolicUtils.isconst(unwrap(c)) && unwrap_const(unwrap(c)) isa Integer && unwrap_const(unwrap(c)) in (1, -1) || return nothing
    n > 0 && !_iszero(unwrap(d)) && return nothing
    a = -p * c
    # a Laplace region of convergence s > -a exists for every real `a`
    (op isa FourierOperator ? _positive(a, facts) : _isreal_symbolic(unwrap(a))) || return nothing
    K0 = q - p * c * d
    # for a shifted step, e^{K0} is emitted apart from the shift's e^{sd/c} and could overflow
    # although their product does not; Laplace had no such limit, so it does not take it on
    k0 = unwrap(K0)
    op isa LaplaceOperator && !_iszero(unwrap(d)) && !(SymbolicUtils.isconst(k0) && abs(unwrap_const(k0)) <= 700) && return nothing
    K = unwrap_const(unwrap(c))^n * factorial(big(n))
    return u, function (w, _)
        F = _pole(op, K, a, w, n + 1)
        return F === nothing ? nothing : (_iszero(unwrap(K0)) ? 1 : exp(K0)) * F
    end
end

# `(u, F)` with `g = h(u)` and `F(x, ν)` the transform of `h(t)` under `op` at `x`, which is
# the angular frequency `w = 2πν` for Fourier and `s` for Laplace.
function _match_pair(op, g, x, facts)
    iscall(g) || return nothing
    f, args = operation(g), arguments(g)
    fourier_only = op isa FourierOperator
    f === rect && !_onesided(op) && return only(args), (w, ν) -> _box(op, w, ν, 1)
    f === tri && !_onesided(op) && return only(args), (w, ν) -> _box(op, w, ν, 2)
    f === sinc && fourier_only && return only(args), (w, ν) -> rect(ν)
    f === (^) && fourier_only && _isconstval(args[2], 2) && _iscall(args[1], sinc) && return only(arguments(args[1])), (w, ν) -> tri(ν)
    if f === exp
        ms = _split_factor(only(args), x)
        ms === nothing && return nothing
        a, s = -ms[1], ms[2]
        # one-sided, e^{-a|t|} = e^{-at}, which needs no condition on `a`
        proven = _positive(a, facts)
        _iscall(s, abs) && (proven || (_onesided(op) && _isreal_symbolic(unwrap(a)))) && return only(arguments(s)), (w, ν) -> _abs_exp(op, a, w)
        proven && !_onesided(op) && _iscall(s, ^) && _isconstval(arguments(s)[2], 2) && return arguments(s)[1], (w, ν) -> _gaussian(op, a, w)
    elseif f === (/) && fourier_only && !_depends_on(args[1], x) && isadd(args[2])
        terms = arguments(args[2])
        i = findall(a -> _depends_on(a, x), terms)
        length(i) == 1 && _iscall(terms[only(i)], ^) && _isconstval(arguments(terms[only(i)])[2], 2) || return nothing
        A = sum(Num, terms[j] for j in eachindex(terms) if j != only(i))
        _positive(A, facts) || return nothing
        b = unwrap(A)
        a = _iscall(b, ^) && _isconstval(arguments(b)[2], 2) && _positive(arguments(b)[1], facts) ? Num(arguments(b)[1]) : sqrt(A)
        return arguments(terms[only(i)])[1], (w, ν) -> Num(args[1]) * Num(π) / a * exp(-a * abs(w))
    elseif f === (*)
        return _match_onesided(op, args, x, facts)
    end
    return nothing
end

# The Laplace transform of `h(t)` at the point of `op`.
_pair_transform(op::LaplaceOperator, F) = F(Num(_mapconsts(_widen, op.point)), nothing)
# The Fourier transform of `h(t)` at the point of `op`, from its angular transform `F`.
function _pair_transform(op::FourierOperator, F)
    k = (op isa FourierTransform ? 1 : -1) * Num(_mapconsts(_widen, op.point))
    ordinary = op.convention === :ordinary
    twopi = 2 * Num(π)
    w, ν = ordinary ? (twopi * k, k) : (k, k / twopi)
    norm = op.convention === :unitary ? 1 / sqrt(twopi) : op isa FourierTransform || ordinary ? 1 : 1 / twopi
    return norm * Complex{Num}(F(w, ν))
end

# `z` with its constants narrowed, or `nothing` if one does not fit
_narrowed(::Nothing, _) = nothing
function _narrowed(z::Num, narrow)
    y = _mapconsts(narrow, z)
    return _nonfinite(y) ? nothing : Num(y)
end
function _narrowed(z::Complex{Num}, narrow)
    re, im_ = _narrowed(real(z), narrow), _narrowed(imag(z), narrow)
    return re === nothing || im_ === nothing ? nothing : Complex{Num}(re, im_)
end

# The table's transform of `g`, or `nothing`. There are no inverse Laplace entries.
_transform_pair(::InverseLaplaceTransform, ::SymbolicT, _) = nothing
function _transform_pair(op::TransformOperator, g::SymbolicT, facts)
    keepbig = _hasbigfloat(g) || _hasbigfloat(op.point)
    matched = _match_pair(op, _mapconsts(_widen, g), op.var, facts)
    matched === nothing && return nothing
    u, F = matched
    narrow = v -> _narrow(v, keepbig, op isa LaplaceOperator)
    return _affine_rule(op, g, u, op′ -> _narrowed(_pair_transform(op′, F), narrow), _pair_multiplier, facts)
end
