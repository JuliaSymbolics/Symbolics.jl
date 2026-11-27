# The table of Fourier transform pairs of decaying signals. Each entry matches `h(u)` with `u`
# affine in the integration variable and gives the angular transform of `h(t)`; the affine
# rule in `fourier.jl` supplies the shift and scaling of `u`.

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

# K / z^m = K conj(z)^m / |z|^2m for an integer `K`, a positive integer `m` and `z = a + iw`,
# by the binomial theorem, with each integer coefficient computed exactly.
function _invpow(K, a, w, m)
    re = sum(K * binomial(big(m), k) * (-1)^(k ÷ 2) * a^(m - k) * w^k for k in 0:2:m)
    im_ = sum((K * binomial(big(m), k) * (-1)^(k ÷ 2) * a^(m - k) * w^k for k in 1:2:m); init = Num(0))
    den = (a^2 + w^2)^m
    return Complex{Num}(re / den, -im_ / den)
end

# `t^n exp(p t + q) heaviside(±t + d)`, which is `K h(u)` for `h(s) = s^n exp(-a s) heaviside(s)`.
function _match_onesided(args, x, facts)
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
    _positive(a, facts) || return nothing
    K0 = q - p * c * d
    K = unwrap_const(unwrap(c))^n * factorial(big(n))
    return u, (w, ν) -> (_iszero(unwrap(K0)) ? 1 : exp(K0)) * _invpow(K, a, w, n + 1)
end

# `(u, F)` with `g = h(u)` and `F(w, ν)` the angular transform of `h(t)` at `w = 2πν`.
function _match_pair(g, x, facts)
    iscall(g) || return nothing
    f, args = operation(g), arguments(g)
    f === rect && return only(args), (w, ν) -> sinc(ν)
    f === tri && return only(args), (w, ν) -> sinc(ν)^2
    f === sinc && return only(args), (w, ν) -> rect(ν)
    f === (^) && _isconstval(args[2], 2) && _iscall(args[1], sinc) && return only(arguments(args[1])), (w, ν) -> tri(ν)
    if f === exp
        ms = _split_factor(only(args), x)
        ms === nothing && return nothing
        a, s = -ms[1], ms[2]
        _positive(a, facts) || return nothing
        _iscall(s, ^) && _isconstval(arguments(s)[2], 2) && return arguments(s)[1], (w, ν) -> sqrt(Num(π) / a) * exp(-w^2 / (4a))
        _iscall(s, abs) && return only(arguments(s)), (w, ν) -> 2a / (a^2 + w^2)
    elseif f === (/) && !_depends_on(args[1], x) && isadd(args[2])
        terms = arguments(args[2])
        i = findall(a -> _depends_on(a, x), terms)
        length(i) == 1 && _iscall(terms[only(i)], ^) && _isconstval(arguments(terms[only(i)])[2], 2) || return nothing
        A = sum(Num, terms[j] for j in eachindex(terms) if j != only(i))
        _positive(A, facts) || return nothing
        b = unwrap(A)
        a = _iscall(b, ^) && _isconstval(arguments(b)[2], 2) && _positive(arguments(b)[1], facts) ? Num(arguments(b)[1]) : sqrt(A)
        return arguments(terms[only(i)])[1], (w, ν) -> Num(args[1]) * Num(π) / a * exp(-a * abs(w))
    elseif f === (*)
        return _match_onesided(args, x, facts)
    end
    return nothing
end

# The transform of `h(t)` at the point of `op`, from its angular transform `F`.
function _pair_transform(op::FourierOperator, F)
    k = (op isa FourierTransform ? 1 : -1) * Num(_mapconsts(_widen, op.point))
    ordinary = op.convention === :ordinary
    twopi = 2 * Num(π)
    w, ν = ordinary ? (twopi * k, k) : (k, k / twopi)
    norm = op.convention === :unitary ? 1 / sqrt(twopi) : op isa FourierTransform || ordinary ? 1 : 1 / twopi
    return norm * Complex{Num}(F(w, ν))
end

function _transform_pair(op::FourierOperator, g::SymbolicT, facts)
    keepbig = _hasbigfloat(g) || _hasbigfloat(op.point)
    matched = _match_pair(_mapconsts(_widen, g), op.var, facts)
    if matched !== nothing
        u, F = matched
        base = function (op′)
            z = reim(_pair_transform(op′, F))
            # integers stay big if machine arithmetic on them could overflow when evaluated
            mass = Ref(big(0))
            foreach(p -> _mapconsts(v -> (v isa Union{Integer, Rational} && (mass[] += abs(numerator(v)) + denominator(v)); v), p), z)
            keepints = mass[] > typemax(Int)
            z = map(p -> _mapconsts(v -> keepints && v isa Union{BigInt, Rational{BigInt}} ? v : _narrow(v, keepbig), p), z)
            return any(_nonfinite, z) ? nothing : Complex{Num}(Num(z[1]), Num(z[2]))
        end
        transformed = _transform_affine(op, g, u, base, facts)
        transformed === nothing || return transformed
    end
    return _transform_term(op, g)
end
