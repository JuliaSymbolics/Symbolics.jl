import DomainSets.ClosedInterval

# exponents for which factorial(n) and Differential(s)^n are defined
function _is_nonneg_int(@nospecialize(x))
    x = unwrap_const(x)
    return x isa Integer && (x >= 0)::Bool
end
# non-integer real exponents with a convergent transform: L{t^n} = Γ(n+1)/s^(n+1) for n > -1
function _is_frac_power(@nospecialize(x))
    x = unwrap_const(x)
    return x isa Real && !(x isa Integer) && (x > -1)::Bool
end
# positive integer exponents n for which the inverse power rule uses factorial(n-1)
function _is_pos_int(@nospecialize(x))
    x = unwrap_const(x)
    return x isa Integer && (x >= 1)::Bool
end
# positive non-integer real exponents n for which the inverse power rule uses gamma(n)
function _is_pos_frac(@nospecialize(x))
    x = unwrap_const(x)
    return x isa Real && !(x isa Integer) && (x > 0)::Bool
end
# factorial(n) on Int overflows for n > 20; BigInt keeps the result exact
_exact_factorial(n::Integer) = n <= 20 ? factorial(n) : factorial(big(n))

# whether a transform result still contains an unevaluated integral-definition fallback
_has_integral(x) = (y = unwrap(x); y isa SymbolicT && SU.query(z -> iscall(z) && operation(z) isa Integral, y))

# whether `expr` is free of the variable `var` — other symbolic variables count
# as constants, so a parameter slot guarded this way can't leak `var` into the result
function _is_free_of(@nospecialize(expr), @nospecialize(var))::Bool
    var = unwrap(var)::SymbolicT
    expr = unwrap(expr)
    expr isa SymbolicT || return true
    isequal(expr, var) && return false
    if iscall(expr)
        for arg in arguments(expr)
            _is_free_of(arg, var) || return false
        end
    end
    return true
end

# coefficient of `var` in a homogeneous-linear multiple of `var`, i.e. simplified `expr/var`
_coef_of_t(expr, var) = simplify(unwrap(expr) / unwrap(var))

# from https://tutorial.math.lamar.edu/Classes/DE/Laplace_Table.aspx

# params-table keys for the runtime `param` markers — one definition shared by
# the rule patterns, the callable right-hand sides and the per-call table
const LAP_T = :𝓉
const LAP_S = :𝓈
const LAP_F = :ℱ
const LAP_FUN = :𝓕
const LAP_FNTYPE = SymbolicUtils.FnType{Tuple{Number}, Number, Nothing}

# constraint-shaped `(vals) -> Bool` wrapper pairing a bound slot with a live param
_lp_free_of(vals) = _is_free_of(vals[1], vals[2])

# `_coef_of_t` with t read from the live params table of the match view
_lp_coef(x, v) = _coef_of_t(x, MatchMaker.getparam(v, LAP_T))

# `lin_t` as a constraint: the argument is a nonzero linear multiple of t
# (arg/t free of t), so sin/cos/exp handle a product (2a*t), a sum (a*t + b*t),
# or a bare t uniformly. A t-leak like cos(t)*t is rejected since (cos(t)*t)/t = cos(t).
function _lp_lin_t(vals)
    x, t = vals[1], vals[2]
    return !_is_free_of(x, t) && _is_free_of(_coef_of_t(x, t), t)
end

# recursive `laplace` from a callable right-hand side, reading the problem
# parameters out of the match view. `s_shift` is the shift applied to the
# frequency variable for the s-shift rules (`nothing` = unshifted).
function _lp_recurse(v, ex, s_shift, trig_reduce)
    t = MatchMaker.getparam(v, LAP_T)
    s = MatchMaker.getparam(v, LAP_S)
    F = MatchMaker.getparam(v, LAP_F)
    f = MatchMaker.getparam(v, LAP_FUN)
    s = s_shift === nothing ? s : s - s_shift
    return unwrap(
        laplace(
            wrap(ex), wrap(f), wrap(t), wrap(F), wrap(s);
            trig_reduce = trig_reduce
        )
    )
end

function _build_laplace_ruleset(trig_reduce::Bool)
    t = MatchMaker.param(LAP_T; type = Number, shape = SU.ShapeVecT())
    s = MatchMaker.param(LAP_S; type = Number, shape = SU.ShapeVecT())
    F = MatchMaker.param(LAP_F; type = LAP_FNTYPE, shape = SU.ShapeVecT())
    f = MatchMaker.param(LAP_FUN; type = LAP_FNTYPE, shape = SU.ShapeVecT())

    slot = MatchMaker.slot
    optional = MatchMaker.optional
    segment = MatchMaker.segment
    @syms a b c g n m u x

    free_t_a = MatchMaker.Constraint(_lp_free_of, [slot(a), t])
    free_t_b = MatchMaker.Constraint(_lp_free_of, [slot(b), t])
    free_t_c = MatchMaker.Constraint(_lp_free_of, [segment(c), t])
    lin_t_x = MatchMaker.Constraint(_lp_lin_t, [slot(x), t])
    cons_a = MatchMaker.Constraint[free_t_a]
    cons_c = MatchMaker.Constraint[free_t_c]
    cons_bc = MatchMaker.Constraint[free_t_b, free_t_c]
    cons_x = MatchMaker.Constraint[lin_t_x]
    vs_shift_a = Dict(a => MatchMaker.slotspec(nothing; default = 0))
    vs_seg_c = Dict(c => MatchMaker.segmentspec(nothing; min = 0))

    return MatchMaker.RuleSet(
        MatchMaker.CompiledRule[
            MatchMaker.mmrule(SConst(1) => 1 / s),
            MatchMaker.mmrule(t => 1 / s^2),
            MatchMaker.mmrule(
                t^slot(n) => (v -> _exact_factorial(unwrap_const(v[n])) / MatchMaker.getparam(v, LAP_S)^(v[n] + 1));
                vars = Dict(n => MatchMaker.slotspec(_is_nonneg_int))
            ),
            # `sqrt(t)` and `t^(1//2)` are distinct stored forms — both are listed
            MatchMaker.mmrule(t^(1 // 2) => term(sqrt, pi) / (2 * s^(3 / 2))),
            MatchMaker.mmrule(sqrt(t) => term(sqrt, pi) / (2 * s^(3 / 2))),
            MatchMaker.mmrule(
                t^slot(n) => (v -> term(gamma, v[n] + 1) / MatchMaker.getparam(v, LAP_S)^(v[n] + 1));
                vars = Dict(n => MatchMaker.slotspec(_is_frac_power))
            ),
            # `t^(-m)` is stored as the quotient `1/t^m`
            MatchMaker.mmrule(
                1 / t^slot(m) => (v -> term(gamma, 1 - v[m]) / MatchMaker.getparam(v, LAP_S)^(1 - v[m]));
                vars = Dict(m => MatchMaker.slotspec(x -> _is_frac_power(-unwrap_const(x))))
            ),
            MatchMaker.mmrule(
                exp(slot(x)) => (v -> (k = _lp_coef(v[x], v); 1 / (-k + MatchMaker.getparam(v, LAP_S)))),
                constraints = cons_x
            ),
            MatchMaker.mmrule(
                exp(slot(u))^slot(n) => (v -> _lp_recurse(v, exp(v[n] * v[u]), nothing, trig_reduce)); # exp(u)^n = exp(n*u)
                vars = Dict(n => MatchMaker.slotspec(_is_nonneg_int))
            ),
            MatchMaker.mmrule(
                sin(slot(x)) => (v -> (k = _lp_coef(v[x], v); k / (k^2 + MatchMaker.getparam(v, LAP_S)^2))),
                constraints = cons_x
            ),
            MatchMaker.mmrule(
                cos(slot(x)) => (v -> (k = _lp_coef(v[x], v); MatchMaker.getparam(v, LAP_S) / (k^2 + MatchMaker.getparam(v, LAP_S)^2))),
                constraints = cons_x
            ),
            MatchMaker.mmrule(
                sinh(slot(x)) => (v -> (k = _lp_coef(v[x], v); k / (-k^2 + MatchMaker.getparam(v, LAP_S)^2))),
                constraints = cons_x
            ),
            MatchMaker.mmrule(
                cosh(slot(x)) => (v -> (k = _lp_coef(v[x], v); MatchMaker.getparam(v, LAP_S) / (-k^2 + MatchMaker.getparam(v, LAP_S)^2))),
                constraints = cons_x
            ),
            MatchMaker.mmrule(
                t * sin(slot(x)) => (v -> (k = _lp_coef(v[x], v); 2 * k * MatchMaker.getparam(v, LAP_S) / (k^2 + MatchMaker.getparam(v, LAP_S)^2)^2)),
                constraints = cons_x
            ),
            MatchMaker.mmrule(
                t * cos(slot(x)) => (v -> (k = _lp_coef(v[x], v); (-k^2 + MatchMaker.getparam(v, LAP_S)^2) / (k^2 + MatchMaker.getparam(v, LAP_S)^2)^2)),
                constraints = cons_x
            ),
            MatchMaker.mmrule(
                sin(segment(c) * t) - segment(c) * t * cos(segment(c) * t) => 2 * segment(c)^3 / (segment(c)^2 + s^2)^2;
                vars = vs_seg_c, constraints = cons_c
            ),
            MatchMaker.mmrule(
                sin(segment(c) * t) + segment(c) * t * cos(segment(c) * t) => 2 * segment(c) * s^2 / (segment(c)^2 + s^2)^2;
                vars = vs_seg_c, constraints = cons_c
            ),
            MatchMaker.mmrule(
                cos(segment(c) * t) - segment(c) * t * sin(segment(c) * t) => s * (-segment(c)^2 + s^2) / (segment(c)^2 + s^2)^2;
                vars = vs_seg_c, constraints = cons_c
            ),
            MatchMaker.mmrule(
                cos(segment(c) * t) + segment(c) * t * sin(segment(c) * t) => s * (s^2 + 3 * segment(c)^2) / (segment(c)^2 + s^2)^2;
                vars = vs_seg_c, constraints = cons_c
            ),
            MatchMaker.mmrule(
                sin(slot(b) + segment(c) * t) => (s * sin(slot(b)) + segment(c) * cos(slot(b))) / (segment(c)^2 + s^2);
                vars = vs_seg_c, constraints = cons_bc
            ),
            MatchMaker.mmrule(
                cos(slot(b) + segment(c) * t) => (s * cos(slot(b)) - segment(c) * sin(slot(b))) / (segment(c)^2 + s^2);
                vars = vs_seg_c, constraints = cons_bc
            ),
            MatchMaker.mmrule(
                exp(slot(x)) * slot(g) => (v -> _lp_recurse(v, v[g], _lp_coef(v[x], v), trig_reduce)); # s-shift rule
                constraints = cons_x
            ),
            MatchMaker.mmrule(
                exp(slot(x)) / slot(g) => (v -> _lp_recurse(v, 1 / v[g], _lp_coef(v[x], v), trig_reduce)); # s-shift rule, negative powers are stored as quotients
                constraints = cons_x
            ),
            # L{t^n * g(t)} = (-1)^n d^n/ds^n L{g(t)}. The nothing-on-integral guard
            # stops the rule looping on untransformable g.
            MatchMaker.mmrule(
                t^slot(n) * slot(g) => (
                    v -> (
                        G = _lp_recurse(v, v[g], nothing, trig_reduce);
                        nn = unwrap_const(v[n]);
                        sv = MatchMaker.getparam(v, LAP_S);
                        _has_integral(G) ? nothing : unwrap(expand_derivatives((-1)^nn * (Differential(sv)^nn)(G)))
                    )
                ); vars = Dict(n => MatchMaker.slotspec(_is_pos_int))
            ),
            MatchMaker.mmrule(
                t * slot(g) => (
                    v -> (
                        G = _lp_recurse(v, v[g], nothing, trig_reduce);
                        sv = MatchMaker.getparam(v, LAP_S);
                        _has_integral(G) ? nothing : unwrap(expand_derivatives(-(Differential(sv))(G)))
                    )
                )
            ),
            # t-shift rule (a = 0 covers f(t)). L{f(t+a)} = exp(as)F(s) assumes f(u) = 0
            # for u < 0, so it holds only for a <= 0. For a > 0 the advance needs the
            # correction exp(as)*(F(s) - ∫₀ᵃ f(u)e^(-su)du); a shift of unknown sign
            # must not fire.
            MatchMaker.mmrule(
                f(optional(a) + t) => (
                    v -> let
                        sv = MatchMaker.getparam(v, LAP_S)
                        Fv = MatchMaker.getparam(v, LAP_F)
                        av = v[a]
                        SU._iszero(av) && return Fv(sv)
                        ua = unwrap_const(av)
                        ua isa Real || return nothing
                        if ua <= 0
                            exp(av * sv) * Fv(sv)
                        else
                            fv = MatchMaker.getparam(v, LAP_FUN)
                            uv = Symbolics.variable(:𝑢)
                            I = Integral(uv in ClosedInterval(Num(0), Num(av)))
                            exp(av * sv) * (Fv(sv) - I(fv(uv) * exp(-sv * uv)))
                        end
                    end
                ); vars = vs_shift_a, constraints = cons_a
            ),
        ], MatchMaker.DiscrimNet
    )
end

mutable struct LaplaceRuleSetCache
    @atomic ruleset::Union{Nothing, MatchMaker.RuleSet{MatchMaker.DiscrimNet}}
end

const _LAPLACE_RULESET_NOREDUCE = LaplaceRuleSetCache(nothing)
const _LAPLACE_RULESET_REDUCE = LaplaceRuleSetCache(nothing)
const _INVERSE_LAPLACE_RULESET = LaplaceRuleSetCache(nothing)
const _LAPLACE_RULESET_LOCK = ReentrantLock()

function _init_laplace_rulesets()
    # Compiled patterns need the current process's hash-consed symbols.
    @atomic _LAPLACE_RULESET_NOREDUCE.ruleset = nothing
    @atomic _LAPLACE_RULESET_REDUCE.ruleset = nothing
    @atomic _INVERSE_LAPLACE_RULESET.ruleset = nothing
    return nothing
end

function _laplace_ruleset(cache, build)
    cached = @atomic :acquire cache.ruleset
    cached === nothing || return cached

    return @lock _LAPLACE_RULESET_LOCK begin
        ruleset = @atomic :acquire cache.ruleset
        if ruleset === nothing
            ruleset = build()
            # A downstream precompile workload can call laplace. Keep image caches empty.
            if ccall(:jl_generating_output, Cint, ()) == 0
                @atomic :release cache.ruleset = ruleset
            end
        end
        return ruleset
    end
end

function _laplace_ruleset(trig_reduce)
    cache = trig_reduce ? _LAPLACE_RULESET_REDUCE : _LAPLACE_RULESET_NOREDUCE
    return _laplace_ruleset(cache, () -> _build_laplace_ruleset(trig_reduce))
end

function transform_rules(f, t, F, s; trig_reduce = false)
    f, t, F, s = value(f), value(t), value(F), value(s)
    params = Dict{Symbol, SymbolicUtils.BasicSymbolic{SymbolicUtils.SymReal}}(
        LAP_T => t, LAP_S => s, LAP_F => F, LAP_FUN => f,
    )
    ruleset = _laplace_ruleset(trig_reduce)
    return MatchMaker.RuleWorkspace(ruleset; params)
end

"""
    laplace(expr, f, t, F, s; trig_reduce=false)

Performs the Laplace transform of `expr` with respect to the variable `t`, where `f(t)` is a function in `expr` being transformed, and `F(s)` is the Laplace transform of `f(t)`. Returns the transformed expression in terms of `s`.

Note that `f(t)` and `F(s)` should be defined using `@syms`

Currently relies mostly on linearity and a rules table. When the rules table does not apply, it falls back to the integral definition of the Laplace transform.

With `trig_reduce=true`, terms the rules cannot transform are first rewritten with `SymbolicUtils.trig_reduce`, turning products and powers of trigonometric and hyperbolic functions of `t` into sums of single harmonics (e.g. `2cos(t)sin(t)` into `sin(2t)`). The rewritten term is used only if it can be fully transformed. This is off by default because `trig_reduce` can be expensive.

# Examples

```jldoctest
julia> using Symbolics

julia> @variables t, s
2-element Vector{Num}:
 t
 s

julia> @syms f(t)::Real F(s)::Real
(f, F)

julia> laplace(exp(4t) + 5, f, t, F, s)
1 / (-4 + s) + 5 / s

julia> laplace(10 + 4t - t^2, f, t, F, s)
10 / s + 4 / (s^2) + -2 / (s^3)

julia> laplace(exp(-2t)*cos(3t) + 5exp(-2t)*sin(3t), f, t, F, s)
(2 + s) / (9 + (2 + s)^2) + 15 / (9 + (2 + s)^2)

julia> laplace(t^2 * f(t), f, t, F, s) # s-derivative rule
Differential(s, 2)(F(s))

julia> laplace(5f(t-4), f, t, F, s) # t-shift rule
5F(s)*exp(-4s)

julia> laplace(log(t), f, t, F, s) # fallback to definition
Integral(t, 0.0 .. Inf)(exp(-s*t)*log(t))

julia> laplace(sqrt(t), f, t, F, s)
sqrt(π) / (2(s^1.5))

julia> laplace(2cos(t)*sin(t), f, t, F, s; trig_reduce=true)
2 / (4 + s^2)
```
"""
function laplace(expr, f, t, F, s; rules = nothing, trig_reduce = false)
    expr = expand(expr)

    if isequal(expr, 0)
        return 0
    end

    Dt = Differential(t)

    if rules === nothing
        rules = transform_rules(f, t, F, s; trig_reduce = trig_reduce)
    end

    # `rules` is a MatchMaker.RuleWorkspace: `nothing` means no rule fired, and
    # non-symbolic subjects (e.g. plain numbers) need Const-wrapping to match
    ex = value(expr)
    transformed = rules(ex isa SymbolicT ? ex : SConst(ex))

    if transformed !== nothing && !isequal(transformed, ex)
        return wrap(transformed)
    end

    # t-derivative rule ((Dt^n)(f(t)) -> s^n*F(s) - s^(n-1)*f(0) - s^(n-2)*f'(0) - ... - f^(n-1)(0))
    n, expr = unwrap_der(expr, Dt)
    if n != 0 && isequal(expr, f(t))
        f0 = Symbolics.variables(:𝒻0, 0:(n - 1))
        transformed = s^n * F(s)
        for i in 1:n
            transformed -= s^(n - i) * f0[i]
        end

        return transformed
    end

    terms = Symbolics.terms(expr)
    result = 0

    # unable to apply linearity, so return based on definition
    if length(terms) == 1 && length(filter(x -> _is_free_of(x, t), _true_factors(terms[1]))) == 0
        # rewrite products and powers of trig/hyperbolic functions as sums of
        # single harmonics, which the rules handle (e.g. 2cos(t)sin(t) -> sin(2t))
        if trig_reduce
            reduced = SymbolicUtils.trig_reduce(unwrap(expr); vars = [unwrap(t)])
            if !isequal(reduced, unwrap(expr))
                # one-shot: re-reducing the output can recurse forever (a reduced
                # term may keep an unmatchable sum argument)
                transformed = laplace(wrap(reduced), f, t, F, s, rules = rules, trig_reduce = false)
                if !_has_integral(transformed)
                    return transformed
                end
            end
        end
        return Integral(t in ClosedInterval(0, Inf))(expr * exp(-s * t))
    end

    for term in terms
        factors = _true_factors(term)
        constant = filter(x -> _is_free_of(x, t), factors)
        if !isempty(constant)
            result += laplace(term / constant[1], f, t, F, s, rules = rules, trig_reduce = trig_reduce) * constant[1]
        else
            result += laplace(term, f, t, F, s, rules = rules, trig_reduce = trig_reduce)
        end
    end

    return result
end

function laplace(expr::CNum, f, t, F, s; kwargs...)
    return wrap(laplace(unwrap(expr), f, t, F, s; kwargs...))
end

function laplace(expr::Equation, f, t, F, s; kwargs...)
    return laplace(expr.lhs, f, t, F, s; kwargs...) ~ laplace(expr.rhs, f, t, F, s; kwargs...)
end

# postprocess_root prevents automatic evaluation of sqrt to its floating point value
function processed_sqrt(x)
    return postprocess_root(term(sqrt, x))
end

# Extract `(is_hyperbolic, ω)` from the s-free constant term `a` of `(s + c)^2 + a`.
# Negative numeric literals and symbolic `-u^2` select hyperbolic forms;
# symbolic `u^2` unwraps to `u` directly, and everything else uses `processed_sqrt`.
function _lp_quad_freq(@nospecialize(a))
    ua = unwrap_const(a)
    if ua isa Real
        return ua < 0 ? (true, processed_sqrt(-a)) : (false, processed_sqrt(a))
    end
    if iscall(a) && operation(a) === (*)
        args = arguments(a)
        if length(args) == 2 && isequal(unwrap_const(args[1]), -1)
            inner = args[2]
            if iscall(inner) && operation(inner) === (^) && isequal(unwrap_const(arguments(inner)[2]), 2)
                return (true, arguments(inner)[1])
            end
        end
    end
    if iscall(a) && operation(a) === (^) && isequal(unwrap_const(arguments(a)[2]), 2)
        return (false, arguments(a)[1])
    end
    return (false, processed_sqrt(a))
end

_lp_exp_shift(c, t) = SU._iszero(c) ? 1 : exp(-c * t)

function _build_inverse_laplace_ruleset()
    t = MatchMaker.param(LAP_T; type = Number, shape = SU.ShapeVecT())
    s = MatchMaker.param(LAP_S; type = Number, shape = SU.ShapeVecT())
    slot = MatchMaker.slot
    optional = MatchMaker.optional
    segment = MatchMaker.segment

    @syms a b c n w

    # frequency/shift/phase slots must not bind expressions containing s, or s
    # leaks into the t-domain result
    free_a = MatchMaker.Constraint(_lp_free_of, [slot(a), s])
    free_b = MatchMaker.Constraint(_lp_free_of, [slot(b), s])
    free_c = MatchMaker.Constraint(_lp_free_of, [slot(c), s])
    free_w = MatchMaker.Constraint(_lp_free_of, [segment(w), s])
    cons_a = MatchMaker.Constraint[free_a]
    cons_ac = MatchMaker.Constraint[free_a, free_c]

    neg_ab(vals) = SU._iszero(vals[1] + vals[2])
    triple_ab(vals) = SU._iszero(vals[1] - 3 * vals[2])
    # exact numbers are squared as BigInt so that the square cannot wrap around
    function sq_wa(vals)
        coeff = unwrap_const(vals[1])
        return SU._iszero((coeff isa Union{Integer, Rational} ? big(coeff) : coeff)^2 - vals[2])
    end
    cons_neg_ab = MatchMaker.Constraint[free_a, MatchMaker.Constraint(neg_ab, [slot(b), slot(a)])]
    cons_3a_ab = MatchMaker.Constraint[free_a, MatchMaker.Constraint(triple_ab, [slot(b), slot(a)])]
    cons_phase = MatchMaker.Constraint[free_a, free_b, free_w, MatchMaker.Constraint(sq_wa, [segment(w), slot(a)])]

    freeshift = MatchMaker.slotspec(nothing; default = 0)
    intspec = MatchMaker.slotspec(_is_pos_int)
    fracspec = MatchMaker.slotspec(_is_pos_frac)
    wseg = MatchMaker.segmentspec(nothing; min = 0)
    vs_shift_a = Dict(a => freeshift)
    vs_shift_c = Dict(c => freeshift)
    vs_power = Dict(a => freeshift, n => intspec)
    vs_power_frac = Dict(a => freeshift, n => fracspec)
    vs_phase = Dict(w => wseg)

    return MatchMaker.RuleSet(
        MatchMaker.CompiledRule[
            MatchMaker.mmrule(
                1 / (s + optional(a)) => (
                    v ->
                    _lp_exp_shift(v[a], MatchMaker.getparam(v, LAP_T))
                );
                vars = vs_shift_a, constraints = cons_a
            ),
            MatchMaker.mmrule(
                1 / (optional(a) - s) => (
                    v ->
                    -_lp_exp_shift(-v[a], MatchMaker.getparam(v, LAP_T))
                );
                vars = vs_shift_a, constraints = cons_a
            ),

            MatchMaker.mmrule(
                1 / (s + optional(a))^slot(n) => (
                    v -> let
                        tv = MatchMaker.getparam(v, LAP_T)
                        nn = unwrap_const(v[n])
                        tv^(nn - 1) * _lp_exp_shift(v[a], tv) / _exact_factorial(nn - 1)
                    end
                ); vars = vs_power, constraints = cons_a
            ),
            MatchMaker.mmrule(
                1 / (s + optional(a))^slot(n) => (
                    v -> let
                        tv = MatchMaker.getparam(v, LAP_T)
                        tv^(v[n] - 1) * _lp_exp_shift(v[a], tv) / term(gamma, v[n])
                    end
                ); vars = vs_power_frac, constraints = cons_a
            ),
            MatchMaker.mmrule(1 / (2 * s^(3 / 2)) => processed_sqrt(t) / term(sqrt, pi)),

            # quadratic denominators (s + c)^2 ± ω^2: optional(c) unifies unshifted
            # and damped forms; _lp_quad_freq unifies symbolic/numeric and trig/hyperbolic
            MatchMaker.mmrule(
                1 / ((optional(c) + s)^2 + slot(a)) => (
                    v -> let
                        tv = MatchMaker.getparam(v, LAP_T)
                        is_hyp, ω = _lp_quad_freq(v[a])
                        ex = _lp_exp_shift(v[c], tv)
                        ex * (is_hyp ? sinh(ω * tv) : sin(ω * tv)) / ω
                    end
                ); vars = vs_shift_c, constraints = cons_ac
            ),
            MatchMaker.mmrule(
                (optional(c) + s) / ((optional(c) + s)^2 + slot(a)) => (
                    v -> let
                        tv = MatchMaker.getparam(v, LAP_T)
                        is_hyp, ω = _lp_quad_freq(v[a])
                        ex = _lp_exp_shift(v[c], tv)
                        ex * (is_hyp ? cosh(ω * tv) : cos(ω * tv))
                    end
                ); vars = vs_shift_c, constraints = cons_ac
            ),

            # squared oscillatory quadratic denominators (s^2 + ω^2)^2
            MatchMaker.mmrule(
                s / (s^2 + slot(a))^2 => (
                    v -> let
                        is_hyp, ω = _lp_quad_freq(v[a])
                        is_hyp && return nothing
                        tv = MatchMaker.getparam(v, LAP_T)
                        tv * sin(ω * tv) / (2 * ω)
                    end
                ); constraints = cons_a
            ),
            MatchMaker.mmrule(
                1 / (s^2 + slot(a))^2 => (
                    v -> let
                        is_hyp, ω = _lp_quad_freq(v[a])
                        is_hyp && return nothing
                        tv = MatchMaker.getparam(v, LAP_T)
                        (sin(ω * tv) - ω * tv * cos(ω * tv)) / (2 * ω^3)
                    end
                ); constraints = cons_a
            ),
            MatchMaker.mmrule(
                s^2 / (s^2 + slot(a))^2 => (
                    v -> let
                        is_hyp, ω = _lp_quad_freq(v[a])
                        is_hyp && return nothing
                        tv = MatchMaker.getparam(v, LAP_T)
                        (sin(ω * tv) + ω * tv * cos(ω * tv)) / (2 * ω)
                    end
                ); constraints = cons_a
            ),
            # `-a`/`3a` can't be pattern terms for numeric frequencies (signs and
            # coefficients collapse into literals), so the numerator constant is its
            # own slot constraint-paired to the denominator frequency
            MatchMaker.mmrule(
                (slot(b) + s^2) / (s^2 + slot(a))^2 => (
                    v -> let
                        is_hyp, ω = _lp_quad_freq(v[a])
                        is_hyp && return nothing
                        tv = MatchMaker.getparam(v, LAP_T)
                        tv * cos(ω * tv)
                    end
                ); constraints = cons_neg_ab
            ),
            MatchMaker.mmrule(
                s * (slot(b) + s^2) / (s^2 + slot(a))^2 => (
                    v -> let
                        is_hyp, ω = _lp_quad_freq(v[a])
                        is_hyp && return nothing
                        tv = MatchMaker.getparam(v, LAP_T)
                        cos(ω * tv) - ω * tv * sin(ω * tv)
                    end
                ); constraints = cons_neg_ab
            ),
            MatchMaker.mmrule(
                s * (slot(b) + s^2) / (s^2 + slot(a))^2 => (
                    v -> let
                        is_hyp, ω = _lp_quad_freq(v[a])
                        is_hyp && return nothing
                        tv = MatchMaker.getparam(v, LAP_T)
                        cos(ω * tv) + ω * tv * sin(ω * tv)
                    end
                ); constraints = cons_3a_ab
            ),

            # phase-shifted forms: segment(w) captures signed/multi-factor coefficients
            # (including `-1 * a`, `-3`, and `1`), with w^2 == a matching symbolic and numeric squares
            MatchMaker.mmrule(
                (s * sin(slot(b)) + segment(w) * cos(slot(b))) / (s^2 + slot(a)) => (
                    v -> let
                        tv = MatchMaker.getparam(v, LAP_T)
                        sin(v[b] + v[w] * tv)
                    end
                ); vars = vs_phase, constraints = cons_phase
            ),
            MatchMaker.mmrule(
                (s * cos(slot(b)) + segment(w) * sin(slot(b))) / (s^2 + slot(a)) => (
                    v -> let
                        tv = MatchMaker.getparam(v, LAP_T)
                        cos(v[b] - v[w] * tv)
                    end
                ); vars = vs_phase, constraints = cons_phase
            ),
        ], MatchMaker.DiscrimNet
    )
end

# F and f aren't used here, but are here for future-proofing
function inverse_transform_rules(F, s, f, t)
    s, t = value(s), value(t)
    params = Dict{Symbol, SymbolicUtils.BasicSymbolic{SymbolicUtils.SymReal}}(
        LAP_T => t, LAP_S => s,
    )
    return MatchMaker.RuleWorkspace(
        _laplace_ruleset(_INVERSE_LAPLACE_RULESET, _build_inverse_laplace_ruleset); params
    )
end

# Inverse transform of a proper rational term (A*s + B)/(a*s^2 + b*s + c) with an
# irreducible or unfactored quadratic denominator, via completing the square:
# a*s^2 + b*s + c = a*((s + α)^2 + β), α = b/(2a), β = (4ac - b^2)/(4a^2).
# Returns `nothing` if `expr` is not such a degree-<=1-over-degree-2 rational in `s`.
function _inverse_quadratic(expr, s, t)
    den = expand(denominator(expr))
    isequal(den, 1) && return nothing
    num = expand(numerator(expr))

    # denominator must be exactly degree 2 in s
    c0 = substitute(den, Dict(s => 0))
    d1 = expand(Symbolics.derivative(den, s))
    c1 = substitute(d1, Dict(s => 0))
    c2 = expand(Symbolics.derivative(d1, s) / 2)
    (_is_free_of(c0, s) && _is_free_of(c1, s) && _is_free_of(c2, s)) || return nothing
    isequal(c2, 0) && return nothing
    isequal(expand(den - (c2 * s^2 + c1 * s + c0)), 0) || return nothing

    # numerator must be at most degree 1 in s
    b0 = substitute(num, Dict(s => 0))
    b1 = substitute(expand(Symbolics.derivative(num, s)), Dict(s => 0))
    (_is_free_of(b0, s) && _is_free_of(b1, s)) || return nothing
    isequal(expand(num - (b1 * s + b0)), 0) || return nothing

    # complete the square: den = c2*((s + α)^2 + β)
    α = c1 / (2 * c2)
    β = (4 * c2 * c0 - c1^2) / (4 * c2^2)

    # rewrite numerator over u = s + α: b1*s + b0 = b1*(s + α) + (b0 - b1*α)
    A = b1 / c2                 # coefficient of (s + α)
    B = (b0 - b1 * α) / c2        # constant

    uβ = unwrap_const(unwrap(β))
    if uβ isa Real && uβ < 0
        # distinct real roots -> hyperbolic form
        ω = processed_sqrt(-β)
        return exp(-α * t) * (A * cosh(ω * t) + (B / ω) * sinh(ω * t))
    elseif uβ isa Real && iszero(uβ)
        # repeated real root
        return exp(-α * t) * (A + B * t)
    else
        # complex-conjugate roots (or symbolic β) -> damped harmonic form
        ω = processed_sqrt(β)
        return exp(-α * t) * (A * cos(ω * t) + (B / ω) * sin(ω * t))
    end
end

"""
    inverse_laplace(expr, F, s, f, t)

Performs the inverse Laplace transform of `expr` with respect to the variable `s`, where `F(s)` is the Laplace transform of `f(t)`. Returns the transformed expression in terms of `t`.

Note that `f(t)` and `F(s)` should be defined using `@syms`.

Will perform partial fraction decomposition and linearity before applying the inverse Laplace transform rules. When unable to find a result, returns `nothing`.

# Examples

```jldoctest
julia> using Symbolics

julia> import Nemo, Groebner

julia> @variables t, s
2-element Vector{Num}:
 t
 s

julia> @syms f(t)::Real F(s)::Real
(f, F)

julia> inverse_laplace(7/(s+3)^3, F, s, f, t)
(7//2)*exp(-3t)*(t^2)

julia> inverse_laplace((s+2)/(s^2 - 3s - 4), F, s, f, t)
-(1//5)*exp(-t) + (6//5)*exp(4t)

julia> inverse_laplace(1/s^4, F, s, f, t)
(t^3) / 6
```
"""
function inverse_laplace(expr, F, s, f, t; rules = nothing, warns = true)
    if isequal(expr, 0)
        return 0
    end

    # check for partial fractions
    partial_fractions = partial_frac_decomposition(expr, s, warns = warns)
    if partial_fractions !== nothing && !isequal(partial_fractions, expr)
        return inverse_laplace(partial_fractions, F, s, f, t, warns = warns)
    end

    if rules === nothing
        rules = inverse_transform_rules(F, s, f, t)
    end

    # `rules` is a MatchMaker.RuleWorkspace: `nothing` means no rule fired, and
    # non-symbolic subjects (e.g. plain numbers) need Const-wrapping to match
    ex = value(expr)
    transformed = rules(ex isa SymbolicT ? ex : SConst(ex))

    if transformed !== nothing && !isequal(transformed, ex)
        return wrap(transformed)
    end

    _terms = terms(numerator(expr)) ./ denominator(expr)

    result = 0
    if length(_terms) == 1 && length(filter(x -> _is_free_of(x, s), _true_factors(_terms[1]))) == 0
        # try completing the square for irreducible/unfactored quadratic denominators
        quad = _inverse_quadratic(expr, s, t)
        quad !== nothing && return quad
        warns && @warn "Inverse laplace failed: $expr"
        return nothing # no result
    end

    for term in _terms
        factors = _true_factors(term)
        constant = filter(x -> _is_free_of(x, s), factors)
        non_constant = filter(x -> !_is_free_of(x, s), factors)
        if !isempty(constant)
            transformed_term = inverse_laplace(prod(non_constant), F, s, f, t, rules = rules, warns = warns)
            isnothing(transformed_term) && return nothing
            result += transformed_term * prod(constant)
        else
            transformed_term = inverse_laplace(term, F, s, f, t, rules = rules, warns = warns)
            isnothing(transformed_term) && return nothing
            result += transformed_term
        end
    end

    return result
end

function inverse_laplace(expr::Equation, F, s, f, t; warns = true)
    return inverse_laplace(expr.lhs, F, s, f, t, warns = warns) ~ inverse_laplace(expr.rhs, F, s, f, t, warns = warns)
end

"""
    laplace_solve_ode(eq, f, t, f0)
    
Solves the ordinary differential equation `eq` for the function `f(t)` using the Laplace transform method.
    
    `f0` is a vector of initial conditions evaluated at `t=0` (`[f(0), f'(0), f''(0), ...]`, must be same length as order of `eq`).

# Examples

```jldoctest
julia> using Symbolics

julia> @variables t, s
2-element Vector{Num}:
 t
 s

julia> @syms f(t)::Real F(s)::Real
(f, F)

julia> Dt = Differential(t)
Differential(t, 1)

julia> laplace_solve_ode(Dt(f(t)) + 3f(t) ~ t^2*exp(-3t) + t*exp(-2t) + t, f, t, [1])
-(1//9) - exp(-2t) + (19//9)*exp(-3t) + (1//3)*t + exp(-2t)*t + (1//3)*exp(-3t)*(t^3)

julia> laplace_solve_ode((Dt^2)(f(t)) + f(t) ~ 2 + 2cos(t), f, t, [0, 0])
(2//1) - (2//1)*cos(t) + sin(t)*t

julia> laplace_solve_ode((Dt^3)(f(t)) - Dt(f(t)) ~ 6 - 3t^2, f, t, [1, 1, 1])
exp(t) + t^3
```
"""
function laplace_solve_ode(eq, f, t, f0; warns = true)
    s = variable(:𝓈)
    @syms 𝓕(s)

    # transform equation
    transformed_eq = laplace(eq, f, t, 𝓕, s)
    # substitute in initial conditions
    transformed_eq = substitute(transformed_eq, Dict(𝓕(s) => variable(:𝓕), [variable(:𝒻0, i - 1) => f0[i] for i in 1:length(f0)]...))
    transformed_eq = expand(transformed_eq.lhs - transformed_eq.rhs)

    # solve for/isolate F(s)
    F_terms = 0
    other_terms = []
    for term in terms(transformed_eq)
        if isempty(get_variables(term, [variable(:𝓕)]))
            push!(other_terms, -1 * term)
        else
            F_terms += term / variable(:𝓕) # assumes term is something times F
        end
    end

    if isempty(other_terms)
        other_terms = 0
    end

    # (a + b + ...)*F(s) = (c + d + ...)  ->  F(s) = (c + d + ...) / (a + b + ...)
    transformed_soln = simplify(sum(other_terms ./ F_terms))

    # perform inverse laplace transform to get f(t)
    return expand(inverse_laplace(transformed_soln, 𝓕, s, f, t, warns = warns))
end
