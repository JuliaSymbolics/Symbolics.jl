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

# constraint-shaped `(vals) -> Bool` wrapper pairing a bound slot with the live `LAP_T` value
_lp_free_of_t(vals) = _is_free_of(vals[1], vals[2])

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
    return unwrap(laplace(wrap(ex), wrap(f), wrap(t), wrap(F), wrap(s);
                          trig_reduce=trig_reduce))
end

function _build_laplace_ruleset(trig_reduce::Bool)
    t = MatchMaker.param(LAP_T; type = Number, shape = SU.ShapeVecT())
    s = MatchMaker.param(LAP_S; type = Number, shape = SU.ShapeVecT())
    F = MatchMaker.param(LAP_F; type = LAP_FNTYPE, shape = SU.ShapeVecT())
    f = MatchMaker.param(LAP_FUN; type = LAP_FNTYPE, shape = SU.ShapeVecT())

    MatchMaker.@slots a b g n m u x
    MatchMaker.@segments c

    free_t_a = MatchMaker.Constraint(_lp_free_of_t, [a, t])
    free_t_b = MatchMaker.Constraint(_lp_free_of_t, [b, t])
    lin_t_x = MatchMaker.Constraint(_lp_lin_t, [x, t])
    free_seg_c = MatchMaker.Constraint(_lp_free_of_t, [c, t])
    cons_a = MatchMaker.Constraint[free_t_a]
    cons_ab = MatchMaker.Constraint[free_t_a, free_t_b]
    cons_x = MatchMaker.Constraint[lin_t_x]
    cons_c = MatchMaker.Constraint[free_seg_c]

    return MatchMaker.RuleSet(MatchMaker.CompiledRule[
    MatchMaker.mmrule(SConst(1) => 1/s),
    MatchMaker.mmrule(t => 1/s^2),
    MatchMaker.mmrule(t^n => (v -> factorial(unwrap_const(v[n])) / MatchMaker.getparam(v, LAP_S)^(v[n] + 1));
                      vars = Dict(n => MatchMaker.slotspec(_is_nonneg_int))),
    # `sqrt(t)` and `t^(1//2)` are distinct stored forms — both are listed
    MatchMaker.mmrule(t^(1//2) => term(sqrt, pi)/(2 * s^(3/2))),
    MatchMaker.mmrule(sqrt(t) => term(sqrt, pi)/(2 * s^(3/2))),
    MatchMaker.mmrule(t^n => (v -> term(gamma, v[n] + 1) / MatchMaker.getparam(v, LAP_S)^(v[n] + 1));
                      vars = Dict(n => MatchMaker.slotspec(_is_frac_power))),
    # `t^(-m)` is stored as the quotient `1/t^m`
    MatchMaker.mmrule(1/t^m => (v -> term(gamma, 1 - v[m]) / MatchMaker.getparam(v, LAP_S)^(1 - v[m]));
                      vars = Dict(m => MatchMaker.slotspec(x -> _is_frac_power(-unwrap_const(x))))),
    MatchMaker.mmrule(exp(x) => (v -> (k = _lp_coef(v[x], v); 1/(-k + MatchMaker.getparam(v, LAP_S)))),
                      constraints = cons_x),
    MatchMaker.mmrule(exp(u)^n => (v -> _lp_recurse(v, exp(v[n] * v[u]), nothing, trig_reduce)); # exp(u)^n = exp(n*u)
                      vars = Dict(n => MatchMaker.slotspec(_is_nonneg_int))),
    MatchMaker.mmrule(sin(x) => (v -> (k = _lp_coef(v[x], v); k/(k^2 + MatchMaker.getparam(v, LAP_S)^2))),
                      constraints = cons_x),
    MatchMaker.mmrule(cos(x) => (v -> (k = _lp_coef(v[x], v); MatchMaker.getparam(v, LAP_S)/(k^2 + MatchMaker.getparam(v, LAP_S)^2))),
                      constraints = cons_x),
    MatchMaker.mmrule(sinh(x) => (v -> (k = _lp_coef(v[x], v); k/(-k^2 + MatchMaker.getparam(v, LAP_S)^2))),
                      constraints = cons_x),
    MatchMaker.mmrule(cosh(x) => (v -> (k = _lp_coef(v[x], v); MatchMaker.getparam(v, LAP_S)/(-k^2 + MatchMaker.getparam(v, LAP_S)^2))),
                      constraints = cons_x),
    MatchMaker.mmrule(t*sin(t) => 2s/(1 + s^2)^2),
    MatchMaker.mmrule(t*sin(x) => (v -> (k = _lp_coef(v[x], v); 2*k*MatchMaker.getparam(v, LAP_S) / (k^2 + MatchMaker.getparam(v, LAP_S)^2)^2)),
                      constraints = cons_x),
    MatchMaker.mmrule(t*cos(t) => (s^2 - 1) / (1 + s^2)^2),
    MatchMaker.mmrule(t*cos(x) => (v -> (k = _lp_coef(v[x], v); (-k^2 + MatchMaker.getparam(v, LAP_S)^2) / (k^2 + MatchMaker.getparam(v, LAP_S)^2)^2)),
                      constraints = cons_x),
    MatchMaker.mmrule(sin(t) - t*cos(t) => 2 / (1 + s^2)^2),
    MatchMaker.mmrule(sin(a*t) - a*t*cos(a*t) => 2*a^3 / (a^2 + s^2)^2,
                      constraints = cons_a),
    MatchMaker.mmrule(sin(t) + t*cos(t) => 2s^2 / (1 + s^2)^2),
    MatchMaker.mmrule(sin(a*t) + a*t*cos(a*t) => 2*a*s^2 / (a^2 + s^2)^2,
                      constraints = cons_a),
    MatchMaker.mmrule(cos(a*t) - a*t*sin(a*t) => s*(-a^2 + s^2) / (a^2 + s^2)^2,
                      constraints = cons_a),
    MatchMaker.mmrule(cos(a*t) + a*t*sin(a*t) => s*(s^2 + 3*a^2) / (a^2 + s^2)^2,
                      constraints = cons_a),
    MatchMaker.mmrule(sin(b + a*t) => (s*sin(b) + a*cos(b)) / (a^2 + s^2),
                      constraints = cons_ab),
    MatchMaker.mmrule(cos(b + a*t) => (s*cos(b) - a*sin(b)) / (a^2 + s^2),
                      constraints = cons_ab),
    MatchMaker.mmrule(exp(a*t) * sin(b*t) => b / (b^2 + (-a+s)^2),
                      constraints = cons_ab),
    MatchMaker.mmrule(exp(a*t) * cos(b*t) => (-a+s) / (b^2 + (-a+s)^2),
                      constraints = cons_ab),
    MatchMaker.mmrule(exp(a*t) * sinh(b*t) => b / (-b^2 + (-a+s)^2),
                      constraints = cons_ab),
    MatchMaker.mmrule(exp(a*t) * cosh(b*t) => (-a+s) / (-b^2 + (-a+s)^2),
                      constraints = cons_ab),
    MatchMaker.mmrule(t^n * exp(a*t) => (v -> factorial(unwrap_const(v[n])) / (-v[a] + MatchMaker.getparam(v, LAP_S))^(v[n] + 1));
                      vars = Dict(n => MatchMaker.slotspec(_is_nonneg_int)),
                      constraints = cons_a),
    MatchMaker.mmrule(t*exp(a*t) => 1 / (-a + s)^(2),
                      constraints = cons_a),
    MatchMaker.mmrule(t^n * exp(t) => (v -> factorial(unwrap_const(v[n])) / (MatchMaker.getparam(v, LAP_S) - 1)^(v[n] + 1));
                      vars = Dict(n => MatchMaker.slotspec(_is_nonneg_int))),
    MatchMaker.mmrule(t*exp(t) => 1 / (s - 1)^(2)),
    MatchMaker.mmrule(exp(c*t) * g => (v -> _lp_recurse(v, v[g], v[c], trig_reduce)); # s-shift rule (coefficient has >= 1 factor)
                      vars = Dict(c => MatchMaker.segmentspec(nothing; min = 1)),
                      constraints = cons_c),
    MatchMaker.mmrule(exp(t) * g => (v -> _lp_recurse(v, v[g], 1, trig_reduce))), # s-shift rule, coefficient-free exp(t)
    MatchMaker.mmrule(exp(c*t) / g => (v -> _lp_recurse(v, 1/v[g], v[c], trig_reduce)); # s-shift rule, negative powers are stored as quotients
                      vars = Dict(c => MatchMaker.segmentspec(nothing; min = 1)),
                      constraints = cons_c),
    MatchMaker.mmrule(exp(t) / g => (v -> _lp_recurse(v, 1/v[g], 1, trig_reduce))), # s-shift rule, coefficient-free exp(t)
    # L{t^n * g(t)} = (-1)^n d^n/ds^n L{g(t)}. The nothing-on-integral guard
    # stops the rule looping on untransformable g.
    MatchMaker.mmrule(t^n * g => (v -> (
        G = _lp_recurse(v, v[g], nothing, trig_reduce);
        nn = unwrap_const(v[n]);
        sv = MatchMaker.getparam(v, LAP_S);
        _has_integral(G) ? nothing : unwrap(expand_derivatives((-1)^nn * (Differential(sv)^nn)(G)))
    )); vars = Dict(n => MatchMaker.slotspec(_is_pos_int))),
    MatchMaker.mmrule(t * g => (v -> (
        G = _lp_recurse(v, v[g], nothing, trig_reduce);
        sv = MatchMaker.getparam(v, LAP_S);
        _has_integral(G) ? nothing : unwrap(expand_derivatives(-(Differential(sv))(G)))
    ))),
    MatchMaker.mmrule(f(a + t) => exp(a*s)*F(s); # t-shift rule
                      constraints = cons_a),
    MatchMaker.mmrule(f(t) => F(s)),
], MatchMaker.DiscrimNet)
end

# The rule sets are typed globals populated in `__init__` since hashconsing
# doesn't survive deserialization from a precompiled image.
global _LAPLACE_RULESET_NOREDUCE::MatchMaker.RuleSet{MatchMaker.DiscrimNet}
global _LAPLACE_RULESET_REDUCE::MatchMaker.RuleSet{MatchMaker.DiscrimNet}

function _init_laplace_rulesets()
    global _LAPLACE_RULESET_NOREDUCE = _build_laplace_ruleset(false)
    global _LAPLACE_RULESET_REDUCE = _build_laplace_ruleset(true)
    return nothing
end

function transform_rules(f, t, F, s; trig_reduce=false)
    f, t, F, s = value(f), value(t), value(F), value(s)
    params = Dict{Symbol, SymbolicUtils.BasicSymbolic{SymbolicUtils.SymReal}}(
        LAP_T => t, LAP_S => s, LAP_F => F, LAP_FUN => f,
    )
    ruleset = trig_reduce ? _LAPLACE_RULESET_REDUCE : _LAPLACE_RULESET_NOREDUCE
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
function laplace(expr, f, t, F, s; rules=nothing, trig_reduce=false)
    expr = expand(expr)

    if isequal(expr, 0)
        return 0
    end

    Dt = Differential(t)

    if rules === nothing
        rules = transform_rules(f, t, F, s; trig_reduce=trig_reduce)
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
        f0 = Symbolics.variables(:𝒻0, 0:(n-1))
        transformed = s^n*F(s)
        for i = 1:n
            transformed -= s^(n-i)*f0[i]
        end

        return transformed
    end

    terms = Symbolics.terms(expr)
    result = 0

    # unable to apply linearity, so return based on definition
    if length(terms) == 1 && length(filter(x->_is_free_of(x, t), _true_factors(terms[1]))) == 0
        # rewrite products and powers of trig/hyperbolic functions as sums of
        # single harmonics, which the rules handle (e.g. 2cos(t)sin(t) -> sin(2t))
        if trig_reduce
            reduced = SymbolicUtils.trig_reduce(unwrap(expr); vars = [unwrap(t)])
            if !isequal(reduced, unwrap(expr))
                # one-shot: re-reducing the output can recurse forever (a reduced
                # term may keep an unmatchable sum argument)
                transformed = laplace(wrap(reduced), f, t, F, s, rules=rules, trig_reduce=false)
                if !_has_integral(transformed)
                    return transformed
                end
            end
        end
        return Integral(t in ClosedInterval(0, Inf))(expr*exp(-s*t))
    end

    for term in terms
        factors = _true_factors(term)
        constant = filter(x -> _is_free_of(x, t), factors)
        if !isempty(constant)
            result += laplace(term / constant[1], f, t, F, s, rules=rules, trig_reduce=trig_reduce) * constant[1]
        else 
            result += laplace(term, f, t, F, s, rules=rules, trig_reduce=trig_reduce)
        end
    end

    return result
end

function laplace(expr::Equation, f, t, F, s; kwargs...)
    return laplace(expr.lhs, f, t, F, s; kwargs...) ~ laplace(expr.rhs, f, t, F, s; kwargs...)
end

# postprocess_root prevents automatic evaluation of sqrt to its floating point value
function processed_sqrt(x)
    return postprocess_root(term(sqrt, x))
end

# Inverse-transform rule table. Numeric constants never store as squares (`9`,
# not `3^2`) and signs collapse into literals (`s^2 - 9` stores as `-9 + s^2`),
# so frequency forms come in two versions each: `a^2`/`b^2` patterns for
# symbolic frequencies, and `s^2 + a` patterns with a sign predicate on `a`
# for numeric ones, where `a` binds the squared frequency directly. Expanded
# unfactored quadratics match neither — `_inverse_quadratic` completes the
# square for those.

_lp_poslit(x) = (ux = unwrap_const(x); ux isa Real && ux > 0)
_lp_neglit(x) = (ux = unwrap_const(x); ux isa Real && ux < 0)

function _build_inverse_laplace_ruleset()
    t = MatchMaker.param(LAP_T; type = Number, shape = SU.ShapeVecT())
    s = MatchMaker.param(LAP_S; type = Number, shape = SU.ShapeVecT())
    slot = MatchMaker.slot
    optional = MatchMaker.optional

    @syms a b c n

    # frequency/shift/phase slots must not bind expressions containing s, or s
    # leaks into the t-domain result
    free_s(vals) = _is_free_of(vals[1], vals[2])
    cons_a = MatchMaker.Constraint[MatchMaker.Constraint(free_s, [slot(a), s])]
    cons_ab = MatchMaker.Constraint[MatchMaker.Constraint(free_s, [slot(a), s]), MatchMaker.Constraint(free_s, [slot(b), s])]
    cons_b = MatchMaker.Constraint[MatchMaker.Constraint(free_s, [slot(b), s])]
    cons_bc = MatchMaker.Constraint[MatchMaker.Constraint(free_s, [slot(b), s]), MatchMaker.Constraint(free_s, [slot(c), s])]
    cons_c = MatchMaker.Constraint[MatchMaker.Constraint(free_s, [slot(c), s])]

    neg_ab(vals) = SU._iszero(vals[1] + vals[2])
    triple_ab(vals) = SU._iszero(vals[1] - 3vals[2])
    cons_neg_ab = MatchMaker.Constraint[MatchMaker.Constraint(neg_ab, [slot(b), slot(a)])]
    cons_3a_ab = MatchMaker.Constraint[MatchMaker.Constraint(triple_ab, [slot(b), slot(a)])]

    freeshift = MatchMaker.slotspec(nothing; default = 0)
    possq = MatchMaker.slotspec(_lp_poslit)
    negsq = MatchMaker.slotspec(_lp_neglit)
    intspec = MatchMaker.slotspec(_is_pos_int)
    fracspec = MatchMaker.slotspec(_is_pos_frac)
    vs_power = Dict(a => freeshift, n => intspec)
    vs_power_frac = Dict(a => freeshift, n => fracspec)
    vs_poslit = Dict(a => possq)
    vs_neglit = Dict(a => negsq)
    vs_shift_poslit = Dict(a => possq)
    vs_shift_neglit = Dict(a => negsq)
    vs_ab_num = Dict(a => possq)

    return MatchMaker.RuleSet(MatchMaker.CompiledRule[
        MatchMaker.mmrule(1/(s + optional(a)) => (v ->
            SU._iszero(v[a]) ? 1 : exp(-v[a] * MatchMaker.getparam(v, LAP_T)));
                          vars = Dict(a => freeshift), constraints = cons_a),

        MatchMaker.mmrule(1/(s + optional(a))^slot(n) => (v -> let
            tv = MatchMaker.getparam(v, LAP_T)
            nn = unwrap_const(v[n])
            ex = SU._iszero(v[a]) ? 1 : exp(-v[a] * tv)
            tv^(nn - 1) * ex / factorial(nn - 1)
        end); vars = vs_power, constraints = cons_a),
        MatchMaker.mmrule(1/(s + optional(a))^slot(n) => (v -> let
            tv = MatchMaker.getparam(v, LAP_T)
            ex = SU._iszero(v[a]) ? 1 : exp(-v[a] * tv)
            tv^(v[n] - 1) * ex / term(gamma, v[n])
        end); vars = vs_power_frac, constraints = cons_a),
        MatchMaker.mmrule(1/(2 * s^(3/2)) => processed_sqrt(t)/term(sqrt, pi)),

        MatchMaker.mmrule(1/(slot(a)^2 + s^2) => sin(slot(a)*t)/slot(a); constraints = cons_a),
        MatchMaker.mmrule(s/(slot(a)^2 + s^2) => cos(slot(a)*t); constraints = cons_a),
        MatchMaker.mmrule(s/(slot(a)^2 + s^2)^2 => t*sin(slot(a)*t)/(2slot(a)); constraints = cons_a),
        MatchMaker.mmrule((-slot(a)^2 + s^2)/(slot(a)^2 + s^2)^2 => t*cos(slot(a)*t); constraints = cons_a),
        MatchMaker.mmrule(1/(slot(a)^2 + s^2)^2 => (sin(slot(a)*t) - slot(a)*t*cos(slot(a)*t))/(2*slot(a)^3); constraints = cons_a),
        MatchMaker.mmrule(s^2/(slot(a)^2 + s^2)^2 => (sin(slot(a)*t) + slot(a)*t*cos(slot(a)*t))/(2slot(a)); constraints = cons_a),
        MatchMaker.mmrule(s*(-slot(a)^2 + s^2)/(slot(a)^2 + s^2)^2 => cos(slot(a)*t) - slot(a)*t*sin(slot(a)*t); constraints = cons_a),
        MatchMaker.mmrule(s*(3*slot(a)^2 + s^2)/(slot(a)^2 + s^2)^2 => cos(slot(a)*t) + slot(a)*t*sin(slot(a)*t); constraints = cons_a),

        MatchMaker.mmrule((s*sin(slot(b)) + slot(a)*cos(slot(b)))/(slot(a)^2 + s^2) => sin(slot(b) + slot(a)*t); constraints = cons_ab),
        MatchMaker.mmrule((s*cos(slot(b)) - slot(a)*sin(slot(b)))/(slot(a)^2 + s^2) => cos(slot(b) + slot(a)*t); constraints = cons_ab),

        MatchMaker.mmrule(1/(s^2 - slot(b)^2) => sinh(slot(b)*t)/slot(b); constraints = cons_b),
        MatchMaker.mmrule(s/(s^2 - slot(b)^2) => cosh(slot(b)*t); constraints = cons_b),

        MatchMaker.mmrule(1/((slot(c) + s)^2 + slot(b)^2) => exp(-slot(c)*t)*sin(slot(b)*t)/slot(b); constraints = cons_bc),
        MatchMaker.mmrule((slot(c) + s)/((slot(c) + s)^2 + slot(b)^2) => exp(-slot(c)*t)*cos(slot(b)*t); constraints = cons_bc),
        MatchMaker.mmrule(1/((slot(c) + s)^2 - slot(b)^2) => exp(-slot(c)*t)*sinh(slot(b)*t)/slot(b); constraints = cons_bc),
        MatchMaker.mmrule((slot(c) + s)/((slot(c) + s)^2 - slot(b)^2) => exp(-slot(c)*t)*cosh(slot(b)*t); constraints = cons_bc),

        # numeric-frequency rules: callable right-hand sides because
        # `processed_sqrt` must run after `a` is bound
        MatchMaker.mmrule(1/(s^2 + slot(a)) => (v -> let w = processed_sqrt(v[a])
            sin(w * MatchMaker.getparam(v, LAP_T)) / w
        end); vars = vs_poslit),
        MatchMaker.mmrule(s/(s^2 + slot(a)) => (v -> cos(processed_sqrt(v[a]) * MatchMaker.getparam(v, LAP_T)));
                          vars = vs_poslit),
        MatchMaker.mmrule(s/(s^2 + slot(a))^2 => (v -> let w = processed_sqrt(v[a])
            MatchMaker.getparam(v, LAP_T) * sin(w * MatchMaker.getparam(v, LAP_T)) / (2w)
        end); vars = vs_poslit),
        MatchMaker.mmrule(1/(s^2 + slot(a))^2 => (v -> let w = processed_sqrt(v[a])
            tv = MatchMaker.getparam(v, LAP_T)
            (sin(w * tv) - w * tv * cos(w * tv)) / (2 * w^3)
        end); vars = vs_poslit),
        MatchMaker.mmrule(s^2/(s^2 + slot(a))^2 => (v -> let w = processed_sqrt(v[a])
            tv = MatchMaker.getparam(v, LAP_T)
            (sin(w * tv) + w * tv * cos(w * tv)) / (2w)
        end); vars = vs_poslit),
        # `-a`/`3a` can't be pattern terms for numeric frequencies (signs and
        # coefficients collapse into literals), so the numerator constant is its
        # own slot constraint-paired to the denominator frequency
        MatchMaker.mmrule((slot(b) + s^2)/(s^2 + slot(a))^2 => (v -> let w = processed_sqrt(v[a])
            MatchMaker.getparam(v, LAP_T) * cos(w * MatchMaker.getparam(v, LAP_T))
        end); vars = vs_ab_num, constraints = cons_neg_ab),
        MatchMaker.mmrule(s*(slot(b) + s^2)/(s^2 + slot(a))^2 => (v -> let w = processed_sqrt(v[a])
            tv = MatchMaker.getparam(v, LAP_T)
            cos(w * tv) - w * tv * sin(w * tv)
        end); vars = vs_ab_num, constraints = cons_neg_ab),
        MatchMaker.mmrule(s*(slot(b) + s^2)/(s^2 + slot(a))^2 => (v -> let w = processed_sqrt(v[a])
            tv = MatchMaker.getparam(v, LAP_T)
            cos(w * tv) + w * tv * sin(w * tv)
        end); vars = vs_ab_num, constraints = cons_3a_ab),

        MatchMaker.mmrule(1/(s^2 + slot(a)) => (v -> let w = processed_sqrt(-v[a])
            sinh(w * MatchMaker.getparam(v, LAP_T)) / w
        end); vars = vs_neglit),
        MatchMaker.mmrule(s/(s^2 + slot(a)) => (v -> cosh(processed_sqrt(-v[a]) * MatchMaker.getparam(v, LAP_T)));
                          vars = vs_neglit),

        MatchMaker.mmrule(1/((slot(c) + s)^2 + slot(a)) => (v -> let w = processed_sqrt(v[a])
            tv = MatchMaker.getparam(v, LAP_T)
            exp(-v[c] * tv) * sin(w * tv) / w
        end); vars = vs_shift_poslit, constraints = cons_c),
        MatchMaker.mmrule((slot(c) + s)/((slot(c) + s)^2 + slot(a)) => (v -> let w = processed_sqrt(v[a])
            tv = MatchMaker.getparam(v, LAP_T)
            exp(-v[c] * tv) * cos(w * tv)
        end); vars = vs_shift_poslit, constraints = cons_c),
        MatchMaker.mmrule(1/((slot(c) + s)^2 + slot(a)) => (v -> let w = processed_sqrt(-v[a])
            tv = MatchMaker.getparam(v, LAP_T)
            exp(-v[c] * tv) * sinh(w * tv) / w
        end); vars = vs_shift_neglit, constraints = cons_c),
        MatchMaker.mmrule((slot(c) + s)/((slot(c) + s)^2 + slot(a)) => (v -> let w = processed_sqrt(-v[a])
            tv = MatchMaker.getparam(v, LAP_T)
            exp(-v[c] * tv) * cosh(w * tv)
        end); vars = vs_shift_neglit, constraints = cons_c),
    ], MatchMaker.DiscrimNet)
end

# typed global populated in `__init__` for the same reason as the forward rule sets
global _INVERSE_LAPLACE_RULESET::MatchMaker.RuleSet{MatchMaker.DiscrimNet}

function _init_inverse_laplace_ruleset()
    global _INVERSE_LAPLACE_RULESET = _build_inverse_laplace_ruleset()
    return nothing
end

# F and f aren't used here, but are here for future-proofing
function inverse_transform_rules(F, s, f, t)
    s, t = value(s), value(t)
    params = Dict{Symbol, SymbolicUtils.BasicSymbolic{SymbolicUtils.SymReal}}(
        LAP_T => t, LAP_S => s,
    )
    return MatchMaker.RuleWorkspace(_INVERSE_LAPLACE_RULESET; params)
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
    isequal(expand(den - (c2*s^2 + c1*s + c0)), 0) || return nothing

    # numerator must be at most degree 1 in s
    b0 = substitute(num, Dict(s => 0))
    b1 = substitute(expand(Symbolics.derivative(num, s)), Dict(s => 0))
    (_is_free_of(b0, s) && _is_free_of(b1, s)) || return nothing
    isequal(expand(num - (b1*s + b0)), 0) || return nothing

    # complete the square: den = c2*((s + α)^2 + β)
    α = c1 / (2*c2)
    β = (4*c2*c0 - c1^2) / (4*c2^2)

    # rewrite numerator over u = s + α: b1*s + b0 = b1*(s + α) + (b0 - b1*α)
    A = b1 / c2                 # coefficient of (s + α)
    B = (b0 - b1*α) / c2        # constant

    uβ = unwrap_const(β)
    if uβ isa Real && uβ < 0
        # distinct real roots -> hyperbolic form
        ω = processed_sqrt(-β)
        return exp(-α*t) * (A*cosh(ω*t) + (B/ω)*sinh(ω*t))
    elseif uβ isa Real && iszero(uβ)
        # repeated real root
        return exp(-α*t) * (A + B*t)
    else
        # complex-conjugate roots (or symbolic β) -> damped harmonic form
        ω = processed_sqrt(β)
        return exp(-α*t) * (A*cos(ω*t) + (B/ω)*sin(ω*t))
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
function inverse_laplace(expr, F, s, f, t; rules=nothing, warns=true)
    if isequal(expr, 0)
        return 0
    end
    
    # check for partial fractions
    partial_fractions = partial_frac_decomposition(expr, s, warns=warns)
    if partial_fractions !== nothing && !isequal(partial_fractions, expr)
        return inverse_laplace(partial_fractions, F, s, f, t, warns=warns)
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
            transformed_term = inverse_laplace(prod(non_constant), F, s, f, t, rules=rules, warns=warns)
            isnothing(transformed_term) && return nothing
            result += transformed_term * constant[1]
        else
            transformed_term = inverse_laplace(term, F, s, f, t, rules=rules, warns=warns)
            isnothing(transformed_term) && return nothing
            result += transformed_term
        end
    end

    return result
end

function inverse_laplace(expr::Equation, F, s, f, t; warns=true)
    return inverse_laplace(expr.lhs, F, s, f, t, warns=warns) ~ inverse_laplace(expr.rhs, F, s, f, t, warns=warns)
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
function laplace_solve_ode(eq, f, t, f0; warns=true)
    s = variable(:𝓈)
    @syms 𝓕(s)

    # transform equation
    transformed_eq = laplace(eq, f, t, 𝓕, s)
    # substitute in initial conditions
    transformed_eq = substitute(transformed_eq, Dict(𝓕(s) => variable(:𝓕), [variable(:𝒻0, i-1) => f0[i] for i=1:length(f0)]...))
    transformed_eq = expand(transformed_eq.lhs - transformed_eq.rhs)

    # solve for/isolate F(s)
    F_terms = 0
    other_terms = []
    for term in terms(transformed_eq)
        if isempty(get_variables(term, [variable(:𝓕)]))
            push!(other_terms, -1*term)
        else
            F_terms += term/variable(:𝓕) # assumes term is something times F
        end
    end

    if isempty(other_terms)
        other_terms = 0
    end

    # (a + b + ...)*F(s) = (c + d + ...)  ->  F(s) = (c + d + ...) / (a + b + ...)
    transformed_soln = simplify(sum(other_terms ./ F_terms))

    # perform inverse laplace transform to get f(t)
    return expand(inverse_laplace(transformed_soln, 𝓕, s, f, t, warns=warns))
end
