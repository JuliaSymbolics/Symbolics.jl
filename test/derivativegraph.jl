using Symbolics
using SymbolicUtils
using Test
using LinearAlgebra
using Symbolics: value, unwrap, dstar_derivative, dstar_jacobian, jacobian

# Standard derivative
@variables x
D = Differential(x)

@test isequal(dstar_derivative(x, x), expand_derivatives(D(x)))
@test isequal(dstar_derivative(2x, x), expand_derivatives(D(2x)))
@test isequal(dstar_derivative(x^2, x), expand_derivatives(D(x^2)))
@test isequal(expand(dstar_derivative(sin(cos(x)) * cos(cos(x)), x)), expand_derivatives(D(sin(cos(x)) * cos(cos(x)))))
@test isequal(expand(dstar_derivative(cos(sin(exp(2x)) + cos(exp(2x))), x)), expand(expand_derivatives(D(cos(sin(exp(2x)) + cos(exp(2x)))))))
@test isequal(expand(dstar_derivative(2sin(x^4 - x) + 3cos(2x), x)), expand(expand_derivatives(D(2sin(x^4 - x) + 3cos(2x)))))
@test isequal(expand(dstar_derivative(2x * exp(x) + 2 * exp(x), x)), expand(expand_derivatives(D(2x * exp(x) + 2 * exp(x)))))

# Standard Jacobian
@variables x y z
Dx = Differential(x)
Dy = Differential(y)
Dz = Differential(z)

@test isequal(dstar_jacobian([x, y], [x, y]), jacobian([x, y], [x, y]))
@test isequal(dstar_jacobian([x, y, z], [x, y, z]), jacobian([x, y, z], [x, y, z]))
@test isequal(dstar_jacobian([x, y, z], [x]), jacobian([x, y, z], [x]))
@test isequal(dstar_jacobian([x], [x, y, z]), jacobian([x], [x, y, z]))
@test isequal(dstar_jacobian([x * y * z], [x, y, z]), jacobian([x * y * z], [x, y, z]))
@test isequal(dstar_jacobian([x * y * z, x + y + z, sqrt(x^2 + y^2 + z^2)], [x, y, z]), jacobian([x * y * z, x + y + z, sqrt(x^2 + y^2 + z^2)], [x, y, z]))
@test isequal(dstar_jacobian([(x^2 + y^2)^2, (x^2 + y^2)^2 * y], [x, y]), jacobian([(x^2 + y^2)^2, (x^2 + y^2)^2 * y], [x, y]))
@test isequal(expand.(dstar_jacobian([(x^2 + y^2) * y, (x^2 + y^2) * x^2 + (x^2 + y^2) * y^2], [x, y])), expand.(jacobian([(x^2 + y^2) * y, (x^2 + y^2) * x^2 + (x^2 + y^2) * y^2], [x, y])))

# Regression tests for parallel edges and edge splitting: factoring creates edges
# that may share endpoints with existing edges and whose reachability extends
# outside the factored subgraph; those outside paths must be preserved
p = x + y
q = x - y
r = p * q
s = p / q
t = r + s
u = r * s
# dstar's factored form can group terms differently than jacobian's expanded
# form (e.g. `(-x - y)` vs `(x + y)` factors that `expand` doesn't normalize the
# same way), so these compare values numerically instead of structurally
function dstar_jac_isapprox(roots, vars, subs)
    dj = dstar_jacobian(roots, vars)
    j = jacobian(roots, vars)
    dvals = Symbolics.value.(substitute.(dj, (subs,); fold = Val(true)))
    jvals = Symbolics.value.(substitute.(j, (subs,); fold = Val(true)))
    return isapprox(Float64.(dvals), Float64.(jvals); rtol = 1.0e-8)
end
xysubs = Dict(x => 2.3, y => 0.7)
@test dstar_jac_isapprox([t, u, t * u], [x, y], xysubs)
@test dstar_jac_isapprox([t, u, t * u, t * u + u], [x, y], xysubs)
u2 = x^2 + x
@test isequal(expand.(dstar_jacobian([u2^2, u2 * x^2], [x])), expand.(jacobian([u2^2, u2 * x^2], [x])))
@test isequal(expand.(dstar_jacobian([u2^2, u2 * x^2, u2 * x^2 + u2], [x])), expand.(jacobian([u2^2, u2 * x^2, u2 * x^2 + u2], [x])))
# Duplicate arguments: partial derivatives for identical argument positions are
# summed into a single edge
@test isequal(dstar_derivative(atan(x, x), x), expand_derivatives(Differential(x)(atan(x, x))))
@test isequal(dstar_derivative(x^x, x), expand_derivatives(Differential(x)(x^x)))
@test isequal(dstar_derivative(x^x * y + atan(x, x), x), expand_derivatives(Differential(x)(x^x * y + atan(x, x))))

# Edge case Jacobian
@test isequal(dstar_jacobian([x], [x, x]), jacobian([x], [x, x]))
@test isequal(dstar_jacobian([x, x], [x]), jacobian([x, x], [x]))
@test isequal(dstar_jacobian([x, x], [x, x]), jacobian([x, x], [x, x]))

# Duplicate roots and vars are deduplicated before graph construction
@test dstar_jac_isapprox([t, u, t * u, t * u], [x, y], xysubs)
@test isequal(expand.(dstar_jacobian([u2^2, u2 * x^2, u2^2], [x])), expand.(jacobian([u2^2, u2 * x^2, u2^2], [x])))
@test isequal(expand.(dstar_jacobian([t, u], [x, y, x])), expand.(jacobian([t, u], [x, y, x])))
@test dstar_jac_isapprox([t, u, t * u], [x, y, y, x], xysubs)

# Unregistered functions throw `DerivativeNotDefinedError` instead of asserting
unregistered_fn(a) = a
@register_symbolic unregistered_fn(a)
@test_throws Symbolics.DerivativeNotDefinedError dstar_derivative(unregistered_fn(x), x)

# Cases mirrored from test/diff.jl that exercise paths not covered above
@testset "diff.jl parity" begin
    @variables t σ ρ β alpha delta x1 x2 x3 b
    @test isequal(
        expand.(dstar_jacobian([σ * (y - x), x * (ρ - z) - y, x * y - β * z], [x, y, z])),
        expand.(jacobian([σ * (y - x), x * (ρ - z) - y, x * y - β * z], [x, y, z]))
    )
    # registered scalar functions
    for ex in [
            csch(t), hypot(x, y), Symbolics.ssqrt(1 + x^2), Symbolics.scbrt(1 + x^2),
            Symbolics.slog(1 + x^2), acos(x), abs2(x), x^(alpha - 1),
        ]
        var = only(intersect(Symbolics.get_variables(ex), Symbolics.unwrap.([t, x])))
        @test isequal(
            expand(Symbolics.unwrap(dstar_derivative(ex, var))),
            expand(expand_derivatives(Differential(var)(ex)))
        )
    end
    # issue #252: symbolic exponent inside a larger expression
    tmp = β * (alpha * exp(x1) * x2^(alpha - 1) + 1 - delta) / x3
    @test isequal(expand.(dstar_jacobian([tmp], [x1, x2])), expand.(jacobian([tmp], [x1, x2])))
    # literal constants as roots differentiate to zero rows
    @test isequal(dstar_jacobian([t, x, 42], [t, x]), jacobian([t, x, 42], [t, x]))
    # `ifelse` with a non-comparison condition function (diff.jl)
    @test isequal(
        dstar_derivative(ifelse(signbit(b), b^2, sqrt(b)), b),
        Symbolics.derivative(ifelse(signbit(b), b^2, sqrt(b)), b)
    )
    # unregistered function nested inside a registered one still throws
    unreg_inner(a) = a
    @register_symbolic unreg_inner(a)
    @test_throws Symbolics.DerivativeNotDefinedError dstar_derivative(hypot(x, unreg_inner(x)), x)
    # distinct elements of an array variable are independent
    @variables xv[1:3]
    xvc = collect(xv)
    @test isequal(dstar_jacobian([xvc[1]], xvc[2:3]), jacobian([xvc[1]], xvc[2:3]))
    # eager array operations scalarize before graph construction
    @variables yv[1:3]
    yvc = collect(yv)
    @test isequal(
        dstar_jacobian([LinearAlgebra.dot(yvc, xvc)], xvc),
        jacobian([LinearAlgebra.dot(yvc, xvc)], xvc)
    )
    @test isequal(dstar_jacobian([xvc' * xvc], xvc), jacobian([xvc' * xvc], xvc))
    @test isequal(
        dstar_jacobian([sum(xvc), prod(xvc)], xvc),
        jacobian([sum(xvc), prod(xvc)], xvc)
    )
    # `norm`/`dot` on unscalarized array variables expand eagerly, matching
    # `executediff` (diff.jl "Derivative of norm"/"dot" testsets)
    @variables yarr[1:3] aarr[1:3]
    yarr_c, aarr_c = collect(yarr), collect(aarr)
    @test isequal(dstar_jacobian([norm(xv)], xvc), jacobian([norm(xv)], xvc))
    @test isequal(dstar_jacobian([norm(xv)^2], xvc), jacobian([norm(xv)^2], xvc))
    @test isequal(dstar_jacobian([dot(yarr, xv)], xvc), jacobian([dot(yarr, xv)], xvc))
    # lazy array reductions are scalarized during graph construction
    @test isequal(
        dstar_derivative(sum(abs2, xv .- aarr), xvc[1]),
        Symbolics.derivative(sum(abs2, xv .- aarr), xvc[1])
    )
    @test isequal(dstar_jacobian([sum(xv)], xvc), jacobian([sum(xv)], xvc))
    @test isequal(
        dstar_jacobian([sum(abs2, xv .- aarr)], xvc),
        jacobian([sum(abs2, xv .- aarr)], xvc)
    )
    # scalarizing also handles reductions nested inside scalar expressions,
    # which `jacobian` rejects (issue #1990) — intentional extra capability
    obj = sum(abs2, xv .- aarr) + (x - 1)^2
    @test isequal(
        dstar_jacobian([obj], [xvc; x]),
        Symbolics.jacobian([Symbolics.scalarize(obj)], [xvc; x])
    )
    # `getindex` of a registered array function (diff.jl "Derivatives of
    # indexed array expressions") — the node's children are the call's args
    # and the partial is the registered array derivative indexed at the element
    @register_array_symbolic dg_foo(x, y) begin
        size = (2,)
        eltype = Real
        ndims = 1
    end
    @register_array_symbolic dg_dfoo1(x, y) begin
        size = (2,)
        eltype = Real
        ndims = 1
    end
    @register_array_symbolic dg_dfoo2(x, y) begin
        size = (2,)
        eltype = Real
        ndims = 1
    end
    @register_derivative dg_foo(x, y) 1 dg_dfoo1(x, y)
    @register_derivative dg_foo(x, y) 2 dg_dfoo2(x, y)
    aex = dg_foo(x + 2y, y)
    @test isequal(dstar_derivative(aex[1], x), Symbolics.derivative(aex[1], x))
    @test isequal(dstar_derivative(aex[1], y), Symbolics.derivative(aex[1], y))
    @test isequal(
        dstar_derivative(aex[2] + aex[1]^2 * y, x),
        Symbolics.derivative(aex[2] + aex[1]^2 * y, x)
    )
    @test isequal(
        dstar_jacobian(aex[1:2], [x, y]), Symbolics.jacobian(aex[1:2], [x, y])
    )
    # only literal integer indices select an element of the registered partial
    @variables dg_i::Integer
    for idx in (1:2, dg_i)
        @test_throws Symbolics.DerivativeNotDefinedError dstar_derivative(unwrap(aex[idx]), x)
    end
    # `Operator` applications act as fresh variables and differentiate to
    # zero, matching `executediff` (diff.jl "non-Differential operators")
    struct DGOp <: SymbolicUtils.Operator end
    op_ex = Symbolics.STerm(DGOp(), [x]; type = Real, shape = UnitRange{Int}[])
    @test isequal(dstar_derivative(op_ex, x), Symbolics.derivative(op_ex, x))
    @test isequal(
        dstar_derivative(op_ex * x + sin(op_ex), x),
        Symbolics.derivative(op_ex * x + sin(op_ex), x)
    )
    # nested `Differential` terms are `Operator` applications too
    @test isequal(
        dstar_derivative(Differential(y)(x), x),
        Symbolics.derivative(Differential(y)(x), x)
    )
    @test isequal(
        dstar_derivative(t * Differential(y)(x) + x^2, x),
        Symbolics.derivative(t * Differential(y)(x) + x^2, x)
    )
end

# Called symbolic functions / dependent variables: partials are symbolic
# `Differential(arg_i)(expr)` edge values, reproducing `chain_diff`
@testset "depvars" begin
    @variables t x y x(t) y(t) z(t) u(..) w(..)
    @test isequal(dstar_derivative(x, t), Symbolics.derivative(x, t))
    @test isequal(dstar_derivative(sin(x), t), Symbolics.derivative(sin(x), t))
    @test isequal(dstar_derivative(u(x), t), Symbolics.derivative(u(x), t))
    @test isequal(dstar_derivative(w(x, y), x), Symbolics.derivative(w(x, y), x))
    @test isequal(dstar_derivative(w(x, y), t), Symbolics.derivative(w(x, y), t))
    @test isequal(dstar_derivative(w(x, x), x), Symbolics.derivative(w(x, x), x))
    # `D_x(w(x, x))` covers both positions; `derivative` counts it once each
    @test isequal(dstar_derivative(w(x, x), t), Differential(x)(w(x, x)) * Differential(t)(x))
    # diff.jl chain-rule testset: Dt(f(y(t))) = Dt(y) * Dy(f) — nested calls
    # need a separately-declared callable since `x` is bound to the `x(t)` term
    @variables f(..)
    @test isequal(dstar_derivative(f(y), t), expand_derivatives(Differential(t)(f(y))))
    @test isequal(dstar_derivative(f(y, z), t), expand_derivatives(Differential(t)(f(y, z))))
    # a depvar in the varset has dual role: leaf for its own column, but still
    # expands through its call arguments for other columns — `d(x(t))/dt`
    # stays `xˍt` even when `x(t)` is itself a differentiated variable
    @test isequal(dstar_jacobian([x], [x, t]), jacobian([x], [x, t]))
    @test isequal(
        dstar_jacobian([w(x, y)], [x, t]),
        [Symbolics.derivative(w(x, y), x) Symbolics.derivative(w(x, y), t)]
    )
    # a composed expression differentiates through every depvar consistently
    # with `derivative` (ordinary `jacobian` under-reports nested depvars —
    # `jacobian([w(x,y)],[t])` returns 0 where `derivative` expands, a
    # `search_variables` pre-filter artifact)
    expr = sin(x) * w(x, y) + z^2
    vars = [x, t, z]
    expected = [Symbolics.derivative(expr, v) for v in vars]'
    @test isequal(expand.(dstar_jacobian([expr], vars)), expand.(expected))
end

# `Differential` terms: `expand_derivatives`-resolvable ones populate their
# expansion's subgraph; residuals (differentials of opaque called functions)
# get edges to the inner expr's children with `executediff`-computed partials
@testset "differentials" begin
    @variables t x y x(t) y(t) z(t) u(..) w(..)
    D = Differential
    # resolvable differentials expand during construction
    @test isequal(
        dstar_derivative(sin(D(y)(x^2 + y)), x),
        expand_derivatives(D(x)(sin(D(y)(x^2 + y))))
    )
    @test isequal(dstar_derivative(D(y)(x^2 + y), t), 0)
    @test isequal(dstar_derivative(D(y)(x), x), Symbolics.derivative(D(y)(x), x))
    @test isequal(
        dstar_derivative(t * D(y)(x) + x^2, x),
        Symbolics.derivative(t * D(y)(x) + x^2, x)
    )
    # residual differentials of called functions
    @test isequal(
        dstar_derivative(D(y)(u(x, y)), x),
        expand_derivatives(D(x)(D(y)(u(x, y))))
    )
    @test isequal(
        dstar_derivative(D(y)(u(x, y)), y),
        expand_derivatives(D(y)(D(y)(u(x, y))))
    )
    @test isequal(dstar_derivative(D(y)(u(x, y)), z), 0)
    # differentiation through a residual is exact up to partial-derivative
    # ordering: `D_x(D_y(u))` vs ordinary's commuted `D_y(D_x(u))` — same value,
    # different term order (`isequal` is structural)
    @test isequal(
        dstar_derivative(D(y)(u(x, y)), t),
        D(x)(D(y)(u(x, y))) * expand_derivatives(D(t)(x)) +
            D(y)(D(y)(u(x, y))) * expand_derivatives(D(t)(y))
    )
    @test isequal(
        dstar_derivative(sin(D(y)(u(x, y))), t),
        cos(D(y)(u(x, y))) * dstar_derivative(D(y)(u(x, y)), t)
    )
    # nested differentials: same-iv produces higher-order terms, cross-iv nests
    # residual-on-residual, both matching the ordinary path term-for-term
    @test isequal(
        dstar_derivative(D(x)(D(x)(u(x))), t),
        expand_derivatives(D(t)(D(x)(D(x)(u(x)))))
    )
    @test isequal(
        dstar_derivative(D(x)(D(y)(u(x, y))), x),
        expand_derivatives(D(x)(D(x)(D(y)(u(x, y)))))
    )
    @test isequal(
        dstar_derivative(D(x)(D(y)(u(x, y))), y),
        expand_derivatives(D(y)(D(x)(D(y)(u(x, y)))))
    )
    # diff.jl: the derivative of an expression built from differential terms
    # itself produces nested differentials
    @variables b(t)
    Dt = Differential(t)
    expr = b - Dt(b)^2 * Dt(Dt(b))
    @test isequal(dstar_derivative(expr, t), expand_derivatives(Dt(expr)))
    @test isequal(dstar_derivative(Dt(Dt(t)), t), expand_derivatives(Dt(Dt(Dt(t)))))
    # nested differentials inside a larger expression
    @test isequal(
        dstar_derivative(sin(D(x)(D(y)(u(x, y)))), t),
        cos(D(x)(D(y)(u(x, y)))) * dstar_derivative(D(x)(D(y)(u(x, y))), t)
    )
    # differentials as call arguments: `w` depends on `x` both directly and
    # through `D_y(u)`, so the chain rule has both terms — `derivative` drops
    # the mediated term for direct depvar args (an occurrence-detection quirk;
    # its `t`-derivative keeps the term), D* keeps the complete sum
    dxy = D(x)(D(y)(u(x, y)))
    @test isequal(
        dstar_derivative(w(x, D(y)(u(x, y))), x),
        D(x)(w(x, D(y)(u(x, y)))) + dxy * D(D(y)(u(x, y)))(w(x, D(y)(u(x, y))))
    )
    # a `Differential` term used as a variable still expands through its inner
    # expression for other columns
    @test isequal(
        dstar_jacobian([D(y)(u(x, y))], [D(y)(u(x, y)), x]),
        [1 expand_derivatives(D(x)(D(y)(u(x, y))))]
    )
end

# `Integral` terms: the derivative is not a local per-argument partial (the
# Leibniz rule differentiates bounds and wraps the integrand's derivative in a
# new `Integral`), so the node gets shortcut edges to each var leaf carrying
# the whole `executediff` partial — the same oracle `derivative` uses
@testset "integrals" begin
    using Symbolics: Integral
    using DomainSets: ClosedInterval
    @variables t x a b y z u(..) v(..)
    I = Integral(x in ClosedInterval(a, b))
    # bound variables differentiate via the fundamental theorem; the
    # integration variable is bound and differentiates to zero; unrelated
    # variables stay zero
    @test isequal(dstar_derivative(I(x^2), a), Symbolics.derivative(I(x^2), a))
    @test isequal(dstar_derivative(I(x^2), b), Symbolics.derivative(I(x^2), b))
    @test isequal(dstar_derivative(I(x^2), x), Symbolics.derivative(I(x^2), x))
    @test isequal(dstar_derivative(I(x^2), z), Symbolics.derivative(I(x^2), z))
    # free variables inside the integrand differentiate inside the integral
    @test isequal(dstar_derivative(I(x^2 + y), y), Symbolics.derivative(I(x^2 + y), y))
    @test isequal(dstar_derivative(I(x^2 + y), a), Symbolics.derivative(I(x^2 + y), a))
    # composition through the integral node
    @test isequal(dstar_derivative(sin(I(x^2)), a), Symbolics.derivative(sin(I(x^2)), a))
    @test isequal(dstar_derivative(sin(I(x^2 + y)), y), Symbolics.derivative(sin(I(x^2 + y)), y))
    # symbolic bound expressions
    I2 = Integral(x in ClosedInterval(1, v(z)))
    @test isequal(dstar_derivative(I2(x^2), z), Symbolics.derivative(I2(x^2), z))
    # depvar inside the integrand: the atom column and the mediated column
    # both match `derivative` — the mediated term comes solely from the
    # `n -> t` shortcut edge's `executediff` total, never re-added by a chain
    @test isequal(dstar_derivative(I(u(t)^2), u(t)), Symbolics.derivative(I(u(t)^2), u(t)))
    @test isequal(dstar_derivative(I(u(t)^2), t), Symbolics.derivative(I(u(t)^2), t))
    # an integral in `vars` keeps the leaf column while still differentiating
    # for other variables
    @test isequal(
        dstar_jacobian([I(x^2)], Symbolics.unwrap.([I(x^2), a])),
        [1 Symbolics.derivative(I(x^2), a)]
    )
    # shared integral terms across roots — `jacobian`'s `search_variables`
    # pre-filter misses bound dependence, so compare against `derivative`
    expected = [Symbolics.derivative(e, v) for e in [I(x^2) * x, I(x^2)^2], v in [a, y]]
    @test isequal(dstar_jacobian([I(x^2) * x, I(x^2)^2], [a, y]), expected)
end

# `ifelse`: conditions are treated as piecewise-constant (matching
# `expand_derivatives`) and excluded from the derivative graph; branch partials
# become `ifelse(c, 1, 0)`/`ifelse(c, 0, 1)` edge values. `simplify` does not
# distribute scalars into branches, so compare numerically via `toexpr`/`eval`.
eval_subs(ex, subs) = eval(Symbolics.toexpr(substitute(Symbolics.unwrap(ex), subs; fold = Val(true))))
@testset "ifelse" begin
    exprs = [
        ifelse(x > 0, x^2, y),
        ifelse(x > 0, x^2, x^3),                  # both branches have nonzero derivatives
        ifelse(x^2 > 1, x^2, y),                  # subexpr shared between condition and branches
        ifelse(x > 0, ifelse(x > 1, x^2, x), y),  # nested
        ifelse(x > 0, ifelse(y > 0, x^2, y), x),  # nested, distinct conditions per path
        ifelse(x > 0, x^-1, y),                   # branch derivative Inf at boundary
        ifelse(x > 0, 1 / x, 1 / y),              # Div edge values under the guard
        y / ifelse(x > 0, x, 1),                  # ifelse node in a denominator
        ifelse(x > 0, x^2, y) * ifelse(x > 1, x, x),  # product: guard * non-guard ifelse value
        ifelse(x > 0, x^2, y) + ifelse(y > 0, y^2, x),  # distinct conditions must not merge
        ifelse(ifelse(x > 0, y > 0, x < 0), x^2, y),    # ifelse inside a condition stays opaque
        Symbolics.ifelse_eager(x > 0, x^2, x^3),
        Symbolics.ifelse_branching(x > 0, x^2, y),
        max(x, y),                                # ifelse inside an edge value
    ]
    for ex in exprs
        dj = dstar_jacobian([ex], [x, y])
        j = jacobian([ex], [x, y])
        for subs in (
                Dict(x => -1.5, y => 0.7), Dict(x => 2.3, y => -0.2),
                Dict(x => 0.0, y => 0.7),
            )
            @test isapprox(eval_subs.(dj, (subs,)), eval_subs.(j, (subs,)))
        end
    end
    # the condition must stay a genuine select: with a branch whose derivative
    # is Inf at the boundary, the guard multiplying the path product would
    # poison the result (`0*Inf` = NaN where the select gives 0)
    # the branch guards are local to D*; `ifelse` has no registered public rule
    for op in (ifelse, Symbolics.ifelse_eager, Symbolics.ifelse_branching), i in 2:3
        term = Symbolics.unwrap(op(x > 0, x, y))
        @test Symbolics.derivative_idx(term, i) === nothing
    end
    d = dstar_derivative(ifelse(x > 0, x^-1, y), x)
    @test isequal(d, ifelse(x > 0, -1 / x^2, 0))
    @test eval_subs(d, Dict(x => 0.0, y => 0.7)) == 0
    # complementary selects on the same condition merge into one, matching
    # `expand_derivatives`' `ifelse(c, Da, Db)` form exactly
    @test isequal(
        dstar_derivative(ifelse(x > 0, x^2, x^3), x),
        expand_derivatives(Differential(x)(ifelse(x > 0, x^2, x^3)))
    )
    @test isequal(dstar_derivative(ifelse(x > 0, x^2, x^3), x), ifelse(x > 0, 2x, 3x^2))
    # derivative w.r.t. a var reached through only one branch keeps the guard
    # on that branch's side
    @test isequal(dstar_derivative(ifelse(x > 0, x^2, y), y), ifelse(x > 0, 0, 1))
    @test isequal(
        dstar_derivative(y / ifelse(x > 0, x, 1), x),
        ifelse(x > 0, -y / ifelse(x > 0, x, 1)^2, 0)
    )
    # the `ifelse` variant is preserved through the fold
    @test isequal(
        dstar_derivative(Symbolics.ifelse_branching(x > 0, x^-1, y), x),
        Symbolics.ifelse_branching(x > 0, -1 / x^2, 0)
    )
    @test isequal(
        dstar_derivative(Symbolics.ifelse_eager(x > 0, x^2, x^3), x),
        Symbolics.ifelse_eager(x > 0, 2x, 3x^2)
    )
    # `ifelse_branching` lowers to real control flow, so a dead-zone DomainError
    # in the untaken branch must never execute — this fails if the guard were
    # left as a product factor evaluating `sqrt(-1.5)` unconditionally
    f_sqrt = eval(
        Symbolics.build_function(
            dstar_derivative(Symbolics.ifelse_branching(x > 0, sqrt(x), y), x), x, y
        )
    )
    @test f_sqrt(-1.5, 0.7) == 0
    @test f_sqrt(4.0, 0.7) == 0.25
    # a variable occurring only in the condition has zero derivative
    @test isequal(only(dstar_jacobian([ifelse(z > 0, x, y)], [z])), 0)
    # distinct Add keys can fold to the same select term: coefficients must
    # accumulate rather than overwrite (2 + 3 = 5, not 3)
    @test isequal(
        Symbolics._fold_ifelse_guards(
            unwrap(2ifelse(x > 0, y, 0) + 3y * ifelse(x > 0, 1, 0))
        ),
        5ifelse(x > 0, y, 0)
    )
end

domainlog(t) = t > 0 ? log(t) : throw(DomainError(t))
@register_symbolic domainlog(t)

@testset "lazy scalar branch derivatives" begin
    b = Symbolics.ifelse_branching
    c = x > 0
    nested = b(c, b(c, sqrt(x), 2), 3)
    product = b(c, sqrt(x), 2) * b(c, sqrt(x), 3)
    f(expr, diff) = Symbolics.build_function(diff(expr, x), x; expression = Val(false))
    jac_entry(expr, var) = only(dstar_jacobian([expr], [var]))
    points = [-1.0, 0.0, 4.0]

    @test f(nested, dstar_derivative).(points) == [0.0, 0.0, 0.25]
    @test f(product, dstar_derivative).(points) == [0.0, 0.0, 1.0]
    @test f(nested, jac_entry).(points) == [0.0, 0.0, 0.25]
    @test f(product, jac_entry).(points) == [0.0, 0.0, 1.0]

    g = domainlog(x) > 0
    guarded_sum = b(x > 0, b(g, 0, x), 0) + b(x > 1, b(g, 0, 2x), 0)
    shared = b(g, x, 2x)
    guarded_shared = b(x > 0, b(x > 1, shared, 0), b(x > 2, shared, 0))
    for diff in (dstar_derivative, jac_entry)
        @test f(guarded_sum, diff).((-1.0, 0.5, 2.0)) == (0, 1, 0)
        @test f(guarded_shared, diff).((-1.0, 0.5, 2.0)) == (0, 0, 1)
    end

    # Inactive-branch overflow: shared high-degree powers must stay under the
    # union of active branch conditions so inactive finite inputs return zero.
    r_f32 = b(x < 1, 2x^21, 0) + b(x < 2, 3x^21, 0)
    r_f16 = b(x < 1, 2x^6, 0) + b(x < 2, 3x^6, 0)
    r_f64 = b(x < 1, 2x^400, 0) + b(x < 2, 3x^400, 0)
    r_else = b(x > 1, 0, 2x^21) + b(x > 2, 0, 3x^21)
    r_mixed = b(x < 1, 2x^21, 0) + b(x > 2, 0, 3x^21)
    u_dom = b(domainlog(x) > 0, x, 0)
    r_dom = b(x > 0, 2u_dom, 0) + b(x > 1, 3u_dom, 0)
    for simp in (false, true)
        for s in (
                dstar_derivative(r_f32, x; simplify = simp),
                only(dstar_jacobian([r_f32], [x]; simplify = simp)),
            )
            fn = build_function(s, x; expression = Val{false})
            @test iszero(fn(100.0f0))
            @test fn(0.5) == 105 * 0.5^20
            @test fn(1.5) == 63 * 1.5^20
        end
        for s in (
                dstar_derivative(r_f16, x; simplify = simp),
                only(dstar_jacobian([r_f16], [x]; simplify = simp)),
            )
            fn = build_function(s, x; expression = Val{false})
            @test iszero(fn(Float16(10)))
            @test fn(0.5) == 30 * 0.5^5
        end
        for s in (
                dstar_derivative(r_f64, x; simplify = simp),
                only(dstar_jacobian([r_f64], [x]; simplify = simp)),
            )
            fn = build_function(s, x; expression = Val{false})
            @test iszero(fn(10.0))
            @test fn(0.5) == 2000 * 0.5^399
        end
        for r_other in (r_else, r_mixed)
            for s in (
                    dstar_derivative(r_other, x; simplify = simp),
                    only(dstar_jacobian([r_other], [x]; simplify = simp)),
                )
                fn = build_function(s, x; expression = Val{false})
                @test iszero(fn(100.0f0))
            end
        end
        for s in (
                dstar_derivative(r_dom, x; simplify = simp),
                only(dstar_jacobian([r_dom], [x]; simplify = simp)),
            )
            fn = build_function(s, x; expression = Val{false})
            @test fn(-1.0) == 0.0
            @test fn(0.5) == 0.0
            @test fn(2.0) == 5.0
        end
    end
end

@testset "shared conditional continuations" begin
    @variables x z w
    count_conditionals(ex) = ex isa Expr ? (ex.head === :if) + sum(count_conditionals, ex.args; init = 0) : 0
    count_eager_calls(ex) = ex isa Expr ? (ex.head === :call && ex.args[1] === Symbolics.ifelse_eager) + sum(count_eager_calls, ex.args; init = 0) : 0
    for op in (ifelse, Symbolics.ifelse_eager, Symbolics.ifelse_branching)
        for n in (5, 10)
            root = foldl(1:n; init = x) do continuation, i
                op(z > i, 2continuation, 3continuation)
            end
            for sensitivity in (dstar_derivative(root, x), only(dstar_jacobian([root], [x])))
                u = Symbolics.unwrap(sensitivity)
                @test operation(u) === (*)
                @test length(arguments(u)) == n
                @test all(a -> operation(a) === op, arguments(u))
                code = build_function(sensitivity, z; expression = Val{true})
                if op === Symbolics.ifelse_eager
                    @test count_conditionals(code) == 0
                    @test count_eager_calls(code) == n
                else
                    @test count_conditionals(code) == n
                end
                slope = build_function(sensitivity, z; expression = Val{false})
                @test slope.(1:(n + 1)) == [2^k * 3^(n - k) for k in 0:n]
            end
        end
    end

    b = Symbolics.ifelse_branching
    for n in (4, 6, 8)
        root = foldl(1:n; init = x) do continuation, i
            b(z > i, 2continuation + b(w > i, 4continuation, 0), 3continuation)
        end
        for sensitivity in (dstar_derivative(root, x), only(dstar_jacobian([root], [x])))
            code = build_function(sensitivity, z, w; expression = Val{true})
            @test count_conditionals(code) <= 2n
            slope = build_function(sensitivity, z, w; expression = Val{false})
            for zv in (0.0, 2.5, n + 1.0), wv in (0.0, 2.5, n + 1.0)
                expected = prod(zv > i ? (wv > i ? 6 : 2) : 3 for i in 1:n)
                @test slope(zv, wv) == expected
            end
        end
    end

    # Guard folding must stay linear/DAG-shared on a deep guard-free coefficient
    @variables c::Bool
    probe_a(d) = begin
        p = foldl((acc, _) -> 1 / (acc + 1) + 1 / (acc + 2), 1:d; init = z)
        r = x * p + b(c, x, 0)
        return p, r
    end
    p10, r10 = probe_a(10)
    p20, r20 = probe_a(20)
    @test isequal(dstar_derivative(r10, x), p10 + b(c, 1, 0))
    @test isequal(dstar_derivative(r20, x), p20 + b(c, 1, 0))
    a10 = @allocated dstar_derivative(r10, x)
    a20 = @allocated dstar_derivative(r20, x)
    @test a20 < 4 * max(a10, 1)

    # Sum of single-arm guards reaching a shared continuation must not expand exponentially
    probe_b(n) = foldl((acc, i) -> b(z > i, 2acc, 0) + b(w > i, 3acc, 0), 1:n; init = x)
    for n in (6, 12, 16)
        u = probe_b(n)
        s = dstar_derivative(u, x)
        code = build_function(s, z, w; expression = Val{true})
        @test count_conditionals(code) <= 3n
        slope = build_function(s, z, w; expression = Val{false})
        @test slope(n + 1.0, n + 1.0) == 5^n
        @test slope(n + 1.0, 0.0) == 2^n
        @test slope(0.0, n + 1.0) == 3^n
        @test slope(0.0, 0.0) == 0
    end
    ub8, ub16 = probe_b(8), probe_b(16)
    dstar_derivative(ub8, x)
    dstar_derivative(ub16, x)
    ab8 = @allocated dstar_derivative(ub8, x)
    ab16 = @allocated dstar_derivative(ub16, x)
    @test ab16 < 4 * max(ab8, 1)

    # Single-pass complementary guard pairing: preserve coefficients/collisions
    # and keep allocation growth subquadratic on wide unmatched sums.
    @variables c1::Bool c2::Bool a1 a2 a3
    mixed_sum = unwrap(2a1 * b(c1, 1, 0) + 3a2 * b(c1, 0, 1) + 4a3 * b(c2, 0, 1) + b(c1, 2a1, 3a2))
    folded_mixed = Symbolics._fold_ifelse_guards(mixed_sum)
    @test isequal(folded_mixed, unwrap(2b(c1, 2a1, 3a2) + 4b(c2, 0, a3)))
    fm = build_function(Num(folded_mixed), c1, c2, a1, a2, a3; expression = Val{false})
    for cv1 in (false, true), cv2 in (false, true)
        expected = (cv1 ? 2 * 1.0 + 2.0 : 3 * 2.0 + 6.0) + (cv2 ? 0.0 : 4 * 5.0)
        @test fm(cv1, cv2, 1.0, 2.0, 5.0) == expected
    end
    make_else_sum(n) = SymbolicUtils.add_worker(
        Symbolics.VartypeT,
        Symbolics.SymbolicT[unwrap(b(z > i, 0, 1) * (x + i)) for i in 1:n]
    )
    es256, es512 = make_else_sum(256), make_else_sum(512)
    fes256 = Symbolics._fold_ifelse_guards(es256)
    fes512 = Symbolics._fold_ifelse_guards(es512)
    al256 = @allocated Symbolics._fold_ifelse_guards(es256)
    al512 = @allocated Symbolics._fold_ifelse_guards(es512)
    @test al512 < 3 * max(al256, 1)
    ff256 = build_function(Num(fes256), x, z; expression = Val{false})
    @test ff256(0.0, 0.0) == 256 * 257 ÷ 2
    @test ff256(0.0, 300.0) == 0.0
    ff512 = build_function(Num(fes512), x, z; expression = Val{false})
    @test ff512(0.0, 0.0) == 512 * 513 ÷ 2
    @test ff512(0.0, 600.0) == 0.0

    # Nested lazy guards must compose exact activation predicates and emit linear conditionals
    nested_b(n) = foldl(1:n; init = x) do a, i
        b(z > i, b(w > i, 2a, 0), 0) + b(z < -i, b(w < -i, 3a, 0), 0)
    end
    for n in (4, 8, 12)
        r_nest = nested_b(n)
        for s in (dstar_derivative(r_nest, x), only(dstar_jacobian([r_nest], [x])))
            for cse in (false, true)
                code = build_function(s, z, w; expression = Val{true}, cse)
                @test count_conditionals(code) <= 8n
                slope = build_function(s, z, w; expression = Val{false}, cse)
                @test slope(n + 1.0, n + 1.0) == 2^n
                @test slope(-(n + 1.0), -(n + 1.0)) == 3^n
                @test slope(0.0, 0.0) == 0
                @test slope(n + 1.0, 0.0) == 0
            end
        end
    end

    # Active-guard deduplication and type inference for _dstar_branch_parts
    op_then = Symbolics._DStarBranch(b, true)
    br1 = Symbolics._dstar_branch(op_then, unwrap(z > 1), unwrap(x))
    @test Base.return_types(Symbolics._dstar_branch_parts, (Symbolics.SymbolicT,)) == [Symbolics._DStarBranchParts]
    @test Symbolics._dstar_branch_parts(br1) !== nothing
    br_scaled = unwrap(2 * Num(br1))
    @test Symbolics._dstar_branch_parts(br_scaled) !== nothing
    ag_rep = Symbolics._dstar_active_guard(
        SymbolicUtils.add_worker(
            Symbolics.VartypeT,
            Symbolics.SymbolicT[
                Symbolics._dstar_branch(op_then, unwrap(z > (i ÷ 2)), unwrap(x + i * w)) for i in 1:8
            ]
        )
    )
    @test ag_rep !== nothing
    code_ag = build_function(Num(ag_rep[2]), z; expression = Val{true}, cse = false)
    count_comparisons(ex) = if ex isa Expr
        is_cmp = ex.head === :call && (
            ex.args[1] in (:(<), :(>), :(<=), :(>=)) ||
                ex.args[1] in (<, >, <=, >=)
        )
        return (is_cmp ? 1 : 0) + sum(count_comparisons, ex.args; init = 0)
    else
        return 0
    end
    @test count_comparisons(code_ag) == 5
    f_ag = build_function(Num(ag_rep[2]), z; expression = Val{false})
    @test f_ag(-1.0) == false
    @test f_ag(1.5) == true
    @test f_ag(10.0) == true
    make_active_sum(n) = SymbolicUtils.add_worker(
        Symbolics.VartypeT,
        Symbolics.SymbolicT[
            Symbolics._dstar_branch(op_then, unwrap(z > i), unwrap(x + i * w)) for i in 1:n
        ]
    )
    as256, as512 = make_active_sum(256), make_active_sum(512)
    Symbolics._dstar_active_guard(as256)
    Symbolics._dstar_active_guard(as512)
    aag256 = @allocated Symbolics._dstar_active_guard(as256)
    aag512 = @allocated Symbolics._dstar_active_guard(as512)
    @test aag512 < 3 * max(aag256, 1)
end

# Array symbolics
@variables z[1:3]
@test isequal(dstar_jacobian(z, z), jacobian(z, z))
@test isequal(dstar_jacobian(2z, z), jacobian(2z, z))

include(joinpath(@__DIR__, "..", "benchmark", "spherical_harmonics.jl"))

@testset "spherical harmonics fixture" begin
    @variables hx hy hz
    Y = spherical_harmonics(4, hx, hy, hz)
    at = Dict(hx => 0.3, hy => 0.5, hz => 0.7)
    value_at(ex) = Float64(Symbolics.value(substitute(ex, at; fold = Val(true))))
    index(l, m) = l^2 + l + m + 1
    @test value_at(Y[index(1, 0)]) ≈ sqrt(3 / (4π)) * 0.7
    @test value_at(Y[index(1, -1)]) ≈ -sqrt(3 / (4π)) * 0.3
    @test value_at(Y[index(1, 1)]) ≈ -sqrt(3 / (4π)) * 0.5
    @test value_at(Y[index(3, -2)]) ≈ sqrt(105 / π) / 2 * 0.3 * 0.5 * 0.7
end

@variables sx sy sz
sh_vars = [sx, sy, sz]

# max_l=4 -> 16 expressions
sh4 = Num.(spherical_harmonics(4, sx, sy, sz))
@test isequal(dstar_jacobian(sh4, sh_vars), jacobian(sh4, sh_vars))

# max_l=5 -> 25 expressions
# (more dominator/postdominator sharing than max_l=4 exercises).
sh5 = Num.(spherical_harmonics(5, sx, sy, sz))
@test isequal(expand.(dstar_jacobian(sh5, sh_vars)), expand.(jacobian(sh5, sh_vars)))

sh13 = Num.(spherical_harmonics(13, sx, sy, sz))
# large enough that dstar_jacobian and jacobian accumulate floating point errors, so sub in vars and use isapprox
let
    dj = dstar_jacobian(sh13, sh_vars)
    j = jacobian(sh13, sh_vars)
    subs = Dict(sx => 0.3, sy => 0.5, sz => 0.7)
    dvals = Symbolics.value.(substitute.(dj, (subs,)))
    jvals = Symbolics.value.(substitute.(j, (subs,)))
    @test isapprox(Float64.(dvals), Float64.(jvals); rtol = 1.0e-8)
end

# Random-DAG fuzzing against `jacobian` in exact rational arithmetic. Divisors
# are `1 + b^2`, so every case is finite.
@testset "fuzz" begin
    using Random
    Random.seed!(7)
    @variables fx fy fz
    fsubs = Dict(fx => big(23) // 10, fy => big(7) // 10, fz => big(11) // 10)
    exact(m) = Symbolics.value.(substitute.(m, (fsubs,); fold = Val(true)))

    function rand_expr(depth, pool)
        depth <= 0 && return rand(vcat([fx, fy, fz], pool))
        a = rand_expr(depth - 1, pool)
        b = rand_expr(depth - 1, pool)
        rand() < 0.3 && (b = a) # duplicate arguments exercise identical-child edges
        op = rand([+, -, *, /])
        op === (/) ? a / (1 + b^2) : op(a, b)
    end

    for _ in 1:50
        pool = [rand_expr(rand(1:2), Num[]) for _ in 1:rand(1:3)]
        roots = [rand_expr(rand(2:4), pool) for _ in 1:rand(1:3)]
        rand() < 0.4 && length(roots) > 1 && push!(roots, rand(roots))
        vars = [fx, fy, fz]
        rand() < 0.3 && (vars = [vars; rand(vars)])

        jvals = exact(jacobian(roots, vars))
        dvals = exact(dstar_jacobian(roots, vars))
        @test all(v -> v isa Union{Integer, Rational} && isfinite(v), dvals)
        @test dvals == jvals
    end
end

# An earlier factoring can leave a path segment of a later subgraph carrying only
# some of its (root, var) pairs
@testset "partially covered subgraphs" begin
    @variables x y z
    at = Dict(x => big(23) // 10, y => big(7) // 10, z => big(11) // 10)
    exact(m) = Symbolics.value.(substitute.(m, (at,); fold = Val(true)))
    p = x + z
    q = 2x + z
    r = x * y + x * z + z
    for roots in ([q * p * (q * p + p * y * z)], [r * x * z + y * x, r * x * z])
        @test exact(dstar_jacobian(roots, [x, y, z])) == exact(jacobian(roots, [x, y, z]))
    end
end

@testset "numeric literal roots" begin
    @variables x
    for vars in ([x], [Symbolics.unwrap(x)])
        J = dstar_jacobian(Any[0.25, x, x^2], vars)
        @test isequal(Symbolics.unwrap.(J), Symbolics.unwrap.(Num[0; 1; 2x;;]))
    end
    @test isequal(dstar_derivative(3, x), Num(0))
end

@testset "roots that share a graph vertex" begin
    @variables x y z v[1:2]
    u = x^2 + y^2
    t = (u^2 + u * y) * (u^2 + y)
    d = Differential(z)(z * t)
    reduction = sum(abs2, u .* v .+ y)
    scalar = Num(Symbolics.scalarize(reduction))
    at = Dict(x => 1, y => 1, v[1] => 1, v[2] => 2)
    for (a, b, expected) in ((d, t, [98 114]), (reduction, scalar, [52 68]))
        @test !isequal(a, b)
        for roots in ([a, b], [b, a], [a], [b])
            J = dstar_jacobian(roots, [x, y])
            actual = value.(substitute.(J, (at,); fold = Val(true)))
            @test actual == repeat(expected, length(roots), 1)
        end
    end

    # Mutating returned matrices or caller input vectors must not alias caches or duplicates
    s = (x + y)^2
    roots = [s, s * y, s, x]
    vars = [x, y, x]
    eval_at_23(M) = value.(substitute.(M, (Dict(x => 2, y => 3),); fold = Val(true)))
    J = dstar_jacobian(roots, vars)
    J_vals = eval_at_23(J)
    @test J_vals[1, 1] == 10
    @test J_vals[3, 1] == 10
    @test J_vals[1, 3] == 10
    @test J_vals[3, 3] == 10
    J_snapshot = copy(J)
    J[1, 1] = Num(999)
    @test isequal(J[3, 1], J_snapshot[3, 1])
    @test isequal(J[1, 3], J_snapshot[1, 3])
    @test isequal(J[3, 3], J_snapshot[3, 3])

    reverse!(roots)
    vars[1] = y
    for simp in (false, true)
        J_reused = dstar_jacobian(roots, vars; simplify = simp)
        J_fresh = dstar_jacobian([x, s, s * y, s], [y, y, x]; simplify = simp)
        @test eval_at_23(J_reused) == eval_at_23(J_fresh)
    end
    @test isequal(J[3, 1], J_snapshot[3, 1])
    @test isequal(J[1, 3], J_snapshot[1, 3])
    @test isequal(J[3, 3], J_snapshot[3, 3])
end

cubic(t) = t^3
@register_symbolic cubic(t)
reg_cubic(t) = t^3
@register_symbolic reg_cubic(t)
@register_derivative reg_cubic(t) 1 3t^2
part1_only(a, t) = a^2 + t^3
@register_symbolic part1_only(a, t)
@register_derivative part1_only(a, t) 1 2a
const _PART2_CALLS = Ref(0)
part2_counted(a, t) = a^2 + t^3
@register_symbolic part2_counted(a, t)
@register_derivative part2_counted(a, t) 1 2a
@register_derivative part2_counted(a, t) 2 (_PART2_CALLS[] += 1; 3t^2)

@testset "Differentials in conditional guards" begin
    @variables x y z f(..)
    e = Differential(x)(x^2)
    opaque = Differential(x)(f(x))
    unknown = Differential(x)(unregistered_fn(x^2))
    for op in (ifelse, Symbolics.ifelse_eager, Symbolics.ifelse_branching)
        r = op(e > 0, y, 2y)
        sensitivities = (
            dstar_derivative(r, y),
            dstar_jacobian([r], [x, y])[1, 2],
            dstar_jacobian([r, e], [x, y])[1, 2],
            dstar_jacobian([e, r], [x, y])[2, 2],
        )
        for sensitivity in sensitivities
            f_y = build_function(sensitivity, x; expression = Val{false})
            @test f_y(3) == 1
            @test f_y(-2) == 2
        end

        target = e^2
        @test isequal(dstar_derivative(op(target > 1, target, 0), target), op(target > 1, 1, 0))
        @test isequal(dstar_derivative(op(e + opaque > 0, y, 0), y), op(2x + opaque > 0, 1, 0))
        @test isequal(dstar_derivative(op(unknown > 0, y, 0), y), op(unknown > 0, 1, 0))

        q = op(z > 0, z, 0)
        e_ind = Differential(x)(x + sqrt(q))
        for simp in (false, true)
            for root in (y * e_ind, op(e_ind > 0, y, 2y))
                for s in (
                        dstar_derivative(root, y; simplify = simp),
                        only(dstar_jacobian([root], [y]; simplify = simp)),
                    )
                    for cse in (false, true)
                        fn = build_function(s, x, z; expression = Val{false}, cse)
                        @test fn(2.0, -1.0) == 1
                        @test fn(2.0, 4.0) == 1
                        root === y * e_ind && @test fn(2.0f0, -1.0f0) == 1.0f0
                    end
                end
            end
        end
    end

    q_ind = Symbolics.ifelse_branching(z > 0, z, 0)
    r_p1 = y * Differential(x)(part1_only(x, q_ind))
    for s in (dstar_derivative(r_p1, y), only(dstar_jacobian([r_p1], [y])))
        @test isequal(s, 2x)
        fn = build_function(s, x, z; expression = Val{false})
        @test fn(2.0, -1.0) == 4.0
        @test fn(2.0, 4.0) == 4.0
    end
    r_p2 = y * Differential(x)(part2_counted(x, q_ind))
    _PART2_CALLS[] = 0
    @test isequal(dstar_derivative(r_p2, y), 2x)
    @test isequal(only(dstar_jacobian([r_p2], [y])), 2x)
    @test _PART2_CALLS[] == 0

    D = Differential(x)
    p = D(cubic(x))
    for (e, expected) in (
            (D(x^2 + cubic(x)), (1, 1, 2)),
            (D(x^2 * cubic(x)), (1, 1, 1)),
            (D(cubic(x) / x^2), (1, 1, 1)),
        )
        r = Symbolics.ifelse_branching(e > 0, y, 2y)
        for sensitivity in (
                dstar_derivative(r, y),
                only(dstar_jacobian([r], [y])),
                dstar_jacobian([r, e], [y])[1, 1],
                dstar_jacobian([e, r], [y])[2, 1],
            )
            f_y = build_function(sensitivity, x, p; expression = Val{false})
            @test map(args -> f_y(args...), ((3, 27), (-1, 3), (-0.25, 0.1875))) == expected
        end
    end

    # Linearity for a supplied differential of a composed opaque call
    for (q, pval) in ((2x, 24.0), (x^2, -6.0), (x, 3.0))
        pq = D(cubic(q))
        eq = D(x + cubic(q)) - pq
        for simp in (false, true)
            for (root, expected) in ((y * eq, 1), (Symbolics.ifelse_branching(eq > 2, y, 2y), 2))
                for sensitivity in (
                        dstar_derivative(root, y; simplify = simp),
                        only(dstar_jacobian([root], [y]; simplify = simp)),
                        dstar_jacobian([root, eq], [y]; simplify = simp)[1, 1],
                        dstar_jacobian([eq, root], [y]; simplify = simp)[2, 1],
                    )
                    fn = build_function(sensitivity, x, pq; expression = Val{false})
                    @test fn(-1.0, pval) == expected
                end
            end
        end
    end

    # Supplied opaque differential nested beneath known outer operations
    p_cub = D(cubic(x))
    for (e_cub, expected_val, expected_guard) in (
            (D(x + cubic(x)^2), 193.0, 1.0),
            (D(sin(cubic(x))), cos(8.0) * 12.0, 2.0),
            (D(sqrt(cubic(x))), 12.0 / (2 * sqrt(8.0)), 1.0),
        )
        for simp in (false, true)
            for (root, expected) in ((y * e_cub, expected_val), (Symbolics.ifelse_branching(e_cub > 1, y, 2y), expected_guard))
                for sensitivity in (
                        dstar_derivative(root, y; simplify = simp),
                        only(dstar_jacobian([root], [y]; simplify = simp)),
                        dstar_jacobian([root, e_cub], [y]; simplify = simp)[1, 1],
                        dstar_jacobian([e_cub, root], [y]; simplify = simp)[2, 1],
                    )
                    fn = build_function(sensitivity, x, p_cub; expression = Val{false})
                    @test fn(2.0, 12.0) ≈ expected
                end
            end
        end
    end

    # Control: registered derivative for composed call
    pr = D(reg_cubic(2x))
    er = D(x + reg_cubic(2x)) - pr
    @test build_function(dstar_derivative(y * er, y), x; expression = Val{false})(-1.0) == 1
    @test build_function(dstar_derivative(Symbolics.ifelse_branching(er > 2, y, 2y), y), x; expression = Val{false})(-1.0) == 2
end

const _DAG_RULE_CALLS = Ref(0)
dag_sq(t) = t^2
@register_symbolic dag_sq(t)
@register_derivative dag_sq(t) 1 (_DAG_RULE_CALLS[] += 1; 2t)

@testset "shared differential DAG expansion" begin
    @variables x y
    p_dag(d, init) = foldl((a, _) -> 1 / (1 + a) + 1 / (2 + a), 1:d; init = init)
    for d in (2, 4, 6)
        r = y * Differential(x)(p_dag(d, x))
        xv = 0.5
        u = xv
        du = 1.0
        for _ in 1:d
            du = -du * ((1 + u)^(-2) + (2 + u)^(-2))
            u = 1 / (1 + u) + 1 / (2 + u)
        end
        for s in (dstar_derivative(r, y), only(dstar_jacobian([r], [y])))
            fn = build_function(s, x; expression = Val{false})
            @test fn(xv) ≈ du
        end
    end
    r7 = y * Differential(x)(p_dag(7, x))
    r14 = y * Differential(x)(p_dag(14, x))
    dstar_derivative(r7, y)
    dstar_derivative(r14, y)
    @test (@allocated dstar_derivative(r14, y)) < 4 * max((@allocated dstar_derivative(r7, y)), 1)
    dstar_jacobian([r7], [y])
    dstar_jacobian([r14], [y])
    @test (@allocated dstar_jacobian([r14], [y])) < 4 * max((@allocated dstar_jacobian([r7], [y])), 1)

    r_cnt = y * Differential(x)(p_dag(14, dag_sq(x)))
    _DAG_RULE_CALLS[] = 0
    dstar_derivative(r_cnt, y)
    @test _DAG_RULE_CALLS[] == 1
    _DAG_RULE_CALLS[] = 0
    dstar_jacobian([r_cnt], [y])
    @test _DAG_RULE_CALLS[] == 1

    # Shared derivative-search cache across multiple roots sharing one DAG operand
    p_shared = p_dag(14, dag_sq(x))
    sin_ops = [sin(i * p_shared) for i in 1:8]
    roots_multi = [y * Differential(x)(s) for s in sin_ops]
    dg1 = Symbolics.DerivativeGraph(unwrap.(roots_multi), unwrap.([y]))
    @test get(dg1.scratch.has_deriv_cache, unwrap(p_shared), nothing) === false
    @test all(s -> get(dg1.scratch.has_deriv_cache, unwrap(s), nothing) === false, sin_ops)
    dg2 = Symbolics.DerivativeGraph(unwrap.(roots_multi), unwrap.([y]))
    @test dg1.scratch.has_deriv_cache !== dg2.scratch.has_deriv_cache
    _DAG_RULE_CALLS[] = 0
    J_multi = dstar_jacobian(roots_multi, [y])
    @test _DAG_RULE_CALLS[] == 1
    xv = 0.5
    u = xv^2
    du = 2 * xv
    for _ in 1:14
        du = -du * ((1 + u)^(-2) + (2 + u)^(-2))
        u = 1 / (1 + u) + 1 / (2 + u)
    end
    for i in (1, 8)
        fn = build_function(J_multi[i, 1], x; expression = Val{false}, cse = true)
        @test fn(xv) ≈ i * cos(i * u) * du
    end

    p32 = unwrap(p_dag(32, x))
    roots_search = Symbolics.SymbolicT[unwrap(sin(i * p32)) for i in 1:64]
    shared_cache = IdDict{Symbolics.SymbolicT, Bool}()
    for r in roots_search
        Symbolics._has_deriv_dag(r, shared_cache)
    end
    empty!(shared_cache)
    alloc_shared = @allocated for r in roots_search
        Symbolics._has_deriv_dag(r, shared_cache)
    end
    alloc_fresh = @allocated for r in roots_search
        Symbolics._has_deriv_dag(r, IdDict{Symbolics.SymbolicT, Bool}())
    end
    @test alloc_shared < alloc_fresh
end

@testset "nested lazy vector operators" begin
    @variables x z
    for a in (Laplacian([x])(x^3), Divergence([x])([3x^2]), Laplacian{true}([x])(x^3), 6x)
        q = Differential(x)(x * a)
        for sensitivity in (
                dstar_derivative(z * q, z),
                only(dstar_jacobian([z * q], [z])),
                dstar_jacobian([z * q, q], [z])[1, 1],
                dstar_jacobian([q, z * q], [z])[2, 1],
                dstar_jacobian([z * q, a], [z])[1, 1],
                dstar_jacobian([a, z * q], [z])[2, 1],
            )
            @test isequal(sensitivity, 12x)
        end
        r = Symbolics.ifelse_branching(q > 0, z, 2z)
        for sensitivity in (
                dstar_derivative(r, z),
                only(dstar_jacobian([r], [z])),
                dstar_jacobian([r, q], [z])[1, 1],
                dstar_jacobian([q, r], [z])[2, 1],
                dstar_jacobian([r, a], [z])[1, 1],
                dstar_jacobian([a, r], [z])[2, 1],
            )
            @test build_function(sensitivity, x; expression = Val{false}).((-1.0, 1.0)) == (2, 1)
        end
    end
    for a in (Laplacian([x])(x^3), Divergence([x])([3x^2]))
        @test isequal(dstar_derivative(z * a, a), z)
        @test isequal(dstar_derivative(a, a), Num(1))
    end

    @variables y
    g_vec = Grad([x, y])(x^3 + y^2)
    @test isequal(dstar_derivative(g_vec[1], x), 6x)
    @test iszero(dstar_derivative(g_vec[2], x))
    @test isequal(dstar_jacobian([g_vec[1], g_vec[2]], [x, y]), Num[6x 0; 0 2])

    c_vec = Curl([x, y, z])([y^2 * z, x * z^2, x^2 * y])
    @test isequal(dstar_derivative(c_vec[1], x), 2x - 2z)
    @test isequal(only(dstar_jacobian([c_vec[1]], [x])), 2x - 2z)

    allocs = Int[]
    for n in (32, 64)
        @variables gv[1:n]
        gvs = collect(gv)
        g = Grad(gvs)(gvs[1]^3)
        comps = [g[i] for i in 1:n]
        expected = reshape(Num[6gvs[1]; fill(Num(0), n - 1)], n, 1)
        @test isequal(dstar_jacobian(comps, [gvs[1]]), expected)
        push!(allocs, @allocated dstar_jacobian(comps, [gvs[1]]))
    end
    @test allocs[2] < 3 * max(allocs[1], 1)
end

@testset "Differentials of compound coordinates" begin
    @variables x y z w
    D = Differential(x + y)
    e = D(x + y)
    for (root, expected) in ((z * e, 1), (Symbolics.ifelse_branching(e > 0, z, 2z), 1), (z * (D^2)(x + y), 0))
        for sensitivity in (
                dstar_derivative(root, z),
                only(dstar_jacobian([root], [z])),
                dstar_jacobian([root, e], [z])[1, 1],
                dstar_jacobian([e, root], [z])[2, 1],
            )
            @test build_function(sensitivity, x, y; expression = Val{false})(3, 4) == expected
        end
    end

    for e_mix in (
            Differential(x)(Differential(y)(x * y)),
            Differential(y)(Differential(x)(x * y)),
        )
        for simp in (false, true)
            @test isequal(dstar_derivative(z * e_mix, z; simplify = simp), 1)
            @test isequal(only(dstar_jacobian([z * e_mix], [z]; simplify = simp)), 1)
            @test isequal(dstar_jacobian([e_mix, z * e_mix], [z]; simplify = simp), Num[0; 1;;])
        end
    end
    for e_comp in (
            Differential(sin(x))(Differential(y)(sin(x) * y)),
            Differential(x + y)(Differential(z)((x + y) * z)),
        )
        @test isequal(dstar_derivative(w * e_comp, w), 1)
        @test isequal(only(dstar_jacobian([w * e_comp], [w])), 1)
    end
end

@testset "formal partials of opaque calls" begin
    @variables x f(..)
    e = Differential(x)(x^2)
    p = Differential(e)(f(e))
    partial = dstar_derivative(f(e), e)
    @test isequal(partial, p)
    @test build_function(partial, p; expression = Val{false})(6) == 6
    for s in (dstar_derivative(f(e), x), dstar_jacobian([f(e), e], [e, x])[1, 2])
        @test isequal(s, 2p)
        @test build_function(s, p, x; expression = Val{false})(6, 3) == 12
    end

    @variables z
    p = Differential(e)(cubic(e))
    product = Differential(e)(e^2 * cubic(e))
    s = dstar_derivative(z * product, z)
    @test build_function(s, x, p; expression = Val{false})(3, 108) == 6480
end

@testset "requested expressions that expand" begin
    @variables x y v[1:2] a f(..)
    n = norm(v)
    vc = collect(v)
    grad = [Symbolics.derivative(n, vi) for vi in vc]
    J = dstar_jacobian([n, n^2], [n; vc[1]; vc[2]])
    @test isequal(J[:, 1], [Num(1), 2n])
    @test isequal(J[1, 2:3], grad)
    @test isequal(J[2, 2:3], 2n .* grad)
    @test isequal(dstar_derivative(n, n), Num(1))
    @test isequal(dstar_derivative(n^2, n), 2n)

    e = Differential(x)(x^2)
    J = dstar_jacobian([e, e^2], [e, x])
    @test isequal(J[:, 1], [Num(1), 2Num(e)])
    @test isequal(J[:, 2], [Num(2), 8x])
    @test build_function(J[2, 2], x; expression = Val{false})(3) == 24
    @test build_function(dstar_derivative(e^2, x), x; expression = Val{false})(3) == 24
    @test isequal(dstar_derivative(sin(e^2), e^2), cos(e^2))

    opaque = Differential(x)(f(x))
    @test isequal(dstar_derivative(y * (Differential(x)(x) + opaque), y), 1 + opaque)

    s = sum(abs2, v .- a)
    J = dstar_jacobian([s^2], [s, a])
    @test isequal(J[1, 1], 2Num(s))
    at = Dict(vc[1] => 2, vc[2] => 3, a => 5)
    value_at(ex) = Symbolics.value(substitute(Symbolics.scalarize(ex), at; fold = Val(true)))
    @test value_at(J[1, 2]) == value_at(Symbolics.derivative(s^2, a))
end

struct DGScaledSquare
    a::Float64
end
(s::DGScaledSquare)(x) = s.a * x^2
dg_dscaledsquare(s::DGScaledSquare, x) = 2 * s.a * x
@register_symbolic dg_dscaledsquare(s::DGScaledSquare, x)
@register_derivative (s::Symbolics.SymbolicCallable{<:DGScaledSquare})(x) 1 dg_dscaledsquare(s.f, x)

struct DGProduct end
(::DGProduct)(x, y) = x * y
dg_dproduct1(s::DGProduct, x, y) = y
dg_dproduct2(s::DGProduct, x, y) = x
@register_symbolic dg_dproduct1(s::DGProduct, x, y)
@register_symbolic dg_dproduct2(s::DGProduct, x, y)
@register_derivative (s::Symbolics.SymbolicCallable{<:DGProduct})(x, y) 1 dg_dproduct1(s.f, x, y)
@register_derivative (s::Symbolics.SymbolicCallable{<:DGProduct})(x, y) 2 dg_dproduct2(s.f, x, y)

@testset "called symbolic functions" begin
    @variables x (f::DGScaledSquare)(..) (g::DGProduct)(..) h(..)
    fs, gs = Symbolics.unwrap(f), Symbolics.unwrap(g)

    df = build_function(dstar_derivative(f(x), x), fs, x; expression = Val{false})
    @test df(DGScaledSquare(3.0), 2.0) == 12.0

    dg = dstar_derivative(g(x, x), x)
    @test isequal(dg, dg_dproduct1(gs, x, x) + dg_dproduct2(gs, x, x))
    @test build_function(dg, gs, x; expression = Val{false})(DGProduct(), 3.0) == 6.0

    u = x^2
    expected = 2x * Differential(u)(h(u, u))
    @test isequal(dstar_derivative(h(u, u), x), expected)
    @test isequal(dstar_jacobian([h(u, u)], [x, u])[1, 1], expected)
end

@testset "known call rules inside composed guards" begin
    @variables x c f(..) (g::DGProduct)(..) h(..)
    gs = Symbolics.unwrap(g)
    Dx = Differential(x)
    opaque = Dx(f(x))
    b = Symbolics.ifelse_branching

    # a called function whose argument is a composed guard carrying an opaque
    # partial: the registered rule must stay in the sensitivity, not collapse
    # to an opaque `Differential(arg)(expr)` partial
    guard = b(c > 0, f(x), x)
    d = dstar_derivative(g(guard, x), x)
    @test isequal(
        d,
        dg_dproduct1(gs, guard, x) * b(c > 0, opaque, 1) + dg_dproduct2(gs, guard, x)
    )

    # compiled value: g(a,b)=a*b => d/dx g(h,x) = h + x·dh/dx
    # under c>0: h = f(x), dh/dx = opaque; under c<0: h = x, dh/dx = 1
    fn = build_function(d, gs, Symbolics.unwrap(f(x)), Symbolics.unwrap(opaque), x, c; expression = Val{false})
    @test fn(DGProduct(), 2.0, 3.0, 4.0, 1.0) == 2.0 + 4.0 * 3.0
    @test fn(DGProduct(), 2.0, 3.0, 4.0, -1.0) == 4.0 + 4.0 * 1.0

    # same guard at both positions: both registered partials must survive
    d2 = dstar_derivative(g(guard, guard), x)
    @test isequal(
        d2,
        (dg_dproduct1(gs, guard, guard) + dg_dproduct2(gs, guard, guard)) * b(c > 0, opaque, 1)
    )
    fn2 = build_function(d2, gs, Symbolics.unwrap(f(x)), Symbolics.unwrap(opaque), x, c; expression = Val{false})
    # g(h,h) = h^2 => d/dx = 2h·dh/dx
    @test fn2(DGProduct(), 2.0, 3.0, 4.0, 1.0) == 2.0 * 2.0 * 3.0
    @test fn2(DGProduct(), 2.0, 3.0, 4.0, -1.0) == 2.0 * 4.0 * 1.0

    # a residual formal partial whose argument is a composed guard carrying a
    # resolvable differential: the guard's `D(x^2)` must expand to `2x` inside
    # the residual the same way `derivative`/`expand_derivatives` resolves it.
    @variables y
    e = Dx(x^2)
    guard2 = b(e > 0, f(x), x)
    residual = Dx(h(x, guard2)) * y
    resolved_guard = b(2x > 0, f(x), x)
    # differentiating w.r.t. y leaves the residual binding `2x` in the guard,
    # matching the base-branch `expand_derivatives`
    @test isequal(
        dstar_derivative(residual, y),
        expand_derivatives(Differential(y)(residual))
    )
    @test isequal(
        dstar_derivative(residual, y),
        Differential(x)(h(x, resolved_guard))
    )
end

@testset "mask subset" begin
    for n in (0, 1, 64, 65)
        a = BitVector(isodd.(1:n))
        for b in (trues(n), falses(n), copy(a), .!a, BitVector((1:n) .!= n))
            @test Symbolics._mask_subset(a, b) == all(b[a])
        end
    end
end

@testset "equal variables with distinct metadata" begin
    @variables x t u(t)
    xm = Num(SymbolicUtils.setmetadata(unwrap(x), Symbolics.VariableDefaultValue, 1.0))
    @test isequal(x, xm) && unwrap(x) !== unwrap(xm)
    for simp in (false, true)
        for (roots, expected) in (([x, xm^2], Num[1; 2x;;]), ([xm^2, x], Num[2x; 1;;]))
            @test isequal(dstar_jacobian(roots, [x]; simplify = simp), expected)
            raw = dstar_jacobian(unwrap.(roots), unwrap.([x]); simplify = simp)
            @test isequal(raw, unwrap.(expected))
        end
        s = dstar_derivative(sin(x) + cos(xm), x; simplify = simp)
        f = build_function(s, x; expression = Val{false})
        @test f(0.4) ≈ cos(0.4) - sin(0.4)
    end
    um = Num(SymbolicUtils.setmetadata(unwrap(u), Symbolics.VariableDefaultValue, 2.0))
    @test isequal(u, um) && unwrap(u) !== unwrap(um)
    @test isequal(dstar_jacobian([u, um^2], [u]), Num[1; 2u;;])
    @test isequal(dstar_jacobian([um^2, u], [u]), Num[2u; 1;;])
end

@testset "uncollected adjoint inner products" begin
    @variables v[1:3] w[1:3]
    vc = collect(v)
    wc = collect(w)
    dv = dstar_derivative(v' * v, v[1])
    dw = dstar_derivative(w' * v, v[1])
    @test isequal(dv, 2v[1])
    @test isequal(dw, w[1])
    fv = build_function(dv, vc; expression = Val{false})
    fw = build_function(dw, wc; expression = Val{false})
    @test fv([3.0, 4.0, 5.0]) == 6.0
    @test fw([7.0, 8.0, 9.0]) == 7.0
    @test isequal(dstar_jacobian([v' * v], vc), reshape(2 .* vc, 1, :))
    @test isequal(dstar_jacobian([w' * v], vc), reshape(wc, 1, :))
    @test isequal(dstar_jacobian([unwrap(v' * v)], unwrap.(vc)), reshape(unwrap.(2 .* vc), 1, :))
    @test isequal(dstar_jacobian([unwrap(w' * v)], unwrap.(vc)), reshape(unwrap.(wc), 1, :))
end

@testset "indexed array conditionals" begin
    @variables c::Bool d::Bool a b i::Int xv[1:2] yv[1:2]
    for op in (ifelse, Symbolics.ifelse_eager, Symbolics.ifelse_branching)
        @test isequal(dstar_derivative(op(c, [a^2, b], [b, a])[1], a), op(c, 2a, 0))
        for (idx, expected) in ((1, 1), (2, 0))
            der = dstar_derivative(op(c, xv, yv)[idx], xv[1])
            @test isequal(substitute(der, Dict(c => true); fold = Val(true)), expected)
            @test iszero(substitute(der, Dict(c => false); fold = Val(true)))
        end
        der_y = dstar_derivative(op(c, xv, yv)[1], yv[1])
        @test isequal(substitute(der_y, Dict(c => false); fold = Val(true)), 1)
        @test iszero(substitute(der_y, Dict(c => true); fold = Val(true)))
        nested = dstar_derivative(op(c, op(d, xv, yv), yv)[1], xv[1])
        @test isequal(substitute(nested, Dict(c => true, d => true); fold = Val(true)), 1)
        @test iszero(substitute(nested, Dict(c => true, d => false); fold = Val(true)))
        @test iszero(substitute(nested, Dict(c => false, d => true); fold = Val(true)))
    end
    der_i = dstar_derivative(Symbolics.Arr([a^2, a * b])[i], a)
    @test isequal(substitute(der_i, Dict(i => 1); fold = Val(true)), 2a)
    @test isequal(substitute(der_i, Dict(i => 2); fold = Val(true)), b)
    @test iszero(dstar_derivative(Symbolics.Arr([a, b])[i], i))
    der_xi = dstar_derivative(Symbolics.Arr([xv[1]^2, xv[2]])[i], xv[1])
    @test isequal(substitute(der_xi, Dict(i => 1); fold = Val(true)), 2xv[1])
    @test iszero(substitute(der_xi, Dict(i => 2); fold = Val(true)))
end

@testset "indexed dependent variable formal partials" begin
    @variables t u(t)[1:2] x(t) y1(x) y(x)[1:1] Y(x)[1:1, 1:1]
    Dt, Dx = Differential.([t, x])
    @test isequal(dstar_derivative(u[1], t), Dt(u[1]))
    @test isequal(dstar_derivative(y1, t), Dt(x) * Dx(y1))
    @test isequal(dstar_derivative(y[1], t), Dt(x) * Dx(y[1]))
    @test isequal(dstar_derivative(Y[1, 1], t), Dt(x) * Dx(Y[1, 1]))
end

@testset "guard folding inference, graph invariants, mask allocations, and edge order" begin
    @variables x y c::Bool
    q = unwrap(ifelse(c, x, 0) / (y + 1))
    folded = @inferred Symbolics._fold_ifelse_guards(q)
    @test substitute(Num(folded), Dict(c => true, x => 6.0, y => 2.0); fold = Val(true)) == 2.0
    @test substitute(Num(folded), Dict(c => false, x => 6.0, y => 2.0); fold = Val(true)) == 0.0

    dg = Symbolics.DerivativeGraph(unwrap.([x * y + sin(x), y^2]), unwrap.([x, y]))
    for v in eachindex(dg)
        @test haskey(dg.child_edges, v)
        @test haskey(dg.parent_edges, v)
        for e in dg.child_edges[v]
            @test any(pe -> pe === e, dg.parent_edges[e.bott_vertex])
        end
        for e in dg.parent_edges[v]
            @test any(ce -> ce === e, dg.child_edges[e.top_vertex])
        end
    end

    # 65-bit masks: overlap/disjoint checks without per-outer-bit `findall` allocation
    dm = trues(65)
    nm = trues(65)
    sub = Symbolics.FactorableSubgraph{Int32, Symbolics.DominatorSubgraph}(Int32(2), Int32(1), trues(65), trues(65), dm, dg)
    e1 = Symbolics.Edge{Int32}(Symbolics.COMMON_ONE, Int32(2), Int32(1), BitVector(isodd.(1:65)), BitVector(1:65 .== 1))
    e2 = Symbolics.Edge{Int32}(Symbolics.COMMON_ONE, Int32(2), Int32(1), BitVector(iseven.(1:65)), BitVector(1:65 .== 2))
    e3 = Symbolics.Edge{Int32}(Symbolics.COMMON_ONE, Int32(2), Int32(1), BitVector(isodd.(1:65)), BitVector(1:65 .== 1))
    @test !Symbolics.has_shared_path(sub, [e1, e2])
    @test Symbolics.has_shared_path(sub, [e1, e3])
    alloc_disjoint = @allocated Symbolics.has_shared_path(sub, [e1, e2])
    @test alloc_disjoint < 1024

    # Distinct parallel edges retain insertion order in DataStructures.OrderedSet
    push!(sub.edges, e2, e1, e3)
    @test collect(sub.edges) == [e2, e1, e3]
    @test sub.edges isa Symbolics.DataStructures.OrderedSet
end

@testset "complex expressions (CNum and Complex{Num})" begin
    @variables t::Real ω::Real x::Real y::Real z::Complex w::Complex
    same(a, b) = iszero(simplify(a - b; expand = true))

    @testset "holomorphic expressions and shared subgraphs" begin
        d_exp = dstar_derivative(exp(im * ω * t), t)
        @test d_exp isa CNum
        @test same(d_exp, Symbolics.derivative(exp(im * ω * t), t))
        @test same(d_exp, im * ω * exp(im * ω * t))

        for ex in (z^2 + sin(z), cis(z), log(z) + sqrt(z) + inv(z), exp(im * z) * cos(z))
            dd = dstar_derivative(ex, z)
            ref = Symbolics.derivative(ex, z)
            @test dd isa CNum
            @test same(dd, ref)
        end

        # Multi-output shared-subgraph complex Jacobian
        u = z^2 + im * z * w
        roots = [u^2 + sin(u), u * exp(w) + u^2 / (1 + w), cis(u)]
        J_dstar = dstar_jacobian(roots, [z, w])
        J_ref = jacobian(roots, [z, w])
        @test J_dstar isa Matrix{CNum}
        @test size(J_dstar) == size(J_ref)
        at = Dict(z => 1.2 + 0.7im, w => -0.4 + 0.9im)
        eval_c(M) = ComplexF64.(Symbolics.value.(substitute.(M, (at,); fold = Val(true))))
        @test eval_c(J_dstar) ≈ eval_c(J_ref) rtol = 1.0e-12

        # Mixed real/complex variables and symtype narrowing
        d_real = dstar_derivative(x * y * z, z)
        @test d_real isa Num
        @test isequal(d_real, x * y)
        J_real = dstar_jacobian([x * y * z], [z])
        @test J_real isa Matrix{Num}
        @test isequal(J_real, Num[x * y;;])

        J_mixed = dstar_jacobian([x * z, x^2 + im * z, x * y * z], [x, y, z])
        @test J_mixed isa Matrix{CNum}
        @test all(same.(J_mixed, jacobian([x * z, x^2 + im * z, x * y * z], [x, y, z])))

        # Complex constant literal roots differentiate to zero
        @test dstar_derivative(1 + 2im, z) isa Num
        @test iszero(dstar_derivative(1 + 2im, z))
        @test dstar_derivative(1 + 2im, x) isa Num
        @test iszero(dstar_derivative(1 + 2im, x))
        @test dstar_jacobian([x^2], [z]) isa Matrix{Num}
        @test all(iszero, dstar_jacobian([x^2], [z]))

        # Complex array variables
        @variables zv[1:2]::Complex
        @test dstar_jacobian(2zv, zv) isa Matrix{Num}
        @test isequal(dstar_jacobian(2zv, zv), jacobian(2zv, zv))
        @test dstar_jacobian(im * zv, zv) isa Matrix{CNum}
        @test all(same.(dstar_jacobian(im * zv, zv), jacobian(im * zv, zv)))

        # Conditional branches with complex values
        d_if = dstar_derivative(ifelse(x > 0, im * x^2, x), x)
        @test d_if isa CNum
        f_if = build_function(d_if, x; expression = Val(false))
        @test f_if(2.0) == 4.0im
        @test f_if(-2.0) == 1.0

        # Type inference: Num/Num stays concrete Num; CNum stays in SymbolicScalar
        @test @inferred(dstar_derivative(x^2, x)) isa Num
        @test @inferred(dstar_derivative(x^2, x; simplify = true)) isa Num
        @test @inferred(dstar_derivative(2.0, x)) isa Num
        @test only(Base.return_types(dstar_derivative, (CNum, CNum))) <: Symbolics.SymbolicScalar
        @test only(Base.return_types(dstar_derivative, (CNum, Num))) <: Symbolics.SymbolicScalar

        # simplify = true on complex expressions
        d_simp = dstar_derivative(z^2 + 0 * z + im * z, z; simplify = true)
        @test d_simp isa CNum
        @test same(d_simp, 2z + im)
        J_simp = dstar_jacobian([z^2 + im * z * w, x * y * z], [z, w]; simplify = true)
        @test J_simp isa Matrix{CNum}
        @test all(same.(J_simp, jacobian([z^2 + im * z * w, x * y * z], [z, w]; simplify = true)))

        # 1xN complex array_literal product is unconjugated bilinear product
        row_lit = Symbolics.Arr(reshape([z, im * w], 1, 2))
        col_lit = Symbolics.Arr([x, y])
        prod_lit = row_lit * col_lit
        J_lit = dstar_jacobian([unwrap(prod_lit)], unwrap.([z, w, x, y]))
        @test isequal(J_lit, unwrap.(CNum[x im * y z im * w]))
        @test all(same.(dstar_jacobian(prod_lit, [z, w, x, y]), CNum[x im * y z im * w]))

        # Complex dot, adjoint product, and norm
        @variables wv[1:2]::Complex zt1(t)::Complex zt2(t)::Complex wt1(t)::Complex wt2(t)::Complex
        zvc, wvc = collect(zv), collect(wv)
        ztv = Symbolics.Arr([zt1, zt2])
        wtv = Symbolics.Arr([wt1, wt2])
        @test isequal(dstar_derivative(dot(zv, wv), wvc[1]), conj(zvc[1]))
        @test isequal(dstar_derivative(dot(zv, wv), zvc[1]), Symbolics.derivative(dot(zv, wv), zvc[1]))
        @test isequal(dstar_derivative(zv' * wv, wvc[1]), conj(zvc[1]))
        @test isequal(dstar_derivative(zv' * wv, zvc[1]), Symbolics.derivative(zv' * wv, zvc[1]))
        @test isequal(expand(dstar_derivative(dot(ztv, wtv), t)), expand(Symbolics.derivative(dot(ztv, wtv), t)))
        @test isequal(expand(dstar_derivative(norm(ztv), t)), expand(Symbolics.derivative(norm(ztv), t)))
        @test isequal(dstar_derivative(norm(zv), zvc[1]), Symbolics.derivative(norm(zv), zvc[1]))
    end

    @testset "real-parameter derivatives of non-holomorphic projections" begin
        @variables t::Real xt(t)::Real zt(t)::Complex

        for (ex, expected_type) in (
                (conj(zt), CNum),
                (real(zt), Num),
                (imag(zt), Num),
                (abs2(zt), Num),
                (abs(zt), Num),
                (angle(zt), Num),
                (hypot(zt, xt), Num),
                (hypot(zt, t), Num),
            )
            dd = dstar_derivative(ex, t)
            ref = Symbolics.derivative(ex, t)
            @test dd isa expected_type
            @test isequal(expand(dd), expand(ref))
            dj = dstar_jacobian([ex], [t])
            @test dj isa Matrix{expected_type}
            @test isequal(expand(only(dj)), expand(ref))
        end

        # Shared non-holomorphic projections inside larger expressions
        p = exp(im * t) + t + im * (2t + 1)
        exprs = [conj(p), real(p), imag(p), abs2(p), abs(p), angle(p), hypot(p, 2t), sin(abs2(p)) + cos(real(p))]
        J_dstar = dstar_jacobian(exprs, [t])
        J_ref = jacobian(exprs, [t])
        @test J_dstar isa Matrix{CNum}
        t0 = 0.43
        for i in eachindex(exprs)
            fd = build_function(J_dstar[i, 1], t; expression = Val(false))
            fr = build_function(J_ref[i, 1], t; expression = Val(false))
            @test fd(t0) ≈ fr(t0) rtol = 1.0e-12
        end

        # Postorder invariant for operator leaves inside larger DAGs
        for (roots_dag, vars_dag) in (
                ([abs2(zt) * sin(xt)], [t]),
                ([abs2(z) * sin(x), abs2(z) + cos(x)], [z, x]),
                ([y * sin(Differential(t)(im * x + t^2))], [y, t]),
                ([conj(zt), sin(conj(zt))], [conj(zt), t]),
            )
            dg = Symbolics.DerivativeGraph(unwrap.(roots_dag), unwrap.(vars_dag))
            @test all(
                e -> e.top_vertex > e.bott_vertex,
                (e for v in eachindex(dg) for e in dg.child_edges[v])
            )
        end
        @test all(
            isequal.(
                expand.(dstar_jacobian([abs2(zt) * sin(xt)], [t])),
                expand.(jacobian([abs2(zt) * sin(xt)], [t]))
            )
        )
        @test all(
            isequal.(
                dstar_jacobian([abs2(z) * sin(x), abs2(z) + cos(x)], [z, x]),
                jacobian([abs2(z) * sin(x), abs2(z) + cos(x)], [z, x])
            )
        )
        J_diff_narrow = dstar_jacobian([y * sin(Differential(t)(im * x + t^2))], [y, t])
        @test J_diff_narrow isa Matrix{Num}
        @test isequal(J_diff_narrow, Num[sin(2t) 2y * cos(2t)])

        # Resolving Differential inside a complex expression narrows symtype to Real/Num
        d_narrow = dstar_derivative(y * sin(Differential(t)(im * x + t^2)), y)
        @test d_narrow isa Num
        @test isequal(d_narrow, sin(2t))

        # Non-holomorphic projection in vars alongside real parameter (no self-loop)
        J_var = dstar_jacobian([conj(zt), sin(conj(zt))], [conj(zt), t])
        @test J_var isa Matrix{CNum}
        @test isequal(J_var[1, 1], CNum(1))
        @test isequal(J_var[1, 2], Symbolics.derivative(conj(zt), t))
        @test isequal(J_var[2, 1], cos(conj(zt)))
        @test isequal(J_var[2, 2], cos(conj(zt)) * Symbolics.derivative(conj(zt), t))

        # Nested Differential of non-holomorphic projection inside a root
        @test isequal(
            dstar_derivative(y * Differential(t)(conj(zt)), y),
            Symbolics.derivative(conj(zt), t)
        )
        @test isequal(
            expand(dstar_derivative(y * Differential(t)(abs2(zt)), y)),
            expand(Symbolics.derivative(abs2(zt), t))
        )
    end

    @testset "Complex{Num} interoperability" begin
        c = Complex(x, y)^2
        @test dstar_derivative(c, x) isa CNum
        @test same(dstar_derivative(c, x), Symbolics.derivative(c, x))
        @test same(dstar_derivative(c, y), Symbolics.derivative(c, y))
        @test isequal(dstar_derivative(Complex(x, 0), x), Num(1))
        @test dstar_derivative(Complex(x, 0), x) isa Num

        # Complex{Num} transcendentals
        zc = Complex(x, y)
        pt = (0.7, 1.3)
        for fop in (exp, sin, log, sqrt)
            ex = fop(zc)
            for (var, ref_deriv) in ((x, Symbolics.derivative(ex, x)), (y, Symbolics.derivative(ex, y)))
                dd = dstar_derivative(ex, var)
                fd = build_function(dd, x, y; expression = Val(false))
                fr = build_function(ref_deriv, x, y; expression = Val(false))
                @test fd(pt...) ≈ fr(pt...) rtol = 1.0e-12
            end
        end

        J_cart = dstar_jacobian([c, Complex(x, y)], [x, y])
        J_cart_ref = jacobian([c, Complex(x, y)], [x, y])
        @test J_cart isa Matrix{CNum}
        @test all(same.(J_cart, J_cart_ref))

        # Direct SymbolicT-vars overload with mixed literal/Complex{Num}/CNum roots
        J_raw = dstar_jacobian(Any[1 + 2im, Complex(x, y), z], [unwrap(x), unwrap(z)])
        @test J_raw isa Matrix{Symbolics.SymbolicT}
        @test isequal(J_raw, unwrap.(CNum[0 0; 1 0; 0 1]))
    end

    @testset "non-holomorphic and real-only rules on complex arguments" begin
        @variables t::Real zt(t)::Complex
        SF = Symbolics.SpecialFunctions
        scalar_cterm(f, args...) = CNum(
            Symbolics.BSImpl.Term{Symbolics.VartypeT}(
                f, Symbolics.SArgsT(Symbolics.SymbolicT[Symbolics._diff_raw(a) for a in args]);
                type = Complex{Real}, shape = SymbolicUtils.ShapeVecT()
            )
        )

        for (ex, expected_type) in (
                (conj(z), CNum),
                (real(z), Num),
                (imag(z), Num),
                (abs2(z), Num),
                (abs(z), Num),
                (angle(z), Num),
                (hypot(z, 1 + im), Num),
                (sign(z), CNum),
                (asec(z), CNum),
                (acsc(z), CNum),
                (asecd(z), CNum),
                (acscd(z), CNum),
                (acsch(z), CNum),
                (scalar_cterm(SF.airybix, z), CNum),
                (scalar_cterm(SF.airybiprimex, z), CNum),
                (scalar_cterm(SF.besselix, 1, z), CNum),
                (scalar_cterm(SF.besseljx, 1, z), CNum),
                (scalar_cterm(SF.besselyx, 1, z), CNum),
                (scalar_cterm(atan, z, x), CNum),
            )
            dd = dstar_derivative(ex, z)
            ref = Symbolics.derivative(ex, z)
            @test dd isa expected_type
            @test Symbolics.is_derivative(dd)
            @test isequal(dd, ref)
            dj = dstar_jacobian([ex], [z])
            @test dj isa Matrix{expected_type}
            @test isequal(dj, jacobian([ex], [z]))
        end

        # 1-arg atan(z) remains holomorphic
        @test same(dstar_derivative(atan(z), z), inv(1 + z^2))

        @test isequal(
            dstar_derivative(sin(conj(z)), z),
            Symbolics.derivative(sin(conj(z)), z)
        )
        # sign(zt) has a real-path derivative rule along real t; asec(zt) stays unevaluated
        @test isequal(dstar_derivative(sign(zt), t), Symbolics.derivative(sign(zt), t))
        @test !Symbolics.is_derivative(dstar_derivative(sign(zt), t))
        @test isequal(dstar_derivative(asec(zt), t), Symbolics.derivative(asec(zt), t))
        @test Symbolics.is_derivative(dstar_derivative(asec(zt), t))
    end
end
