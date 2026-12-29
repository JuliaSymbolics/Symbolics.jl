# Distributions

Symbolics provides tempered distributions (generalized functions) and their distributional
derivatives, including locally integrable regular distributions (`heaviside`, `rect`, `tri`)
and singular distributions (`dirac`, `diraccomb`). They are public but not exported, so refer
to them as `Symbolics.dirac` or import them explicitly.

```@example distributions
using Symbolics
using Symbolics: heaviside, rect, tri

@variables t
D = Differential(t)
expand_derivatives(D(rect(t)))
```

```@example distributions
f = build_function(heaviside(t) * tri(t), t; expression = Val{false})
f.([-0.5, 0.0, 0.5])
```

| Distribution | Pointwise value | Distributional derivative |
|:-------------|:----------------|:--------------------------|
| `heaviside(t)` | `0` for `t < 0`, `1/2` at `t = 0`, `1` for `t > 0` | `dirac(t)` |
| `rect(t)` | `1` for `abs(t) < 1/2`, `1/2` at `abs(t) = 1/2`, else `0` | `dirac(t + 1/2) - dirac(t - 1/2)` |
| `tri(t)` | `max(1 - abs(t), 0)` | `1` on `(-1, 0)`, `-1` on `(0, 1)`, `0` outside |
| `dirac(t)`, `dirac(t, n)` | `0` for `t != 0`, `DomainError` at `t = 0` | `dirac(t, n + 1)` |
| `diraccomb(t, T)` | `0` away from integer multiples of `T`, `DomainError` on them | left unevaluated |

At its points of non-differentiability (`t = -1, 0, 1`), the weak first derivative of `tri`
evaluates to the symmetric mean of its one-sided limits.

The translated Dirac delta distributions in the distributional derivatives of `rect` and `tri`
are represented using the internal function `_dirac_at(t, a, n)`, denoting the `n`-th
distributional derivative of `dirac(t - a)`. It compares `t` with `a` instead of subtracting,
so integer and rational arguments cannot wrap or overflow.

The regular distributions `heaviside`, `rect`, and `tri` are registered with
[`@register_discontinuity`](@ref Symbolics.@register_discontinuity). The singular
distributions `dirac` and `diraccomb` deliberately are not: they vanish identically on both
sides of every point in their support, so a tool that rewrites a registered function as a
piecewise classical function would silently replace the distribution by zero.

A root function with two sides cannot express an isolated point value at a jump discontinuity.
A piecewise form reconstructed from the registration therefore takes a one-sided limit at a
jump: `1` instead of `1/2` for `heaviside(0)`, and `0` instead of `1/2` for `rect(±1/2)`.

```@docs
Symbolics.heaviside
Symbolics.dirac
Symbolics.rect
Symbolics.tri
Symbolics.diraccomb
```
