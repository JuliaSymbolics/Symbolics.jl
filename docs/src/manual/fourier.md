# Signal Functions

Symbolics provides the elementary signals used in Fourier analysis. Apart from `sinc` and
`cosc`, which come from Base, they are public but not exported, so refer to them as
`Symbolics.rect` or import them explicitly.

```@example signals
using Symbolics
using Symbolics: heaviside, rect, tri

@variables t
D = Differential(t)
expand_derivatives(D(rect(t)))
```

```@example signals
f = build_function(heaviside(t) * tri(t), t; expression = Val{false})
f.([-0.5, 0.0, 0.5])
```

| Function | Value | Derivative |
|:---------|:------|:-----------|
| `heaviside(t)` | `0`, `1/2` at `t = 0`, `1` | `dirac(t)` |
| `rect(t)` | `1` for `abs(t) < 1/2`, `1/2` at `abs(t) = 1/2`, else `0` | `dirac(t + 1/2) - dirac(t - 1/2)` |
| `tri(t)` | `max(1 - abs(t), 0)` | `1` on `(-1, 0)`, `-1` on `(0, 1)`, `0` outside |
| `dirac(t)`, `dirac(t, n)` | `0` for `t != 0`, `DomainError` at `0` | `dirac(t, n + 1)` |
| `diraccomb(t, T)` | `0` away from multiples of `T`, `DomainError` on them | left unevaluated |
| `sinc(t)` | `sin(π t) / (π t)`, `1` at `t = 0` | `cosc(t)`, held as `dsinc(t, 1)` |

At its kinks the derivative of `tri` takes the mean of the two sides.

`sinc` is Julia's normalized `sinc`. Its derivatives are held as the internal function
`dsinc(t, n)`, which evaluates every order, including at `t = 0`, where the second is
`-π^2/3`, and stays finite where Base's `cosc` overflows. It evaluates in the precision of
its argument without cancellation, so a `Float64` result is accurate to about `1e-14`
relative even at order 600. Only where `π^n`, or `sinpi` of a complex argument, would
overflow does it use `BigFloat`, for its range; it then throws an `ArgumentError` if the
`BigFloat` precision is below 106 bits.

The shifted impulses in the derivatives of `rect` and `tri` are held as the internal
function `_dirac_at(t, a, n)`, the `n`-th derivative of `dirac(t - a)`. It compares `t`
with `a` instead of subtracting, so integer and rational arguments cannot wrap or overflow.

`heaviside`, `rect` and `tri` are registered with
[`@register_discontinuity`](@ref Symbolics.@register_discontinuity). `dirac` and `diraccomb`
deliberately are not: they are zero on both sides of an impulse, so a tool that rewrites a
registered function as a piecewise function would silently replace the impulse by zero.

A root function with two sides cannot express the value at a single point. A piecewise form
reconstructed from the registration therefore takes a one-sided value exactly at a jump:
`1` instead of `1/2` for `heaviside(0)`, and `0` instead of `1/2` for `rect(±1/2)`.

```@docs
Symbolics.heaviside
Symbolics.dirac
Symbolics.rect
Symbolics.tri
Symbolics.diraccomb
```
