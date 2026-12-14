# Fourier Transforms

[`fourier`](@ref) and [`inverse_fourier`](@ref) compute symbolic Fourier transforms. The
transform is an unevaluated operator, [`FourierTransform`](@ref), in the same way that
[`Differential`](@ref) is: applying it builds a term, and [`expand_transforms`](@ref) applies
the transform rules to it, as [`expand_derivatives`](@ref) applies the derivative rules.

```julia
using Symbolics
@variables t ω t₀
@syms f(t)

fourier(3f(t), t => ω)       # 3F(ω)
fourier(f(-2t), t => ω)      # F(-ω/2)/2
fourier(f(t - 1), t => 2)    # e^{-2i} F(2)
fourier(f(t - 1), t => ω)    # stays unevaluated: generated code could round the phase
fourier(f(t)^2, t => ω)      # stays unevaluated
```

The rules are linearity and the shift, scaling and reversal of a symbolic function, with a
shift of a symbolic function applied only at a numeric frequency, where its phase is exact (see
[`expand_transforms`](@ref)), and the table of pairs below. Anything else
stays an exact, unevaluated transform term. Results are `Complex{Num}` in Cartesian form, so a
transform term appears through `real(FourierTransform(t => ω)(f(t)))` and
`imag(FourierTransform(t => ω)(f(t)))`. The `convention` keyword selects `:angular` (the
default), `:ordinary` or `:unitary`.

## Transform pairs

The transforms of the decaying signals below are evaluated, together with their shifts and
scalings `u = c t + d`, where `c` is a nonzero number or a symbol whose sign is proven. The
table is in the angular convention, ``F(ω) = ∫ f(t) e^{-iωt} dt``; the other conventions
follow from it, and [`inverse_fourier`](@ref) uses the same table.

| ``f(t)`` | ``F(ω)`` | Condition |
|:---------|:---------|:----------|
| `rect(t / T)` | ``T \operatorname{sinc}(ωT / 2π)`` | ``T > 0`` |
| `tri(t / T)` | ``T \operatorname{sinc}^2(ωT / 2π)`` | ``T > 0`` |
| `sinc(B * t)` | ``\operatorname{rect}(ω / 2πB) / B`` | ``B > 0`` |
| `sinc(B * t)^2` | ``\operatorname{tri}(ω / 2πB) / B`` | ``B > 0`` |
| `exp(-a * t^2)` | ``\sqrt{π / a}\, e^{-ω^2 / 4a}`` | ``a > 0`` |
| `exp(-a * t) * heaviside(t)` | ``1 / (a + iω)`` | ``a > 0`` |
| `exp(a * t) * heaviside(-t)` | ``1 / (a - iω)`` | ``a > 0`` |
| `exp(-a * abs(t))` | ``2a / (a^2 + ω^2)`` | ``a > 0`` |
| `t^n * exp(-a * t) * heaviside(t)` | ``n! / (a + iω)^{n+1}`` | ``a > 0``, literal integer ``n ≥ 1`` |
| `1 / (a^2 + t^2)` | ``(π / a)\, e^{-a \lvert ω \rvert}`` | ``a > 0`` |

A pair is used only when its condition is proven: the parameter is a positive number, or the
`assume` keyword states it (`assume = [a > 0]`), or it is a product, quotient, power or square
root of proven positive factors. Otherwise the transform stays unevaluated; there is no
assumptions engine.

```julia
using Symbolics: heaviside
@variables t ω a
fourier(exp(-a * t) * heaviside(t), t => ω; assume = [a > 0])  # a/(a² + ω²) - iω/(a² + ω²)
fourier(exp(-a * t) * heaviside(t), t => ω)                    # stays unevaluated
```

```@docs
FourierTransform
Symbolics.InverseFourierTransform
fourier
inverse_fourier
expand_transforms
```

## Convolution

[`convolve`](@ref) computes ``(f ∗ g)(t) = ∫ f(τ) g(t - τ) dτ``. As with the transforms, the
convolution is an unevaluated operator, [`Symbolics.Convolution`](@ref), and
[`expand_transforms`](@ref) evaluates its closed forms. The rules are bilinearity over sums
and factors free of `t`, and four pairs:

| `f(t)` | `g(t)` | `(f ∗ g)(t)` | condition |
|:-------|:-------|:-------------|:----------|
| `rect(t)` | `rect(t)` | `tri(t)` | |
| `heaviside(t)` | `heaviside(t)` | `t * heaviside(t)` | |
| `exp(-a t^2)` | `exp(-b t^2)` | `sqrt(π/(a + b)) exp(-a b t^2/(a + b))` | `a`, `b` positive numbers |
| `dirac(t - t₀)` | `g(t)` | `g(t - t₀)` | `t₀` free of `t`, `g` free of operator terms |

Any other convolution stays an unevaluated term. The Fourier transform of a convolution in
the transform variable is the product of the transforms: ``F G`` in the `:angular` and
`:ordinary` conventions and ``\sqrt{2π} F G`` in the `:unitary` one; the inverse transform of
a convolution in `:angular` is ``2π f g``.

```@example convolution
using Symbolics
using Symbolics: rect, heaviside
@variables t ω
@syms f(t) g(t)

convolve(rect(t), rect(t), t)
```

```@example convolution
convolve(exp(-t^2), 2exp(-t^2), t)
```

```@example convolution
fourier(Symbolics.Convolution(t)(f(t), g(t)), t => ω)
```

```@docs
convolve
Symbolics.Convolution
```

## Recognising signal functions

[`fourier_simplify`](@ref) rewrites elementary forms that equal a signal function into that
function, so that the transform table applies to them. Each rewrite holds at every real
point, the jumps and kinks included:

| Form | Becomes | Condition |
|:-----|:--------|:----------|
| `(1 + sign(u))/2`, `(1 - sign(u))/2` | `heaviside(u)`, `heaviside(-u)` | both are `1/2` at `u = 0` |
| `max(1 - abs(u), 0)`, `ifelse(abs(u) < 1, 1 - abs(u), 0)` | `tri(u)` | `<` or `<=`; both are `0` at `abs(u) = 1` |
| `c * sin(x) / d` with `x = k d` | `c * k * sinc(x / π)` | `x` and `d` affine in `t` with proven nonzero slopes |
| a `Convolution` term | its closed form | every convolution in it closes |

`u` is any real expression in `t`. The `sinc` rule fills the removable singularity at
`x = 0`, where `sin(x)/d` is `NaN`, with its limit `c k`. A symbolic slope needs a proven
sign, given as for [`fourier`](@ref) with `assume`. A form that differs from a signal
function at a single point is left alone. For example, `ifelse(t > 0, 1, 0)` is `0` at
`t = 0` while `heaviside(0) = 1/2`, and `ifelse(abs(t) < 1/2, 1, 0)` is `0` at the edges of
`rect`. Derivative, integral and transform terms are not entered, and an expression with no
match is returned unchanged. The pass makes a single bottom-up sweep, and applying it again
changes nothing. A search for simpler forms through a transform and its inverse is not
attempted.

```@example simplify
using Symbolics
@variables t a
fourier_simplify(sin(π * t) / (π * t) + (1 + sign(t - 1)) / 2, t)
```

```@example simplify
fourier_simplify(sin(a * t) / t, t; assume = [a > 0])
```

```@docs
fourier_simplify
```

## Signal Functions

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
