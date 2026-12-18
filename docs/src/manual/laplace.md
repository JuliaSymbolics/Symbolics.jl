# Laplace Transforms

Besides the table-driven `laplace(expr, f, t, F, s)` and `inverse_laplace(expr, F, s, f, t)` of
[Symbolic ODE Solving](@ref), Symbolics has unevaluated Laplace transform
operators, in the same style as [`FourierTransform`](@ref). [`LaplaceTransform`](@ref) builds a
transform term, [`expand_transforms`](@ref) applies the rules to it, and `laplace(ex, t => s)`
and `inverse_laplace(F, s => t)` do both in one call. A term no rule applies to stays an
unevaluated operator term rather than falling back to an `Integral`.

```julia
using Symbolics, Nemo
@variables t s
@syms f(t) G(s)

laplace(t^2 + exp(-3t), t => s)                # 2/s^3 + 1/(s + 3)
laplace(exp(-t) * f(2t), t => s)               # F((s + 1)/2)/2
laplace(f(t - 1), t => s)                      # stays unevaluated: one-sided, a shift is not determined by F
laplace(f(t - 1), t => s; twosided = true)     # e^{-s} F(s)
inverse_laplace((s + 2) / (s^2 - 3s - 4), s => t)  # (6/5)e^{4t} - (1/5)e^{-t}
inverse_laplace(G(2s + 1), s => t)             # e^{-t/2} g(t/2)/2
```

The default is the one-sided transform ``∫_0^∞ f(t) e^{-st} dt``, which `laplace(expr, f, t, F, s)`
computes; `twosided = true` selects ``∫_{-∞}^{∞} f(t) e^{-st} dt``, which at ``s = iω`` is the
Fourier transform. The one-sided rules include the elementary-function tables of `laplace` and
`inverse_laplace`; the inverse uses partial fractions, which need `using Nemo`.

## Laplace transform pairs

The forward transforms share the [table of Fourier pairs](@ref "Transform pairs"), written in
``s``; the Fourier transform is ``s = iω``. Shifts and scalings apply as they do there.

| ``f(t)`` | ``F(s)`` | Region of convergence | Condition | One-sided |
|:---------|:---------|:----------------------|:----------|:----------|
| `rect(t / T)` | ``\sinh(sT/2) / (s/2)`` | all ``s`` | ``T > 0`` | no |
| `tri(t / T)` | ``T (\sinh(sT/2) / (sT/2))^2`` | all ``s`` | ``T > 0`` | no |
| `exp(-a * t^2)` | ``\sqrt{π / a}\, e^{s^2 / 4a}`` | all ``s`` | ``a > 0`` | no |
| `exp(-a * abs(t))` | ``1 / (a + s) + 1 / (a - s)`` | ``-a < s < a`` | ``a > 0`` | ``1 / (a + s)``, any real ``a`` |
| `t^n * exp(-a * t) * heaviside(t)` | ``n! / (s + a)^{n+1}`` | ``s > -a`` | real ``a`` | the same |

`sinc`, `sinc^2` and `1 / (a^2 + t^2)` have Fourier pairs only, since their two-sided Laplace
integrals converge nowhere off the imaginary axis. The inverse transform does not use the table.

```julia
using Symbolics: heaviside
@variables t s a
laplace(exp(-a * abs(t)), t => s; twosided = true, assume = [a > 0])  # 1/(a + s) + 1/(a - s)
laplace(exp(-a * abs(t)), t => s; twosided = true)                    # stays unevaluated
```

```@docs
LaplaceTransform
Symbolics.InverseLaplaceTransform
Symbolics.laplace(::Any, ::Pair)
Symbolics.inverse_laplace(::Any, ::Pair)
```
