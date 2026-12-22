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
shift applied only at a numeric frequency, where its phase is exact (see
[`expand_transforms`](@ref)). Anything else
stays an exact, unevaluated transform term. Results are `Complex{Num}` in Cartesian form, so a
transform term appears through `real(FourierTransform(t => ω)(f(t)))` and
`imag(FourierTransform(t => ω)(f(t)))`. The `convention` keyword selects a
[`FourierConvention`](@ref): `FourierConvention.Angular` (the default),
`FourierConvention.Ordinary` or `FourierConvention.Unitary`.

[`expand_transforms`](@ref) caches its intermediate results in a
[`Symbolics.TransformExpander`](@ref), so a subexpression shared within an expression is
processed once. Reusing one expander shares that work between calls. The `operators` keyword
of both limits the expansion to some operator types, for example `operators = FourierTransform`
leaves the inverse transforms unevaluated.

```@docs
FourierTransform
Symbolics.InverseFourierTransform
FourierConvention
fourier
inverse_fourier
expand_transforms
Symbolics.TransformExpander
```
