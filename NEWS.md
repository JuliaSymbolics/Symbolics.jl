## 7.51.0

### New features

- `split_complex_equation(lhs, rhs)` equates two sides like `lhs ~ rhs`, but when
  the equation splits into real-part and imaginary-part equations it returns a
  `SplitComplexEquation`: a read-only two-element `AbstractVector{Equation}`
  that also records the original unsplit equation. Consumers can tell it apart
  from a user-written pair of real equations with `isa SplitComplexEquation`.
  An unequal pair of numeric real or imaginary parts raises an `ArgumentError` when
  the other component contains symbols. Numeric parts of different types may be
  compared when both are built-in integers, rationals of built-in integers, or
  built-in floating-point numbers. Other mixed numeric types raise an `ArgumentError`.
  Components of `Complex{Num}` operands with symbolic types broader than `Real`
  are projected with `real` in the stored original and component equations.
  `lhs ~ rhs` itself still returns a `Vector{Equation}` for a complex split.

## 7.37.0

### Behavior changes

- `is_derivative` now unwraps wrapper types before inspecting the expression, so
  `is_derivative(D(x))` is `true` where it previously returned `false` (`D(x)` is a `Num`,
  and the old catch-all method answered `false` for anything that was not a raw expression
  tree). This applies to any registered wrapper, including `Arr`. Code that relied on the
  old answer to distinguish a wrapped value from an unwrapped one should test
  `Symbolics.iswrapped` instead.

## 7.0.0

### Breaking changes

- `substitute` no longer recurses into `Differential` arguments. This is due to
  SymbolicUtils.jl v4's `default_substitute_filter`, which treats `Operator` subclasses
  (including `Differential`) as substitution boundaries. Use the new `substitute_in_deriv`
  or `substitute_in_deriv_and_depvar` functions to substitute inside `Differential`
  expressions. See the [Derivatives documentation](https://docs.sciml.ai/Symbolics/stable/manual/derivatives/)
  for details.

## 4.0.0
- Symbolics.jl now supports the latest symbolic computing architecture backed by Metatheory.jl v1.2
  and SymbolicUtils.jl v0.18 for generic term rewriting.
- Support for automatic code optimization through Metatheory.jl EGraphs and SymbolicUtils's `optimize` function.

## 3.3.0

- adds `simplify_fractions` which turns an expression into a single fraction
  and simplifies by dividing the numerator and denominator factors by
  appropriate GCDs
- Use new `fraction_iszero` and `fraction_isone` functions from SymbolicUtils
  to implement `iszero` and `isone` respectively.
- `x / x` etc. are no more simplified on construction, call
  `simplify_fractions` to simplify them.
