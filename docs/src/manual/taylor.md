# Taylor Series

For a real example of how to use the Taylor series functionality, see [this tutorial](@ref perturb_alg).

```@docs
series
taylor
taylor_coeff
```

## Laurent / Puiseux series expansion

[`taylor`](@ref) and [`taylor_coeff`](@ref) compute Taylor coefficients by differentiation
at the expansion point, so singular expressions give nonfinite coefficients or raise an
error. [`expand_series`](@ref) returns the full truncated expansion of an expression,
automatically selecting:

  * a **Taylor** series when the expression is analytic at the point (non-negative integer
    exponents),
  * a **Laurent** series when it has a **pole** (negative integer exponents), and
  * a **Puiseux** series when it has a **branch point** (fractional exponents, e.g. `sqrt`).

Coefficients are kept **exact**, including irrational ones (`sqrt(2)`, `sin(1)`, `exp(1)`
are preserved symbolically rather than approximated as floating-point numbers).

```@docs
expand_series
```

### Limitations

`expand_series` computes a single-variable series around a *point on the real
line*. The following mathematical cases are **not** supported and are either rejected with
an informative `ArgumentError` or outside the current scope. They are documented here so
the limits are explicit rather than silently wrong:

  * **Complex-valued expressions** are rejected. There is no real series in `x` for e.g.
    `exp(im*x)` or any expression carrying a non-real constant; these raise an
    `ArgumentError` rather than returning a complex expansion.
  * **Essential singularities** are rejected. Essential singularities such as `exp(1/x)`,
    `sin(1/x)`, and `cos(1/x)` have Laurent expansions with infinitely many negative powers.
    `expand_series` raises an `ArgumentError` because its result stores finitely many terms.
  * **Logarithmic terms in the result are not representable.** An expansion whose result
    contains a `log(x)` term — e.g. `log(x)` itself, `log(1/x)`, or any `log` of an
    expression that vanishes or blows up at the point — is rejected, because a
    power/Laurent/Puiseux series cannot carry a `log(x)` term. (`log(1 + x)`, whose
    argument is nonzero and finite at `0`, expands normally.)
  * **Branch cuts and multivalued functions** are handled only through the principal
    branch implied by the chosen fractional powers / `sqrt`. There is no selection of a
    particular branch, no tracking of branch cuts, and no directional (one-sided)
    expansion. Fractional powers of a *negative or complex* constant are therefore not
    supported. For example, `sqrt(x^2)` raises an `ArgumentError` because its real
    expansion would require an absolute value. A domain check can inspect leading terms
    beyond the requested output order. If bounded probing cannot find the radicand's
    leading term, a principal fractional power raises an `ArgumentError`.
  * **Kinks and jumps** are rejected. `abs`, `sign`, `signbit`, `floor`, `ceil`, `trunc`,
    `max`, `min` and `clamp` expand only when the leading term of their argument (or of the
    difference of tied `max`/`min` arguments) shows that the same piece applies on both
    sides of the point, as in `max(x^2, 0)` or `floor(1 + x^2)`; `abs(x)` or `floor(1 + x)`
    raise an `ArgumentError`. This also applies to an `atan(x, -1)` branch cut, an
    `ifelse(x < 0, -x, x)` kink, or `hypot(x, x)` at the expansion point. A `clamp` with equal
    bounds is constant, so a kink or jump of its operand is discarded, as in
    `clamp(abs(x), 1, 1)` or `clamp(signbit(x), 1, 1)`; the operand must still be real.
  * **Constants are treated as generic when their value cannot be decided.** A constant
    without `x` that the built-in exact rules cannot prove to be zero, an integer, or of a
    given sign, such as `log(8)/log(2) - 3`, is treated like a free parameter: as
    `1/(a + x)` assumes `a ≠ 0`, `1/(log(8)/log(2) - 3 + x)` is expanded as if the
    constant were nonzero, and `floor(log(8)/log(2) + x)` as if it were not at a jump.
  * **Denominators and negative powers must have a nonzero term below `x^256`.** The
    leading exponent of a denominator is found by expanding it to increasing orders up to
    `x^256`; a denominator with no term below that, e.g. `1/(sin(x^86) - x^86)`, raises an
    `ArgumentError`.
  * **Multivariate (joint) series** are not supported. `expand_series` expands in a single
    variable; other symbols appear only inside the coefficients, not as a second expansion
    variable. There is no simultaneous `O(xⁱyʲ)` truncation.
  * **Dual-number expansion points** are rejected: `expand_series` cannot be differentiated
    with respect to `x0`, for example with ForwardDiff.
  * **Nested integrals whose inner limits depend on an outer integration variable** are
    outside the supported series scope, as in `Integral(s in (0, x))(Integral(t in (0, s))(t))`.
  * **Expansion about `x = ∞`** is not supported directly. Substitute `x → 1/t` and expand
    about `t = 0` if an asymptotic expansion at infinity is required.

When an expression is analytic and these limitations do not apply, `expand_series` agrees
with the Taylor results from [`taylor_coeff`](@ref).
