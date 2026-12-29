# [Complex numbers](@id complex_numbers)

Symbolics has two representations of a complex symbolic scalar.

  - [`CNum`](@ref) wraps one expression tree whose numeric domain is not known to be real.
    It is atomic: `exp(im * x)` stays a single exponential and a variable `z::Complex` stays
    a single variable.
  - `Complex{Num}` stores the real and imaginary parts as two `Num`s. It is the explicit
    Cartesian form, built with `Complex(re, im)` or `Complex(z)`.

```@example complex
using Symbolics
@variables x::Real y::Real z::Complex
typeof(z), typeof(im * x), typeof(Complex(x, y))
```

## Numeric-domain contract

The wrapper is chosen from the symtype of the underlying expression. A symtype that is a
subtype of `Real` gives a `Num`, and any other `Number` symtype gives a `CNum`.
Since `Num <: Real` and `CNum <: Number`, the Julia type always states what is
known about the domain.

Algebraic and analytic operations on `CNum` return `CNum` for type stability, while
real-valued projections (`real`, `imag`, `abs`, `abs2`, `angle`, `hypot`, `norm`) return
`Num`:

```@example complex
typeof.((real(z), imag(z), abs(z), angle(z)))
```

Combining a real symbolic value with a complex constant, or substituting a complex value
into a real expression, widens the result to a `CNum`:

```@example complex
typeof(x + im), typeof(substitute(x^2, Dict(x => z)))
```

Promotion follows the same rule, so a collection that mixes `Num` and `CNum`
has element type `CNum`:

```@example complex
[x, z]
```

An equation between complex expressions is a single `Equation`; it is not split into
real and imaginary parts. Use `real(eq)`, `imag(eq)`, `reim(eq)`, or `conj(eq)` when you
want to split or conjugate an equation explicitly.

## Working with `Complex{Num}`

Arithmetic between `Complex{Num}` values stays in Cartesian form. Mixing a
`Complex{Num}` with a `CNum` promotes to `CNum`, and `CNum(c)` converts a `Complex{Num}`
to atomic form:

```@example complex
c = Complex(x, y)
iszero(CNum(c) - (x + im * y))
```

To go the other way, split a `CNum` into its parts:

```@example complex
typeof(Complex(z)), reim(Complex(z))
```

Expansion in a compound coordinate is structural. Use an atomic complex variable if the
coordinate must be recognized after sums have been flattened.

## Differentiation

Derivatives are computed on the raw expressions, and the result container is chosen from
the results. If every entry is real, the result has element type `Num`; otherwise it has
element type `CNum`. This holds for any mix of real and complex expressions and
variables, for dense and sparse Jacobians and Hessians alike:

```@example complex
Symbolics.jacobian([im * x, x * z], [x, z])
```

```@example complex
Symbolics.jacobian([x^2, x * y], [x, y])
```

Non-holomorphic projections (`real`, `imag`, `conj`, `abs`, `abs2`, `angle`, `hypot`)
differentiate along real variables (`symtype(var) <: Real`) and stay unevaluated (or throw
`DerivativeNotDefinedError` when `throw_no_derivative = true`) with respect to complex
variables. Vector norms `norm(v, p)` differentiate for finite nonzero real orders `p`
(including `p = 1` and `p = 2`) as well as `p = Inf` and `p = -Inf` (via `max`/`min` over
component magnitudes away from ties), and follow the same unevaluated or strict-error
fallback for other orders such as `0` or symbolic `p`.

## API

```@docs
CNum
Symbolics.SymbolicScalar
```
