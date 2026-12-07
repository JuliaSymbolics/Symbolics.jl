# Transfer Functions and Frequency Response

The transfer function of a linear state-space system `x' = Ax + Bu`, `y = Cx + Du` can be
computed symbolically, keeping the parameters, and then evaluated on a frequency grid. For
example, for a series RLC circuit with the capacitor voltage and the inductor current as
states, driven by a voltage source and measured across the capacitor:

```@example transfer
using Symbolics
@variables s R L C
A = [0 1/C; -1/L -R/L]
B = [0, 1/L]
G = transfer_function(A, B, [1, 0], 0, s)
```

Substitute values for the parameters to obtain the frequency response at `s = im*ω`:

```@example transfer
H = frequency_response(substitute(G, Dict(R => 1.0, L => 0.5, C => 0.2)), s, [0.1, 1.0, 10.0])
```

Magnitude and phase of the first input-output pair are `abs.(H[1, 1, :])` and
`angle.(H[1, 1, :])`.

The coefficients of `G` are kept exact, and `frequency_response` evaluates each entry which
is a fraction of polynomials in `s` in exact rational arithmetic before rounding to
`ComplexF64`, because the expanded polynomials can cancel to far fewer digits than `Float64`
holds near a lightly damped resonance. Other entries of the same matrix, for example a delay
`exp(-s)`, are evaluated in `ComplexF64` arithmetic and do not change how the rational
entries are evaluated. `frequency_response(G, s, ωs; exact = false)` evaluates all entries in
`ComplexF64` arithmetic, as written, which is tens of times faster for a rational entry on a
grid of many frequencies (about as fast for a single frequency, where generating the
evaluation function dominates), but can give `NaN` or inaccurate values close to such a
resonance. With `exact = false`, expanded
coefficients can also overflow or underflow Float64 away from resonance.
`substitute` folds constants in the arithmetic of the values it is given, so floating-point
values round there. Substitute rational values to keep the evaluation exact:

```@example transfer
vals = Dict(R => Rational{BigInt}(1.0e-8), L => 1, C => 1)
frequency_response(substitute(G, vals), s, [1.0])
```

The matrices of a nonlinear model linearized symbolically, for example by
ModelingToolkit's `linearize_symbolic`, can be passed directly. That linearization uses
symbolic differentiation, so it only works for models whose operations can all be
differentiated symbolically. Systems in descriptor form `Ex' = Ax + Bu` are not supported;
pass the reduced matrices.

`s` may appear in `B` and `D`. A system which also depends on the input derivative, with
`B = B1 + s*B2` and `D = D1 + s*D2`, is passed in this form:

```@example transfer
G = transfer_function(fill(-1, 1, 1), [1 + 2s], [1], 3s, s)
```

For a nonlinear model the entries of the linearized matrices contain state atoms, such as
`x(t)`. Substitute their values at the operating point, together with the parameters,
before calling `frequency_response`.

```@docs
transfer_function
frequency_response
```
