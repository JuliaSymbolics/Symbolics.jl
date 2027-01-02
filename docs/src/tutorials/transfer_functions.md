# Transfer Functions of a Series RLC Circuit

Take a series RLC circuit driven by a voltage source and measured across the capacitor, with
the capacitor voltage and the inductor current as states. [`transfer_function`](@ref) computes
its transfer function from the state-space matrices, keeping the parameters:

```@example rlc
using Symbolics
@variables s R L C
A = [0 1/C; -1/L -R/L]
B = [0, 1/L]
G = transfer_function(A, B, [1, 0], 0, s)
```

Substitute values for the parameters to obtain the frequency response at `s = im*ω`:

```@example rlc
H = frequency_response(substitute(G, Dict(R => 1.0, L => 0.5, C => 0.2)), s, [0.1, 1.0, 10.0])
```

Magnitude and phase of the first input-output pair are `abs.(H[1, 1, :])` and
`angle.(H[1, 1, :])`:

```@example rlc
abs.(H[1, 1, :]), angle.(H[1, 1, :])
```

See [Transfer Functions and Frequency Response](@ref) for the accepted models and the
precision of the evaluation.
