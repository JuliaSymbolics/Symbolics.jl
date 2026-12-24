<!-- sciml-agents-repo v0.2.0 sha256:26d449ca3a85 generated, do not edit; see AGENTS.md -->
# Rules for Symbolics.jl

_Rules for this repository alone, generated from what maintainers said in reviews of agent work here. The whole file is replaced at each update, so do not edit it: to change it, open an issue in this repository._

## Type stability

- Copy a term's arguments buffer with `copy(args)`, not `collect(args)`. `collect` turns the `SArgsT` buffer into a `Vector`, so the variable becomes a `Union` and later code stops inferring.

## Operators, macros and package load

- The vector-calculus operators (`Grad`, `Divergence`, `Curl`, `Laplacian`) build an unevaluated term with the operator as its head when `E = false`, and expand on construction when `E = true`. Put input handling, such as splitting a vector field into components with `_scalarized`, inside the `E = true` call methods, so that `Op{true}(vars)(x)` accepts every `x` that `expand_derivatives(Op{false}(vars)(x))` accepts. Do not prepare the argument in `expand_derivatives` instead.
- `@register_symbolic` and `@register_array_symbolic` must work in a module that only imports the macro (`import Symbolics: @register_symbolic`). Expand the code (`wrap_func_expr`) inside Symbolics and `esc` only at the macro boundary, rather than interpolating `Symbolics` or emitting `@wrapped` into the caller's code. Add new cases to `test/registration_without_using.jl`.
- Build rule sets (such as the Laplace and inverse Laplace `RuleSet`s) on first use through a cache, as `_laplace_ruleset` does, not in `__init__`. `__init__` only resets the caches. Building them at load time broke `juliac --trim` executables in two releases.

## Tests

- Do not add tests, or code to make them pass, for inputs no caller produces. Examples are a field of plain numbers passed through `Curl{true}`, or the same `Set` passed to `get_variables!` as both the allowlist and the output buffer. Test the uses that real callers have.
- Test a `substitute` fix with a symbolic replacement value as well as a numeric one. For example, substituting `x => im * y` into a `Complex{Num}` expression must substitute the real and imaginary parts and combine them. A fix that only works when the result folds to a constant is not a fix.

## Documentation and downstream

- Document a function on the manual page for its topic under `docs/src/manual/`. Do not collect docstrings on a separate catch-all API page.
- For a name reexported from SymbolicUtils (such as `expand` or `substitute`), list the SymbolicUtils docstring in the manual's `@docs` block, as `SymbolicUtils.substitute` is listed. Do not write a second docstring in Symbolics.
- When a change alters `latexify` output, check the ModelingToolkit latexify tests and open a follow-up pull request there for the ones it changes.
