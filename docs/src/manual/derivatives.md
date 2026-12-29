# Derivatives and Differentials

A `Differential(op)` is a partial derivative with respect to `op`,
which can then be applied to some other operations. For example, `D=Differential(t)`
is what would commonly be referred to as `d/dt`, which can then be applied to
other operations using its function call, so `D(x+y)` is `d(x+y)/dt`.

By default, the derivatives are left unexpanded to capture the symbolic
representation of the differential equation. If the user would like to expand
out all the differentials, the `expand_derivatives` function eliminates all
the differentials down to basic one-variable expressions.

```@docs
Differential
NormalDerivative
expand_derivatives
is_derivative
```

!!! note
    For symbolic differentiation, all registered functions in the symbolic expression
    need a registered derivative. For more information, see the
    [function registration](@ref function_registration) page.

## High-Level Differentiation Functions

The following functions are not exported and thus must be accessed in a namespaced
way, i.e. `Symbolics.jacobian`.

### [Choosing a Differentiation Function](@id choosing_differentiation)

Symbolics provides three families of high-level differentiation routines:

- **Standard holomorphic differentiation** ([`Symbolics.derivative`](@ref),
  [`Symbolics.gradient`](@ref), [`Symbolics.jacobian`](@ref),
  [`Symbolics.sparsejacobian`](@ref), [`Symbolics.hessian`](@ref),
  [`Symbolics.sparsehessian`](@ref)): expands [`Differential`](@ref) terms with standard
  chain rules. Differentiates real expressions and holomorphic functions of complex
  variables. Non-holomorphic operations (`conj`, `real`, `imag`, `abs`, `abs2`, `angle`,
  `hypot`, `sign`) differentiate with respect to real variables and stay unevaluated (or
  throw `DerivativeNotDefinedError` when `throw_no_derivative = true`) with respect to
  complex variables.
- **DAG-factored holomorphic differentiation** ([`Symbolics.dstar_derivative`](@ref),
  [`Symbolics.dstar_jacobian`](@ref)): uses the D* derivative-graph algorithm to factor
  shared paths in large, heavily shared expression DAGs. Uses the same holomorphic
  derivative rules as `Symbolics.derivative` and `Symbolics.jacobian`.
- **Wirtinger (CR-calculus) differentiation** ([`Symbolics.wirtinger_derivative`](@ref),
  [`Symbolics.wirtinger_gradient`](@ref), [`Symbolics.wirtinger_jacobian`](@ref),
  [`Symbolics.sparse_wirtinger_jacobian`](@ref), [`Symbolics.wirtinger_hessian`](@ref)):
  explicitly computes paired ``(\partial / \partial z, \partial / \partial \bar{z})``
  derivatives (and the four-block second-order Hessian) for non-holomorphic complex
  expressions and mixed real/complex variable vectors. Use this for real-valued
  Hamiltonians, energies, loss functions, or Nambu/Bogoliubov linearizations over complex
  variables.

```@docs
Symbolics.derivative
Symbolics.jacobian
Symbolics.sparsejacobian
Symbolics.sparsejacobian_vals
Symbolics.dstar_jacobian
Symbolics.dstar_derivative
Symbolics.gradient
Symbolics.hessian
Symbolics.sparsehessian
Symbolics.sparsehessian_vals
Symbolics.wirtinger_derivative
Symbolics.wirtinger_gradient
Symbolics.wirtinger_jacobian
Symbolics.sparse_wirtinger_jacobian
Symbolics.wirtinger_hessian
Symbolics.get_differential_vars
Symbolics.substitute_in_deriv
Symbolics.substitute_in_deriv_and_depvar
```

## Vector Calculus Operators

Symbolics also provides multivariate differential operators for vector
calculus: `Grad` (`∇`), `Divergence` (`∇⋅`),
`Curl` (`∇×`) and `Laplacian` (`∇⋅∇`). Each is parameterized by
`E`: `Op{false}` (the default, also constructed by `Op(vars)`) builds a lazy
term with the operator as the head, which `expand_derivatives` expands, while
`Op{true}` expands into `Differential`s eagerly at application. `Grad`
composes with `LinearAlgebra.dot` and `LinearAlgebra.cross` into the other
operators. `Curl` accepts two or three independent variables: on a
2-component field it produces the scalar curl `D(vars[1])(v[2]) -
D(vars[2])(v[1])`, and on a 3-component field the usual vector curl:

```julia
julia> using Symbolics, LinearAlgebra

julia> @variables x y z u[1:3];

julia> ∇ = Grad([x, y, z]);

julia> ∇(x^2 + y^2 + z^2)          # gradient, lazily
(∇(x^2 + y^2 + z^2))[1:3]

julia> expand_derivatives(ans)     # expanded
(SymbolicUtils.array_literal((3,), 2x, 2y, 2z))[1:3]

julia> ∇ ⋅ u                        # divergence
∇⋅(u)

julia> ∇ × u                        # curl
(∇×(u))[1:3]

julia> (∇ ⋅ ∇)(x^2 + y^2 + z^2)     # Laplacian
∇⋅∇(x^2 + y^2 + z^2)
```

With two independent variables, `∇ × v` is the scalar curl of a 2-vector field,
identical to `Curl([x, y])(v)`:

```julia
julia> expand_derivatives(Grad([x, y]) × [x^2 * y, y^3 + x])
1 - (x^2)
```

```@docs
Symbolics.Grad
Symbolics.Divergence
Symbolics.Curl
Symbolics.Laplacian
Symbolics.is_vector_operator
Symbolics.is_laplacian
```

## Adding Analytical Derivatives

There are many derivatives pre-defined by
[DiffRules.jl](https://github.com/JuliaDiff/DiffRules.jl).
For example,
```@example derivatives
using Symbolics
@variables x y z
f(x,y,z) = x^2 + sin(x+y) - z
```

`f` automatically has the derivatives defined via the tracing mechanism. It will do
this by directly building the internals of your function and
differentiating that.

However, often you may want to define your own derivatives so that way
automatic Jacobian etc. calculations can utilize this information. This can
allow for more succinct versions of the derivatives to be calculated
to scale to larger systems. You can define derivatives for your
function via the macro:

```julia
@register_derivative my_function(args...) i begin
    # ...
end
```

where `i` means that it's the derivative with respect to the `i`th argument. `args` is the
array of arguments, so, for example, if your function is `f(x,t)`, then `args = [x,t]`.
You should return an `Term` for the derivative of your function.

For example, `sin(t)`'s derivative (by `t`) is given by the following:

```@example derivatives
@register_derivative sin(t) 1 cos(t)
```

For more information see [`@register_derivative`](@ref).
