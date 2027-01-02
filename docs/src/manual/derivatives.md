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

```@docs
Symbolics.derivative
Symbolics.jacobian
Symbolics.sparsejacobian
Symbolics.sparsejacobian_vals
Symbolics.dstar_jacobian
Symbolics.dstar_sparsejacobian
Symbolics.dstar_derivative
Symbolics.gradient
Symbolics.hessian
Symbolics.sparsehessian
Symbolics.sparsehessian_vals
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

## Declaring Total Derivatives

A function can declare its total derivative along a variable by specializing
[`Symbolics.total_derivative`](@ref); returning `nothing` keeps the chain rule and the
registered partial derivatives.

```@example derivatives
@variables time s v
pos(s, v) = s
@register_symbolic pos(s, v)
@register_derivative pos(s, v) 1 Symbolics.SConst(1)
@register_derivative pos(s, v) 2 Symbolics.SConst(0)

function Symbolics.total_derivative(::typeof(pos), args, D)
    isequal(D.x, Symbolics.unwrap(time)) || return nothing
    return args[2]
end

expand_derivatives(Differential(time)(pos(s, v))) # v
```

The hook is used for every `Differential(time)`, including `jacobian(..., [time])`,
so define it only where this is intended. Mixed derivatives need not commute.
For hooked expressions, Hessians preserve the order
`H[i, j] = Differential(vars[i])(Differential(vars[j])(expr))` rather than
assuming symmetry; their sparsity is computed from the first derivatives.

```@docs
Symbolics.total_derivative
```
