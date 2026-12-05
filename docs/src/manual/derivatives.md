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
Symbolics.gradient
Symbolics.hessian
Symbolics.sparsehessian
Symbolics.sparsehessian_vals
Symbolics.get_differential_vars
Symbolics.substitute_in_deriv
Symbolics.substitute_in_deriv_and_depvar
```

## Vector Calculus Operators

Symbolics provides the gradient `Grad` (``\nabla``), the divergence `Divergence`
(``\nabla \cdot``), the curl `Curl` (``\nabla \times``), the Laplacian `Laplacian`
(``\nabla^2 = \nabla \cdot \nabla``) and the directional derivative ``v \cdot \nabla``, in
Cartesian and in orthogonal curvilinear coordinates.

### Cartesian operators

For the variables `vars` ``= (x_1, \ldots, x_n)``:
```math
(\nabla f)_i = \frac{\partial f}{\partial x_i}, \qquad
\nabla \cdot v = \sum_i \frac{\partial v_i}{\partial x_i}, \qquad
\nabla^2 f = \sum_i \frac{\partial^2 f}{\partial x_i^2},
```
and in three dimensions the curl
``(\nabla \times v)_1 = \frac{\partial v_3}{\partial x_2} - \frac{\partial v_2}{\partial x_3}``,
with the other components cyclically.
`Grad` combines with `LinearAlgebra`: with `∇ = Grad(vars)`, `∇ ⋅ v` is the divergence,
`∇ × v` the curl and `∇ ⋅ ∇` the Laplacian. Applying an operator gives a lazy term, which
`expand_derivatives` turns into derivatives; `collect` turns an array result into a `Vector`
or `Matrix`:

```jldoctest vc_cartesian
julia> using Symbolics, LinearAlgebra

julia> @variables x y z;

julia> ∇ = Grad([x, y, z]);

julia> collect(expand_derivatives(∇(x^2 * y)))
3-element Vector{Num}:
 2x*y
  x^2
    0

julia> expand_derivatives(∇ ⋅ [x * y, y * z, z * x])
x + y + z

julia> collect(expand_derivatives(∇ × [-y, x, 0]))
3-element Vector{Num}:
 0
 0
 2

julia> expand_derivatives((∇ ⋅ ∇)(x^2 + y^2 + z^2))
6
```

With two variables, the curl of a 2-vector field ``v`` is the scalar
``\frac{\partial v_2}{\partial x_1} - \frac{\partial v_1}{\partial x_2}``:

```jldoctest vc_cartesian
julia> expand_derivatives(Grad([x, y]) × [x^2 * y, y^3 + x])
1 - (x^2)
```

### [Lazy and eager evaluation](@id vc_lazy_eager)

The lazy term keeps the operator in the expression until `expand_derivatives` expands it.
Each operator has a parameter `E` that chooses this: `Grad(vars)` is `Grad{false}(vars)`,
the lazy form, and `Grad{true}(vars)` applies the operator at once and gives `Differential`s.
The same holds for the other operators. `Symbolics.is_vector_operator` and
`Symbolics.is_laplacian` detect the lazy terms.

```jldoctest vc_lazy
julia> using Symbolics

julia> @variables x y;

julia> g = Grad([x, y])(x * y)
(∇(x*y))[1:2]

julia> Symbolics.is_vector_operator(g)
true

julia> collect(expand_derivatives(g))
2-element Vector{Num}:
 y
 x

julia> Grad{true}([x, y])(x * y)
2-element Vector{Num}:
 Differential(x, 1)(x*y)
 Differential(y, 1)(x*y)
```

Applied to a `Vector{Num}`, the operators return `Num`, a `Vector{Num}` or `Matrix{Num}`
for `E = true`, or an `Arr`, a [symbolic array](@ref symbolic_arrays), for a lazy array
result. Applied to a symbolic expression they
return a symbolic expression.

### Curvilinear coordinates

In orthogonal coordinates `vars` ``= (q_1, \ldots, q_n)`` with scale factors
`h` ``= (h_1, \ldots, h_n)``, where ``h_i = \left| \partial x / \partial q_i \right|`` for the
Cartesian position ``x``, and ``H = h_1 h_2 \cdots h_n``:
```math
(\nabla f)_i = \frac{1}{h_i} \frac{\partial f}{\partial q_i}, \qquad
\nabla \cdot v = \frac{1}{H} \sum_i \frac{\partial}{\partial q_i} \left( \frac{H}{h_i} v_i \right), \qquad
\nabla^2 f = \frac{1}{H} \sum_i \frac{\partial}{\partial q_i} \left( \frac{H}{h_i^2} \frac{\partial f}{\partial q_i} \right).
```
Vector components are in the orthonormal basis ``\hat{e}_1, \ldots, \hat{e}_n``, which must be
right-handed in the order of `vars`. Pass a coordinate system after the variables, or the
scale factors with the `scale` keyword. The built-in systems are `Symbolics.Polar()`
``(r, \theta)``, `Symbolics.Cylindrical()` ``(r, \theta, z)`` and `Symbolics.Spherical()`
``(r, \theta, \varphi)``, with ``\theta`` the polar angle. They take their variables by
position, whatever their names.

```jldoctest vc_curvilinear
julia> using Symbolics

julia> using Symbolics: Polar, Cylindrical, Spherical

julia> @variables r θ φ z;

julia> L = Laplacian([r, θ], Polar())
∇[Polar]⋅∇

julia> expand_derivatives(L(r^2))
4

julia> simplify(expand_derivatives(Laplacian([r, θ, φ], Spherical())(1 / r)))
0

julia> Grad([r, θ]; scale = [1, r]) == Grad([r, θ], Polar())
true
```

A stream function ``\psi(r, \theta)`` gives the velocity ``\nabla \times (\psi \hat{e}_z)``,
and an axisymmetric problem uses `Cylindrical` with fields that do not depend on ``\theta``:

```jldoctest vc_curvilinear
julia> @variables ψ(..);

julia> collect(expand_derivatives(Curl([r, θ, z], Cylindrical())([0, 0, ψ(r, θ)])))
3-element Vector{Num}:
 Differential(θ, 1)(ψ(r, θ)) / r
    -Differential(r, 1)(ψ(r, θ))
                               0

julia> simplify(expand_derivatives(Laplacian([r, θ, z], Cylindrical())(r^2 * z^2)))
2(r^2) + 4(z^2)
```

### Simplifying results

`expand_derivatives(ex, true)` simplifies the result. Curvilinear results often still contain
trigonometric identities; `trig_reduce = true` rewrites powers and products of trigonometric
functions as sums, which cancels them, at a higher cost. A vector of variables, as in
`trig_reduce = [θ]`, restricts it to functions of those variables.

```jldoctest vc_simplify
julia> using Symbolics

julia> @variables r θ φ;

julia> L = Laplacian([r, θ, φ], Symbolics.Spherical());

julia> expand_derivatives(L(r^2 * sin(θ)^2), true)
4(cos(θ)^2) + 4(sin(θ)^2)

julia> isequal(expand_derivatives(L(r^2 * sin(θ)^2), true; trig_reduce = true), 4)
true
```

### Vector fields

The directional derivative ``v \cdot \nabla`` along a real vector `v` is
```math
(v \cdot \nabla) f = \sum_i \frac{v_i}{h_i} \frac{\partial f}{\partial q_i}.
```
Applied to a vector field ``w``, ``(v \cdot \nabla) w`` and ``\nabla^2 w`` also differentiate
the basis vectors, such as ``\partial \hat{e}_r / \partial \theta = \hat{e}_\theta`` in polar
coordinates. Broadcasting the operator over the components of ``w`` does not, so it gives
these only in Cartesian coordinates.

```jldoctest vc_vectors
julia> using Symbolics, LinearAlgebra

julia> @variables r θ;

julia> ∇ = Grad([r, θ], Symbolics.Polar());

julia> collect(expand_derivatives(([0, 1] ⋅ ∇)([1, 0])))
2-element Vector{Num}:
     0
 1 / r

julia> simplify.(collect(expand_derivatives(Laplacian([r, θ], Symbolics.Polar())([r^2 * θ, 0]))))
2-element Vector{Num}:
 3θ
  2
```

### Vector gradient and tensor divergence

`Grad` of a vector field ``v`` is the vector gradient, and `Divergence` of an ``n \times n``
matrix ``T`` is the tensor divergence over its second index:
```math
(\nabla v)_{ij} = \frac{1}{h_j} (\partial_j v)_i, \qquad
(\nabla \cdot T)_i = \sum_j \frac{1}{h_j} (\partial_j T)_{ij},
```
where ``\partial_j = \partial / \partial q_j`` also differentiates the basis vectors. So
``\nabla \cdot (\nabla v) = \nabla^2 v`` and ``\nabla \cdot (p I) = \nabla p``.

```jldoctest vc_tensors
julia> using Symbolics, LinearAlgebra

julia> @variables x y r θ;

julia> collect(expand_derivatives(Grad([x, y])([x^2 * y, y])))
2×2 Matrix{Num}:
 2x*y  x^2
    0    1

julia> simplify.(collect(expand_derivatives(Grad([r, θ], Symbolics.Polar())([r^2, 0]))))
2×2 Matrix{Num}:
 2r  0
  0  r

julia> simplify.(collect(expand_derivatives(Divergence([r, θ], Symbolics.Polar())(r^2 * I(2)))))
2-element Vector{Num}:
 2r
  0
```

### Operator algebra

- `Divergence(vars) ∘ Grad(vars)` and `∇ ⋅ ∇` are a `Laplacian` when the variables and scale
  factors agree.
- `Curl(vars) ∘ Grad(vars)`, and with three variables `Divergence(vars) ∘ Curl(vars)`, are zero.
  Applying the operators one after the other to an unknown function can instead leave mixed
  partial derivatives in different orders, which do not cancel.
- `D * op` and `op * D` compose an operator with a `Differential` `D`.
- `L^n` applies a `Laplacian` `n` times, such as the biharmonic operator ``\nabla^4 = (\nabla^2)^2``.

```jldoctest vc_algebra
julia> using Symbolics

julia> @variables x y r θ φ;

julia> Divergence([x, y]) ∘ Grad([x, y])
∇⋅∇

julia> S = Symbolics.Spherical();

julia> (Curl([r, θ, φ], S) ∘ Grad([r, θ, φ], S))(r^2 * sin(θ) * φ)
3-element Vector{Num}:
 0
 0
 0

julia> expand_derivatives((Differential(x) * Laplacian([x, y]))(x^3 * y))
6y

julia> expand_derivatives((Laplacian([x, y])^2)(x^4 * y^2))
48(x^2) + 24(y^2)
```

### Complex fields

The operators differentiate the real and imaginary parts of a complex field separately.
`expand_derivatives` does not reach inside a `Complex`, so use the
[eager operators](@ref vc_lazy_eager) and broadcast `expand_derivatives` over the result:

```jldoctest vc_complex
julia> using Symbolics

julia> @variables x y;

julia> expand_derivatives.(Grad{true}([x, y])(complex(x^2, y)))
2-element Vector{Complex{Num}}:
 2x
 im
```

### Coordinate utilities

`Symbolics.to_cartesian` and `Symbolics.from_cartesian` convert points, and vector
components between the orthonormal basis and the Cartesian one. `Symbolics.basis_vectors`
gives the basis vectors ``\hat{e}_j`` as columns, `Symbolics.volume_element` the product
``h_1 \cdots h_n``, and `Symbolics.Cartesian()` the system without scale factors, for code
that is generic over coordinate systems.

```jldoctest vc_utilities
julia> using Symbolics

julia> using Symbolics: Polar, Spherical

julia> @variables x y z r θ φ;

julia> Symbolics.from_cartesian(Spherical(), [x, y, z])
3-element Vector{Num}:
           sqrt(x^2 + y^2 + z^2)
 acos(z / sqrt(x^2 + y^2 + z^2))
                      atan(y, x)

julia> Symbolics.to_cartesian(Spherical(), [r, θ, φ], [1, 0, 0])
3-element Vector{Num}:
 cos(φ)*sin(θ)
 sin(θ)*sin(φ)
        cos(θ)

julia> Symbolics.basis_vectors(Polar(), [r, θ])
2×2 Matrix{Num}:
 cos(θ)  -sin(θ)
 sin(θ)   cos(θ)

julia> simplify.(Symbolics.from_cartesian(Polar(), [r, θ], [cos(θ), sin(θ)]))
2-element Vector{Num}:
 1
 0

julia> Symbolics.volume_element(Spherical(), [r, θ, φ])
(r^2)*sin(θ)

julia> Grad([x, y], Symbolics.Cartesian()) == Grad([x, y])
true
```

### Defining a coordinate system

A new system is a subtype of `Symbolics.OrthogonalCoordinateSystem` with a method of
`Symbolics.scale_factors`, which gives ``h_i``. A method of `Symbolics.to_cartesian`, which
gives ``x(q)``, is optional but recommended: it gives `basis_vectors`, the vector forms of
`to_cartesian` and `from_cartesian`, and a [check of the system](@ref vc_validation). Operators of a new system
print with their scale factors. Parabolic cylindrical coordinates ``(\sigma, \tau, z)``, with
``x = \left( (\sigma^2 - \tau^2)/2, \sigma \tau, z \right)`` and
``h = \left( \sqrt{\sigma^2 + \tau^2}, \sqrt{\sigma^2 + \tau^2}, 1 \right)``:

```jldoctest vc_define
julia> using Symbolics

julia> struct Parabolic <: Symbolics.OrthogonalCoordinateSystem end

julia> Symbolics.scale_factors(::Parabolic, q) = (h = sqrt(q[1]^2 + q[2]^2); [h, h, 1]);

julia> Symbolics.to_cartesian(::Parabolic, q) = [(q[1]^2 - q[2]^2) / 2, q[1] * q[2], q[3]];

julia> @variables σ τ z;

julia> L = Laplacian([σ, τ, z], Parabolic())
∇[sqrt(σ^2 + τ^2), sqrt(σ^2 + τ^2), 1]⋅∇

julia> simplify(expand_derivatives(L(σ^2 - τ^2)))   # σ² - τ² = 2x is harmonic
0
```

A system can have parameters, such as the focal distance ``a`` of elliptic coordinates
``(\mu, \nu, z)``. Substituting a value for ``a`` also substitutes it in the scale factors,
and `Symbolics.jacobian` sees the dependence on ``a``. `Symbolics.get_variables` does not: it
finds only the variables in the arguments of an unexpanded operator, so expand it first.

```jldoctest vc_define
julia> struct Elliptic <: Symbolics.OrthogonalCoordinateSystem
           a
       end

julia> Symbolics.scale_factors(cs::Elliptic, q) = (h = cs.a * sqrt(sinh(q[1])^2 + sin(q[2])^2); [h, h, 1]);

julia> Symbolics.to_cartesian(cs::Elliptic, q) = [cs.a * cosh(q[1]) * cos(q[2]), cs.a * sinh(q[1]) * sin(q[2]), q[3]];

julia> @variables a μ ν;

julia> g = Grad([μ, ν, z], Elliptic(a))(μ);

julia> collect(expand_derivatives(substitute(g, Dict(a => 2))))
3-element Vector{Num}:
 1 / (2sqrt(sin(ν)^2 + sinh(μ)^2))
                                 0
                                 0

julia> Symbolics.jacobian([g[1]], [a])
1×1 Matrix{Num}:
 -1 / ((a^2)*sqrt(sin(ν)^2 + sinh(μ)^2))
```

### [Validation](@id vc_validation)

An operator built from a system that makes no sense throws an `ArgumentError`. Each scale
factor must be a real scalar, a numeric one must be positive, and with scale factors the
variables must be distinct. When `to_cartesian` is defined, `Symbolics.check_coordinate_system`
compares the system with it at a few sample points: the coordinate directions must be
orthogonal, each scale factor must be the length of its direction, and the basis must be
right-handed. `check = false` skips the comparison.

```jldoctest vc_validation; filter = r"-?[0-9]+\.[0-9]+"
julia> using Symbolics

julia> @variables s t r θ;

julia> struct Skew <: Symbolics.OrthogonalCoordinateSystem end

julia> Symbolics.scale_factors(::Skew, q) = [1, sqrt(2)];

julia> Symbolics.to_cartesian(::Skew, q) = [q[1] + q[2], q[2]];

julia> Grad([s, t], Skew())
ERROR: ArgumentError: `Skew` is not orthogonal: the directions of s and t in `to_cartesian` have dot product 1.0 at s = 0.396264, t = 0.810478.

julia> struct BadPolar <: Symbolics.OrthogonalCoordinateSystem end

julia> Symbolics.scale_factors(::BadPolar, q) = [1, q[1]^2];

julia> Symbolics.to_cartesian(::BadPolar, q) = [q[1] * cos(q[2]), q[1] * sin(q[2])];

julia> Laplacian([r, θ], BadPolar())
ERROR: ArgumentError: The scale factor r^2 of `BadPolar` for θ disagrees with `to_cartesian`: it is 0.656874 at r = 0.810478, θ = 0.396264, but the derivative of the Cartesian position along θ has length 0.810478.

julia> struct LeftPolar <: Symbolics.OrthogonalCoordinateSystem end   # polar with the angle first

julia> Symbolics.scale_factors(::LeftPolar, q) = [q[2], 1];

julia> Symbolics.to_cartesian(::LeftPolar, q) = [q[2] * cos(q[1]), q[2] * sin(q[1])];

julia> Curl([θ, r], LeftPolar())
ERROR: ArgumentError: `LeftPolar` is not right-handed with variables θ, r: the Jacobian of `to_cartesian` has determinant -0.396264 at θ = 0.810478, r = 0.396264. Reorder the variables.

julia> Curl([θ, r], LeftPolar(); check = false)
∇[r, 1]×

julia> Grad([r, θ]; scale = [1, -2])
ERROR: ArgumentError: Scale factors must be positive and finite. Got -2 in [1, -2].
```

### API

```@docs
Symbolics.Grad
Symbolics.Divergence
Symbolics.Curl
Symbolics.Laplacian
Base.:^(::Symbolics.Laplacian, ::Integer)
Symbolics.DirectionalDerivative
Symbolics.is_vector_operator
Symbolics.is_laplacian
Symbolics.CoordinateSystem
Symbolics.OrthogonalCoordinateSystem
Symbolics.Cartesian
Symbolics.Polar
Symbolics.Cylindrical
Symbolics.Spherical
Symbolics.scale_factors
Symbolics.to_cartesian
Symbolics.from_cartesian
Symbolics.basis_vectors
Symbolics.volume_element
Symbolics.check_coordinate_system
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
