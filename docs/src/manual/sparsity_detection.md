# Structure and Sparsity Detection

Using the tracing system provided by Symbolics.jl expressions, Symbolics.jl
can automatically detect the sparsity patterns of Julia functions efficiently.
This functionality is described in more detail in the paper:

```
@inproceedings{gowda2019neuripsw-sparsity,
  title     = {{Sparsity Programming: Automated Sparsity-Aware Optimizations in Differentiable Programming}},
  author    = {Gowda, Shashi and Ma, Yingbo and Churavy, Valentin and Edelman, Alan and Rackauckas, Christopher},
  booktitle = {NeurIPS 2019 Workshops: Program_Transformations},
  year      = {2019},
  url       = {https://mlanthology.org/neuripsw/2019/gowda2019neuripsw-sparsity/},
  abstract  = {Previous studies in numerical analysis have shown how the calculation of a Jacobian, Hessian, and their factorizations can be accelerated when their sparsity pattern is known. However, accurate Jacobian and Hessian sparsity patterns cannot be computed numerically, leaving the burden on the user to provide them. As scientific simulations have grown in complexity, the application of differentiable programming for calculating the derivatives of arbitrary programs with respect to parameters has been on the rise, but current methodologies do not automatically detect and make use of sparsity-related accelerations. In this manuscript we develop a method for the accurate and efficient construction of sparsity patterns by transforming an input program into one that computes the sparsity pattern of its Jacobian or Hessian. Our implementation, which we demonstrate on partial differential equations, is a scalable technique for acceleration of automatic differentiation on arbitrarily complex multivariate programs. This demonstrates that dynamic program analysis can be effective in more scenarios than are currently well known in differentiable programming.},
  note      = {Original paper: https://openreview.net/forum?id=rJlPdcY38B}
}
```

Please cite this work if the functionality is used.

## Sparsity Detection

```@docs
Symbolics.jacobian_sparsity
Symbolics.hessian_sparsity
```

## Structure Detection

```@docs
Symbolics.islinear
Symbolics.isaffine
```

## ADTypes.jl interface

```@docs
Symbolics.SymbolicsSparsityDetector
```
