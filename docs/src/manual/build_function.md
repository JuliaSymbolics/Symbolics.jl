# Function Building and Compilation (build_function)

At any time, callable functions can be generated from Symbolics IR by
using `Symbolics.toexpr`. This performs some cleaning to return an
expression without extraneous pieces that commonly matches expressions one
would write in functions like those for differential equation solvers and
optimization libraries. Generated Julia functions can specialize on types like
static arrays and sparse matrices. `build_function` generates serial Julia code
by default and supports opt-in sharding for suitable dense arrays.

The core compilation process of Symbolics IR is `build_function`.
`build_function` takes an operation or an `AbstractArray` of operations and
generates a compilable version of the model for numerical solvers. The form of
this output is dependent on the `target`. By default, the target outputs
Julia code, but other formats, such as C, Stan, and MATLAB are available.
For the default Julia target these can be generated as expressions which can then
be evaluated into a callable function (`expression=Val{false}`), or returned as
Julia source (`expression=Val{true}`). Non-Julia targets such as C, Stan, and
MATLAB return source code as a `String` only (`expression=Val{true}`); they do
not compile or return a callable.

## build_function

```@docs
build_function
```

### Sharding a dense array

For the Julia target, sharding a large, materialized dense array of scalar
expressions can shorten compilation by splitting the generated code into smaller
functions. Each shard needs to be independent of bindings introduced by
`postprocess_fbody`, such as observed variables. Symbolic arrays (`Arr`) ignore
`parallel`. Use serial code generation for sparse vectors.

```jldoctest
julia> using Symbolics

julia> @variables x;

julia> expressions = [x + i for i in 1:1501];

julia> f, _ = build_function(expressions, x; target = Symbolics.JuliaTarget(),
           parallel = Symbolics.ShardedForm(), expression = Val(false));

julia> f(3) == [3 + i for i in 1:1501]
true
```

## Low-Level Code Generation

Consumers that already maintain a `SymbolicUtils.IRStructure` can generate Julia function
expressions directly with `codegen_function`.

```@docs
Symbolics.CodegenFunctionOptions
Symbolics.FunctionUnimplementedError
Symbolics.codegen_function
```

For mixed arrays that contain symbolic complex outputs such as `complex(x, y)`,
these generators promote built-in numeric values when conversion preserves each
real and imaginary component. Otherwise the array keeps the original values in
a common supertype. The result's element type can depend on input values. For
example, `ComplexF64` cannot store the real integer `2^53 + 1` exactly.

## Target-Specific Definitions

### MATLAB

```@docs
Symbolics.MATLABTarget
```

```@docs
Symbolics._build_function(target::Symbolics.JuliaTarget,rhss::AbstractArray,args...;kwargs...)
Symbolics._build_function(target::Symbolics.CTarget,eqs::Array{<:Equation},args...;kwargs...)
Symbolics._build_function(target::Symbolics.StanTarget,eqs::Array{<:Equation}, vs, ps, iv;kwargs...)
Symbolics._build_function(target::Symbolics.MATLABTarget,eqs::Array{<:Equation},args...;kwargs...)
```

## Limitations

`build_function` 
