# Metadata

Symbolics.jl provides a metadata system for attaching additional information to symbolic variables. This system allows for extensible annotations that can be used to store default values, source information, and custom user-defined metadata.

## Using Metadata

Metadata can be attached to variables when they are created with the `@variables` macro. Common metadata includes default values and other annotations:

```julia
using Symbolics, Latexify

# Variable with default value
@variables x=1.0 y=2.0

# Variables with custom metadata (once registered)
@variables z [description="Temperature in Kelvin"]

# Per-variable LaTeX rendering (see also the Latexification section in I/O)
@variables w0 [latexwrapper = s -> raw"\omega_{0}"]
```

## Extending Metadata

You can define custom metadata types for use with the `@variables` macro by defining a new metadata type and registering it:

```julia
using Symbolics

# Define a custom metadata type
struct MyCustomMetadata <: Symbolics.AbstractVariableMetadata end

# Register it for use in @variables
Symbolics.option_to_metadata_type(::Val{:my_custom}) = MyCustomMetadata

# Now you can use it
@variables x [my_custom = "some value"]
```

A more-specific registration for `:domain` takes precedence over the built-in
`VariableDomain` key.

## Variable domains

The `domain` option records the set of values a variable is assumed to take, as a DomainSets
`Domain`:

```julia
using Symbolics, DomainSets

@variables x [domain = HalfLine()]       # x >= 0
@variables y [domain = (10, Inf)]        # shorthand for `Interval(10, Inf)`
@variables n [domain = Integers()]
```

That is the representation the `x ∈ Interval(...)` pairings of `Symbolics.VarDomainPairing`
already use, so a domain means the same thing wherever it appears. A `(lo, hi)` tuple is
converted to an `Interval`, exactly as `∈` converts it. Anything else is rejected: a condition
no existing `Domain` expresses is written as a `Domain` subtype with a `Base.in` method, which
keeps it composable with `UnionDomain` and the rest of DomainSets.

Nothing in Symbolics reads the key yet. It is there so that downstream packages and
user-written rewrite rules can act on a variable's assumptions — for instance to drop the
absolute value that `sqrt(z^2)` otherwise needs:

```jldoctest
julia> using Symbolics, SymbolicUtils, DomainSets

julia> function nonnegative(v)
           d = Symbolics.getmetadata(Symbolics.unwrap(v), Symbolics.VariableDomain, nothing)
           d isa Union{DomainSets.Interval, DomainSets.HalfLine} || return false
           lower = DomainSets.leftendpoint(d)
           return lower isa Union{Integer, Rational, AbstractFloat} && lower >= 0
       end;

julia> r = @rule sqrt((~z)^2) => nonnegative(~z) ? ~z : sqrt((~z)^2);

julia> struct MembershipOnly <: DomainSets.Domain{Real} end

julia> Base.in(x, ::MembershipOnly) = x == 2;

julia> @variables a p [domain = HalfLine()] q [domain = Interval(-1, 1)] s [domain = (a, 3)] t [domain = MembershipOnly()];

julia> isequal(r(Symbolics.unwrap(sqrt(p^2))), Symbolics.unwrap(p))
true

julia> all(v -> isequal(r(Symbolics.unwrap(sqrt(v^2))), Symbolics.unwrap(sqrt(v^2))), (q, s, t))
true
```

This rule uses numeric lower endpoints of intervals and positive half-lines. It leaves symbolic
bounds and other domains to specialized rules.

## Metadata API

```@docs
Symbolics.VariableDefaultValue
Symbolics.VariableSource
Symbolics.VariableDomain
Symbolics.option_to_metadata_type
```

`Symbolics.Unknown` is reexported from
[SymbolicUtils](https://symbolicutils.juliasymbolics.org/api/#SymbolicUtils.Unknown).
