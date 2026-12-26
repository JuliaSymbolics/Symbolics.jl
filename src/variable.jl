using SymbolicUtils: FnType, Sym
using TermInterface: metadata
using Accessors

const IndexMap = Dict{Char, Char}(
    '-' => '₋',
    '0' => '₀',
    '1' => '₁',
    '2' => '₂',
    '3' => '₃',
    '4' => '₄',
    '5' => '₅',
    '6' => '₆',
    '7' => '₇',
    '8' => '₈',
    '9' => '₉'
)

abstract type AbstractVariableMetadata end
"""
    $TYPEDEF

Symbolic metadata key for storing the default value of a symbolic variable.
"""
struct VariableDefaultValue <: AbstractVariableMetadata end
"""
    $TYPEDEF

Symbolic metadata key for storing the macro used to create a symbolic variable.
"""
struct VariableSource <: AbstractVariableMetadata end

function _default_is_array_shaped(val)
    u = unwrap(val)
    if u isa AbstractArray
        return ndims(u) > 0
    elseif u isa SymbolicUtils.BasicSymbolic
        ush = shape(u)
        return !(ush isa SymbolicUtils.Unknown) && !isempty(ush)
    end
    return false
end

function setdefaultval(x, val)
    val === nothing && return x
    sh = shape(x)
    if sh isa SymbolicUtils.Unknown
        if !(sh.ndims == -1 || ndims(val) == sh.ndims)
            throw(ArgumentError("Variable $x must have default of matching `ndims`. Got $val with `ndims` $(ndims(val))."))
        end
    elseif val !== missing && !(symtype(x) <: FnType)
        if isempty(sh)
            if _default_is_array_shaped(val)
                throw(ArgumentError("Variable $x must have default of matching size. Got $val with size $(size(val))."))
            end
        elseif size(x) != size(val)
            throw(ArgumentError("Variable $x must have default of matching size. Got $val with size $(size(val))."))
        end
    end
    return setmetadata(x, VariableDefaultValue, val)
end

"""
    map_subscripts(indices)

Convert the decimal characters in an index to the Unicode subscript
characters used in symbolic variable names.

# Arguments

- `indices`: an integer or other value whose string representation consists of
  characters in `-0123456789`.

# Examples

```julia
julia> Symbolics.map_subscripts(-12)
"₋₁₂"
```
"""
function map_subscripts(indices)
    str = string(indices)
    return join(IndexMap[c] for c in str)
end


# Build variables more easily
"""
    $(TYPEDSIGNATURES)

Parse variables using the syntax expected by `@variables`. Used for implementing custom
macros similar to `@variables`. `macroname` refers to the name of the macro creating the
variables. This is stored in the `VariableSource` metadata of created variables. `type`
is the default type of created variables. `x` is the tuple of expressions passed to the
macro. `transform` is an optional function that takes constructed variables and performs
custom postprocessing to them, returning the created variables. This function returns the
`Expr` for constructing the parsed variables.

See also: [`_parse_vars`](@ref).
"""
function parse_vars(macroname, type, x, transform = identity; mod = nothing)
    return esc(_parse_vars(macroname, type, x, transform; mod))
end

"""
    $TYPEDSIGNATURES

The worker function for [`parse_vars`](@ref). This returns the expanded code, exactly as it
should be run. In other words, this does not require sanitization and the result should be
passed through `esc` before returning from the macro. `parse_vars` does this automatically.
This function also guarantees that the last expression in the returned `Expr(:block)` is an
`Expr(:vect)` of the identifiers for the created variables.
"""
function _parse_vars(macroname, type, x, transform = identity; mod = nothing)
    ex = Expr(:block)
    var_names = Expr(:vect)
    # if parsing things in the form of
    # begin
    #     x
    #     y
    #     z
    # end
    x = x isa Tuple && first(x) isa Expr && first(x).head == :tuple ? first(x).args : x # tuple handling
    x = flatten_expr!(x)
    cursor = 0
    isoption(ex) = Meta.isexpr(ex, [:vect, :vcat, :hcat])
    while cursor < length(x)
        cursor += 1
        var_expr = x[cursor]

        default = nothing
        options = nothing
        if Meta.isexpr(var_expr, :(=))
            var_expr, default = var_expr.args
            # defaults with metadata for function variables
            if Meta.isexpr(default, :block)
                Base.remove_linenums!(default)
                default = only(default.args)
            end
            if Meta.isexpr(default, :tuple) && length(default.args) == 2 && isoption(default.args[2])
                options = default.args[2].args
                default = default.args[1]
            end
        end
        parse_result = SymbolicUtils.parse_variable(var_expr; default_type = type)
        handle_nonconcrete_symtype!(parse_result)
        sym = SymbolicUtils.sym_from_parse_result(parse_result, VartypeT; do_esc = false)
        sym = handle_maybe_dependent_variable!(parse_result, sym, type)

        if options === nothing && cursor < length(x) && isoption(x[cursor + 1])
            options = x[cursor + 1].args
            cursor += 1
        end
        sym = _add_metadata(parse_result, sym, default, macroname, options)
        sym = Expr(:call, transform, wrap_call_fastpath(mod, parse_result, sym))

        if parse_result[:isruntime]
            varname = gensym(Symbol(parse_result[:name]))
        else
            varname = parse_result[:name]
        end
        push!(var_names.args, varname)
        push!(ex.args, Expr(:(=), varname, sym))
    end
    push!(ex.args, var_names)
    return ex
end

function wrap_call_fastpath(mod, parse_result, sym)
    mod === nothing && return Expr(:call, wrap, sym)
    type = parse_result[:type]
    wrappable = try
        Core.eval(mod, :($has_symwrapper($type)))::Bool
    catch
        return Expr(:call, wrap, sym)
    end
    wrappable || return Expr(:call, wrap, sym)
    wrapperT = try
        Core.eval(mod, :($wrapper_type($type)))
    catch
        return Expr(:call, wrap, sym)
    end
    return Expr(:call, wrapperT, sym)
end

function _normalize_complex_type_expr(ex)
    ex === :Complex && return :(Complex{Real})
    ex === Complex && return Complex{Real}
    if Meta.isexpr(ex, :curly) &&
            ex.args[1] in (:Array, :Vector, :Matrix, :Tuple, :FnType, Array, Vector, Matrix, Tuple, SymbolicUtils.FnType)
        return Expr(:curly, ex.args[1], map(_normalize_complex_type_expr, @view ex.args[2:end])...)
    end
    return ex
end

function handle_nonconcrete_symtype!(parse_result)
    parse_result[:type] = _normalize_complex_type_expr(parse_result[:type])
    if haskey(parse_result, :args)
        for parse_arg in parse_result[:args]
            handle_nonconcrete_symtype!(parse_arg)
        end
    end
    return nothing
end

function parse_result_is_dependent_variable(parse_result)
    # This means it is a function call
    return haskey(parse_result, :args) &&
        # This checks `fnT` in `FnType{argsT, retT, fnT}`
        parse_result[:type].args[4] === Nothing &&
        # This ensures all arguments have defined names
        all(
        n -> n !== nothing && n != :..,
        (get(arg, :name, nothing) for arg in parse_result[:args])
    )
end

function handle_maybe_dependent_variable!(parse_result, sym, type)
    # is a function call and the function doesn't have a type and all arguments
    # are named
    parse_result_is_dependent_variable(parse_result) || return sym

    args = parse_result[:args]
    argnames = Any[get(arg, :name, nothing) for arg in args]
    # if the last arg is a `Vararg`, splat it
    if !isempty(args) && Meta.isexpr(args[end][:type], :curly) && args[end][:type].args[1] == :Vararg
        argnames[end] = Expr(:..., argnames[end])
    end
    # Turn the result into something of the form `@variables x(..)`.
    # This makes it so that the `FnType` is recognized as a dependent variable
    # according to `SymbolicUtils.is_function_symtype`
    parse_result[:args] = [SymbolicUtils.parse_variable(:(..); default_type = type)]
    parse_result[:type].args[2] = Tuple
    # Re-create the `Sym`
    sym = SymbolicUtils.sym_from_parse_result(parse_result, VartypeT; do_esc = false)
    # Change the type
    parse_result[:type] = parse_result[:type].args[3]
    sym = Expr(:call, sym)
    append!(sym.args, argnames)
    return sym
end

function handle_maybe_callandwrap!(parse_result, sym)
    type = parse_result[:type]
    if Meta.isexpr(type, :curly) && (type.args[1] == :FnType || type.args[1] === SymbolicUtils.FnType)
        sym = Expr(:call, CallAndWrap, sym)
    end
    return sym
end

function _add_metadata(parse_result, var::Expr, default, macroname::Symbol, metadata::Union{Nothing, Vector{Any}})
    @nospecialize var default metadata
    if default !== nothing
        var = Expr(:call, setdefaultval, var, default)
    end
    varname = parse_result[:name]
    if !parse_result[:isruntime]
        varname = Meta.quot(varname)
    end
    var = Expr(:call, setmetadata, var, VariableSource, Expr(:tuple, Meta.quot(macroname), varname))
    metadata === nothing && return var
    for ex in metadata
        Meta.isexpr(ex, :(=)) || error("Metadata must of the form of `key = value`")
        key, value = ex.args
        key_type = option_to_metadata_type(Val{key}())::DataType
        var = Expr(:call, setmetadata, var, key_type, value)
    end
    return var
end

"""
    $(TYPEDSIGNATURES)

Define a new metadata key assignable in `@variables`. This function should take `Val{name}`
where `name` is a `Symbol`, and return the key type for the given metadata name `name`. For
example,

```julia
Symbolics.option_to_metadata_type(::Val{:custom_name}) = CustomType
```

Allows the following syntax:

```julia
@variables x [custom_name = 1]
```

And stores `1` as the value associated with the `CustomType` key in the symbolic metadata
of `x`.
"""
function option_to_metadata_type(::Val{opt}) where {opt}
    throw(Base.Meta.ParseError("unknown property type $opt"))
end

# add enough additional methods that the compiler gives up on specializing this
# and downstream definitions don't cause massive invalidation.
option_to_metadata_type(::Val{:_____!_internal_1}) = error("Invalid option")
option_to_metadata_type(::Val{:_____!_internal_2}) = error("Invalid option")
option_to_metadata_type(::Val{:_____!_internal_3}) = error("Invalid option")
option_to_metadata_type(::Val{:_____!_internal_4}) = error("Invalid option")
option_to_metadata_type(::Val{:_____!_internal_5}) = error("Invalid option")

"""

Define one or more unknown variables.

```julia
@variables t α σ(..) β[1:2]
@variables w(..) x(t) y z(t, α, x)

expr = β[1]* x + y^α + σ(3) * (z - t) - β[2] * w(t - 1)
```

`(..)` signifies that the value should be left uncalled.

Symbolics supports creating variables that denote an array of some size.

```jldoctest
julia> @variables x[1:3]
1-element Vector{Symbolics.Arr{Num, 1}}:
 x[1:3]

julia> @variables y[1:3, 1:6] # support for  tensors
1-element Vector{Symbolics.Arr{Num, 2}}:
 y[1:3,1:6]

julia> @variables t z(t)[1:3] # also works for dependent variables
2-element Vector{Any}:
 t
  (z(t))[1:3]
```

A symbol or expression that represents an array can be turned into an array of
symbols or expressions using the `scalarize` function.

```jldoctest
julia> @variables t z(t)[1:3]
2-element Vector{Any}:
 t
  (z(t))[1:3]

julia> Symbolics.scalarize(z)
3-element Vector{Num}:
 (z(t))[1]
 (z(t))[2]
 (z(t))[3]
```

Note that `@variables` returns a vector of all the defined variables.

`@variables` can also take runtime symbol values by the `\$` interpolation
operator, and in this case, `@variables` doesn't automatically assign the value,
instead, it only returns a vector of symbolic variables. All the rest of the
syntax also applies here.

```jldoctest
julia> a, b, c = :runtime_symbol_value, :value_b, :value_c
(:runtime_symbol_value, :value_b, :value_c)

julia> length(@variables t \$a \$b(t) \$c(t)[1:3])
4
```
"""
macro variables(xs...)
    return parse_vars(:variables, Real, xs; mod = __module__)
end

const _fail = Dict()

getsource(x, val = _fail) = getmetadata(unwrap(x), VariableSource, val)

SymbolicIndexingInterface.symbolic_type(::Type{Symbolics.Num}) = ScalarSymbolic()
SymbolicIndexingInterface.symbolic_type(::Type{Complex{Symbolics.Num}}) = ScalarSymbolic()
SymbolicIndexingInterface.symbolic_type(::Type{Symbolics.Arr{T, N}}) where {T, N} = ArraySymbolic()
SymbolicIndexingInterface.symbolic_type(::Type{Symbolics.Arr{T}}) where {T} = ArraySymbolic()
SymbolicIndexingInterface.symbolic_type(::Type{Symbolics.Arr}) = ArraySymbolic()

SymbolicIndexingInterface.hasname(x::Union{Num, Arr, Complex{Num}}) = hasname(unwrap(x))
function SymbolicIndexingInterface.getname(x::Union{Num, Arr, Complex{Num}})
    return SymbolicIndexingInterface.getname(unwrap(x))
end

function SymbolicIndexingInterface.symbolic_evaluate(ex::Union{Num, CNum, Complex{Num}, Arr, BasicSymbolic, Equation, Inequality}, d::Dict; kwargs...)
    val = fixpoint_sub(ex, d; fold = Val(true), kwargs...)
    return _recursive_unwrap(val, Val(true))
end

function LinearAlgebra.symmetric(x::BasicSymbolic{VartypeT}, ::Symbol = :U)
    SymbolicUtils.is_array_shape(shape(x)) && throw(
        ArgumentError(
            "LinearAlgebra.symmetric is only defined for scalar BasicSymbolic expressions, not array-shaped symbolics."
        )
    )
    return x
end
LinearAlgebra.symmetric_type(::Type{BasicSymbolic{VartypeT}}) = BasicSymbolic{VartypeT}
function LinearAlgebra.hermitian(x::BasicSymbolic{VartypeT}, ::Symbol = :U)
    SymbolicUtils.is_array_shape(shape(x)) && throw(
        ArgumentError(
            "LinearAlgebra.hermitian is only defined for scalar BasicSymbolic expressions, not array-shaped symbolics."
        )
    )
    return real(x)
end
LinearAlgebra.hermitian_type(::Type{BasicSymbolic{VartypeT}}) = BasicSymbolic{VartypeT}

for T in [LinearAlgebra.UpperTriangular, LinearAlgebra.LowerTriangular]
    @eval function _recursive_unwrap(val::$T, ::Val{eval} = Val(false)) where {eval}
        return $T(_recursive_unwrap(collect(val), Val{eval}()))
    end
end

function _recursive_unwrap(val::LinearAlgebra.Diagonal, ::Val{eval} = Val(false)) where {eval}
    d = _recursive_unwrap(val.diag, Val{eval}())
    E = eltype(d)
    if isconcretetype(E) && (E <: Number || E === BasicSymbolic{VartypeT})
        return LinearAlgebra.Diagonal(d)
    elseif all(x -> x isa Union{Number, BasicSymbolic{VartypeT}}, d)
        if !eval && !isempty(d)
            if any(x -> x isa BasicSymbolic{VartypeT}, d)
                sd = BasicSymbolic{VartypeT}[x isa BasicSymbolic{VartypeT} ? x : Const{VartypeT}(x) for x in d]
                return LinearAlgebra.Diagonal(sd)
            else
                T = mapreduce(typeof, promote_type, d)
                return LinearAlgebra.Diagonal(convert(Vector{T}, d))
            end
        end
        n = length(d)
        M = Matrix{E}(undef, n, n)
        for j in 1:n, i in 1:n
            M[i, j] = i == j ? d[i] : 0
        end
        return M
    end
    return _recursive_unwrap(collect(val), Val{eval}())
end

function _fill_triangle!(dest::Matrix, vals::Vector{Any}, n::Int, is_upper::Bool, to_sym::Bool = false)
    idx = 0
    for j in 1:n
        irange = is_upper ? (1:j) : (j:n)
        for i in irange
            idx += 1
            v = vals[idx]
            dest[i, j] = (to_sym && !(v isa BasicSymbolic{VartypeT})) ? Const{VartypeT}(v) : v
        end
    end
    return dest
end

for T in [LinearAlgebra.Symmetric, LinearAlgebra.Hermitian]
    is_herm = T === LinearAlgebra.Hermitian
    @eval function _recursive_unwrap(val::$T, ::Val{eval} = Val(false)) where {eval}
        P = parent(val)
        uplo = val.uplo
        is_upper = uplo === 'U'
        if P isa AbstractSparseArray
            tri = is_upper ? LinearAlgebra.triu(P) : LinearAlgebra.tril(P)
            Is, Js, Vs = findnz(tri)
            new_Vs = Vector{Any}(undef, length(Vs))
            for k in eachindex(Vs)
                v = _recursive_unwrap(Vs[k], Val{eval}())
                new_Vs[k] = ($is_herm && Is[k] == Js[k]) ? real(v) : v
            end
            if isempty(new_Vs)
                E = eltype(P) <: Number ? eltype(P) : BasicSymbolic{VartypeT}
                return $T(sparse(Is, Js, E[], size(P, 1), size(P, 2)), Symbol(uplo))
            elseif all(x -> x isa BasicSymbolic{VartypeT}, new_Vs)
                typed_Vs = BasicSymbolic{VartypeT}[v for v in new_Vs]
                return $T(sparse(Is, Js, typed_Vs, size(P, 1), size(P, 2)), Symbol(uplo))
            elseif all(x -> x isa Number, new_Vs)
                E = mapreduce(typeof, promote_type, new_Vs)
                return $T(sparse(Is, Js, convert(Vector{E}, new_Vs), size(P, 1), size(P, 2)), Symbol(uplo))
            elseif !eval && all(x -> x isa Union{Number, BasicSymbolic{VartypeT}}, new_Vs)
                typed_Vs = BasicSymbolic{VartypeT}[v isa BasicSymbolic{VartypeT} ? v : Const{VartypeT}(v) for v in new_Vs]
                return $T(sparse(Is, Js, typed_Vs, size(P, 1), size(P, 2)), Symbol(uplo))
            end
            return _recursive_unwrap(collect(val), Val{eval}())
        end
        n = LinearAlgebra.checksquare(P)
        if n == 0
            E = eltype(P) <: Number ? eltype(P) : BasicSymbolic{VartypeT}
            return $T(Matrix{E}(undef, 0, 0), Symbol(uplo))
        end
        # Unwrap only the referenced triangle so `#undef` in the unreferenced triangle is never read,
        # and drop any imaginary diagonal component for `Hermitian` so OOP and IIP agree.
        ref_vals = Vector{Any}(undef, (n * (n + 1)) ÷ 2)
        idx = 0
        for j in 1:n
            irange = is_upper ? (1:j) : (j:n)
            for i in irange
                idx += 1
                v = _recursive_unwrap(P[i, j], Val{eval}())
                ref_vals[idx] = ($is_herm && i == j) ? real(v) : v
            end
        end
        if all(x -> x isa BasicSymbolic{VartypeT}, ref_vals)
            cleaned = fill(COMMON_ZERO, n, n)
            return $T(_fill_triangle!(cleaned, ref_vals, n, is_upper), Symbol(uplo))
        elseif all(x -> x isa Number, ref_vals)
            E = mapreduce(typeof, promote_type, ref_vals)
            return $T(_fill_triangle!(zeros(E, n, n), ref_vals, n, is_upper), Symbol(uplo))
        elseif !eval && all(x -> x isa Union{Number, BasicSymbolic{VartypeT}}, ref_vals)
            cleaned = fill(COMMON_ZERO, n, n)
            return $T(_fill_triangle!(cleaned, ref_vals, n, is_upper, true), Symbol(uplo))
        elseif all(x -> x isa Union{Number, BasicSymbolic{VartypeT}}, ref_vals)
            M = Matrix{Any}(undef, n, n)
            idx = 0
            for j in 1:n
                irange = is_upper ? (1:j) : (j:n)
                for i in irange
                    idx += 1
                    v = ref_vals[idx]
                    M[i, j] = v
                    if i != j
                        M[j, i] = $is_herm ? conj(v) : v
                    end
                end
            end
            return M
        end
        return _recursive_unwrap(collect(val), Val{eval}())
    end
end

function _recursive_unwrap(val, ::Val{eval} = Val(false)) where {eval}
    if symbolic_type(val) == NotSymbolic() && val isa Union{AbstractArray, Tuple}
        if val isa AbstractArray && parent(val) !== val && hasfield(typeof(val), :parent)
            return Accessors.@set val.parent = _recursive_unwrap(parent(val), Val{eval}())
        end
        return _recursive_unwrap.(val, Val{eval}())
    else
        return eval ? value(val) : unwrap(val)
    end
end

function _recursive_unwrap(val::NamedTuple, ::Val{eval} = Val(false)) where {eval}
    return map(v -> _recursive_unwrap(v, Val{eval}()), val)
end

function _recursive_unwrap(val::StaticArraysCore.SizedVector, ::Val{eval} = Val(false)) where {eval}
    return _recursive_unwrap.(val, Val{eval}())
end

function _recursive_unwrap(val::AbstractSparseArray, ::Val{eval} = Val(false)) where {eval}
    if val isa AbstractSparseVector
        (Is, Vs) = findnz(val)
        Vs = _recursive_unwrap.(Vs, Val{eval}())
        return SparseVector(length(val), Is, Vs)
    else
        (Is, Js, Vs) = findnz(val)
        Vs = _recursive_unwrap.(Vs, Val{eval}())
        return sparse(Is, Js, Vs, size(val)...)
    end
end

struct FPSubFilterer{O, F}
    fallback_filterer::F
end

function FPSubFilterer{O}(; fallback_filterer = SymbolicUtils.default_substitute_filter) where {O}
    return FPSubFilterer{O, typeof(fallback_filterer)}(fallback_filterer)
end

function (filt::FPSubFilterer{O})(ex::BasicSymbolic{T}) where {T, O}
    return @match ex begin
        BSImpl.Term(; f) && if f isa Operator end => !(f isa O)
        _ => filt.fallback_filterer(ex)
    end
end

"""
    FixpointSubstituter{Fold, #= ... =# } <: SymbolicUtils.Substituter{Fold}

A substituter which repeatedly substitutes an expression until a fixpoint is reached,
or a maximum number of substitutions in case of circular rules. For example, the rules
`[x => y, y => x]` will lead to hitting the maximum iterations. This follows
the same caching rules as
[`SymbolicUtils.Substituter`](https://symbolicutils.juliasymbolics.org/api/).

See also: [`fixpoint_sub`](@ref).
"""
struct FixpointSubstituter{Fold, S <: SU.Substituter{Fold}} <: SU.Substituter{Fold}
    wrapped::S
    maxiters::Int
    warn_maxiters::Bool
end

"""
    $TYPEDSIGNATURES

Construct a `FixpointSubstituter` from the given substituter `subber`. Optionally specify
the maximum number of iterations to substitute. Set `warn_maxiters = false` to suppress
the warning emitted when substitution hits the iteration limit.
"""
function FixpointSubstituter(subber::S; maxiters::Integer = 1000, warn_maxiters::Bool = true) where {Fold, S <: SU.Substituter{Fold}}
    return FixpointSubstituter{Fold, S}(subber, maxiters, warn_maxiters)
end

"""
    $TYPEDSIGNATURES

Construct a `FixpointSubstituter`, specifying whether it constant-folds via `Fold`.
`Op` prevents substitution of expressions inside operators of the given type. Set
`warn_maxiters = false` to suppress the warning emitted when substitution hits the
iteration limit.
"""
function FixpointSubstituter{Fold}(
        rules, filterer = SU.default_substitute_filter, op::Type{Op} = Nothing; maxiters = 1000,
        warn_maxiters::Bool = true
    ) where {Fold, Op}
    fpfilterer = FPSubFilterer{Op}(; fallback_filterer = filterer)
    return FixpointSubstituter(SU.Substituter{Fold}(rules, fpfilterer); maxiters, warn_maxiters)
end

SymbolicUtils.clear_cache!(s::FixpointSubstituter) = SU.clear_cache!(s.wrapped)
function SymbolicUtils.get_substitution_dict(s::FixpointSubstituter)
    return SU.get_substitution_dict(s.wrapped)
end

function (sub::FixpointSubstituter)(ex::SymbolicT)
    iters = sub.maxiters
    new_ex = sub.wrapped(ex)
    while !isequal(ex, new_ex) && iters > 0
        ex = new_ex
        new_ex = sub.wrapped(new_ex)
        iters -= 1
    end

    if !isequal(ex, new_ex) && iters == 0 && sub.warn_maxiters
        @warn lazy"""
        Did not converge after `maxiters = $(sub.maxiters)` substitutions. Either there \
        is a cycle in the rules or `maxiters` needs to be higher.
        """
    end

    return new_ex
end

"""
    fixpoint_sub(
        expr, dict, ::Type{OP} = Nothing;
        maxiters = 1000,
        warn_maxiters = true,
        filterer = SymbolicUtils.default_substitute_filter,
        fold = Val(false),
    )

Recursively apply the substitutions in `dict` until `expr` no longer changes.
Substitutions that depend on one another are fully expanded. Circular substitutions stop
after `maxiters` applications.

# Arguments

- `expr`: symbolic expression, equation, inequality, or array to transform.
- `dict`: substitution rules accepted by `SymbolicUtils.Substituter`.
- `OP`: operator type whose contents should not be substituted. The default `Nothing`
  does not exclude an operator type.

# Keywords

- `maxiters::Integer = 1000`: maximum number of repeated substitutions.
- `warn_maxiters::Bool = true`: emit a warning when the iteration limit is reached.
- `filterer = SymbolicUtils.default_substitute_filter`: predicate controlling which
  expression nodes may be substituted.
- `fold::Val = Val(false)`: whether to constant-fold while substituting.

# Returns

The transformed value after reaching a fixpoint or the iteration limit.

# Examples

```jldoctest
julia> using Symbolics

julia> @variables x y;

julia> Symbolics.fixpoint_sub(x, Dict(x => y, y => 3))
3
```

See also: [`FixpointSubstituter`](@ref).
"""
function fixpoint_sub(x, dict, ::Type{OP} = Nothing; maxiters = 1000, warn_maxiters::Bool = true, filterer = SymbolicUtils.default_substitute_filter, fold::Val{FOLD} = Val{false}(), kw...) where {OP, FOLD}
    if get(kw, :operator, nothing) !== nothing
        Base.depwarn(
            """
            The `operator` keyword to `fixpoint_sub` is deprecated. Please pass it as the \
            third positional argument instead.
            """, :fixpoint_sub_op_kwarg
        )
        return fixpoint_sub(x, dict, kw[:operator]; maxiters, warn_maxiters, filterer, fold)
    end
    subber = FixpointSubstituter{FOLD}(dict, filterer, OP; maxiters, warn_maxiters)
    return subber(x)
end

function is_array_of_symbolics(x)
    symbolic_type(x) == ArraySymbolic() && return true
    symbolic_type(x) == ScalarSymbolic() && return false
    return x isa AbstractArray &&
        any(y -> symbolic_type(y) != NotSymbolic() || is_array_of_symbolics(y), x)
end

function getmetadata_maybe_indexed(x::SymbolicT, key::DataType, default)
    hasmetadata(x, key) && return getmetadata(x, key, default)
    return @match x begin
        BSImpl.Term(; f, args) && if f === getindex end => begin
            hasmetadata(args[1], key) || return default
            idxs = unwrap_const.(@view args[2:end])
            return getmetadata(args[1], key)[idxs...]
        end
        _ => return default
    end
end

function getdefaultval(x, val = _fail)
    x = unwrap(x)
    val = getmetadata(x, VariableDefaultValue, val)
    if val !== _fail
        return val
    else
        @match x begin
            BSImpl.Term(; f, args) && if f === getindex end => begin
                parentval = getdefaultval(args[1], val)
                if parentval === missing
                    return missing
                end
                idxs = Iterators.map(unwrap_const, Iterators.drop(args, 1))
                return parentval[idxs...]
            end
            _ => error("$x has no default value")
        end
    end
end

"""
    variables(name::Symbol, indices...)

Create a multi-dimensional array of individual variables named with subscript
notation. Use `@variables` instead to create symbolic array variables (as
opposed to array of variables). See `variable` to create one variable with
subscripts.

```jldoctest
julia> Symbolics.variables(:x, 1:3, 3:6)
3×4 Matrix{Num}:
 x₁ˏ₃  x₁ˏ₄  x₁ˏ₅  x₁ˏ₆
 x₂ˏ₃  x₂ˏ₄  x₂ˏ₅  x₂ˏ₆
 x₃ˏ₃  x₃ˏ₄  x₃ˏ₅  x₃ˏ₆
```
"""
function variables(name, indices...; T = Real)
    return [variable(name, ij...; T = T) for ij in Iterators.product(indices...)]
end

"""
    variable(name::Symbol, idx::Integer...; T=Real)

Create a variable with the given name along with subscripted indices with the
`symtype=T`. When `T` is a fully parameterized `FnType` such as
`FnType{Tuple, Real, Nothing}`, it creates a symbolic function. Incomplete
forms (`FnType`, `FnType{Tuple, Real}`, ...) throw an `ArgumentError` asking
for the fully parameterized type.

```jldoctest
julia> Symbolics.variable(:x, 4, 2, 0)
x₄ˏ₂ˏ₀

julia> Symbolics.variable(:x, 4, 2, 0, T=Symbolics.FnType{Tuple{Real}, Real, Nothing})
x₄ˏ₂ˏ₀⋆
```

Also see `variables`.
"""
function variable(name, idx...; T = Real)
    name_ij = Symbol(name, join(map_subscripts.(idx), "ˏ"))
    if T isa UnionAll && T <: FnType
        throw(ArgumentError("Symbolics.variable(:f; T = FnType) needs a fully parameterized FnType, e.g. FnType{Tuple, Real, Nothing} (what @variables f(..) uses)"))
    end
    v = Sym{VartypeT}(name_ij; type = T)
    return wrap(setmetadata(v, VariableSource, (:variables, name_ij)))
end

##### Renaming #####
# getname
# rename
# getindex parent
# calls
# symbolic function x[1:3](..)
#
# x_t
# sys.x

function renamed_metadata(metadata::Union{Nothing, SymbolicUtils.MetadataT}, name::Symbol)
    @nospecialize metadata
    if metadata === nothing
        return metadata
    elseif metadata isa Base.ImmutableDict{DataType, Any}
        newmeta = Base.ImmutableDict{DataType, Any}()
        for (k, v) in metadata
            if k === VariableSource
                v = v::NTuple{2, Symbol}
                v = (v[1], name)
            end
            newmeta = Base.ImmutableDict(newmeta, k => v)
        end
        return newmeta
    end
    error()
end

rename(x::Union{Num, CNum, Arr}, name) = wrap(rename(unwrap(x), name))
rename(x::Complex{Num}, name) = Complex(wrap(rename(unwrap(x), name)))

function rename(x::BasicSymbolic{T}, newname::Symbol) where {T}
    return @match x begin
        BSImpl.Sym(; name, type, shape, metadata) => begin
            metadata = renamed_metadata(metadata, newname)
            return BSImpl.Sym{T}(newname; type, shape, metadata)
        end
        BSImpl.Term(; f, args, type, shape, metadata) && if f === getindex end => begin
            newargs = copy(parent(args))
            newargs[1] = rename(newargs[1], newname)
            return BSImpl.Term{T}(f, newargs; type, shape, metadata)
        end
        BSImpl.Term(; f, args, type, shape, metadata) && if f isa BasicSymbolic{T} end => begin
            f = rename(f, newname)
            metadata = renamed_metadata(metadata, newname)
            return BSImpl.Term{T}(f, args; type, shape, metadata)
        end
        _ => error("Cannot rename $x.")
    end
end

#### Callable ###

struct CallAndWrap{T}
    f::BasicSymbolic{VartypeT}
end

rettype_from_fntype(::Type{T}) where {A, R, T <: SymbolicUtils.FnType{A, R}} = R

function CallAndWrap(f::BasicSymbolic{VartypeT})
    @assert symtype(f) <: SymbolicUtils.FnType
    R = rettype_from_fntype(symtype(f))
    return if hasmethod(wrapper_type, Tuple{Type{R}})
        CallAndWrap{wrapper_type(R)}(f)
    else
        f
    end
end

function (caw::CallAndWrap{T})(args...) where {T}
    return T(caw.f(args...))
end

SymbolicIndexingInterface.symbolic_type(::Type{CallAndWrap{T}}) where {T} = ScalarSymbolic()
SymbolicIndexingInterface.symbolic_type(::Type{CallAndWrap}) = ScalarSymbolic()

Base.isequal(a::CallAndWrap, b::CallAndWrap) = isequal(a.f, b.f)
Base.isequal(a::BasicSymbolic{VartypeT}, b::CallAndWrap) = isequal(a, b.f)
Base.isequal(a::CallAndWrap, b::BasicSymbolic{VartypeT}) = isequal(a.f, b)
Base.hash(x::CallAndWrap, h::UInt) = hash(x.f, h)

function Base.show(io::IO, caw::CallAndWrap)
    warn_load_latexify()
    show(io, caw.f)
    return print(io, "⋆")
end

has_symwrapper(::Type{T}) where {A, R, T <: SymbolicUtils.FnType{A, R}} = has_symwrapper(R)
wrapper_type(::Type{T}) where {A, R, T <: SymbolicUtils.FnType{A, R}} = CallAndWrap{wrapper_type(R)}
is_wrapper_type(::Type{T}) where {T <: CallAndWrap} = true
wraps_type(::Type{T}) where {W, T <: CallAndWrap{W}} = FnType{A, R} where {A, R <: wraps_type(W)}
iswrapped(::CallAndWrap) = true
SymbolicUtils.unwrap(x::CallAndWrap) = x.f
SymbolicUtils.infer_vartype(::Type{CallAndWrap{T}}) where {T} = VartypeT
SymbolicUtils.symtype(x::CallAndWrap) = symtype(x.f)
SymbolicIndexingInterface.getname(x::CallAndWrap) = getname(x.f)
SymbolicIndexingInterface.hasname(x::CallAndWrap) = hasname(x.f)
Symbolics.rename(x::CallAndWrap, name) = CallAndWrap(rename(x.f, name))
SymbolicUtils.getmetadata(x::CallAndWrap, args...) = SymbolicUtils.getmetadata(x.f, args...)
SymbolicUtils.setmetadata(x::CallAndWrap, args...) = SymbolicUtils.setmetadata(x.f, args...)
SymbolicUtils.hasmetadata(x::CallAndWrap, args...) = SymbolicUtils.hasmetadata(x.f, args...)
