using Base.Threads
using SymbolicUtils.Code: LazyState, apply_optimization_rules

abstract type BuildTargets end
struct JuliaTarget <: BuildTargets end
struct StanTarget <: BuildTargets end
struct CTarget <: BuildTargets end

"""
    MATLABTarget()

A `build_function` target that generates an anonymous function expression for MATLAB and
GNU Octave.

# Arguments

None.

# Keywords

None. Pass this target as `target` to [`build_function`](@ref).

# Examples

```julia
julia> @variables x
1-element Vector{Num}:
 x

julia> build_function(x^2, x; target = MATLABTarget()) isa String
true
```
"""
struct MATLABTarget <: BuildTargets end
@public MATLABTarget

abstract type ParallelForm end
struct SerialForm <: ParallelForm end

"""
    ShardedForm{multithread}(cutoff, ncalls)

Split a long array construction into nested functions where each function calls
`ncalls` other functions, and the leaf functions populate at most `cutoff` number
of items in the array. If `multithread` is true, uses threading.
"""
struct ShardedForm{multithreaded} <: ParallelForm
    cutoff::Union{Nothing, Int}
    ncalls::Int
end

ShardedForm(cutoff, ncalls) = ShardedForm{false}(cutoff, ncalls)
ShardedForm() = ShardedForm(80, 4)

const MultithreadedForm = ShardedForm{true}

MultithreadedForm() = MultithreadedForm(nothing, 2 * nthreads())

function throw_missing_specialization(n)
    throw(ArgumentError("Missing specialization for $n arguments. Check `iip_config`."))
end

"""
    build_function(ex, args...;
                   expression = Val{true},
                   target = JuliaTarget(),
                   parallel=nothing,
                   kwargs...)

Generates a numerically-usable function from a Symbolics `Num`, a symbolic
array (`Arr`), or an `AbstractArray` of `Num`s.

Arguments:

- `ex`: The `Num`, `Arr`, or `AbstractArray` of `Num`s to compile
- `args`: The arguments of the function
- `expression`: Whether to generate code or whether to generate the compiled form.
  By default, `expression = Val{true}`, which means that the code for the
  function is returned. If `Val{false}`, then the returned value is compiled.

Return Value:

- If `ex` is a scalar, a single function `f(args...)` is returned which
  computes the value of the expression.
- If `ex` is a `Tuple` or `NamedTuple` (possibly nested), a single out-of-place
  function `f(args...)` is returned which computes a `Tuple` or `NamedTuple` of values.
- If `ex` is an `AbstractArray` or an `Arr`, a 2-tuple of functions `(f, f!)`
  is returned:
    - `f(args...)`: the out-of-place function, which computes and returns the
      output array.
    - `f!(out, args...)`: the in-place function, which mutates `out` with the
      result and returns it.

When `expression = Val{true}`, these are returned as `Expr`s which can be
`eval`ed into functions. When `expression = Val{false}`, the returned
functions are compiled `RuntimeGeneratedFunction`s which can be called
directly, e.g.:

```julia
f, f! = build_function(ex, args...; expression = Val{false})
f(args)        # out-of-place evaluation
f!(out, args)  # in-place evaluation
```

Keyword Arguments:

- `target`: The output target of the compilation process. Possible options are:
    - `JuliaTarget`: Generates a Julia function
    - `CTarget`: Generates a C function
    - `StanTarget`: Generates a function for compiling with the Stan probabilistic
      programming language
    - `MATLABTarget`: Generates an anonymous function for use in MATLAB and Octave
      environments
- `parallel`: Controls code splitting for `JuliaTarget`. Code generation is
  serial by default (`parallel = nothing`, equivalent to `Symbolics.SerialForm()`
  for materialized arrays). For a large, materialized dense array of scalar
  expressions, `parallel = Symbolics.ShardedForm()` splits the generated code
  into smaller functions and can shorten compilation. Each shard must be
  independent of bindings introduced by `postprocess_fbody`, such as observed
  variables. Symbolic arrays (`Arr`) ignore `parallel`. Use serial code
  generation for sparse vectors. Qualify parallel forms with `Symbolics`.
  The choices are:
  - `SerialForm()`: Serial execution.
  - `ShardedForm(cutoff, ncalls)`: Splits the generated code into smaller functions
    called by the top-level function.
  - `MultithreadedForm()`: Multithreaded execution with a static split, evenly
    splitting the number of expressions per thread.
- `fname`: Used by some targets for the name of the function in the target space.
- `iip_config`: A 2-tuple of `Bool`s `(oop, iip)` selecting whether the out-of-place
  and in-place functions are generated. Defaults to `(true, true)`. A variant that
  is turned off is still returned as a stub so that the 2-tuple shape is kept, and
  calling the stub throws an `ArgumentError`. Only applies when `ex` is an array
  (scalar, `Tuple` or `NamedTuple` `ex` returns a single function).

Note that not all build targets support the full compilation interface. Check the
individual target documentation for details.
"""
function build_function(args...; target = JuliaTarget(), kwargs...)
    return _build_function(target, args...; kwargs...)
end

# Scalar output

unwrap_nometa(x) = unwrap(x)
function destructure_arg(arg::Union{AbstractArray, Tuple, NamedTuple}, inbounds, name)
    return if !(arg isa Arr)
        DestructuredArgs(map(unwrap_nometa, arg), name, inbounds = inbounds, create_bindings = false)
    else
        unwrap_nometa(arg)
    end
end
destructure_arg(arg, _, _) = unwrap_nometa(arg)

function default_arg_name(i)
    return Symbol("ˍ₋arg$(i)")
end

const DEFAULT_OUTSYM = Symbol("ˍ₋out")

_tuple_codegen(x::Tuple) = Code.MakeTuple(map(_tuple_codegen, x))
_tuple_codegen(x::NamedTuple{names}) where {names} = term(NamedTuple{names}, _tuple_codegen(Tuple(x)))
_tuple_codegen(x::AbstractArray) = _has_tuple(x) ? _make_array(x, typeof(x)) : x
_tuple_codegen(x) = x
_has_tuple(x) = x isa Union{Tuple, NamedTuple} || (x isa AbstractArray && any(_has_tuple, x))

# don't CSE inside operators
SymbolicUtils.Code.cse_inside_expr(sym, ::Symbolics.Operator) = false
# don't CSE inside `getindex` of things created via `@variables`
# EXCEPT called variables
function SymbolicUtils.Code.cse_inside_expr(sym, ::typeof(getindex))
    x = arguments(sym)[1]
    return !hasmetadata(x, VariableSource) || SymbolicUtils.is_called_function_symbolic(x)
end

function _build_function(
        target::JuliaTarget, op, args...;
        conv = toexpr,
        expression = Val{true},
        expression_module = @__MODULE__(),
        checkbounds = false,
        states = LazyState(),
        linenumbers = true,
        wrap_code = nothing,
        cse = false,
        nanmath = true,
        kwargs...
    )
    op = _recursive_unwrap(op)
    op isa Union{Tuple, NamedTuple} && (op = _tuple_codegen(op))
    if symtype(op) <: AbstractArray
        if wrap_code === nothing
            wrap_code = (identity, identity)
        end
        return _build_function(target, wrap(op), args...; conv, expression, expression_module, checkbounds, states, linenumbers, cse, nanmath, wrap_code, kwargs...)
    end
    states.rewrites[:nanmath] = nanmath
    dargs = map((x) -> destructure_arg(x[2], !checkbounds, default_arg_name(x[1])), enumerate(collect(args)))
    fun = Func(dargs, [], op)
    if wrap_code !== nothing
        fun = wrap_code(fun)
    end
    if cse
        fun = Code.cse(fun)
    end
    expr = conv(fun, states)
    if !checkbounds
        @assert Meta.isexpr(expr, :function)
        expr.args[2] = :(
            @inbounds begin
                $(expr.args[2])
            end
        )
    end
    return if expression == Val{true}
        expr
    else
        _build_and_inject_function(expression_module, expr)
    end
end

function get_unimplemented_expr(dargs)
    return Func(dargs, [], term(throw_missing_specialization, length(dargs)))
end

SymbolicUtils.Code.get_rewrites(x::Arr) = SymbolicUtils.Code.get_rewrites(unwrap(x))

function _build_function(
        target::JuliaTarget, op::Arr, args...;
        conv = toexpr,
        expression = Val{true},
        expression_module = @__MODULE__(),
        checkbounds = false,
        states = LazyState(),
        linenumbers = true,
        cse = false,
        nanmath = true,
        wrap_code = (identity, identity),
        iip_config = (true, true),
        kwargs...
    )
    op = _recursive_unwrap(op)
    dargs = map((x) -> destructure_arg(x[2], !checkbounds, default_arg_name(x[1])), enumerate(collect(args)))
    states.rewrites[:nanmath] = nanmath
    if iip_config[1]
        oop_expr = wrap_code[1](Func(dargs, [], op))
    else
        oop_expr = get_unimplemented_expr(dargs)
    end

    outsym = DEFAULT_OUTSYM
    if iip_config[2]
        body = inplace_expr(op, outsym)
        iip_expr = wrap_code[2](Func(vcat(outsym, dargs), [], body))
    else
        iip_expr = get_unimplemented_expr([outsym; dargs])
    end

    if cse
        oop_expr = Code.cse(oop_expr)
        iip_expr = Code.cse(iip_expr)
    end
    oop_expr = conv(oop_expr, states)
    if SymbolicUtils.isarrayop(op) && !haskey(states.rewrites, :arrayop_output)
        states.rewrites[:arrayop_output] = outsym
    end
    iip_expr = conv(iip_expr, states)

    if !checkbounds
        @assert Meta.isexpr(oop_expr, :function)
        oop_expr.args[2] = :(
            @inbounds begin
                $(oop_expr.args[2])
            end
        )
        @assert Meta.isexpr(iip_expr, :function)
        iip_expr.args[2] = :(
            @inbounds begin
                $(iip_expr.args[2])
            end
        )
    end
    return if expression == Val{true}
        oop_expr, iip_expr
    else
        _build_and_inject_function(expression_module, oop_expr),
            _build_and_inject_function(expression_module, iip_expr)
    end
end

function _build_and_inject_function(mod::Module, ex)
    if ex.head == :function && ex.args[1].head == :tuple
        ex.args[1] = Expr(:call, :($mod.$(gensym())), ex.args[1].args...)
    elseif ex.head == :(->)
        return _build_and_inject_function(mod, Expr(:function, ex.args...))
    end
    return RuntimeGeneratedFunction(mod, mod, _shards_to_rgfs(mod, ex))
end

# Inside a RuntimeGeneratedFunction the inline `MultithreadedForm` shard closures would
# become opaque closures, and on Julia 1.10/1.11 calling an opaque closure with three or
# more arguments through `Funcall` segfaults. Compile each shard to its own RGF instead.
function _shards_to_rgfs(mod::Module, ex)
    ex isa Expr || return ex
    args = Any[_shards_to_rgfs(mod, a) for a in ex.args]
    if ex.head === :call && length(args) == 3 && args[1] === Funcall &&
            Meta.isexpr(args[2], :function)
        args[2] = drop_expr(RuntimeGeneratedFunction(mod, mod, args[2]; opaque_closures = false))
    end
    return Expr(ex.head, args...)
end

toexpr(n::Num, st) = toexpr(value(n), st)

function fill_array_with_zero!(x::AbstractArray)
    if eltype(x) <: AbstractArray
        foreach(fill_array_with_zero!, x)
    else
        fill!(x, false)
    end
    return x
end

"""
    _build_function(target::JuliaTarget, rhss::AbstractArray, args...;
                       conv=toexpr,
                       expression = Val{true},
                       expression_module = @__MODULE__(),
                       checkbounds = false,
                       postprocess_fbody=ex -> ex,
                       linenumbers = false,
                       outputidxs=nothing,
                       skipzeros = false,
                       force_SA = false,
                       wrap_code = (nothing, nothing),
                       fillzeros = skipzeros && !(rhss isa SparseMatrixCSC),
                       states = LazyState(),
                       iip_config = (true, true),
                       parallel=nothing, cse = false, kwargs...)

Build function target: `JuliaTarget`

```julia
_build_function(target::JuliaTarget, rhss, args...;
                conv = toexpr,
                expression = Val{true},
                checkbounds = false,
                linenumbers = false,
                headerfun = addheader, outputidxs=nothing,
                convert_oop = true, force_SA = false,
                skipzeros = outputidxs===nothing,
                fillzeros = skipzeros && !(typeof(rhss)<:SparseMatrixCSC),
                parallel=nothing, kwargs...)
```

Generates a Julia function which can then be utilized for further evaluations.
If expression=Val{false}, the return is a Julia function which utilizes
RuntimeGeneratedFunctions.jl to be free of world-age issues.

If the `rhss` is a scalar, the generated function is a function
with a scalar output. Otherwise, if it's an `AbstractArray`, the output
is two functions, one for out-of-place AbstractArray output and a second which
is a mutating function. The outputted functions match the given argument order,
i.e., f(u,p,args...) for the out-of-place and scalar functions and
`f!(du,u,p,args..)` for the in-place version.

Special Keyword Arguments:

- `parallel`: Defaults to `nothing`, which generates serial code like
  `Symbolics.SerialForm()`. For a large, materialized dense array of scalar
  expressions, `parallel = Symbolics.ShardedForm()` splits the generated code
  into smaller functions and can shorten compilation. Each shard must be
  independent of bindings introduced by `postprocess_fbody`. Use serial code
  generation for sparse vectors. Qualify parallel forms with `Symbolics`.
  The choices are:
  - `SerialForm()`: Serial execution.
  - `ShardedForm(cutoff, ncalls)`: Splits the generated code into smaller functions
    called by the top-level function.
  - `MultithreadedForm()`: Multithreaded execution with a static split, evenly
    splitting the number of expressions per thread.
- `conv`: The conversion function of symbolic types to Expr. By default, this uses
  the `toexpr` function.
- `checkbounds`: For whether to enable bounds checking inside the generated
  function. Defaults to false, meaning that `@inbounds` is applied.
- `linenumbers`: Determines whether the generated function expression retains
  the line numbers. Defaults to true.
- `convert_oop`: Determines whether the OOP version should try to convert
  the output to match the type of the first input. This is useful for
  cases like LabelledArrays or other array types that carry extra
  information. Defaults to true.
- `force_SA`: Forces the output of the OOP version to be a StaticArray.
  Defaults to `false`, and outputs a static array when the first argument
  is a static array.
- `similarto`: An `AbstractArray` subtype which controls the type of the
  returned array for the OOP version. If provided, it ignores the value of `force_SA`.
- `skipzeros`: Whether to skip filling zeros in the in-place version if the
  filling function is 0.
- `fillzeros`: Whether to perform `fill(out,0)` before the calculations to ensure
  safety with `skipzeros`.
- `iip_config`: A 2-tuple of `Bool`s `(oop, iip)` selecting whether the out-of-place
  and in-place functions are generated. Defaults to `(true, true)`. A variant that
  is turned off is still returned as a stub so that the 2-tuple shape is kept, and
  calling the stub throws an `ArgumentError`. Only applies when `rhss` is an array
  (scalar `rhss` returns a single function).
"""
function _build_function(
        target::JuliaTarget, rhss::AbstractArray, args...;
        conv = toexpr,
        expression = Val{true},
        expression_module = @__MODULE__(),
        checkbounds = false,
        postprocess_fbody = ex -> ex,
        linenumbers = false,
        outputidxs = nothing,
        skipzeros = false,
        force_SA = false,
        similarto = nothing,
        wrap_code = (nothing, nothing),
        fillzeros = skipzeros && !(rhss isa SparseMatrixCSC),
        states = LazyState(),
        iip_config = (true, true),
        nanmath = true,
        parallel = nothing, cse = false,
        optimize = nothing,
        kwargs...
    )
    if rhss isa SubArray
        rhss = copy(rhss)
    end
    rhss = _recursive_unwrap(rhss)
    states.rewrites[:nanmath] = nanmath
    # Bindings introduced by postprocess_fbody are local to the outer function.
    dargs = map(
        (x) -> destructure_arg(
            x[2], !checkbounds,
            Symbol("ˍ₋arg$(x[1])")
        ), enumerate([args...])
    )
    i = findfirst(x -> x isa DestructuredArgs, dargs)
    if similarto === nothing
        similarto = force_SA ? SArray : i === nothing ? Array : dargs[i].name
    end

    oop, iip = iip_config
    if oop
        oop_expr = Func(dargs, [], postprocess_fbody(make_array(parallel, dargs, rhss, similarto)))
        if wrap_code[1] !== nothing
            oop_expr = wrap_code[1](oop_expr)
        end
    else
        oop_expr = get_unimplemented_expr(dargs)
    end


    if iip
        out = Sym{VartypeT}(DEFAULT_OUTSYM; type = Any, shape = SymbolicUtils.Unknown(-1))
        iip_expr = Func(
            vcat(out, dargs), [], postprocess_fbody(
                set_array(
                    parallel,
                    dargs,
                    out,
                    outputidxs,
                    rhss,
                    checkbounds,
                    skipzeros
                )
            )
        )
        if wrap_code[2] !== nothing
            iip_expr = wrap_code[2](iip_expr)
        end
    else
        iip_expr = get_unimplemented_expr([DEFAULT_OUTSYM; dargs])
    end

    if cse
        oop_expr = Code.cse(oop_expr)
        iip_expr = Code.cse(iip_expr)
    end

    if !isnothing(optimize)
        iip_expr = apply_optimization_rules(iip_expr, states, optimize)
        oop_expr = apply_optimization_rules(oop_expr, states, optimize)
    end

    oop_expr = conv(oop_expr, states)
    iip_expr = conv(iip_expr, states)

    if !checkbounds
        @assert Meta.isexpr(oop_expr, :function)
        oop_expr.args[2] = :(
            @inbounds begin
                $(oop_expr.args[2])
            end
        )
        @assert Meta.isexpr(iip_expr, :function)
        iip_expr.args[2] = :(
            @inbounds begin
                $(iip_expr.args[2])
            end
        )
    end
    if expression == Val{true}
        return oop_expr, iip_expr
    else
        return _build_and_inject_function(expression_module, oop_expr),
            _build_and_inject_function(expression_module, iip_expr)
    end
end

_nnz(x::AbstractArray) = length(x)
_nnz(x::AbstractSparseArray) = nnz(x)
_nnz(x::Union{Base.ReshapedArray, LinearAlgebra.Transpose}) = _nnz(parent(x))

function make_array(s, dargs, arr, similarto)
    s !== nothing && Base.@warn("Parallel form of $(typeof(s)) not implemented")
    return _make_array(arr, similarto)
end

function make_array(s::SerialForm, dargs, arr, similarto)
    return _make_array(arr, similarto)
end

function make_array(s::ShardedForm, closed_args, arr, similarto)
    if arr isa AbstractSparseArray
        return term(SparseMatrixCSC, arr.m, arr.n, copy(arr.colptr), copy(arr.rowval), make_array(s, closed_args, arr.nzval, Vector))
    end
    per_task = ceil(Int, length(arr) / s.ncalls)
    slices = collect(Iterators.partition(arr, per_task))
    arrays = map(slices) do slice
        Func(closed_args, [], _make_array(slice, similarto)), closed_args
    end
    return SpawnFetch{typeof(s)}(
        first.(arrays), last.(arrays),
        VcatReshape(size(arr))
    )
end

struct Funcall{F, T}
    f::F
    args::T
end

(f::Funcall)() = f.f(f.args...)

struct VcatReshape{Dims}
    dims::Dims
end

(c::VcatReshape)(xs...) = reshape(vcat(xs...), c.dims)

function toexpr(p::SpawnFetch{MultithreadedForm}, st)
    args = isnothing(p.args) ?
        Iterators.repeated((), length(p.exprs)) : p.args
    spawns = map(p.exprs, args) do thunk, a
        ex = :(
            $Funcall(
                $(toexpr(thunk, st)),
                ($(toexpr.(a, (st,))...),)
            )
        )
        quote
            let task = Base.Task($ex)
                task.sticky = false
                Base.schedule(task)
                task
            end
        end
    end
    return quote
        $(toexpr(p.combine, st))(map(fetch, ($(spawns...),))...)
    end
end

function toexpr(p::SpawnFetch{ShardedForm{false}}, st)
    args = isnothing(p.args) ?
        Iterators.repeated((), length(p.exprs)) : p.args
    spawns = map(p.exprs, args) do thunk, a
        :($(drop_expr(@RuntimeGeneratedFunction(@__MODULE__, toexpr(thunk, st), false)))($(toexpr.(a, (st,))...)))
    end
    return quote
        $(toexpr(p.combine, st))($(spawns...))
    end
end

function nzmap(f, x::Union{Base.ReshapedArray, LinearAlgebra.Transpose})
    return Accessors.@set x.parent = nzmap(f, x.parent)
end

function nzmap(f, x::SubArray)
    unview = copy(x)
    if unview isa Union{SparseMatrixCSC, SparseVector}
        n = nnz(unview)
        if n != length(unview.nzval)
            resize!(unview.nzval, n)
            resize!(unview.rowval, n)
        end
    end
    return nzmap(f, unview)
end

function nzmap(f, x::AbstractSparseArray)
    return Accessors.@set x.nzval = nzmap(f, x.nzval)
end

function nzmap(f, x::UpperTriangular)
    return UpperTriangular(nzmap(f, parent(x)))
end

function nzmap(f, x::LowerTriangular)
    return UpperTriangular(nzmap(f, parent(x)))
end

nzmap(f, x) = map(f, x)

_issparse(x::AbstractArray) = issparse(x)
_issparse(x::Union{SubArray, Base.ReshapedArray, LinearAlgebra.Transpose}) = _issparse(parent(x))

function setparent(arr, val)
    return Accessors.@set arr.parent = val
end

function set_nzval(arr, val)
    return Accessors.@set arr.nzval = val
end

function _make_sparse_array(arr, similarto)
    if arr isa Union{SubArray, Base.ReshapedArray, LinearAlgebra.Transpose}
        newarr = _make_array(parent(arr), typeof(parent(arr)))
        return term(setparent, nzmap(Returns(true), arr), newarr)
    else
        # Empty `nzval` has no eltype to infer; `Int` matches literal constants.
        output_eltype = isempty(arr.nzval) ? Int : nothing
        newarr = _make_array(arr.nzval, Vector{symtype(eltype(arr))}, output_eltype)
        return Let([Assignment(:__reference, term(copy, nzmap(Returns(true), arr)))], term(set_nzval, :__reference, newarr), true)
    end
end

function _make_array(rhs::UpperTriangular, similarto)
    return term(UpperTriangular, _make_array(parent(rhs), similarto))
end
function _make_array(rhs::LowerTriangular, similarto)
    return term(LowerTriangular, _make_array(parent(rhs), similarto))
end

function _make_array(rhss::AbstractArray, similarto, output_eltype = nothing)
    arr = nzmap(x -> _make_array(x, similarto), rhss)
    return if _issparse(arr)
        _make_sparse_array(arr, similarto)
    else
        MakeArray(arr, similarto, output_eltype)
    end
end

_make_array(x::Union{Tuple, NamedTuple}, similarto) = _tuple_codegen(x)
_make_array(x, similarto) = x

## In-place version

function set_array(p, closed_vars, args...)
    p !== nothing && Base.@warn("Parallel form of $(typeof(p)) not implemented")
    return _set_array(args...)
end

function set_array(s::SerialForm, closed_vars, args...)
    return _set_array(args...)
end

function recursive_split(leaf_f, s, out, args, outputidxs, xs)
    cutoff = isnothing(s.cutoff) ? ceil(Int, length(xs) / (2 * s.ncalls)) : s.cutoff
    if length(xs) <= cutoff
        return leaf_f(outputidxs, xs)
    else
        per_part = ceil(Int, length(xs) / s.ncalls)
        slices = collect(Iterators.partition(zip(outputidxs, xs), per_part))
        fs = map(slices) do slice
            recursive_split(leaf_f, s, out, args, first.(slice), last.(slice))
        end
        return Func(
            args, [],
            SpawnFetch{typeof(s)}(
                fs, [args for f in fs],
                Returns(nothing)
            ),
            []
        )
    end
end

function set_array(s::ShardedForm, closed_args, out, outputidxs, rhss, checkbounds, skipzeros)
    if rhss isa AbstractSparseArray
        return set_array(
            s,
            closed_args,
            LiteralExpr(:($out.nzval)),
            nothing,
            rhss.nzval,
            checkbounds,
            skipzeros
        )
    end

    outvar = !(out isa Sym) ? gensym("out") : out

    if outputidxs === nothing
        outputidxs = collect(eachindex(rhss))
    end
    all_args = [outvar, closed_args...]
    ex = recursive_split(s, outvar, all_args, outputidxs, rhss) do idxs, xs
        Func(
            all_args, [],
            _set_array(outvar, idxs, xs, checkbounds, skipzeros),
            []
        )
    end.body

    return out isa Sym ? ex : LiteralExpr(
            quote
                $outvar = $out
                $ex
            end
        )
end

function _set_array(out, outputidxs, rhss::AbstractSparseArray, checkbounds, skipzeros)
    return Let([Assignment(Symbol("%$out"), _set_array(LiteralExpr(:($out.nzval)), nothing, rhss.nzval, checkbounds, skipzeros))], out, false)
end

function _set_array(out, outputidxs, rhss::AbstractArray, checkbounds, skipzeros)
    if parent(rhss) !== rhss
        # Sparse parents are written through `out.nzval`. Any other wrapper (e.g.
        # `Transpose`) may index differently from its parent, so densify it.
        if _issparse(rhss)
            return _set_array(out, outputidxs, parent(rhss), checkbounds, skipzeros)
        end
        rhss = collect(rhss)
    end
    if outputidxs === nothing
        outputidxs = collect(eachindex(rhss))
    end
    indexes = AtIndex[]
    for (i, outi) in enumerate(outputidxs)
        if !(rhss[i] isa AbstractArray) && !(skipzeros && _iszero(rhss[i]))
            push!(indexes, AtIndex(outi, _tuple_codegen(rhss[i])))
        elseif rhss[i] isa AbstractArray
            push!(indexes, AtIndex(outi, _set_array(LiteralExpr(:($out[$outi])), nothing, rhss[outi], checkbounds, skipzeros)))
        end
    end
    return SetArray(!checkbounds, out, indexes, true)
end

_set_array(out, outputidxs, rhs, checkbounds, skipzeros) = rhs


function vars_to_pairs(name, vs::Union{Tuple, AbstractArray}, symsdict = Dict())
    vs_names = tosymbol.(vs)
    for (v, k) in zip(vs_names, vs)
        symsdict[k] = Sym{symtype(k)}(v)
    end
    exs = [:($name[$i]) for (i, u) in enumerate(vs)]
    return vs_names, exs
end
function vars_to_pairs(name, vs, symsdict)
    symsdict[vs] = Sym{symtype(vs)}(tosymbol(vs))
    return [tosymbol(vs)], [name]
end

get_varnumber(varop, vars::Vector) = findfirst(x -> isequal(x, varop), vars)
get_varnumber(varop, var) = isequal(var, varop) ? 0 : nothing

function buildvarnumbercache(args...)
    varnumsdict = Pair[]
    for (argi, arg) in enumerate(args)
        if isa(arg, AbstractArray)
            for (eli, el) in enumerate(arg)
                push!(varnumsdict, el => (argi, eli))
            end
        else
            push!(varnumsdict, arg => (argi, 0))
        end
    end
    return Dict(varnumsdict)
end

function numbered_expr(
        O::BasicSymbolic, varnumbercache, args...; varordering = args[1], offset = 0,
        states = LazyState(),
        lhsname = :du, rhsnames = [Symbol("MTK$i") for i in 1:length(args)],
        rewrite_ssqrt = nothing
    )
    O = value(O)
    O isa BasicSymbolic || return O
    if (issym(O) || issym(operation(O))) || (iscall(O) && operation(O) == getindex)
        (j, i) = get(varnumbercache, O, (nothing, nothing))
        if !isnothing(j)
            return i == 0 ? :($(rhsnames[j])) : :($(rhsnames[j])[$(i + offset)])
        end
    end
    return if iscall(O)
        op = operation(O)
        if op === getindex
            args = arguments(O)
            Expr(:ref, toexpr(args[1], states), toexpr.(args[2:end] .+ offset, (states,))...)
        else
            if op === ssqrt && rewrite_ssqrt !== nothing
                rewritten = rewrite_ssqrt(
                    O, varnumbercache, args...; offset = offset, lhsname = lhsname,
                    rhsnames = rhsnames, varordering = varordering, states = states,
                    rewrite_ssqrt = rewrite_ssqrt
                )
                rewritten !== nothing && return rewritten
            end
            Expr(
                :call, Symbol(op), (
                    numbered_expr(
                        x, varnumbercache, args...; offset = offset, lhsname = lhsname,
                        rhsnames = rhsnames, varordering = varordering, states = states,
                        rewrite_ssqrt = rewrite_ssqrt
                    ) for x in sorted_arguments(O)
                )...
            )
        end
    elseif issym(O)
        tosymbol(O, escape = false)
    else
        O
    end
end

function numbered_expr(
        de::Equation, varnumbercache, args...; varordering = args[1],
        lhsname = :du, rhsnames = [Symbol("MTK$i") for i in 1:length(args)], offset = 0
    )

    varordering = value.(args[1])
    var = var_from_nested_derivative(de.lhs)[1]
    i = findfirst(x -> isequal(tosymbol(issym(x) ? x : operation(x), escape = false), tosymbol(var, escape = false)), varordering)
    return :(
        $lhsname[$(i + offset)] = $(
            numbered_expr(
                de.rhs, varnumbercache, args...; offset = offset,
                varordering = varordering,
                lhsname = lhsname,
                rhsnames = rhsnames
            )
        )
    )
end
numbered_expr(c, args...; kwargs...) = c
numbered_expr(c::Num, args...; kwargs...) = error("Num found")


# The solver introduces "safe" variants of some math functions that handle
# negative/complex inputs in Julia. They have no C equivalent, so map them back
# to the standard math.h names when generating C code.
const c_safe_function_renames = Dict(:ssqrt => :sqrt, :scbrt => :cbrt, :slog => :log)

# Cardano's formula produces discriminants of the form `(n1/d1)^3 + (n2/d2)^2`
# (or `(1//27)*a^3 + (1//4)*b^2` for depressed cubics). Dividing by non-power-of-2
# constants like 9, 27, or 54 before cubing and squaring can round a zero
# discriminant slightly negative, turning C's `sqrt` into `NaN`. Putting the two
# terms over a common denominator in C avoids that rounding while keeping
# factored and translated coefficient expressions unexpanded. Fall back to the
# generated radicand if the rescaled result is negative or outside the safe range.
const c_cardano_disc_source = """
#ifndef SYMBOLICS_CARDANO_DISC
#define SYMBOLICS_CARDANO_DISC
#include <float.h>
static double symbolics_cardano_disc(double n1, double d1, double n2, double c1, double c2, double fallback) {
  double c1n1 = c1 * n1;
  double c1n1_sq = c1n1 * n1;
  double c2n2 = c2 * n2;
  double p1 = c1n1_sq * n1;
  double p2 = c2n2 * n2;
  double den = c1 * d1 * d1 * d1;
  if ((n1 == 0.0 || fabs(p1) >= 1e-300) && (n2 == 0.0 || fabs(p2) >= 1e-300) &&
      isfinite(p1) && isfinite(p2) && isfinite(den) && fabs(den) >= 1e-300) {
    double sum = p1 + p2;
    if (p1 < 0.0 && fabs(sum) <= 8.0 * DBL_EPSILON * p2) {
      /* The sum is exact near cancellation; compensate the product roundoff. */
      double err1 = fma(c1, n1, -c1n1);
      err1 = fma(err1, n1, fma(c1n1, n1, -c1n1_sq));
      err1 = fma(err1, n1, fma(c1n1_sq, n1, -p1));
      double err2 = fma(fma(c2, n2, -c2n2), n2, fma(c2n2, n2, -p2));
      sum += err1 + err2;
    }
    double disc = sum / den;
    if (isfinite(disc) && disc >= 0.0) return disc;
  }
  return fallback;
}
#endif
"""

function _exact_int_root(n::Integer, k::Int)
    0 <= n <= (Int64(1) << 52) || return nothing
    if k == 2
        r = isqrt(n)
        return r * r == n ? r : nothing
    elseif k == 3
        r = round(typeof(n), cbrt(Float64(n)))
        return r >= 0 && r^3 == n ? r : nothing
    end
    return nothing
end

# Extract `(num, den)` such that `coeff * t == (num / den)^k` for `k in (2, 3)`.
function _extract_pow_frac(t, coeff, k::Int)
    t = value(t)
    c = value(coeff)
    c isa Union{Integer, Rational} && c > 0 || return nothing
    cn = _exact_int_root(numerator(c), k)
    cd = _exact_int_root(denominator(c), k)
    (cn === nothing || cd === nothing) && return nothing
    t isa BasicSymbolic || return nothing
    return @match t begin
        BSImpl.Term(; f, args) => begin
            f === (^) && length(args) == 2 || return nothing
            exp = value(args[2])
            (exp isa Integer && exp == k) || return nothing
            base = value(args[1])
            n, d = if base isa BasicSymbolic
                @match base begin
                    BSImpl.Div(; num, den) => (num, den)
                    _ => (base, 1)
                end
            else
                (base, 1)
            end
            (cn == 1 ? n : cn * n, cd == 1 ? d : cd * d)
        end
        _ => nothing
    end
end

function _pair_pow_fracs(t1, c1, t2, c2)
    p1 = _extract_pow_frac(t1, c1, 3)
    p2 = _extract_pow_frac(t2, c2, 2)
    if p1 !== nothing && p2 !== nothing
        return (p1, p2)
    end
    p1 = _extract_pow_frac(t2, c2, 3)
    p2 = _extract_pow_frac(t1, c1, 2)
    if p1 !== nothing && p2 !== nothing
        return (p1, p2)
    end
    return nothing
end

function _common_pow_sum_coeffs(d1, d2)
    d1v, d2v = value(d1), value(d2)
    ratio = if d1v isa Union{Integer, Rational} && d2v isa Union{Integer, Rational}
        (iszero(d1v) || iszero(d2v)) && return nothing
        Rational{BigInt}(d1v)^3 / Rational{BigInt}(d2v)^2
    else
        r = value(unwrap(d1v)^3 / unwrap(d2v)^2)
        r isa Union{Integer, Rational} || return nothing
        r
    end
    ratio > 0 || return nothing
    c1 = denominator(ratio)
    c2 = numerator(ratio)
    max_exact = BigInt(1) << 52
    (c1 <= max_exact && c2 <= max_exact) || return nothing
    return (Float64(c1), Float64(c2))
end

# Match `(n1/d1)^3 + (n2/d2)^2` with a positive rational ratio `d1^3 / d2^2`,
# excluding the trivial `d1 == d2 == 1` case so already-simplified factored
# terms like `1 + (p - q)^3` stay untouched.
function _match_common_pow_sum(O)
    O = value(O)
    O isa BasicSymbolic || return nothing
    return @match O begin
        BSImpl.AddMul(; coeff, dict, variant) => begin
            variant === SymbolicUtils.AddMulVariant.ADD || return nothing
            c0 = value(coeff)
            len = length(dict)
            pair = if iszero(c0) && len == 2
                (t1, c1), state = iterate(dict)
                (t2, c2), _ = iterate(dict, state)
                _pair_pow_fracs(t1, c1, t2, c2)
            elseif c0 isa Union{Integer, Rational} && c0 > 0 && len == 1
                t1, c1 = first(dict)
                rn = _exact_int_root(numerator(c0), 2)
                rd = _exact_int_root(denominator(c0), 2)
                (rn === nothing || rd === nothing) && return nothing
                f1 = _extract_pow_frac(t1, c1, 3)
                f1 === nothing && return nothing
                (f1, (rn, rd))
            else
                nothing
            end
            pair === nothing && return nothing
            (n1, d1), (n2, d2) = pair
            isequal(value(d1), 1) && isequal(value(d2), 1) && return nothing
            cs = _common_pow_sum_coeffs(d1, d2)
            cs === nothing && return nothing
            (n1, d1, n2, cs[1], cs[2])
        end
        _ => nothing
    end
end

function _rewrite_ssqrt_for_c(O, varnumbercache, args...; kwargs...)
    O_args = arguments(O)
    length(O_args) == 1 || return nothing
    radicand = only(O_args)
    matched = _match_common_pow_sum(radicand)
    matched === nothing && return nothing
    n1, d1, n2, c1, c2 = matched
    ne(x) = numbered_expr(x, varnumbercache, args...; kwargs...)
    return Expr(:call, :sqrt, Expr(:call, :symbolics_cardano_disc, ne(n1), ne(d1), ne(n2), c1, c2, ne(radicand)))
end

# Replace certain multiplication and power expressions so they form valid C code
# Extra factors of 1 are hopefully eliminated by the C compiler
function coperators(expr)
    expr isa Expr || return expr
    for e in expr.args
        if e isa Expr
            coperators(e)
        end
    end
    if expr.head == :call && expr.args[1] isa Symbol
        expr.args[1] = get(c_safe_function_renames, expr.args[1], expr.args[1])
    end
    for i in eachindex(expr.args)
        if expr.args[i] isa Rational
            expr.args[i] = float(expr.args[i]) # Evaluate rational numbers to floating-point
        end
    end
    # Introduce another factor 1 to prevent contraction of terms like "5 * t" to "5t" (not valid C code)
    if expr.head == :call && expr.args[1] == :* && length(expr.args) == 3 && isa(expr.args[2], Real) && isa(expr.args[3], Symbol)
        push!(expr.args, 1)
        # Power operator does not exist in C, replace by multiplication or "pow"
    elseif expr.head == :call && expr.args[1] == :^
        @assert length(expr.args) == 3 "Don't know how to handle ^ operation with <> 2 arguments"
        x = expr.args[2]
        n = expr.args[3]
        empty!(expr.args)
        # Replace by multiplication/division if
        #   x is a symbol and  n is a small integer
        #   x is a more complex expression and n is ±1
        #   n is exactly 0
        if (isa(n, Integer) && ((isa(x, Symbol) && abs(n) <= 3) || abs(n) <= 1)) || n == 0
            if n >= 0
                append!(expr.args, [:*, fill(x, n)...])
                # fill up with factor 1 so this expr can still be a multiplication
                while length(expr.args) < 3
                    push!(expr.args, 1)
                end
            else # inverse of the above
                if n == -1
                    term = x
                else
                    term = :(($(x))^($(-n)))
                    coperators(term)
                end
                append!(expr.args, [:/, 1.0, term])
            end
            #... otherwise use "pow" function
        else
            append!(expr.args, [:pow, x, n])
        end
    end
    return expr
end

function _check_ctarget_expression(expression)
    expression == Val{true} && return
    if expression isa Bool
        throw(
            ArgumentError(
                "CTarget does not accept expression=$(expression) (a Bool). " *
                    "Pass expression=Val{true} to get the C source as a String, then " *
                    "compile it yourself (e.g. with Libdl/ccall)."
            )
        )
    else
        throw(
            ArgumentError(
                "CTarget with expression=$(expression) is not supported. " *
                    "CTarget emits C source code, not Julia; use expression=Val{true} " *
                    "and compile the generated C yourself (e.g. with Libdl/ccall)."
            )
        )
    end
end


"""
Build function target: `CTarget`

```julia
_build_function(target::CTarget, eqs::Array{<:Equation}, args...;
                conv = toexpr, expression = Val{true},
                fname = :diffeqf,
                lhsname=:du,rhsnames=[Symbol("RHS\$i") for i in 1:length(args)],
                libpath=tempname(), compiler=:gcc)
```

This builds an in-place C function. Only works on arrays of equations.
`expression` must be `Val{true}` (the default); the return value is C source
code as a `String`. `expression=Val{false}` is not supported because CTarget
emits C, not Julia, and Symbolics cannot guarantee a C compiler or library path.
Pass `expression=Val{true}` (not a `Bool` such as `true`). The keyword
arguments `libpath` and `compiler` are accepted for API compatibility but are
unused.
"""
function _build_function(
        target::CTarget, eqs::Array{<:Equation}, args...;
        conv = toexpr, expression = Val{true},
        fname = :diffeqf,
        lhsname = :du, rhsnames = [Symbol("RHS$i") for i in 1:length(args)],
        libpath = tempname(), compiler = :gcc
    )

    @warn "build_function(::Array{<:Equation}...) is deprecated. Use build_function(::AbstractArray...) instead."

    _check_ctarget_expression(expression)

    varnumbercache = buildvarnumbercache(args...)
    differential_equation = string(
        join(
            [
                numbered_expr(
                    eq, varnumbercache, args..., lhsname = lhsname,
                    rhsnames = rhsnames, offset = -1
                ) for
                    (i, eq) in enumerate(eqs)
            ], ";\n  "
        ), ";"
    )

    argstrs = join(vcat("double* $(lhsname)", [typeof(args[i]) <: AbstractArray ? "double* $(rhsnames[i])" : "double $(rhsnames[i])" for i in 1:length(args)]), ", ")
    ex = """
    void $fname($(argstrs...)) {
      $differential_equation
    }
    """

    return ex
end


"""
Build function target: `CTarget`

```julia
_build_function(target::CTarget, ex::AbstractArray, args...;
                columnmajor = true,
                conv        = toexpr,
                expression  = Val{true},
                fname       = :diffeqf,
                lhsname     = :du,
                rhsnames    = [Symbol("RHS\$i") for i in 1:length(args)],
                libpath     = tempname(),
                compiler    = :gcc)
```

This builds an in-place C function. Only works on expressions.
`expression` must be `Val{true}` (the default); the return value is C source
code as a `String`. `expression=Val{false}` is not supported because CTarget
emits C, not Julia, and Symbolics cannot guarantee a C compiler or library path.
Pass `expression=Val{true}` (not a `Bool` such as `true`). The keyword
arguments `libpath` and `compiler` are accepted for API compatibility but are
unused.
"""
function _build_function(
        target::CTarget, ex::AbstractArray, args...;
        columnmajor = true,
        conv = toexpr,
        expression = Val{true},
        fname = :diffeqf,
        lhsname = :du,
        rhsnames = [Symbol("RHS$i") for i in 1:length(args)],
        libpath = tempname(),
        compiler = :gcc
    )

    _check_ctarget_expression(expression)

    if !columnmajor
        return _build_function(
            target, hcat([row for row in eachrow(ex)]...), args...;
            columnmajor = true,
            conv = conv,
            expression = expression,
            fname = fname,
            lhsname = lhsname,
            rhsnames = rhsnames,
            libpath = libpath,
            compiler = compiler
        )
    end


    varnumbercache = buildvarnumbercache(args...)
    equations = Vector{String}()
    for col in 1:size(ex, 2)
        for row in 1:size(ex, 1)
            lhs = string(lhsname, "[", (col - 1) * size(ex, 1) + row - 1, "]")
            rhs = numbered_expr(
                value(ex[row, col]), varnumbercache, args...;
                lhsname = lhsname,
                rhsnames = rhsnames,
                offset = -1,
                rewrite_ssqrt = _rewrite_ssqrt_for_c
            ) |> coperators |> string  # Filter through coperators to produce valid C code in more cases
            push!(equations, string(lhs, " = ", rhs, ";"))
        end
    end

    argstrs = join(vcat("double* $(lhsname)", [typeof(args[i]) <: AbstractArray ? "const double* $(rhsnames[i])" : "const double $(rhsnames[i])" for i in 1:length(args)]), ", ")
    helpers = any(contains("symbolics_cardano_disc("), equations) ? c_cardano_disc_source : ""

    ccode = """
    #include <math.h>
    $(helpers)void $fname($(argstrs...)) {$([string("\n  ", eqn) for eqn in equations]...)\n}
    """

    return ccode
end
_build_function(target::CTarget, ex::Num, args...; kwargs...) = _build_function(target, [ex], args...; kwargs...)


"""
Build function target: `StanTarget`

```julia
_build_function(target::StanTarget, eqs::Array{<:Equation}, vs, ps, iv;
                conv = toexpr, expression = Val{true},
                fname = :diffeqf, lhsname=:internal_var___du,
                rhsnames=[:internal_var___u,:internal_var___p,:internal_var___t])
```

This builds an in-place Stan function compatible with the Stan differential equation solvers.
Unlike other build targets, this one requires `(vs, ps, iv)` as the function arguments.
Only allowed on arrays of equations.
"""
function _build_function(
        target::StanTarget, eqs::Array{<:Equation}, vs, ps, iv;
        conv = toexpr, expression = Val{true},
        fname = :diffeqf, lhsname = :internal_var___du,
        rhsnames = [:internal_var___u, :internal_var___p, :internal_var___t]
    )

    @warn "build_function(::Array{<:Equation}...) is deprecated. Use build_function(::AbstractArray...) instead."
    @assert expression == Val{true}

    varnumbercache = buildvarnumbercache(vs, ps...)
    par_str = join(["real $(rhsnames[2])_$i" for i in 1:length(ps)], ", ")
    rhsnames_mod = [:internal_var___u, [Symbol("$(rhsnames[2])_$i") for i in 1:length(ps)]..., :internal_var___t]
    differential_equation = string(
        join(
            [
                numbered_expr(
                    eq, varnumbercache, vs, ps, lhsname = lhsname,
                    rhsnames = rhsnames_mod
                ) for
                    (i, eq) in enumerate(eqs)
            ], ";\n  "
        ), ";"
    )


    return """
    vector $fname(real $(conv(iv)),vector $(rhsnames[1]), $par_str) {
      vector[$(length(eqs))] $lhsname;
      $differential_equation
      return $lhsname;
    }
    """
end

"""
Build function target: `StanTarget`

```julia
_build_function(target::StanTarget, ex::AbstractArray, vs, ps, iv;
                columnmajor = true,
                conv        = toexpr,
                expression  = Val{true},
                fname       = :diffeqf, lhsname=:internal_var___du,
                rhsnames    =  [:internal_var___u,:internal_var___p,:internal_var___t])
```

This builds an in-place Stan function compatible with the Stan differential equation solvers.
Unlike other build targets, this one requires `(vs, ps, iv)` as the function arguments.
Only allowed on expressions, and arrays of expressions.
"""
function _build_function(
        target::StanTarget, ex::AbstractArray, vs, ps, iv;
        columnmajor = true,
        conv = toexpr,
        expression = Val{true},
        fname = :diffeqf, lhsname = :internal_var___du,
        rhsnames = [:internal_var___u, :internal_var___p, :internal_var___t]
    )

    @assert expression == Val{true}

    if !columnmajor
        return _build_function(
            target, hcat([row for row in eachrow(ex)]...), vs, ps, iv;
            columnmajor = true,
            conv = conv,
            expression = expression,
            fname = fname,
            lhsname = lhsname,
            rhsnames = rhsnames
        )
    end

    varnumbercache = buildvarnumbercache(vs, ps, iv)
    equations = Vector{String}()
    for col in 1:size(ex, 2)
        for row in 1:size(ex, 1)
            lhs = string(lhsname, "[", (col - 1) * size(ex, 1) + row, "]")
            rhs = numbered_expr(
                value(ex[row, col]), varnumbercache, vs, ps, iv;
                lhsname = lhsname,
                rhsnames = rhsnames,
                offset = 0
            ) |> string
            push!(equations, string(lhs, " = ", rhs, ";"))
        end
    end

    return """
    vector $fname(real $(conv(iv)),vector $(rhsnames[1]),vector $(rhsnames[2])) {
      vector[$(length(equations))] $lhsname;
    $([eqn == equations[end] ? string("  ", eqn) : string("  ", eqn, "\n") for eqn in equations]...)
      return $lhsname;
    }
    """
end
_build_function(target::StanTarget, ex::Num, vs, ps, iv; kwargs...) = _build_function(target, [ex], vs, ps, iv; kwargs...)

"""
Build function target: `MATLABTarget`

```julia
_build_function(target::MATLABTarget, eqs::Array{<:Equation}, args...;
                conv = toexpr, expression = Val{true},
                lhsname=:internal_var___du,
                rhsnames=[:internal_var___u,:internal_var___p,:internal_var___t])
```

This builds an out of place anonymous function `@(t,rhsnames[1])` to be used in MATLAB.
Compatible with the MATLAB differential equation solvers. Only allowed on expressions,
and arrays of expressions.
"""
function _build_function(
        target::MATLABTarget, eqs::Array{<:Equation}, args...;
        conv = toexpr, expression = Val{true},
        fname = :diffeqf, lhsname = :internal_var___du,
        rhsnames = [:internal_var___u, :internal_var___p, :internal_var___t]
    )

    @warn "build_function(::Array{<:Equation}...) is deprecated. Use build_function(::AbstractArray...) instead."
    @assert expression == Val{true}

    varnumbercache = buildvarnumbercache(args...)
    matstr = join(
        [
            numbered_expr(
                eq.rhs, varnumbercache, args..., lhsname = lhsname,
                rhsnames = rhsnames
            ) for
                (i, eq) in enumerate(eqs)
        ], "; "
    )

    matstr = replace(matstr, "[" => "(")
    matstr = replace(matstr, "]" => ")")
    matstr = "$fname = @($(rhsnames[3]),$(rhsnames[1])) [" * matstr * "];"
    return matstr
end

"""
Build function target: `MATLABTarget`

```julia
_build_function(target::MATLABTarget, ex::AbstractArray, args...;
                columnmajor = true,
                conv        = toexpr,
                expression  = Val{true},
                fname       = :diffeqf,
                lhsname     = :internal_var___du,
                rhsnames    = [:internal_var___u,:internal_var___p,:internal_var___t])
```

This builds an out of place anonymous function @(t,rhsnames[1]) to be used in MATLAB.
Compatible with the MATLAB differential equation solvers. Only allowed on expressions,
and arrays of expressions.
"""
function _build_function(
        target::MATLABTarget, ex::AbstractArray, args...;
        columnmajor = true,
        conv = toexpr,
        expression = Val{true},
        fname = :diffeqf,
        lhsname = :internal_var___du,
        rhsnames = [:internal_var___u, :internal_var___p, :internal_var___t]
    )

    @assert expression == Val{true}

    if !columnmajor
        return _build_function(
            target, hcat([row for row in eachrow(ex)]...), args...;
            columnmajor = true,
            conv = conv,
            expression = expression,
            fname = fname,
            lhsname = lhsname,
            rhsnames = rhsnames
        )
    end

    varnumbercache = buildvarnumbercache(args...)
    matstr = ""
    for row in 1:size(ex, 1)
        row_strings = Vector{String}()
        for col in 1:size(ex, 2)
            lhs = string(lhsname, "[", (col - 1) * size(ex, 1) + row - 1, "]")
            rhs = numbered_expr(
                value(ex[row, col]), varnumbercache, args...;
                lhsname = lhsname,
                rhsnames = rhsnames,
                offset = 0
            ) |> string
            push!(row_strings, rhs)
        end
        matstr = matstr * "  " * join(row_strings, ", ") * ";\n"
    end

    matstr = replace(matstr, "[" => "(")
    matstr = replace(matstr, "]" => ")")
    matstr = "$fname = @($(rhsnames[3]),$(rhsnames[1])) [\n" * matstr * "];\n"

    return matstr

end
_build_function(target::MATLABTarget, ex::Num, args...; kwargs...) = _build_function(target, [ex], args...; kwargs...)
