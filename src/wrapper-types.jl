export @symbolic_wrap, @wrapped

# Turn A{X} <: B{Int, X} into
#
# B{Int, X} where X
function set_where(subt, supert)
    if !(supert isa Expr && supert.head == :curly)
        return supert
    end

    Ss = []
    if subt isa Expr && subt.head == :curly
        Ss = subt.args[2:end]
    end

    Ts = intersect(supert.args[2:end], Ss)
    return Expr(:where, supert, Ts...)
end

function _get_type_name(x::Union{Symbol, Expr})
    x isa Symbol && return x
    @assert Meta.isexpr(x, :curly)
    return x.args[1]
end

"""
    @symbolic_wrap struct W <: T
        ...
    end

Define `W` as the symbolic wrapper type for the symbolic type `T`, and register the
correspondence between the two with Symbolics.

Symbolic expressions are stored as untyped expression trees (`BasicSymbolic`), but Julia
code dispatches on types: a function written for `Real` will not accept an expression tree.
Symbolics bridges the two by *wrapping* an expression tree in a struct that subtypes the
type the expression stands for. `Num <: Real` is the built-in example — it holds an
expression tree whose `symtype` is `Real` and can therefore be passed anywhere a `Real` is
expected. `@symbolic_wrap` is how a package declares its own such pairing, so that
Symbolics knows to wrap results of that symbolic type in `W` and to unwrap `W` back to the
expression tree at the boundaries.

The macro takes a struct definition whose supertype is the symbolic type being wrapped. It
emits the struct unchanged, plus the trait methods that tie `W` and `T` together:
`Symbolics.has_symwrapper(::Type{<:T})`, `Symbolics.wrapper_type(::Type{<:T}) = W`,
`Symbolics.is_wrapper_type(::Type{<:W})`, `Symbolics.wraps_type(::Type{W}) = T` and
`Symbolics.iswrapped(::W)`. Once those exist, [`Symbolics.wrap`](@ref) maps a value of
symbolic type `T` to a `W`, [`SymbolicUtils.unwrap`](https://symbolicutils.juliasymbolics.org/api/#SymbolicUtils.unwrap) maps it back, [`@wrapped`](@ref)
generates wrapper-accepting methods, and `@register_symbolic` knows `W` counts as symbolic.

Two things are the caller's responsibility. `W` must be constructible from the value it
wraps, because that is how `Symbolics.wrap` builds it, and a `Symbolics.unwrap` method must
be defined for `W` to get the value back out.

The registration is on the *unparameterized* supertype, so
`Symbolics.wrapper_type(T{Int})` also returns `W`; if a parameterized wrapper is wanted
there, add the method by hand.

Only one wrapper may be registered per symbolic type, and `Real` is already taken by `Num`.
`@symbolic_wrap` is therefore for introducing wrappers over *new* symbolic types, not for
replacing the built-in ones.

# Example

```julia
using Symbolics

abstract type AbstractFoo{T} end
struct Foo{T} <: AbstractFoo{T} end

@symbolic_wrap struct FooWrap{T} <: AbstractFoo{T}
    val::Foo{T}
end

Symbolics.unwrap(r::FooWrap) = r.val

wrap(Foo{Int}())            # FooWrap{Int}
unwrap(wrap(Foo{Int}()))    # Foo{Int}
```

With that in place, [`@wrapped`](@ref) can generate methods that accept `FooWrap` wherever
they declare an `AbstractFoo` argument.

See also: [`@wrapped`](@ref), [`Symbolics.wrap`](@ref),
[`SymbolicUtils.unwrap`](https://symbolicutils.juliasymbolics.org/api/#SymbolicUtils.unwrap).
"""
macro symbolic_wrap(expr)
    @assert expr isa Expr && expr.head == :struct
    @assert expr.args[2].head == :(<:)
    sig = expr.args[2]
    T = _get_type_name(sig.args[1])
    supertype = set_where(sig.args[1], sig.args[2])

    return quote
        $expr

        Symbolics.has_symwrapper(::Type{<:$supertype}) = true
        Symbolics.wrapper_type(::Type{<:$supertype}) = $T
        Symbolics.is_wrapper_type(::Type{<:$T}) = true # used in `@register`
        Symbolics.wraps_type(::Type{$T}) = $supertype
        Symbolics.iswrapped(::$T) = true
    end |> esc
end

iswrapped(x) = false

"""
    $(TYPEDSIGNATURES)

Wrap the symbolic or non-symbolic value `x` in the appropriate wrapper type.
"""
function wrap(x)
    iswrapped(x) && return x
    T = SymbolicUtils.symtype(x)
    return Symbolics.has_symwrapper(T) ?
        Symbolics.wrapper_type(T)(x) : x
end

function wrapper_type end
function wraps_type end

has_symwrapper(::Type) = false
is_wrapper_type(::Type) = false
wrapper_types(::Type{T}) where {T} = has_symwrapper(T) ? (wrapper_type(T),) : ()

fntype_callable_type(::Type{FnType{A, R, T}}) where {A, R, T} = T
fntype_callable_type(::Any) = Nothing

# A symbolic function whose `symtype` is `FnType{A, R, T}` stands for a value of type `T`.
function symtype_represents(S, T)
    S <: T && return true
    C = fntype_callable_type(S)
    return C !== Nothing && C <: T
end

function registration_signatures(block)
    Meta.isexpr(block, :block) || throw(ArgumentError("registration options must be a block"))
    signatures = []
    for option in block.args
        MacroTools.isline(option) && continue
        Meta.isexpr(option, :(=), 2) && option.args[1] === :signatures ||
            throw(ArgumentError("expected signatures = [...] in registration options"))
        signatures = option.args[2]
    end
    return signatures
end

function parse_args_list(args_list)
    if args_list isa AbstractVector
        return map(args_list) do signature
            signature isa Tuple ? signature : (signature,)
        end
    end
    return args_list
end

function wrap_func_expr(mod, expr, wrap_arrays = true, args_list = [], include_cartesian::Bool = false)
    @assert expr.head == :function || (
        expr.head == :(=) &&
            expr.args[1] isa Expr &&
            expr.args[1].head == :call
    )

    def = splitdef(expr)

    sig = expr.args[1]
    body = def[:body]

    fname = def[:name]
    args = get(def, :args, [])
    kwargs = get(def, :kwargs, [])

    if fname isa Expr && fname.head == :(::) && length(fname.args) > 1
        self = fname.args[1]
    else
        self = :nothing # LOL -- in this case the argument named nothing is passed nothing
    end
    impl_name = Symbol(fname, "_", hash(string(args) * string(kwargs)))

    function kwargname(kwarg)
        return if kwarg isa Expr && kwarg.head in (:kw, :(...), :(::))
            kwargname(kwarg.args[1])
        else
            kwarg
        end
    end

    function argname(arg)
        return if arg isa Expr && arg.head == :(...)
            throw(ArgumentError("@wrapped does not support varargs arguments; got `$arg` in the definition of `$fname`"))
        elseif arg isa Expr && arg.head == :(::)
            arg.args[1]
        elseif arg isa Expr
            error("$arg not supported as an argument")
        else
            arg
        end
    end

    names = argname.(args)
    kwnames = kwargname.(kwargs)

    is_symbolic_wrapper(T) = is_wrapper_type(T) || (include_cartesian && T === Complex{Num})

    function type_options(arg)
        # for every argument find the types that
        # should be allowed as argument. These are:
        #
        # (1) T    (2) wrapper_type(T)    (3) BasicSymbolic
        #
        # However later while emitting methods we omit the one
        # method where all arguments are (1) since those are
        # expected to be defined outside Symbolics
        return if arg isa Expr && arg.head == :(::)
            T = Base.eval(mod, arg.args[2])
            Ts = Any[T, SymbolicT]
            for W in wrapper_types(T)
                push!(Ts, W)
            end
            if include_cartesian && (T === Number || T <: Complex)
                push!(Ts, Complex{Num})
            end
            if T <: AbstractArray && wrap_arrays
                eT = eltype(T)
                _arr_type_fn = if hasmethod(ndims, Tuple{Type{T}})
                    (elT) -> AbstractArray{S, ndims(T)} where {S <: elT}
                else
                    (elT) -> AbstractArray{S} where {S <: elT}
                end
                push!(Ts, _arr_type_fn(SymbolicT))
                arr_wrappers = eT == Any ? wrapper_types(Number) : wrapper_types(eT)
                for W in arr_wrappers
                    is_wrapper_type(W) || continue
                    push!(Ts, _arr_type_fn(W))
                end
                if include_cartesian && (eT === Any || eT === Number || eT <: Complex)
                    push!(Ts, _arr_type_fn(Complex{Num}))
                end
            end
            Ts
        else
            Any[Any]
        end
    end

    types = Vector{Any}[type_options(a) for a in args]

    impl = :(
        function $impl_name($self, $(names...), $(kwnames...))
            $body
        end
    )

    function is_wrapped_array_eltype(T)
        T <: AbstractArray || return false
        if T isa UnionAll
            _inner = T.body
            while _inner isa UnionAll
                _inner = _inner.body
            end
            return _inner.parameters[1] == T.var && is_symbolic_wrapper(T.var.ub)::Bool ||
                is_symbolic_wrapper(eltype(T))::Bool
        elseif T isa DataType
            return is_symbolic_wrapper(eltype(T))::Bool
        end
        error("Unreachable")
    end
    if args_list isa Union{Expr, Symbol}
        args_list = Base.eval(mod, args_list)
    end
    args_list = parse_args_list(args_list)
    default_signatures = isempty(args_list)
    signatures = Vector{Any}[]
    if !default_signatures
        for signature in args_list
            length(signature) == length(args) || throw(
                ArgumentError(
                    "each argument signature must match the number of positional arguments"
                )
            )
            Ts = Any[T isa Type ? T : Base.eval(mod, T) for T in signature]
            all(T -> T isa Type, Ts) || throw(
                ArgumentError(
                    "argument signatures must contain types"
                )
            )
            all(i -> any(U -> Ts[i] <: U, types[i]), eachindex(Ts)) ||
                throw(ArgumentError("argument signatures must use supported argument types"))
            any(
                T -> T <: SymbolicT || is_symbolic_wrapper(T) ||
                    (
                    T <: AbstractArray && (
                        T <: AbstractArray{<:SymbolicT} ||
                            is_wrapped_array_eltype(T)
                    )
                ), Ts
            ) || throw(
                ArgumentError(
                    "each argument signature must include a symbolic argument"
                )
            )
            push!(signatures, Ts)
        end
    end
    methods = Expr[]
    method_args = Vector{Expr}(undef, length(names))
    impl_args = Vector{Any}(undef, length(names))

    function emit_method(Ts)
        any_wrapper = false
        method_body = Expr(:block)
        for i in eachindex(names)
            name = names[i]
            T = Ts[i]
            method_args[i] = Expr(:(::), name, T)
            if is_symbolic_wrapper(T)
                any_wrapper = true
                impl_args[i] = :($unwrap($name))
            elseif T <: AbstractArray && is_wrapped_array_eltype(T)
                any_wrapper = true
                impl_args[i] = :($_recursive_unwrap($name))
            else
                impl_args[i] = name
            end
            if T === BasicSymbolic{VartypeT}
                push!(method_body.args, :(@assert $symtype_represents($symtype($name), $(types[i][1]))))
            elseif T <: (AbstractArray{S} where {S <: SymbolicT}) && eltype(types[i][1]) !== Any
                push!(method_body.args, :(@assert $symtype($name[1]) <: $(eltype(types[i][1]))))
            end
        end
        implcall = Expr(:call, impl_name, self, impl_args..., kwnames...)
        if any_wrapper
            implcall = Expr(:call, wrap, implcall)
        end

        push!(method_body.args, implcall)

        method_sig = if isempty(kwargs)
            Expr(:call, fname, method_args...)
        else
            Expr(:call, fname, Expr(:parameters, kwargs...), method_args...)
        end
        function_body = quote
            $method_body
        end
        return push!(methods, Expr(:function, method_sig, function_body))
    end

    if default_signatures
        indices = CartesianIndices(Tuple(length.(types)))
        signature_types = Vector{Any}(undef, length(types))
        foreach(Iterators.drop(indices, 1)) do index
            for i in eachindex(types)
                signature_types[i] = types[i][index[i]]
            end
            emit_method(signature_types)
        end
    else
        for Ts in signatures
            emit_method(Ts)
        end
    end

    return quote
        $impl
        $(methods...)
    end
end

"""
    @wrapped function f(x::T, ...) ... end
    @wrapped f(x::T, ...) = ...
    @wrapped function f(x::T, ...) ... end false

Given one function definition written against concrete types, generate the additional
methods that accept symbolic expressions and wrapper types in those argument positions.

A function written as `f(x::Real)` will not accept a `Num`, because `Num` holds an
expression tree rather than a number, and will not accept a raw `BasicSymbolic` either.
Writing the symbolic methods by hand means one method per combination of "concrete /
symbolic / wrapped" across all arguments, each of which has to unwrap its wrapper
arguments, call the body, and re-wrap the result. `@wrapped` writes that combinatorial
expansion for you.

The body is emitted once under a private name, and one method of `f` is emitted per element
of the product of the type options for each argument. For an argument annotated `::T` the
options are `T` itself, a symbolic expression whose `symtype` is `T`, and — when `T` has a
wrapper registered via [`@symbolic_wrap`](@ref) — that wrapper type. When `T` is an array
type, array-of-symbolic and array-of-wrapper options are added as well. Unannotated
arguments are left as `Any`.

The all-concrete method is deliberately *not* emitted: `@wrapped function f(x::Real)` does
not define `f(::Real)`. That method is assumed to already exist outside Symbolics (often it
is the very Base function being extended), and emitting it would be piracy. Consequently
`f` must have a non-symbolic definition of its own if it is to be called on plain values.

In each generated method, wrapper-typed arguments are unwrapped before the body runs, and
the result is re-wrapped with [`Symbolics.wrap`](@ref) whenever at least one argument was
wrapped — so passing `Num`s in gets a `Num` back out, while passing raw `BasicSymbolic`s in
returns a raw expression. Symbolic arguments additionally get an `@assert` that their
`symtype` matches the declared annotation, which turns a type mismatch into an error at the
call rather than a wrong answer downstream. A symbolic function whose `symtype` is
`FnType{A, R, T}` matches an annotation `T`, since it stands for a callable of type `T`.

Keyword arguments are forwarded as declared and are not expanded over; only positional
arguments participate in the product. Varargs arguments (`xs...`) are not supported and
throw an `ArgumentError` at macro-expansion time.

The optional trailing argument (default `true`) controls whether array-typed arguments are
expanded over their symbolic-array and wrapped-array options. Pass `false` to suppress
that, which is useful when the method is meant to see the container itself rather than a
symbolic array.

# Example

Continuing the wrapper from [`@symbolic_wrap`](@ref):

```julia
@wrapped function foo(f::AbstractFoo, x::Real)
    x > 1 ? Foo{Int}() : 0
end

applicable(foo, Foo{Int}(), 2)             # false: the all-concrete method is not emitted
applicable(foo, Foo{Int}(), wrap(2))       # true
applicable(foo, wrap(Foo{Int}()), 2)       # true
applicable(foo, wrap(Foo{Int}()), wrap(2)) # true
```

See also: [`@symbolic_wrap`](@ref), [`Symbolics.wrap`](@ref),
[`SymbolicUtils.unwrap`](https://symbolicutils.juliasymbolics.org/api/#SymbolicUtils.unwrap).

A final options block can set `signatures = [(Num, Real), ...]` to select the
symbolic overloads to generate. Each tuple must match the positional argument
count and include a symbolic type. Omitting `signatures`, or using an empty
list, generates the default combinations.
"""
macro wrapped(expr, wrap_arrays = true, block = :(begin end))
    if Meta.isexpr(wrap_arrays, :block)
        block, wrap_arrays = wrap_arrays, true
    end
    return esc(wrap_func_expr(__module__, expr, wrap_arrays, registration_signatures(block)))
end
