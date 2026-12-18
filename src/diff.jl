"""
$(TYPEDEF)

Represents a differential operator.

# Fields
$(FIELDS)

# Examples

```jldoctest
julia> using Symbolics

julia> @variables x y;

julia> D = Differential(x)
Differential(x, 1)

julia> D(y) # Differentiate y wrt. x
Differential(x, 1)(y)

julia> Dx = Differential(x) * Differential(y) # d^2/dxy operator
Differential(x, 1) ∘ Differential(y, 1)

julia> D3 = Differential(x)^3 # 3rd order differential operator
Differential(x, 3)
```
"""
struct Differential <: Operator
    """The variable or expression to differentiate with respect to."""
    x::BasicSymbolic{VartypeT}
    """The derivative order. Can be rational for fractional derivatives."""
    order::Union{Int, Rational{Int}}
    function Differential(x::BasicSymbolic{VartypeT}, order = 1)
        @assert order > 0 "Derivative order must be positive"
        @match x begin
            BSImpl.Const(;) => throw(ArgumentError("Cannot take derivative with respect to constant."))
            _ => new(x, order)
        end
    end
    Differential(x::Union{Num, Arr}, order = 1) = Differential(unwrap(x), order)
    Differential(::CallAndWrap, order = 1) = throw(ArgumentError("Cannot take derivative with respect to a symbolic function."))
    Differential(::Union{AbstractFloat, Integer}) = error("D(::Number) is not a valid derivative. Derivatives must be taken w.r.t. symbolic variables.")
end
function (D::Differential)(x::BasicSymbolic{VartypeT})
    @match x begin
        BSImpl.Term(; f, args) && if f isa Differential && isequal(f.x, D.x) end => begin
            return Differential(D.x, D.order + f.order)(args[1])
        end
        _ => return BSImpl.Term{VartypeT}(D, SArgsT((x,)); type = symtype(x), shape = shape(x))
    end
end

(D::Differential)(::Union{AbstractFloat, Integer}) = Num(COMMON_ZERO)
(D::Differential)(x::Num) = Num(D(unwrap(x)))
(D::Differential)(x::Arr{T, N}) where {T, N} = Arr{T, N}(D(unwrap(x)))
(D::Differential)(x::Complex{Num}) = Complex{Num}(Num(D(unwrap(real(x)))), Num(D(unwrap(imag(x)))))
SymbolicUtils.isbinop(f::Differential) = false

function (s::SymbolicUtils.Substituter)(x::Differential)
    Differential(s(x.x), x.order)
end

function SymbolicUtils.operator_to_term(::Differential, ex::BasicSymbolic{VartypeT})
    return diff2term(ex)
end

"""
$(TYPEDEF)

Represents the normal derivative operator on a boundary piece `Γ`. `Dn = NormalDerivative(Γ)`
applied to a trace `u(t, Γ)` (a call of a dependent variable whose spatial arguments are
replaced by the domain `Γ`) gives `Dn(u(t, Γ))`, printed as `Dn_Γ(u(t, Γ))`: the trace of the
normal derivative. That is, differentiate `u` along the outward normal of `Γ`, then evaluate
on `Γ`.

Like [`Differential`](@ref), applying a `NormalDerivative` only builds a symbolic term, with
the operator as its operation and the trace as its single argument. The term is left alone
by [`expand_derivatives`](@ref), and [`Symbolics.substitute_in_deriv`](@ref) descends into
it. This type does not check that the piece of the operator matches the piece in the trace;
that is up to the consumer. Both are recoverable from the term: the operator's piece is
`operation(term).piece`, and the trace's is among `arguments(only(arguments(term)))`.

# Fields
$(FIELDS)

# Examples

```jldoctest
julia> using Symbolics

julia> @variables t u(..);

julia> Γ = Symbolics.DomainSets.UnitInterval(); # any `DomainSets.Domain`; typically a named boundary piece

julia> Dn = NormalDerivative(Γ);

julia> Dn(u(t, Γ))
Dn_0.0 .. 1.0 (Unit)(u(t, 0.0 .. 1.0 (Unit)))
```
"""
struct NormalDerivative{D <: Domain} <: Operator
    """The boundary piece whose outward normal the derivative is taken along."""
    piece::D
end
function (Dn::NormalDerivative)(x::BasicSymbolic{VartypeT})
    return BSImpl.Term{VartypeT}(Dn, SArgsT((x,)); type = symtype(x), shape = shape(x))
end
(Dn::NormalDerivative)(x::Num) = Num(Dn(unwrap(x)))
(Dn::NormalDerivative)(x::Arr{T, N}) where {T, N} = Arr{T, N}(Dn(unwrap(x)))
SymbolicUtils.isbinop(::NormalDerivative) = false

Base.:(==)(a::NormalDerivative, b::NormalDerivative) = isequal(a, b)
Base.isequal(a::NormalDerivative, b::NormalDerivative) = _isequal_integral_domain(a.piece, b.piece)
Base.hash(a::NormalDerivative, h::UInt) = hash(a.piece, hash(NormalDerivative, h))

function Base.show(io::IO, Dn::NormalDerivative)
    label = hasproperty(Dn.piece, :name) ? Dn.piece.name : Dn.piece
    return print(io, "Dn_", label)
end

"""
    is_derivative(x)

Return `true` if `x` is an unapplied derivative term, i.e. a symbolic expression whose
operation is a [`Differential`](@ref). Return `false` for everything else.

Applying a `Differential` does not differentiate immediately: `D(x^2)` is stored as the
symbolic application of `D` to `x^2` until [`expand_derivatives`](@ref) is called. This
predicate is the test for "this node is still an unapplied derivative", and is the usual
building block for finding them inside an expression.

Wrapper types are unwrapped first, so the `Num` that `D(x)` returns and the raw expression
tree `Symbolics.unwrap(D(x))` give the same answer. That holds for any registered wrapper
([`@symbolic_wrap`](@ref)), including `Arr`.

Two things to be aware of when calling it:

  - It only inspects the top node. `D(x) + y` is not a derivative term even though it
    contains one. Combine it with `Symbolics.hasnode` or `Symbolics.filterchildren` to ask
    about a whole tree.
  - A `Differential` applied to a `Complex{Num}` distributes over the real and imaginary
    parts rather than forming one derivative term, so `is_derivative` is `false` for it
    even though each part is a derivative.

```julia
julia> using Symbolics

julia> @variables t x(t);

julia> D = Differential(t);

julia> is_derivative(D(x))
true

julia> is_derivative(Symbolics.unwrap(D(x)))
true

julia> is_derivative(D(x) + x)
false

julia> is_derivative(expand_derivatives(D(x^2)))
false

julia> Symbolics.hasnode(is_derivative, D(x) + x)
true
```

See also: [`Differential`](@ref), [`expand_derivatives`](@ref), [`Symbolics.hasnode`](@ref),
[`Symbolics.filterchildren`](@ref),
[`SymbolicUtils.unwrap`](https://symbolicutils.juliasymbolics.org/api/#SymbolicUtils.unwrap).
"""
function is_derivative(x::SymbolicT)
    @match x begin
        BSImpl.Term(; f) && if f isa Differential end => true
        _ => false
    end
end
is_derivative(x) = iswrapped(x) && is_derivative(unwrap(x))

Base.:*(D1::ComposedFunction, D2::Differential) = D1 ∘ D2
Base.:*(D1::Differential, D2::Union{Operator, Function}) = D1 ∘ D2
function Base.:^(D::Differential, n::Integer)
    iszero(n) && return identity
    return Differential(D.x, D.order * n)
end

function Base.show(io::IO, D::Differential)
    warn_load_latexify()
    print(io, "Differential(", D.x, ", ", D.order, ")")
end
Base.nameof(D::Differential) = :Differential

Base.:(==)(D1::Differential, D2::Differential) = isequal(D1.x, D2.x) && isequal(D1.order, D2.order)
Base.hash(D::Differential, u::UInt) = hash(D.order, hash(D.x, xor(u, 0xdddddddddddddddd % UInt)))

"""
    $(TYPEDSIGNATURES)

Clear caches of all cached functions involved in computing derivatives.
"""
function clear_derivative_caches!() # public
    SymbolicUtils.clear_cache!(occursin_info)
    SymbolicUtils.clear_cache!(recursive_hasoperator)
end

"""
    $(TYPEDSIGNATURES)

Toggle caching in derivative related functions.
"""
function toggle_derivative_caching!(value::Bool) # public
    SymbolicUtils.toggle_caching!(occursin_info, value)
    SymbolicUtils.toggle_caching!(recursive_hasoperator, value)
end

"""
    $(TYPEDSIGNATURES)

Return a collection of all functions involved in derivative computation
that are cached.
"""
function cached_derivative_functions() # public
    (occursin_info, recursive_hasoperator)
end

# Apply concrete indices before inspecting literal elements, and retain only the
# symbolic indices for indexing the resulting slice.
function indexed_literal_slice(arr, idxs)
    idxs = map(unwrap_const, idxs)
    concrete = map(i -> i isa Integer ? i : Colon(), idxs)
    return SymbolicUtils.scalarize(arr)[concrete...], filter(i -> !(i isa Integer), idxs)
end

SymbolicUtils.@cache limit = 500_000 function occursin_info(x::BasicSymbolic{VartypeT}, expr::BasicSymbolic{VartypeT}, fail::Bool = true)::Bool
    _occursin_info(x, expr, fail)
end

occursin_info(x::BasicSymbolic{VartypeT}, expr, fail::Bool = true) = false

# Allow scalarized expressions
@inline function is_scalar_indexed(ex::BasicSymbolic{VartypeT})
    # any `BSImpl.Term(; f = getindex)` is scalar - slicing is an arrayop
    @match ex begin
        BSImpl.Term(; f) && if f === getindex end => true
        _ => false
    end
end

# `idx` is a literal index like the `Const`-wrapped `2` in `arr[2]` or `1:2` in
# `arr[1:2]`, as opposed to a symbolic index.
@inline _is_literal_index(idx::Union{Integer, AbstractVector{<:Integer}, Colon}) = true
@inline _is_literal_index(idx::BasicSymbolic{VartypeT}) =
    SymbolicUtils.isconst(idx) && _is_literal_index(unwrap_const(idx))
@inline _is_literal_index(idx) = false

function _occursin_info(x::BasicSymbolic{VartypeT}, expr::BasicSymbolic{VartypeT}, fail::Bool = true)
    shexpr = shape(expr)
    isix = is_scalar_indexed(x)
    isie = is_scalar_indexed(expr)

    if SymbolicUtils.is_array_shape(shexpr)
        fail && error("Differentiation with array expressions is not yet supported")
        if isix
            arr = arguments(x)[1]
            (isequal(expr, arr) || SymbolicUtils.query(isequal(x), expr) || _occurs_in_coefficients(x, expr)) && return true
            # `x` occurs only via `arr` inside a composite lazy array expression;
            # the derivative would need scalarization, which we do not do implicitly.
            SymbolicUtils.query(isequal(arr), expr) &&
                error("Differentiation of `$x` inside lazy array expressions is not supported; scalarize the expression with `Symbolics.scalarize` first")
            return false
        end
        return SymbolicUtils.query(isequal(x), expr) || _occurs_in_coefficients(x, expr)
    end

    iscall(expr) || return isequal(x, expr)
    isequal(x, expr) && return true

    @match expr begin
        BSImpl.ArrayOp(; expr, term) && if term === nothing end => begin
            aop_pred = let x = x, isix = isix
                function _aop_pred(ex::SymbolicT)
                    isequal(ex, x) || isix && iscall(ex) && operation(ex) === getindex && isequal(arguments(ex)[1], arguments(x)[1])
                end
            end
            return SU.query(aop_pred, expr)
        end
        _ => nothing
    end
    if isie
        if isix
            arr = arguments(expr)[1]
            if iscall(arr) && (operation(arr) === ifelse || operation(arr) === ifelse_eager ||
                operation(arr) === ifelse_branching)
                # These composite arrays have elementwise derivative rules. Check
                # their scalar branches without treating an array variable as a leaf.
                _, iftrue, iffalse = arguments(arr)
                idxs = map(unwrap_const, @view arguments(expr)[2:end])
                return occursin_info(x, iftrue[idxs...]) || occursin_info(x, iffalse[idxs...])
            elseif iscall(arr) && operation(arr) === SymbolicUtils.array_literal
                slice, _ = indexed_literal_slice(arr, @view arguments(expr)[2:end])
                slice isa AbstractArray || return occursin_info(x, slice)
                return any(a -> occursin_info(x, a), slice)
            end
            return false
        end
        return SymbolicUtils.query(isequal(x), expr) || _occurs_in_coefficients(x, expr)
    end

    op = operation(expr)
    op isa LazyVectorOperator && _occurs_in_coefficients(x, expr) && return true

    if op isa Integral
        # check if x occurs in limits
        domain = op.domain
        lower, upper = unwrap.(IntervalSets.endpoints(domain.domain))
        (occursin_info(x, lower) || occursin_info(x, upper)) && return true

        # check if x is shadowed by integration variable in integrand
        isequal(domain.variables, x) && return false
    end

    predicate = let cond = op !== getindex &&
            op !== LinearAlgebra.dot &&
            op !== LinearAlgebra.norm &&
            !SU.isarrayop(expr),
            x = x
        function __predicate(a)
            return occursin_info(x, a, cond)
        end
    end
    any(predicate, arguments(expr))
end

"""
    hasderiv(O)

Returns true if the expression or equation `O` contains [`Differential`](@ref) terms.
"""
hasderiv(O) = recursive_hasoperator(Union{Differential, LazyVectorOperator}, O)


_recursive_hasoperator(::Type{op}, eq::Equation) where {op} = recursive_hasoperator(op, eq.lhs) || recursive_hasoperator(op, eq.rhs)
_recursive_hasoperator(::Type{op}) where {op} = Base.Fix1(recursive_hasoperator, op) # curry version
_recursive_hasoperator(::Type{T}, ::T) where T = true


"""
    recursive_hasoperator(op, O)

An internal function that contains the logic for [`hasderiv`](@ref).
Return true if `O` contains a term with `Operator` `op`.
"""
SymbolicUtils.@cache function recursive_hasoperator(op::Any, O::Any)::Bool
    _recursive_hasoperator(op, O)
end

function _recursive_hasoperator(::Type{op}, O::SymbolicT) where {op}
    @match O begin
        BSImpl.Const(;) => false
        BSImpl.Sym(;) => false
        BSImpl.Term(; f, args) => f isa op || any(_recursive_hasoperator(op), args)
        BSImpl.AddMul(; dict) => any(_recursive_hasoperator(op), keys(dict))
        BSImpl.Div(; num, den) => recursive_hasoperator(op, num) || recursive_hasoperator(op, den)
        BSImpl.ArrayOp(; expr, term) => begin
            if term isa SymbolicT
                recursive_hasoperator(op, term) && return true
            end
            recursive_hasoperator(op, expr)
        end
        BSImpl.ArrayMaker(; values) => any(_recursive_hasoperator(op), values)
    end
end
_recursive_hasoperator(::Type{op}, O) where {op} = false

struct DerivativeNotDefinedError <: Exception
    expr
    i::Int
end

function Base.showerror(io::IO, err::DerivativeNotDefinedError)
    op = operation(err.expr)
    nargs = length(arguments(err.expr))
    # `Markdown.parse` instead of `@md_str` to allow interpolating inside `literal` blocks
    # and code fences
    err_str = Markdown.parse("""
        Derivative of `$(err.expr)` with respect to its $(err.i)-th argument is not defined.
        Define a derivative by using `@register_derivative`:

        ```julia
        @register_derivative $op(args...) $(err.i) begin
            # ...
        end
        ```

        Refer to the documentation for `@register_derivative` and the
        "[Adding Analytical Derivatives](@ref)" section of the docs for further information.
        """)
    show(io, MIME"text/plain"(), err_str)
end

function symdiff_substitute_filter(ex::BasicSymbolic{T}) where {T}
    SymbolicUtils.default_substitute_filter(ex) || @match ex begin
        BSImpl.Term(; f) && if f isa Union{Differential, NormalDerivative} end => true
        _ => false
    end
end

"""
    $(TYPEDSIGNATURES)

Identical to `substitute` except it also substitutes inside operator applications such as
`Differential` and [`NormalDerivative`](@ref).
"""
function substitute_in_deriv(ex, rules; kw...)
    substitute(ex, rules; kw..., filterer = symdiff_substitute_filter)
end

function deriv_and_depvar_substitute_filter(ex::SymbolicT)
    SymbolicUtils.default_substitute_filter(ex) || @match ex begin
        BSImpl.Term(; f) && if f isa Union{Differential, NormalDerivative} end => true
        BSImpl.Term(; f) && if f isa SymbolicT end => true
        _ => false
    end
end

"""
    $(TYPEDSIGNATURES)

Identical to `substitute` except it also substitutes inside operator applications such as
`Differential` and [`NormalDerivative`](@ref), and inside dependent variables.
"""
function substitute_in_deriv_and_depvar(ex, rules; kw...)
    substitute(ex, rules; kw..., filterer = deriv_and_depvar_substitute_filter)
end

function chain_diff(D::Differential, arg::BasicSymbolic{VartypeT}, inner_args::SymbolicUtils.ROArgsT{VartypeT}; kw...)
    any(isequal(D.x), inner_args) && return D(arg)

    summed_args = SymbolicUtils.ArgsT{VartypeT}()
    sizehint!(summed_args, length(inner_args))
    for a in inner_args
        t1 = executediff(Differential(a), arg; kw...)
        t2 = executediff(D, a; kw...)
        push!(summed_args, t1 * t2)
    end
    return SymbolicUtils.add_worker(VartypeT, summed_args)
end

function symbolic_callable_diff(D::Differential, arg::BasicSymbolic{VartypeT}, inner_args::SymbolicUtils.ROArgsT{VartypeT}; kw...)
    partials = Union{Nothing, SymbolicT}[derivative_idx(arg, i) for i in eachindex(inner_args)]
    for (t, a) in zip(partials, inner_args)
        t === nothing && occursin_info(D.x, a) && return nothing
    end
    summed_args = SymbolicUtils.ArgsT{VartypeT}()
    sizehint!(summed_args, length(inner_args))
    for (t, a) in zip(partials, inner_args)
        t === nothing && continue
        t2 = executediff(D, a; kw...)::SymbolicT
        _iszero(t2) && continue
        push!(summed_args, _isone(t2) ? t : t * t2)
    end
    return SymbolicUtils.add_worker(VartypeT, summed_args)
end

"""
    $(TYPEDSIGNATURES)

Peel a chain of field accesses and indices (`s.q.z[2]`) down to the symbolic it projects
from. Returns `x` unchanged if it is not such a projection.
"""
function symstruct_projection_root(x)
    while iscall(x)
        f = operation(x)
        f isa SymbolicGetproperty || f === getindex || break
        x = arguments(x)[1]
    end
    return x
end

"""
    $(TYPEDSIGNATURES)

Re-apply the chain of field accesses and indices that takes `root` to `x` onto `value`,
so that `reproject_symstruct(s.q.a, s, der)` is `der.q.a`.
"""
function reproject_symstruct(x, root, value)
    isequal(x, root) && return value
    f = operation(x)
    args = arguments(x)
    base = reproject_symstruct(args[1], root, value)
    f isa SymbolicGetproperty && return unwrap(f(base))
    return base[SymbolicUtils.StableIndex(x)]
end

"""
    $(TYPEDSIGNATURES)

Whether `x` projects a field out of a symbolic struct, possibly through indices.
"""
function is_symstruct_projection(x)
    while iscall(x)
        f = operation(x)
        f isa SymbolicGetproperty && return true
        f === getindex || return false
        x = arguments(x)[1]
    end
    return false
end

"""
    $TYPEDSIGNATURES

Return the zero that differentiating `arg` should produce, when `arg` does not depend on the
differentiation variable. This is `COMMON_ZERO` for the overwhelmingly common case of a
numeric expression, and otherwise a zero carrying the symtype of `arg` - see
[`symbolic_zero`](@ref). Throws if `arg` has a symtype with no zero, such as a symbolic
struct with a `String` field.
"""
function differential_zero(arg::BasicSymbolic{VartypeT})
    T = symtype(arg)
    T <: Number && return COMMON_ZERO
    return symbolic_zero(T, shape(arg))
end

"""
    $TYPEDSIGNATURES

Whether the derivative `x` is zero, in either representation [`differential_zero`](@ref)
produces. A derivative of non-numeric symtype is a lazy [`SymbolicZero`](@ref) rather than
a constant, which `_iszero` does not recognise - it only sees through constants. A term
whose derivative is zero contributes nothing, whatever its symtype, so the two are treated
alike here.
"""
_iszero_derivative(x) = _iszero(x) || is_symbolic_zero(x)

"""
    executediff(D, arg; simplify=false, occurrences=nothing)

Apply the passed Differential D on the passed argument.

This function differs to `expand_derivatives` in that in only expands the
passed differential and not any other Differentials it encounters.

# Arguments
- `D::Differential`: The differential to apply
- `arg::BasicSymbolic`: The symbolic expression to apply the differential on.
- `simplify::Bool=false`: Whether to simplify the resulting expression using
    [`SymbolicUtils.simplify`](https://symbolicutils.juliasymbolics.org/api/#SymbolicUtils.simplify).
- `occurrences=nothing`: Information about the occurrences of the independent
    variable in the argument of the derivative. This is used internally for
    optimization purposes.
- `throw_no_derivative=false`: Whether to throw if a function with unknown
    derivative is encountered.
"""
function executediff(D::Differential, arg::BasicSymbolic{VartypeT}; simplify=false, throw_no_derivative=false)
    isinteger(D.order) || throw(ArgumentError("`executediff` requires integer derivative order."))
    order = floor(Int, D.order)
    if order > 1
        for _ in 1:order
            arg = executediff(Differential(D.x), arg; simplify, throw_no_derivative)
        end
        return arg
    end
    isequal(arg, D.x) && return COMMON_ONE
    @match arg begin
        BSImpl.Term(; f, args, shape) && if f === (*) && length(args) == 2 && isempty(shape) end => begin
            @match args[1] begin
                BSImpl.Term(; f = f2, args = args2) && if f2 === adjoint end => begin
                    arg = LinearAlgebra.dot(
                        collect(args2[1])::Vector{SymbolicT},
                        collect(args[2])::Vector{SymbolicT}
                    )
                end
                _ => nothing
            end
        end
        BSImpl.Term(; f, args) && if f === LinearAlgebra.dot end => begin
            arg = LinearAlgebra.dot(
                collect(args[1])::Vector{SymbolicT}, collect(args[2])::Vector{SymbolicT}
            )
        end
        BSImpl.Term(; f, args) && if f === LinearAlgebra.norm end => begin
            add_buffer = SArgsT()
            arr = args[1]
            for i in SymbolicUtils.stable_eachindex(arr)
                push!(add_buffer, abs2(arr[i]))
            end
            arg = sqrt(SymbolicUtils.add_worker(VartypeT, add_buffer))
        end
        BSImpl.ArrayOp(; output_idx) && if isempty(output_idx) end => begin
            # Some sort of `mapreduce`
            arg = SymbolicUtils.scalarize(arg)::SymbolicT
        end
        BSImpl.Term(; f, args, type, shape) && if f === SU.array_literal end => begin
            # An array of expressions, such as a lazy vector `Laplacian`, is differentiated
            # elementwise; `args[1]` is its size.
            new_args = SArgsT()
            resize!(new_args, length(args))
            new_args[1] = args[1]
            for i in 2:length(args)
                new_args[i] = executediff(D, args[i]; simplify, throw_no_derivative)
            end
            return STerm(SU.array_literal, new_args; type, shape)
        end
        BSImpl.Term(; f, args) && if f isa LazyVectorOperator end => begin
            # expanding the operator first evaluates its partial derivatives before `D` could merge
            # with them into a higher order; vector results come back as an `array_literal`
            res = executediff(f, expand_derivatives(args[1]; throw_no_derivative); throw_no_derivative)
            return executediff(D, res; simplify, throw_no_derivative)
        end
        BSImpl.Const(; val) && if val isa AbstractArray end => return SConst(map(_ -> 0, val))
        _ => nothing
    end
    occursin_info(D.x, arg) || return differential_zero(arg)

    # We can safely assume `arg` is scalar, else `occursin_info` would have errored.
    @match arg begin
        # Const case will never be reached because of `occursin_info`
        # if the sym were equal to `D.x` we wouldn't be here
        BSImpl.Sym(;) => return differential_zero(arg)
        BSImpl.Term(; f, args) => begin
            if f isa BasicSymbolic{VartypeT}
                # the only case where `f` is a symbolic is if this is a called symbolic
                # function or a dependent variable. In either case, we know it contains
                # `D.x` because of `occursin_info`. A symbolic function of a known
                # callable type uses the rules registered for `SymbolicCallable`, and
                # falls back to `chain_diff` if a partial derivative it needs has none.
                inner_args = arguments(arg)
                if fntype_callable_type(symtype(f)) !== Nothing
                    der = symbolic_callable_diff(D, arg, inner_args; simplify, throw_no_derivative)
                    der === nothing || return der
                end
                return chain_diff(D, arg, inner_args; simplify, throw_no_derivative)
            elseif is_symstruct_projection(arg)
                # distribute derivatives over the arguments of the record, and re-apply the projection chain to each derivative
                root = symstruct_projection_root(arg)
                iscall(root) || return D(arg)
                inner_args = arguments(root)
                summed_args = SArgsT()
                sizehint!(summed_args, length(inner_args))
                for (i, a) in enumerate(inner_args)
                    der = derivative_idx(root, i)::Union{Nothing, SymbolicT}
                    if isequal(a, D.x)
                        der === nothing && return D(arg)
                        push!(summed_args, reproject_symstruct(arg, root, der))
                        continue
                    elseif der === nothing
                        push!(summed_args, Differential(a)(arg) * executediff(D, a))
                    else
                        push!(summed_args, reproject_symstruct(arg, root, der) * executediff(D, a))
                    end
                end
                return SymbolicUtils.add_worker(VartypeT, summed_args)
            elseif f === getindex
                arr = arguments(arg)[1]
                if iscall(arr) && (operation(arr) === ifelse || operation(arr) === ifelse_eager ||
                    operation(arr) === ifelse_branching)
                    # Index each branch before differentiating, so the scalar chain rule
                    # never attempts to differentiate an entire array-valued branch.
                    cond, iftrue, iffalse = arguments(arr)
                    idxs = map(unwrap_const, @view arguments(arg)[2:end])
                    return executediff(D, operation(arr)(cond, iftrue[idxs...], iffalse[idxs...]);
                        simplify, throw_no_derivative)
                elseif iscall(arr) && operation(arr) === SymbolicUtils.array_literal
                    slice, idxs = indexed_literal_slice(arr, @view arguments(arg)[2:end])
                    slice isa AbstractArray || return executediff(D, slice; simplify, throw_no_derivative)
                    der = map(slice) do a
                        executediff(D, a; simplify, throw_no_derivative)
                    end
                    all(_iszero_derivative, der) && return differential_zero(arg)
                    return SConst(der)[idxs...]
                end
                inner_args = arguments(arguments(arg)[1])
                idx = SymbolicUtils.StableIndex(@views arguments(arg)[2:end])
                summed_args = SymbolicUtils.ArgsT{VartypeT}()
                sizehint!(summed_args, length(inner_args))
                # We know `D.x` is in `arg`, so the derivative is not identically zero.
                # `arg` cannot be `D.x` since, that would have also early exited.
                for (i, a) in enumerate(inner_args)
                    der = derivative_idx(arr, i)::Union{Nothing, SymbolicT}
                    if isequal(a, D.x)
                        der === nothing && return D(arg)
                        push!(summed_args, der[idx])
                        continue
                    elseif der === nothing
                        push!(summed_args, Differential(a)(arg) * executediff(D, a))
                    else
                        push!(summed_args, der[idx] * executediff(D, a))
                    end
                end
                return SymbolicUtils.add_worker(VartypeT, summed_args)
            elseif f === ifelse || f === ifelse_eager || f === ifelse_branching
                inner_args = arguments(arg)
                dtrue = executediff(D, inner_args[2]; throw_no_derivative)
                dfalse = executediff(D, inner_args[3]; throw_no_derivative)
                args = SymbolicUtils.ArgsT{VartypeT}((inner_args[1], dtrue, dfalse))
                # Preserve the conditional variant so the derivative keeps the same
                # eager/branching lowering behaviour as the primal.
                return BSImpl.Term{VartypeT}(f, args; type = symtype(arg), shape = shape(arg))
            elseif f isa Differential
                # The recursive expand_derivatives was not able to remove
                # a nested Differential. We can attempt to differentiate the
                # inner expression wrt to the outer iv. And leave the
                # unexpandable Differential outside.
                isequal(f.x, D.x) && return D(arg)
                inner_args = arguments(arg)
                innerdiff = executediff(D, inner_args[1]; simplify, throw_no_derivative)
                return @match innerdiff begin
                    BSImpl.Term(; f = finner) && if finner isa Differential end => D(arg)
                    _ => executediff(f, innerdiff; simplify, throw_no_derivative)
                end
            elseif f isa Integral && f.domain.domain isa AbstractInterval
                domain = f.domain.domain
                domainvars = f.domain.variables
                a, b = unwrap.(IntervalSets.endpoints(domain))
                summed_args = SymbolicUtils.ArgsT{VartypeT}()
                inner_function = arguments(arg)[1]
                if iscall(a) || isequal(a, D.x)
                    t1 = substitute_in_deriv_and_depvar(inner_function, Dict(domainvars => a))
                    t2 = executediff(D, a; simplify, throw_no_derivative)
                    push!(summed_args, -t1*t2)
                end
                if iscall(b) || isequal(b, D.x)
                    t1 = substitute_in_deriv_and_depvar(inner_function, Dict(domainvars => b))
                    t2 = executediff(D, b; simplify, throw_no_derivative)
                    push!(summed_args, t1*t2)
                end
                inner = executediff(D, inner_function; simplify, throw_no_derivative)
                push!(summed_args, f(inner))
                return SymbolicUtils.add_worker(VartypeT, summed_args)
            elseif f === (^) && SymbolicUtils.isconst(args[2])
                base, exp = args
                prod_args = (exp, (base ^ Const{VartypeT}(exp - 1))::BasicSymbolic{VartypeT}, executediff(D, base; simplify, throw_no_derivative))
                return SymbolicUtils.mul_worker(VartypeT, prod_args)
            elseif f isa NormalDerivative # not constant in D.x, so stay unevaluated rather than 0
                return D(arg)
            elseif f isa SymbolicUtils.Operator # operator applications return a new variable
                return differential_zero(arg)
            else
                inner_args = arguments(arg)
                summed_args = SymbolicUtils.ArgsT{VartypeT}()

                for (i, iarg) in enumerate(inner_args)
                    occursin_info(D.x, iarg) || continue #skip if inner arg doesn't need this var
                    t2 = executediff(D, iarg; simplify, throw_no_derivative)::SymbolicT
                    _iszero_derivative(t2) && continue
                    t = derivative_idx(arg, i)::Union{Nothing, SymbolicT}
                    if t === nothing
                        throw_no_derivative && throw(DerivativeNotDefinedError(arg, i))
                        t = D(arg)
                    end
                    if !_isone(t2)
                        t = t * t2
                    end
                    push!(summed_args, t)
                end
                return SymbolicUtils.add_worker(VartypeT, summed_args)
            end
        end
        BSImpl.AddMul(; coeff, dict, variant) => begin
                if variant == SymbolicUtils.AddMulVariant.ADD
                    inner_args = arguments(arg)
                    summed_args = SymbolicUtils.ArgsT{VartypeT}()
                    for iarg in inner_args
                        t2 = executediff(D, iarg; simplify, throw_no_derivative)
                        _iszero_derivative(t2) && continue
                        push!(summed_args, t2)
                    end
                    return SymbolicUtils.add_worker(VartypeT, summed_args)
                else
                    # Do the `add_with_div` trick where we write to `inner_args` to avoid
                    # copying the array but restore its state after.
                    # TODO: This might be possible to do faster by using `_mul_worker!`
                    # directly
                    inner_args = parent(arguments(arg))
                    summed_args = SymbolicUtils.ArgsT{VartypeT}()

                    for (i, iarg) in enumerate(inner_args)
                            t2 = executediff(D, iarg; simplify, throw_no_derivative)
                            _iszero_derivative(t2) && continue
                        try
                            inner_args[i] = t2
                            push!(summed_args, SymbolicUtils.mul_worker(VartypeT, inner_args))
                        finally
                            inner_args[i] = iarg
                        end
                    end
                    return SymbolicUtils.add_worker(VartypeT, summed_args)
                end
        end
        BSImpl.Div(; num, den) => begin
            dnum = executediff(D, num; simplify, throw_no_derivative)
            dden = executediff(D, den; simplify, throw_no_derivative)
            return (dnum / den - num * dden / den^2)
            newnum = den * dnum - num * dden
            newden = dden ^ 2
            return SymbolicUtils.Div{VartypeT}(newnum, newden, false; type = symtype(arg), shape = shape(arg))
        end
        BSImpl.ArrayOp(; output_idx, expr, reduce, term, ranges) => begin
            if term !== nothing
                term = executediff(D, term; simplify, throw_no_derivative)
            end
            expr = executediff(D, expr; simplify, throw_no_derivative)
            return BSImpl.ArrayOp{VartypeT}(output_idx, expr, reduce, term, ranges; type = symtype(arg), shape = shape(arg))
        end
    end
end
executediff(D::Differential, arg::Num; kw...) = executediff(D, unwrap(arg); kw...)
executediff(D::Differential, arg::Number; kw...) = COMMON_ZERO

# `simplify` an expanded expression; array literals are simplified elementwise and other array
# expressions are returned unchanged
function _simplify_expanded(x::SymbolicT, trig_reduce)
    @match x begin
        BSImpl.Term(; f, args, type, shape) && if f === SU.array_literal end => begin
            new_args = SArgsT()
            resize!(new_args, length(args))
            new_args[1] = args[1]
            for i in 2:length(args)
                new_args[i] = _simplify_expanded(args[i], trig_reduce)
            end
            return STerm(SU.array_literal, new_args; type, shape)
        end
        _ => SU.is_array_shape(SU.shape(x)) ? x : SymbolicUtils.simplify(x; trig_reduce)
    end
end

"""
$(SIGNATURES)

Expands derivatives within a symbolic expression `O`.

This function recursively traverses a symbolic expression, applying the chain rule
and other derivative rules to expand any derivatives it encounters. This includes
the lazy applications built by the vector calculus operators [`Grad`](@ref),
[`Divergence`](@ref), [`Curl`](@ref), [`Laplacian`](@ref) and
[`Symbolics.DirectionalDerivative`](@ref).

# Arguments
- `O::BasicSymbolic`: The symbolic expression to expand.
- `simplify::Bool=false`: Whether to simplify the resulting expression using
    [`SymbolicUtils.simplify`](https://symbolicutils.juliasymbolics.org/api/#SymbolicUtils.simplify).

# Keyword Arguments
- `throw_no_derivative=false`: Whether to throw if a function with unknown
   derivative is encountered.
- `trig_reduce=false`: Passed to `SymbolicUtils.simplify`, and ignored unless
   `simplify = true`. With `trig_reduce = true` products and powers of trigonometric
   functions are rewritten as sums, which cancels identities such as
   `cos(x)^4 - sin(x)^4 - cos(2x)` that `simplify` alone leaves. A vector of variables, such
   as `trig_reduce = [θ]`, restricts this to trigonometric functions of those variables. It is
   several times slower than `simplify`, so it is off by default.

# Examples
```jldoctest
julia> @variables x y z k;

julia> f = k*(abs(x-y)/y-z)^2
k*((-z + abs(x - y) / y)^2)

julia> Dx = Differential(x) # Differentiate wrt x
Differential(x, 1)

julia> dfx = expand_derivatives(Dx(f))
(2ifelse(signbit(x - y), -1, 1)*k*(-z + abs(x - y) / y)) / y

julia> @variables r θ φ;

julia> L = Laplacian([r, θ, φ], Symbolics.Spherical());

julia> expand_derivatives(L(r^2 * sin(θ)^2), true)
4(cos(θ)^2) + 4(sin(θ)^2)

julia> isequal(expand_derivatives(L(r^2 * sin(θ)^2), true; trig_reduce = [θ]), 4)
true
```
"""
function expand_derivatives(O::BasicSymbolic, simplify=false; throw_no_derivative=false, trig_reduce=false)
    @match O begin
        BSImpl.Term(; f, args) && if f isa Union{Differential, LazyVectorOperator} end => begin
            res = if f isa Differential && iscall(args[1]) && operation(args[1]) isa LazyVectorOperator
                executediff(f, args[1]; throw_no_derivative)
            else
                executediff(f, expand_derivatives(args[1], false; throw_no_derivative); throw_no_derivative)
            end
            return simplify ? _simplify_expanded(res, trig_reduce) : res
        end
        BSImpl.Term(; f, args) && if f isa Integral end => begin
            return f(expand_derivatives(args[1]; throw_no_derivative))
        end
        if !hasderiv(O) end => return O
        _ => begin
            newargs = SArgsT()
            for arg in arguments(O)
                push!(newargs, expand_derivatives(arg, false; throw_no_derivative))
            end
            O1 = maketerm(SymbolicT, operation(O), newargs, nothing; type = symtype(O))
            return simplify ? _simplify_expanded(O1, trig_reduce) : O1
        end
    end
end
function expand_derivatives(n::Num, simplify=false; kwargs...)
    Num(expand_derivatives(value(n), simplify; kwargs...))
end
function expand_derivatives(x::Arr, simplify=false; kwargs...)
    Arr(expand_derivatives(unwrap(x), simplify; kwargs...))
end
function expand_derivatives(n::Complex{Num}, simplify=false; kwargs...)
    re = expand_derivatives(real(n), simplify; kwargs...)
    img = expand_derivatives(imag(n), simplify; kwargs...)
    Complex{Num}(Num(re), Num(img))
end
expand_derivatives(x, simplify=false; kwargs...) = x

function count_order(x)
    @assert !(x isa Symbol) "The variable $x must have an order of differentiation that is greater or equal to 1!"
    n = 1
    while !(x.args[1] isa Symbol)
        n = n+1
        x = x.args[1]
    end
    n, x.args[1]
end

_repeat_apply(f, n) = n == 1 ? f : ComposedFunction{Any,Any}(f, _repeat_apply(f, n-1))
function _differential_macro(x)
    ex = Expr(:block)
    push!(ex.args,  :(Base.depwarn("`@derivatives D'''~x` is deprecated. Use `Differential(x)^3` instead.", Symbol("@derivatives"))))
    lhss = Symbol[]
    x = x isa Tuple && first(x).head == :tuple ? first(x).args : x # tuple handling
    x = flatten_expr!(x)
    for di in x
        @assert di isa Expr && di.args[1] == :~ "@derivatives expects a form that looks like `@derivatives D''~t E'~t` or `@derivatives (D''~t), (E'~t)`"
        lhs = di.args[2]
        rhs = di.args[3]
        order, lhs = count_order(lhs)
        push!(lhss, lhs)
        expr = :($lhs = Differential($rhs, $order))
        push!(ex.args,  expr)
    end
    push!(ex.args, Expr(:tuple, lhss...))
    ex
end

"""
$(SIGNATURES)

Define one or more differentials.

# Examples

```jldoctest
julia> using Symbolics

julia> @variables x y z;

julia> Dx = Differential(x); Dy = Differential(y);  # Create differentials wrt. x and y

julia> Dx(z)  # Differentiate z wrt. x
Differential(x, 1)(z)

julia> Dy(z)  # Differentiate z wrt. y
Differential(y, 1)(z)
```
"""
macro derivatives(x...)
    esc(_differential_macro(x))
end


### Jacobians & Hessians

"""
$(SIGNATURES)

A helper function for computing the derivative of the expression `O` with respect to
`var`.

# Keyword Arguments

- `simplify=false`: The simplify argument of `expand_derivatives`.

All other keyword arguments are forwarded to `expand_derivatives`.
"""
function derivative(O, var; simplify=false, kwargs...)
    if O isa AbstractArray
        Num[Num(expand_derivatives(Differential(var)(unwrap(o)), simplify; kwargs...)) for o in O]
    else
        Num(expand_derivatives(Differential(var)(unwrap(O)), simplify; kwargs...))
    end
end
derivative(f::Function, var::Union{SymbolicT, Num}) = derivative(f(var), var)
derivative(::Function, x::Any) = throw(TypeError(:derivative, "2nd argument", Union{Num, SymbolicT}, x))

"""
$(SIGNATURES)

A helper function for computing the gradient of the expression `O` with respect to
an array of variable expressions.

# Keyword Arguments

- `simplify=false`: The simplify argument of `expand_derivatives`.

All other keyword arguments are forwarded to `expand_derivatives`.
"""
function gradient(O, vars::AbstractVector; simplify=false, kwargs...)
    Num[Num(expand_derivatives(Differential(vars[vi])(unwrap(O)),simplify; kwargs...)) for vi in eachindex(vars)]
end

"""
$(SIGNATURES)

A helper function for computing the Jacobian of an array of expressions with respect to
an array of variable expressions.

# Keyword Arguments

- `simplify=false`: The simplify argument of `expand_derivatives`.
- `scalarize=true`: Whether to scalarize `ops` and `vars` before computing the jacobian.

All other keyword arguments are forwarded to `expand_derivatives`.
"""
function jacobian(ops::AbstractVector, vars::AbstractVector{SymbolicT};
                  simplify=false, scalarize::Union{Val{true}, Val{false}}=Val(true), kwargs...)
    if scalarize isa Val{true}
        ops = Symbolics.scalarize(ops)
        vars = Symbolics.scalarize(vars)
    end
    # the chain rule does not go through `getindex` of a lazy vector operator term
    ops = map(op -> _expand_lazy_vector_ops(unwrap(op)), ops)
    # Pre-compute variable sets to skip differentiating trivially zero Jacobian entries.
    op_varsets = map(op -> _coefficient_variables!(_augment_with_call_args!(SymbolicUtils.search_variables(op)), unwrap(op)), ops)
    result = fill(COMMON_ZERO, length(ops), length(vars))
    for i in eachindex(ops), j in eachindex(vars)
        v = vars[j]
        # `arr[k]` also occurs when the lazy array `arr` is in the variable set.
        (v in op_varsets[i] ||
            (is_scalar_indexed(v) && (arguments(v)[1] in op_varsets[i]))) || continue
        result[i, j] = executediff(Differential(v), ops[i]; simplify, kwargs...)
    end
    return result
end

function _augment_with_call_args!(vs)
    extra = SymbolicT[]
    nested = Set{SymbolicT}() # every subexpression of array variable arguments
    expanded = nothing # array variables whose arguments are already in `nested`
    for s in vs
        SymbolicUtils.iscall(s) || continue
        args = SymbolicUtils.arguments(s)
        # A literal element `arr[1]` of a variable is not an occurrence of the whole of
        # `arr`; only what `arr` depends on is, such as `t` in `arr(t + 1)[1]`.
        if is_scalar_indexed(s) && all(i -> unwrap_const(i) isa Integer, Iterators.drop(args, 1))
            arr = args[1]
            SymbolicUtils.issym(arr) && continue
            if SymbolicUtils.iscall(arr) && SymbolicUtils.operation(arr) isa SymbolicT
                expanded === nothing && (expanded = Set{SymbolicT}())
                arr in expanded && continue
                push!(expanded, arr)
                for arg in SymbolicUtils.arguments(arr)
                    arg in nested && continue
                    # Record every subexpression. One recorded earlier is reported as atomic,
                    # to walk it only once; `arg` itself may be asked about more than once.
                    record = x -> x !== arg && x in nested || (push!(nested, x); false)
                    SymbolicUtils.search_variables!(nested, arg; is_atomic = record)
                end
                continue
            end
        end
        append!(extra, args)
    end
    return union!(vs, extra, nested)
end

function jacobian(ops, vars; simplify=false, kwargs...)
    ops = vec(scalarize(ops))
    ops isa Vector || (ops = collect(ops))
    if ops isa Vector{Num}
        ops = unwrap.(ops)::Vector{SymbolicT}
    elseif ops isa Vector{SymbolicT}
    else
        ops = ops::Vector{eltype(ops)}
    end
    # Suboptimal, but prevents wrong results on Arr for now. Arr resulting from a symbolic function will fail on this due to unknown size.
    vars = vec(scalarize(vars))
    vars isa Vector || (vars = collect(vars))
    if vars isa Vector{Num}
        vars = unwrap.(vars)::Vector{SymbolicT}
    elseif vars isa Vector{SymbolicT}
    else
        error("This should not happen! `vars` must be convertible to Vector{SymbolicT}. \nReceived vars = $vars")
    end
    _res = jacobian(ops, vars; simplify=simplify, scalarize=Val(false), kwargs...)
    res = similar(_res, Num)
    map!(Num, res, _res)
    return res
end

function faster_maybe_scalarize!(arg::Vector)
    for (i, x) in enumerate(arg)
        arg[i] = scalarize(x)
    end
    return arg
end

faster_maybe_scalarize!(arg) = scalarize(arg)

"""
$(SIGNATURES)

A helper function for computing the sparse Jacobian of an array of expressions with respect to
an array of variable expressions.

# Keyword Arguments

- `simplify=false`: The simplify argument of `expand_derivatives`.

All other keyword arguments are forwarded to `expand_derivatives`.
"""
function sparsejacobian(ops::AbstractVector, vars::AbstractVector; simplify::Bool=false, kwargs...)
    ops = faster_maybe_scalarize!(ops)
    vars = faster_maybe_scalarize!(vars)
    sp = jacobian_sparsity(ops, vars)
    I,J,_ = findnz(sp)

    exprs = sparsejacobian_vals(ops, vars, I, J; simplify=simplify, kwargs...)

    sparse(I, J, exprs, length(ops), length(vars))
end

"""
$(SIGNATURES)

A helper function for computing the values of the sparse Jacobian of an array of expressions with respect to
an array of variable expressions given the sparsity structure.

# Keyword Arguments

- `simplify=false`: The simplify argument of `expand_derivatives`.

All other keyword arguments are forwarded to `expand_derivatives`.
"""
function sparsejacobian_vals(ops::AbstractVector, vars::AbstractVector, I::AbstractVector, J::AbstractVector; simplify::Bool=false, kwargs...)
    ops = faster_maybe_scalarize!(ops)
    vars = faster_maybe_scalarize!(vars)

    exprs = Num[]
    sizehint!(exprs, length(I))

    for (i,j) in zip(I, J)
        push!(exprs, Num(expand_derivatives(Differential(vars[j])(ops[i]), simplify; kwargs...)))
    end
    exprs
end

"""
$(TYPEDSIGNATURES)

Return the sparsity pattern of the Jacobian of an array of expressions with respect to
an array of variable expressions.

# Arguments
- `exprs`: an array of symbolic expressions.
- `vars`: an array of symbolic variables.

# Examples
```jldoctest
julia> using Symbolics

julia> vars = @variables x₁ x₂;

julia> exprs = [2x₁, 3x₂, 4x₁ * x₂];

julia> Symbolics.jacobian_sparsity(exprs, vars)
3×2 SparseArrays.SparseMatrixCSC{Bool, Int64} with 4 stored entries:
 1  ⋅
 ⋅  1
 1  1
```
"""
function jacobian_sparsity(exprs::AbstractArray, vars::AbstractArray)
    exprs = collect(exprs)
    vars = collect(vars)
    if any(iswrapped, exprs)
        du = map(value, exprs)
    else
        du = exprs
    end
    if any(iswrapped, vars)
        u = map(value, vars)
    else
        u = vars
    end
    dict = Dict(zip(u, 1:length(u)))

    # `arrdict[arr]` maps a lazy array to the columns of its element vars
    # `arr[k]`, since occurrences of `arr`/`arr[i]` mark all of them.
    arrdict = Dict{SymbolicT, Vector{Int}}()
    for (j, v) in enumerate(u)
        v isa SymbolicT && is_scalar_indexed(v) || continue
        push!(get!(Vector{Int}, arrdict, arguments(v)[1]), j)
    end

    i = Ref(1)
    I = Int[]
    J = Int[]
    sizehint!(I, 2length(exprs))
    sizehint!(J, 2length(vars))


    # This rewriter notes down which u's appear in a
    # given du (whose index is stored in the `i` Ref)

    function r(x, is_indexee::Bool = false)
        if iscall(x)
            f = operation(x)
            f isa LazyVectorOperator && foreach(r, _coefficients(f))
            args = arguments(x)
            # A literal `arr[1]` or `arr[1:2]` is element access, not a whole-array
            # occurrence; `arr` itself is an indexee and only contributes the
            # variables inside it, not a dependency on every element.
            literal_idx = operation(x) === getindex && length(args) > 1 &&
                all(_is_literal_index, Iterators.drop(args, 1))
            for (k, y) in enumerate(args)
                r(y, literal_idx && k == 1)
            end
            if literal_idx && SymbolicUtils.is_array_shape(shape(x))
                foreach(r ∘ Base.Fix1(getindex, x), SU.stable_eachindex(x)) # if `x` is e.g. `arr[1:2]`, also visit `arr[1]` and `arr[2]` (only the latter are in `vars`)
            end
        end
        j = get(dict, x, -1)
        if j != -1
            push!(I, i[])
            push!(J, j)
        end
        x isa SymbolicT || return
        is_indexee && return
        for j in get(arrdict, x, ())
            push!(I, i[])
            push!(J, j)
        end
    end

    for ii = 1:length(du)
        i[] = ii
        r(du[ii])
    end

    sparse(I, J, true, length(du), length(u))
end
"""
$(TYPEDSIGNATURES)

Return the sparsity pattern of the Jacobian of the mutating function `f!`.

# Arguments
- `f!`: an in-place function `f!(output, input, args...; kwargs...)`.
- `output`: output array.
- `input`: input array.

The [eltype](https://docs.julialang.org/en/v1/base/collections/#Base.eltype)
of `output` and `input` can be either symbolic or
[primitive](https://docs.julialang.org/en/v1/manual/types/#Primitive-Types).

# Examples
```jldoctest
julia> using Symbolics

julia> f!(y, x) = y .= [x[2], 2x[1], 3x[1] * x[2]];

julia> output = Vector{Float64}(undef, 3);

julia> input = Vector{Float64}(undef, 2);

julia> Symbolics.jacobian_sparsity(f!, output, input)
3×2 SparseArrays.SparseMatrixCSC{Bool, Int64} with 4 stored entries:
 ⋅  1
 1  ⋅
 1  1
```
"""
function jacobian_sparsity(f!, output::AbstractArray, input::AbstractArray,
                           args...; kwargs...)
    exprs = similar(output, Num)
    fill!(exprs, false)
    vars = ArrayInterface.restructure(input, map(variable, eachindex(input)))
    f!(exprs, vars, args...; kwargs...)
    jacobian_sparsity(exprs, vars)
end

"""
    exprs_occur_in(exprs::Vector, expr)

Return an array of booleans `finds` where `finds[i]` is true if `exprs[i]` occurs in `expr`
false otherwise.
"""
function exprs_occur_in(exprs, expr)
    vec(jacobian_sparsity([expr], exprs))
end

"""
$(SIGNATURES)

A helper function for computing the Hessian of the expression `O` with respect to
an array of variable expressions.

# Keyword Arguments

- `simplify=false`: The simplify argument of `expand_derivatives`.

All other keyword arguments are forwarded to `expand_derivatives`.
"""
function hessian(O, vars::AbstractVector; simplify=false, kwargs...)
    vars = map(value, vars)
    first_derivs = map(value, vec(jacobian([values(O)], vars; simplify=simplify, kwargs...)))
    n = length(vars)
    H = Array{Num, 2}(undef,(n, n))
    fill!(H, 0)
    for i=1:n
        for j=1:i
            H[j, i] = H[i, j] = expand_derivatives(Differential(vars[i])(first_derivs[j]), simplify; kwargs...)
        end
    end
    H
end

hessian(O, vars::Arr; kwargs...) = hessian(O, collect(vars); kwargs...)

isidx(x) = unwrap_const(x) isa TermCombination

basic_mkterm(t, g, args, m) = metadata(Term{VartypeT}(g, args; type = Any), m)

const _scalar = one(TermCombination)

const linearity_rules = (
      (@rule +(~~xs) => reduce(+, filter(isidx, map(unwrap_const, ~~xs)), init=_scalar)),
      (@rule *(~~xs) => reduce(*, filter(isidx, map(unwrap_const, ~~xs)), init=_scalar)),

      (@rule (~f)(~x) => isidx(~x) ? combine_terms_1(linearity_1(~f), ~x) : _scalar),
      (@rule (^)(~x::isidx, ~y) => ~y isa Number && isone(~y) ? ~x : (~x) * (~x)),
      (@rule (~f)(~x, ~y) => combine_terms_2(linearity_2(~f), isidx(~x) ? ~x : _scalar, isidx(~y) ? ~y : _scalar)),

      (@rule ~x::issym => 0),

      # `ifelse(cond, x, y)` can be written as cond * x + (1 - cond) * y
      # where condition `cond` is considered constant in differentiation
      (@rule ifelse(~cond, ~x, ~y) => (isidx(~x) ? ~x : _scalar) + (isidx(~y) ? ~y : _scalar)),
      (@rule ifelse_eager(~cond, ~x, ~y) => (isidx(~x) ? ~x : _scalar) + (isidx(~y) ? ~y : _scalar)),
      (@rule ifelse_branching(~cond, ~x, ~y) => (isidx(~x) ? ~x : _scalar) + (isidx(~y) ? ~y : _scalar)),

      # Fallback: Unknown functions with arbitrary number of arguments have non-zero partial derivatives
      # Functions with 1 and 2 arguments are already handled above
      (@rule (~f)(~~xs) => reduce(+, filter(isidx, map(unwrap_const, ~~xs)); init=_scalar)^2),
)
const linearity_rules_affine = (
      (@rule +(~~xs) => reduce(+, filter(isidx, map(unwrap_const, ~~xs)), init=_scalar)),
      (@rule *(~~xs) => reduce(*, filter(isidx, map(unwrap_const, ~~xs)), init=_scalar)),

      (@rule (~f)(~x) => isidx(~x) ? combine_terms_1(linearity_1(~f), ~x) : _scalar),
      (@rule (^)(~x::isidx, ~y) => ~y isa Number && isone(~y) ? unwrap_const(~x) : unwrap_const(~x) * unwrap_const(~x)),
      (@rule (~f)(~x, ~y) => combine_terms_2(linearity_2(~f), isidx(~x) ? unwrap_const(~x) : _scalar, isidx(~y) ? unwrap_const(~y) : _scalar)),

      (@rule ~x::issym => 0),
      # if the condition is dependent on the variable, do not consider this as affine
      (@rule ifelse(~cond, ~x, ~y) => combine_terms_ifelse_affine(
            isidx(~cond) ? unwrap_const(~cond)::TermCombination : _scalar,
            isidx(~x) ? unwrap_const(~x)::TermCombination : _scalar,
            isidx(~y) ? unwrap_const(~y)::TermCombination : _scalar)),
      (@rule ifelse_eager(~cond, ~x, ~y) => combine_terms_ifelse_affine(
            isidx(~cond) ? unwrap_const(~cond)::TermCombination : _scalar,
            isidx(~x) ? unwrap_const(~x)::TermCombination : _scalar,
            isidx(~y) ? unwrap_const(~y)::TermCombination : _scalar)),
      (@rule ifelse_branching(~cond, ~x, ~y) => combine_terms_ifelse_affine(
            isidx(~cond) ? unwrap_const(~cond)::TermCombination : _scalar,
            isidx(~x) ? unwrap_const(~x)::TermCombination : _scalar,
            isidx(~y) ? unwrap_const(~y)::TermCombination : _scalar)),
      # Fallback: Unknown functions with arbitrary number of arguments have non-zero partial derivatives
      # Functions with 1 and 2 arguments are already handled above
      (@rule (~f)(~~xs) => reduce(+, filter(isidx, map(unwrap_const, ~~xs)); init=_scalar)^2),
)
const linearity_propagator = Fixpoint(Postwalk(Chain(linearity_rules); maketerm=basic_mkterm))
const affine_linearity_propagator = Fixpoint(Postwalk(Chain(linearity_rules_affine); maketerm=basic_mkterm))

# For an indexed `x`, `occursin_info(x, ex)` can only throw if it reaches an array
# expression or the limits of an `Integral`.
_is_array_or_integral(ex) = SymbolicUtils.is_array_shape(shape(ex)) || iscall(ex) && operation(ex) isa Integral

# `arr[i]` or `arr(t)[i]`, which `occursin_info` never looks inside
function _is_array_element(ex)
    is_scalar_indexed(ex) || return false
    arr = arguments(ex)[1]
    return issym(arr) || iscall(arr) && issym(operation(arr))
end

"""
$(TYPEDSIGNATURES)

Return the sparsity pattern of the Hessian of an expression with respect to
an array of variable expressions.

# Arguments
- `expr`: a symbolic expression.
- `vars`: a vector of symbolic variables.

# Examples
```jldoctest
julia> using Symbolics

julia> vars = @variables x₁ x₂;

julia> expr = 3x₁^2 + 4x₁ * x₂;

julia> Symbolics.hessian_sparsity(expr, vars)
2×2 SparseArrays.SparseMatrixCSC{Bool, Int64} with 3 stored entries:
 1  1
 1  ⋅
```
"""
function hessian_sparsity(expr, vars::AbstractVector; full::Bool=true, linearity_propagator = linearity_propagator)
    @assert !(expr isa AbstractArray)
    # a lazy vector operator can depend on variables through its scale factors, which the
    # linearity analysis does not see, so it is expanded first
    expr = _expand_lazy_vector_ops(value(expr))
    u = map(value, vars)
    # element vars inside lazy array expressions are invisible to the linearity
    # analysis; `occursin_info` throws for those rather than returning a
    # silently wrong pattern. Each call walks all of `expr`, so first check once
    # whether any of them could throw.
    if expr isa SymbolicT && SymbolicUtils.query(_is_array_or_integral, expr; recurse = !_is_array_element)
        for ui in u
            ui isa SymbolicT && is_scalar_indexed(ui) && occursin_info(ui, expr)
        end
    end
    dict = Dict(ui => TermCombination(Set([Dict(i=>1)])) for (i, ui) in enumerate(u))
    f = Rewriters.Prewalk(x-> get(dict, x, x); maketerm=basic_mkterm)(expr)
    lp = unwrap_const(linearity_propagator(f))
    S = _sparse(lp, length(u))
    S = full ? S : tril(S)
end

"""
$(TYPEDSIGNATURES)

Return the sparsity pattern of the Hessian of the given function `f`.

# Arguments
- `f`: an out-of-place function `f(input, args...; kwargs...)`.
- `input`: a vector of input values whose [eltype](https://docs.julialang.org/en/v1/base/collections/#Base.eltype) can be either symbolic or [primitive](https://docs.julialang.org/en/v1/manual/types/#Primitive-Types).

# Examples
```jldoctest
julia> using Symbolics

julia> f(x) = 4x[1] * x[2] - 5x[2]^2;

julia> input = Vector{Float64}(undef, 2);

julia> Symbolics.hessian_sparsity(f, input)
2×2 SparseArrays.SparseMatrixCSC{Bool, Int64} with 3 stored entries:
 ⋅  1
 1  1
```
"""
function hessian_sparsity(f::Function, input::AbstractVector, args...; full::Bool=true, kwargs...)
    vars = ArrayInterface.restructure(input, map(variable, eachindex(input)))
    expr = f(vars, args...; kwargs...)
    hessian_sparsity(expr, vars, full=full)
end

"""
$(SIGNATURES)

Check if an expression is affine with respect to a list of variable expressions.
"""
function isaffine(ex, u)
    isempty(hessian_sparsity(ex, u; linearity_propagator = affine_linearity_propagator).nzval)
end

"""
$(SIGNATURES)

Check if an expression is linear with respect to a list of variable expressions.
"""
function islinear(ex, u)
    isaffine(ex, u) && iszero(Num(substitute(ex, Dict(u .=> 0))))
end

"""
$(SIGNATURES)

A helper function for computing the sparse Hessian of an expression with respect to
an array of variable expressions.

# Keyword Arguments

- `simplify=false`: The simplify argument of `expand_derivatives`.
- `full=false`: Whether to construct the full hessian by also including entries in
  the upper-triangular half of the matrix.

All other keyword arguments are forwarded to `expand_derivatives`.
"""
function sparsehessian(op, vars::AbstractVector; simplify::Bool=false, full::Bool=true, kwargs...)
    op = value(op)
    vars = map(value, vars)
    S = hessian_sparsity(op, vars, full=full)
    I, J, _ = findnz(S)

    exprs = sparsehessian_vals(op, vars, I, J; simplify=simplify, kwargs...)

    H = sparse(I, J, exprs, length(vars), length(vars))

    if full
        for (i, j) in zip(I, J)
            j > i && (H[i, j] = H[j, i])
        end
    end
    return H
end

"""
$(SIGNATURES)

A helper function for computing the values of the sparse Hessian of an expression with respect to
an array of variable expressions given the sparsity structure.

# Keyword Arguments

- `simplify=false`: The simplify argument of `expand_derivatives`.

All other keyword arguments are forwarded to `expand_derivatives`.
"""
function sparsehessian_vals(op, vars::AbstractVector, I::AbstractVector, J::AbstractVector; simplify::Bool=false, kwargs...)
    vars = Symbolics.scalarize(vars)

    exprs = Array{Num}(undef, length(I))
    fill!(exprs, 0)

    prev_j = 0
    d = nothing
    for (k, (i, j)) in enumerate(zip(I, J))
        j > i && continue
        if j != prev_j
            d = expand_derivatives(Differential(vars[j])(op), false; kwargs...)
        end
        expr = expand_derivatives(Differential(vars[i])(d), simplify; kwargs...)
        exprs[k] = expr
        prev_j = j
    end
    exprs
end

#######################################################################################################################
# Vector Calculus
#######################################################################################################################

_check_der_wrt_const(x::Num) = _check_der_wrt_const(unwrap(x))
_check_der_wrt_const(x::SymbolicT) = SU.isconst(x) && throw(ArgumentError(lazy"Cannot take derivative w.r.t constant $x"))

# Num validates for us
_check_der_wrt_number(x::Num) = nothing
function _check_der_wrt_number(x::SymbolicT)
    T = symtype(x)
    T <: Number || throw(ArgumentError(lazy"Cannot take derivative w.r.t non-numeric variable $x with symtype $T"))
    return nothing
end

_check_nonempty_vars(vars, opname) = isempty(vars) && throw(ArgumentError(lazy"`$opname` requires at least one independent variable."))

# `vars` given as a tuple, as a vector of the symbolic variables
function _tuple_vars(vars::Tuple, opname)
    _check_nonempty_vars(vars, opname)
    for v in vars
        v isa Union{Num, SymbolicT} || throw(ArgumentError(lazy"`$opname` requires symbolic independent variables. Got $v in $vars."))
    end
    return SymbolicT[unwrap(v) for v in vars]
end

function _multivariate_der_op_check(x::Union{AbstractVector, Tuple})
    for var in x
        _check_der_wrt_const(var)
        _check_der_wrt_number(var)
    end
end

# Scale factors of right-handed orthogonal coordinates; vector components are in the orthonormal basis.
# A scale factor is a length, so it must be a real scalar, and a numeric one must be positive and
# finite. Symbolic scale factors are only checked for their type.
# `[1, 0]` rather than the type-qualified vector that `$scale` prints
_list(xs) = join(xs, ", ")
# the error for a field with the wrong number of components
_field_length_error(m::Integer, n::Integer) = DimensionMismatch(lazy"The vector field must have one component per independent variable. Got $m components for $n variables.")
_scale_vector(::Nothing, vars) = nothing
function _scale_vector(scale::Union{AbstractVector, Tuple}, vars)
    n = length(vars)
    length(scale) == n || throw(ArgumentError(lazy"`scale` must have one scale factor per independent variable. Got $(length(scale)) scale factors for $n variables."))
    allunique(unwrap.(vars)) || throw(ArgumentError(lazy"Curvilinear coordinates require distinct independent variables. Got $(_list(vars))."))
    h = SArgsT()
    for hi in scale
        u = unwrap_const(unwrap(hi))
        if u isa Number
            isreal(u) || throw(ArgumentError(lazy"Scale factors must be real. Got $hi in [$(_list(scale))]."))
            isfinite(u) && real(u) > 0 || throw(ArgumentError(lazy"Scale factors must be positive and finite. Got $hi in [$(_list(scale))]."))
            # `2 + 0im` is stored as `2`
            u = real(u)
        elseif !(u isa SymbolicT && !SU.is_array_shape(SU.shape(u)) && symtype(u) <: Real)
            throw(ArgumentError(lazy"Scale factors must be real scalar expressions. Got $hi in [$(_list(scale))]."))
        end
        push!(h, SConst(u))
    end
    return all(SU._isone, h) ? nothing : h
end

_hmul(::Nothing, i::Int, x) = x
_hmul(h::SArgsT, i::Int, x) = h[i] * x
_hdiv(::Nothing, x, i::Int...) = x
_hdiv(h::SArgsT, x, i::Int) = x / h[i]
_hdiv(h::SArgsT, x, i::Int, j::Int) = x / (h[i] * h[j])
_cofactor(h::SArgsT, i::Int) = prod(h[j] for j in eachindex(h) if j != i; init = COMMON_ONE)

# keywords that carry the coordinates of `op` to an operator built from it
_coords(op) = (; scale = op.scale)

@doc raw"""
    CoordinateSystem

Supertype of coordinate systems. The vector calculus operators accept a
[`Symbolics.OrthogonalCoordinateSystem`](@ref) as their second argument; other coordinate
systems are not supported yet.
"""
abstract type CoordinateSystem end

@doc raw"""
    OrthogonalCoordinateSystem <: CoordinateSystem

Supertype of orthogonal coordinate systems ``(q_1, \ldots, q_n)``, whose coordinate directions
are perpendicular at every point. Their geometry is given by one scale factor ``h_i`` per
coordinate. The vector calculus operators take a system as their second argument, as in
`Laplacian([r, θ], Symbolics.Polar())`.

A new system `C <: OrthogonalCoordinateSystem` defines
- [`Symbolics.scale_factors`](@ref)`(::C, vars)`, which is required, and
- [`Symbolics.to_cartesian`](@ref)`(::C, vars)`, which is optional but gives
  [`Symbolics.basis_vectors`](@ref), the vector forms of `to_cartesian` and
  [`Symbolics.from_cartesian`](@ref), and a check of the system.

When an operator is built from a new system with `check = true`, each scale factor must be a
positive real scalar, and if `to_cartesian` is defined,
[`Symbolics.check_coordinate_system`](@ref) runs. Operators are defined by their variables
and scale factors, so operators of a new system print with their scale factors.
"""
abstract type OrthogonalCoordinateSystem <: CoordinateSystem end

Base.nameof(cs::CoordinateSystem) = nameof(typeof(cs))

@doc raw"""
    Cartesian()

Cartesian coordinates ``(x_1, \ldots, x_n)`` in any dimension, with all scale factors ``1``.
`Grad(vars, Cartesian())` is `Grad(vars)`, and likewise for the other operators.
"""
struct Cartesian <: OrthogonalCoordinateSystem end

@doc raw"""
    Polar()

Polar coordinates ``(r, \theta)``, with scale factors ``(1, r)``. The two variables are
taken by position: the first is the radius whatever its name.

```jldoctest
julia> @variables r θ;

julia> Symbolics.scale_factors(Symbolics.Polar(), [r, θ])
2-element Vector{Num}:
 1
 r
```
"""
struct Polar <: OrthogonalCoordinateSystem end

@doc raw"""
    Cylindrical()

Cylindrical coordinates ``(r, \theta, z)``, with scale factors ``(1, r, 1)``. The three
variables are taken by position.
"""
struct Cylindrical <: OrthogonalCoordinateSystem end

@doc raw"""
    Spherical()

Spherical coordinates ``(r, \theta, \varphi)``, with ``\theta`` the polar angle from the
``z`` axis and ``\varphi`` the azimuthal angle, and scale factors ``(1, r, r \sin\theta)``.
The three variables are taken by position.
"""
struct Spherical <: OrthogonalCoordinateSystem end

@doc raw"""
    scale_factors(cs::OrthogonalCoordinateSystem, vars)

The scale factors of `cs` at the point with coordinates `vars` ``= (q_1, \ldots, q_n)``:
```math
h_i = \left| \frac{\partial x}{\partial q_i} \right|,
```
the length of the derivative of the Cartesian position ``x`` along ``q_i``, in the order of
`vars`. A new system must define this method. It is called with a one-based `Vector{Num}`.

```jldoctest
julia> struct Parabolic <: Symbolics.OrthogonalCoordinateSystem end

julia> Symbolics.scale_factors(::Parabolic, q) = (h = sqrt(q[1]^2 + q[2]^2); [h, h, 1]);

julia> @variables u v z;

julia> Grad([u, v, z], Parabolic())
∇[sqrt(u^2 + v^2), sqrt(u^2 + v^2), 1]
```
"""
function scale_factors end

const _Builtin = Union{Cartesian, Polar, Cylindrical, Spherical}

# The methods of a coordinate system are always called with a one-based `Vector{Num}`
_coordinate_vars(vars) = Num.(collect(scalarize(vars)))

function _system_scale(cs::OrthogonalCoordinateSystem, vars; check = true)
    q = _coordinate_vars(vars)
    hasmethod(scale_factors, Tuple{typeof(cs), Vector{Num}}) ||
        throw(ArgumentError(lazy"`$(nameof(cs))` does not define `Symbolics.scale_factors(::$(typeof(cs)), vars)`, which an `OrthogonalCoordinateSystem` must define."))
    h = scale_factors(cs, q)
    length(h) == length(q) || throw(ArgumentError(lazy"`$(nameof(cs))` gives $(length(h)) scale factors for $(length(q)) independent variables $(_list(q))."))
    check && !(cs isa _Builtin) && hasmethod(to_cartesian, Tuple{typeof(cs), Vector{Num}}) && check_coordinate_system(cs, q)
    return h
end

function _system_scale(cs::CoordinateSystem, vars; check = true)
    throw(ArgumentError(lazy"`$(nameof(cs))` is not an `OrthogonalCoordinateSystem`. The vector calculus operators only support orthogonal coordinate systems."))
end

_ncoords(::Polar) = 2
_ncoords(::Union{Cylindrical, Spherical}) = 3

function _check_ncoords(cs::CoordinateSystem, vars)
    n = _ncoords(cs)
    length(vars) == n || throw(ArgumentError(lazy"`$(nameof(cs))` requires $n independent variables. Got $(length(vars))."))
    return nothing
end

scale_factors(::Cartesian, v) = ones(Int, length(v))
scale_factors(cs::Polar, v) = (_check_ncoords(cs, v); [1, v[1]])
scale_factors(cs::Cylindrical, v) = (_check_ncoords(cs, v); [1, v[1], 1])
scale_factors(cs::Spherical, v) = (_check_ncoords(cs, v); [1, v[1], v[1] * sin(v[2])])

@doc raw"""
    to_cartesian(cs::OrthogonalCoordinateSystem, vars)
    to_cartesian(cs::OrthogonalCoordinateSystem, vars, v)

The Cartesian position ``x(q)`` of the point with coordinates `vars` ``= q``. With a vector
`v` of components in the orthonormal basis of `cs` at that point, the Cartesian components
of `v`, `basis_vectors(cs, vars) * v`. A new system defines the two-argument method; the
three-argument method then follows from it.

```jldoctest
julia> @variables r θ;

julia> Symbolics.to_cartesian(Symbolics.Polar(), [r, θ])
2-element Vector{Num}:
 cos(θ)*r
 r*sin(θ)

julia> Symbolics.to_cartesian(Symbolics.Polar(), [r, θ], [1, 0])
2-element Vector{Num}:
 cos(θ)
 sin(θ)
```
"""
function to_cartesian end

to_cartesian(::Cartesian, v) = collect(v)
to_cartesian(cs::Polar, v) = (_check_ncoords(cs, v); (r, θ) = v; [r * cos(θ), r * sin(θ)])
to_cartesian(cs::Cylindrical, v) = (_check_ncoords(cs, v); (r, θ, z) = v; [r * cos(θ), r * sin(θ), z])
to_cartesian(cs::Spherical, v) = (_check_ncoords(cs, v); (r, θ, φ) = v; [r * sin(θ) * cos(φ), r * sin(θ) * sin(φ), r * cos(θ)])

# The basis vectors of `cs` at `vars`, and the components of `v` as a vector
function _basis_and_vector(cs, vars, v)
    q, v = _coordinate_vars(vars), collect(v)
    length(v) == length(q) || throw(DimensionMismatch(lazy"`v` must have one component per independent variable. Got $(length(v)) and $(length(q))."))
    return basis_vectors(cs, q), v
end

function to_cartesian(cs::OrthogonalCoordinateSystem, vars, v)
    Q, v = _basis_and_vector(cs, vars, v)
    return [sum(Q[i, j] * v[j] for j in axes(Q, 2)) for i in axes(Q, 1)]
end

@doc raw"""
    from_cartesian(cs::CoordinateSystem, xs)
    from_cartesian(cs::OrthogonalCoordinateSystem, vars, v)

- **Point:** the coordinates in `cs` of the point with Cartesian coordinates `xs`, for the
  built-in systems. Angles are `atan(y, x)`, in ``[-\pi, \pi]``, and the polar angle of
  `Spherical` is `acos(z / r)`, in ``[0, \pi]``. `Spherical` is undefined at the origin.
- **Vector:** the components in the orthonormal basis of `cs` at the point `vars` of the
  vector with Cartesian components `v`, `transpose(basis_vectors(cs, vars)) * v`. This
  inverts `to_cartesian(cs, vars, v)`, for every system that defines `to_cartesian`.

```jldoctest
julia> @variables x y r θ;

julia> Symbolics.from_cartesian(Symbolics.Polar(), [x, y])
2-element Vector{Num}:
 sqrt(x^2 + y^2)
      atan(y, x)

julia> Symbolics.from_cartesian(Symbolics.Polar(), [r, θ], [1, 0])
2-element Vector{Num}:
  cos(θ)
 -sin(θ)
```
"""
function from_cartesian(cs::CoordinateSystem, xs)
    throw(ArgumentError(lazy"`$(nameof(cs))` does not define `Symbolics.from_cartesian(::$(typeof(cs)), xs)`."))
end
from_cartesian(::Cartesian, xs) = collect(xs)
from_cartesian(cs::Polar, xs) = (_check_ncoords(cs, xs); (x, y) = xs; [sqrt(x^2 + y^2), atan(y, x)])
from_cartesian(cs::Cylindrical, xs) = (_check_ncoords(cs, xs); (x, y, z) = xs; [sqrt(x^2 + y^2), atan(y, x), z])
function from_cartesian(cs::Spherical, xs)
    _check_ncoords(cs, xs)
    x, y, z = xs
    r = sqrt(x^2 + y^2 + z^2)
    return [r, acos(z / r), atan(y, x)]
end

function from_cartesian(cs::OrthogonalCoordinateSystem, vars, v)
    Q, v = _basis_and_vector(cs, vars, v)
    # transpose, not adjoint: `Q` is real and a complex `v` is not conjugated
    return [sum(Q[i, j] * v[i] for i in axes(Q, 1)) for j in axes(Q, 2)]
end

@doc raw"""
    basis_vectors(cs::OrthogonalCoordinateSystem, vars)

The orthonormal basis of `cs` at the point `vars` ``= q``, in Cartesian components. Column
``j`` is the unit vector
```math
\hat{e}_j = \frac{1}{h_j} \frac{\partial x}{\partial q_j},
```
`(∂x/∂vars[j]) / h[j]`, with ``x`` from [`Symbolics.to_cartesian`](@ref), which `cs` must
define, and ``h`` from [`Symbolics.scale_factors`](@ref).

```jldoctest
julia> @variables r θ;

julia> Symbolics.basis_vectors(Symbolics.Polar(), [r, θ])
2×2 Matrix{Num}:
 cos(θ)  -sin(θ)
 sin(θ)   cos(θ)
```
"""
function basis_vectors(cs::OrthogonalCoordinateSystem, vars)
    q = _coordinate_vars(vars)
    hasmethod(to_cartesian, Tuple{typeof(cs), Vector{Num}}) ||
        throw(ArgumentError(lazy"`$(nameof(cs))` does not define `Symbolics.to_cartesian(::$(typeof(cs)), vars)`."))
    J = jacobian(to_cartesian(cs, q), q)
    h = scale_factors(cs, q)
    return Num[J[i, j] / h[j] for i in axes(J, 1), j in axes(J, 2)]
end
basis_vectors(::Cartesian, vars) = Matrix{Num}(LinearAlgebra.I, length(vars), length(vars))

@doc raw"""
    volume_element(cs::OrthogonalCoordinateSystem, vars)

The volume element ``h_1 h_2 \cdots h_n`` of `cs`, the product of its
[`Symbolics.scale_factors`](@ref): ``dV = h_1 \cdots h_n \, dq_1 \cdots dq_n``.

```jldoctest
julia> @variables r θ φ;

julia> Symbolics.volume_element(Symbolics.Spherical(), [r, θ, φ])
(r^2)*sin(θ)
```
"""
function volume_element(cs::OrthogonalCoordinateSystem, vars)
    q = _coordinate_vars(vars)
    return Num(prod(_system_scale(cs, q; check = false); init = 1))
end

@doc raw"""
    check_coordinate_system(cs::OrthogonalCoordinateSystem, vars)

Return `nothing`, or throw an `ArgumentError` if `cs` is not an orthogonal, right-handed
system for `vars` whose scale factors agree with [`Symbolics.to_cartesian`](@ref). With
``J`` the Jacobian of `to_cartesian(cs, vars)`, the columns of ``J`` must be nonzero and
orthogonal, column ``i`` must have length ``h_i``, and ``\det J > 0``.

The check is numerical, at a few sample points. If the system is not real at any of them,
it throws; `check = false` on the operator skips the check.
"""
function check_coordinate_system(cs::OrthogonalCoordinateSystem, vars)
    q = _coordinate_vars(vars)
    x = to_cartesian(cs, q)
    length(x) == length(q) || throw(ArgumentError(lazy"`to_cartesian` of `$(nameof(cs))` gives $(length(x)) Cartesian coordinates for $(length(q)) independent variables."))
    J = jacobian(x, q)
    h = scale_factors(cs, q)
    syms = collect(union(get_variables.(J)..., get_variables.(Num.(h))..., unwrap.(q)))
    checked = 0
    for k in 1:3
        # distinct values for distinct symbols, from the fractional parts of multiples of √2 and √3
        point = Dict(v => 0.25 + mod(i * sqrt(2) + k * sqrt(3), 1) for (i, v) in enumerate(syms))
        Jv, hv = _eval_real(J, point), _eval_real(h, point)
        (Jv === nothing || hv === nothing) && continue
        checked += 1
        at = join(("$v = $(_round6(point[unwrap(v)]))" for v in q), ", ")
        lens = [sqrt(sum(abs2, Jv[:, i])) for i in eachindex(q)]
        for i in eachindex(q)
            lens[i] > 1e-8 * max(1.0, maximum(lens)) || throw(ArgumentError(lazy"`to_cartesian` of `$(nameof(cs))` does not move with $(q[i]) at $at: the map is singular there."))
        end
        for i in eachindex(q), j in 1:(i - 1)
            d = sum(Jv[:, i] .* Jv[:, j])
            abs(d) <= 1e-8 * lens[i] * lens[j] || throw(ArgumentError(lazy"`$(nameof(cs))` is not orthogonal: the directions of $(q[j]) and $(q[i]) in `to_cartesian` have dot product $(_round6(d)) at $at."))
        end
        for i in eachindex(q)
            isapprox(lens[i], hv[i]; rtol = 1e-8) || throw(ArgumentError(lazy"The scale factor $(h[i]) of `$(nameof(cs))` for $(q[i]) disagrees with `to_cartesian`: it is $(_round6(hv[i])) at $at, but the derivative of the Cartesian position along $(q[i]) has length $(_round6(lens[i]))."))
        end
        LinearAlgebra.det(Jv) > 0 || throw(ArgumentError(lazy"`$(nameof(cs))` is not right-handed with variables $(_list(q)): the Jacobian of `to_cartesian` has determinant $(_round6(LinearAlgebra.det(Jv))) at $at. Reorder the variables."))
    end
    checked > 0 || throw(ArgumentError(lazy"`$(nameof(cs))` could not be checked: `to_cartesian` or the scale factors are not real at any sample point. Build the operator with `check = false` to skip the check."))
    return nothing
end

_round6(x) = round(x; sigdigits = 6)

_scale_text(::Nothing) = "1"
_scale_text(h) = _list(h)

# `xs` evaluated at `point` as Float64, or `nothing` if a value is not real and finite
function _eval_real(xs, point)
    vals = map(xs) do e
        v = try
            u = unwrap_const(unwrap(e))
            u isa SymbolicT ? unwrap_const(unwrap(substitute(u, point; fold = Val(true)))) : u
        catch
            nothing
        end
        v isa Real && isfinite(v) ? Float64(v) : nothing
    end
    return any(isnothing, vals) ? nothing : Float64.(vals)
end

@doc raw"""
    Grad{E}(vars; check = true, scale = nothing)
    Grad{E}(vars, cs::OrthogonalCoordinateSystem; check = true)

The gradient ``\nabla`` with respect to `vars` ``= (q_1, \ldots, q_n)``, with scale factors
`h` ``= (h_1, \ldots, h_n)``, all ``1`` unless given.

- **Scalar field** ``f``: the vector
  ```math
  (\nabla f)_i = \frac{1}{h_i} \frac{\partial f}{\partial q_i},
  ```
  `Differential(vars[i])(f) / h[i]`.
- **Vector field** ``v`` with one component per variable: the vector gradient, the matrix
  ```math
  (\nabla v)_{ij} = \frac{1}{h_j} (\partial_j v)_i,
  ```
  where ``\partial_j v`` includes the derivatives of the basis vectors. In Cartesian
  coordinates this is `jacobian(v, vars)`.
- **Complex field:** the real and imaginary parts are differentiated separately.

Components are in the orthonormal basis of the coordinates, which must be right-handed in
the order of `vars`. `Grad{false}`, also built by `Grad(vars)`, gives a lazy term that
[`expand_derivatives`](@ref) expands; `Grad{true}` expands at once. Applied to a
`Vector{Num}` the result is a `Vector{Num}` or `Matrix{Num}` for `E = true` and an `Arr` for
`E = false`; applied to a symbolic expression it is symbolic.

With `∇ = Grad(vars)`, `∇ ⋅ v` is a [`Divergence`](@ref), `∇ × v` a [`Curl`](@ref),
`∇ ⋅ ∇` a [`Laplacian`](@ref) and `v ⋅ ∇` a [`Symbolics.DirectionalDerivative`](@ref), all
with the same scale factors.

# Keywords
- `check = true`: check that `vars` are non-constant symbolic scalars, and that a new `cs`
  passes [`Symbolics.check_coordinate_system`](@ref). `check = false` skips both.
- `scale`: the scale factors, one positive real scalar per variable, of orthogonal
  coordinates of Euclidean space. With scale factors, the variables must be distinct.
  `Grad(vars, cs)` takes them from `cs`.

# Examples
```jldoctest
julia> @variables r θ;

julia> ∇ = Grad([r, θ], Symbolics.Polar())
∇[Polar]

julia> collect(expand_derivatives(∇(r^2 * sin(θ))))
2-element Vector{Num}:
 2r*sin(θ)
  cos(θ)*r
```
"""
struct Grad{E}
    vars::SArgsT
    scale::Union{Nothing, SArgsT}

    function Grad{E}(vars::AbstractVector{T}; check = true, scale = nothing) where {E, T <: Union{Num, SymbolicT}}
        _check_nonempty_vars(vars, "Grad")
        check && _multivariate_der_op_check(vars)
        h = _scale_vector(scale, vars)
        return new{E}(SArgsT(unwrap.(vars)), h)
    end
end

function Grad{E}(vars::Arr{T, 1}; check = true, scale = nothing) where {E, T}
    vars = unwrap(vars)
    return Grad{E}(map(Base.Fix1(getindex, vars), SU.stable_eachindex(vars)); check, scale)
end
Grad{E}(vars::Tuple; check = true, scale = nothing) where {E} = Grad{E}(_tuple_vars(vars, "Grad"); check, scale)

"""
$(TYPEDSIGNATURES)

Alias for `Grad{false}(vars)`.
"""
Grad(vars; check = true, scale = nothing) = Grad{false}(vars; check, scale)

SU.promote_symtype(::Grad, T::SU.TypeT) = T <: AbstractVector ? Matrix{eltype(T)} : Vector{T}
function SU.promote_shape(g::Grad, @nospecialize(sh::SU.ShapeT))
    n = length(g.vars)
    SU.is_array_shape(sh) || return SU.ShapeVecT((1:n,))
    (sh isa SU.ShapeVecT && isone(length(sh))) ||
        throw(ArgumentError(lazy"`Grad` applies to scalars and to vector fields. Got an argument with shape $sh. Use `LinearAlgebra.dot($g, u)` for the divergence."))
    length(only(sh)) == n || throw(_field_length_error(length(only(sh)), n))
    return SU.ShapeVecT((1:n, 1:n))
end

function (g::Grad{false})(x::SymbolicT)
    return STerm(g, SArgsT((x,)); type = SU.promote_symtype(g, symtype(x)), shape = SU.promote_shape(g, SU.shape(x)))
end
(g::Grad{false})(x::Num) = Arr{Num, 1}(g(unwrap(x)))
function (g::Grad{true})(x::SymbolicT)
    # For validation
    SU.promote_shape(g, SU.shape(x))
    SU.is_array_shape(SU.shape(x)) && return _vector_grad(g, _scalarized(x)::Vector{SymbolicT})

    res = SArgsT()
    resize!(res, length(g.vars))
    for i in eachindex(res)
        res[i] = Differential(g.vars[i])(x)
        g.scale === nothing || (res[i] = res[i] / g.scale[i])
    end
    return res
end
(g::Grad{true})(x::Num) = Num.(g(unwrap(x)))
(g::Grad)(x::Number) = g(Num(x))
(g::Grad)(z::Complex) = _complex_out(g(real(z)), g(imag(z)))
(g::Grad{false})(x::Arr{T, 1}) where {T} = Arr{T, 2}(g(unwrap(x)))
(g::Grad{true})(x::Arr{T, 1}) where {T} = T.(g(unwrap(x)))
function (g::Grad{E})(x::AbstractArray) where {E}
    isone(ndims(x)) || throw(ArgumentError(lazy"`Grad` applies to scalars and to vector fields. Got an array with size $(size(x)). Use `LinearAlgebra.dot($g, u)` for the divergence."))
    _has_complex(x) && return _complex_out(g(real.(x)), g(imag.(x)))
    v = _vector_field(g, x)
    return _wrap_out(x, E ? _vector_grad(g, v) : g(SConst(v)))
end

# A complex field is split into its real and imaginary parts, since the scale factors are real
_has_complex(x) = eltype(x) <: Complex || !(eltype(x) <: Real) && any(c -> c isa Complex, x)
_complex_out(re::Union{Num, SymbolicT}, im::Union{Num, SymbolicT}) = Complex{Num}(Num(re), Num(im))
_complex_out(re::AbstractArray, im::AbstractArray) = Complex{Num}.(Num.(collect(re)), Num.(collect(im)))

# The result of an operator applied to the array `arr`: raw symbolic for symbolic elements, else wrapped
_wrap_out(arr, res) = eltype(arr) <: SymbolicT ? res : _wrap(res)
_wrap(res::SymbolicT) = (sh = SU.shape(res); SU.is_array_shape(sh) ? Arr{Num, length(sh)}(res) : Num(res))
_wrap(res::AbstractArray) = Num.(res)

@doc raw"""
    Divergence{E}(vars; check = true, scale = nothing)
    Divergence{E}(vars, cs::OrthogonalCoordinateSystem; check = true)

The divergence ``\nabla \cdot`` with respect to `vars` ``= (q_1, \ldots, q_n)``, with scale
factors `h` and ``H = h_1 h_2 \cdots h_n``.

- **Vector field** ``v`` with one component per variable: the scalar
  ```math
  \nabla \cdot v = \frac{1}{H} \sum_i \frac{\partial}{\partial q_i} \left( \frac{H}{h_i} v_i \right),
  ```
  `sum(Differential(vars[i])(H / h[i] * v[i]) for i in eachindex(vars)) / H`.
- **Matrix field** ``T`` of size ``n \times n``: the tensor divergence over the second index,
  ```math
  (\nabla \cdot T)_i = \sum_j \frac{1}{h_j} (\partial_j T)_{ij},
  ```
  where ``\partial_j T`` includes the derivatives of the basis vectors. So
  ``\nabla \cdot (\nabla v) = \nabla^2 v`` and ``\nabla \cdot (\nabla v)^T = \nabla (\nabla \cdot v)``.
- **Complex field:** the real and imaginary parts are differentiated separately.

`∇ ⋅ v` with a [`Grad`](@ref) `∇` builds it. See [`Grad`](@ref) for `E`, the keywords and
the result types.

# Examples
```jldoctest
julia> @variables r θ;

julia> expand_derivatives(Divergence([r, θ], Symbolics.Polar())([r, 0]))
2
```
"""
struct Divergence{E}
    vars::SArgsT
    scale::Union{Nothing, SArgsT}

    function Divergence{E}(vars::AbstractVector{T}; check = true, scale = nothing) where {E, T <: Union{Num, SymbolicT}}
        _check_nonempty_vars(vars, "Divergence")
        check && _multivariate_der_op_check(vars)
        h = _scale_vector(scale, vars)
        return new{E}(SArgsT(unwrap.(vars)), h)
    end
end

function Divergence{E}(vars::Arr{T, 1}; check = true, scale = nothing) where {E, T}
    vars = unwrap(vars)
    return Divergence{E}(map(Base.Fix1(getindex, vars), SU.stable_eachindex(vars)); check, scale)
end
Divergence{E}(vars::Tuple; check = true, scale = nothing) where {E} = Divergence{E}(_tuple_vars(vars, "Divergence"); check, scale)

"""
$(TYPEDSIGNATURES)

Alias for `Divergence{false}(vars)`.
"""
Divergence(vars; check = true, scale = nothing) = Divergence{false}(vars; check, scale)

SU.promote_symtype(::Divergence, T::SU.TypeT) = T <: AbstractMatrix ? Vector{eltype(T)} : eltype(T)::SU.TypeT
function SU.promote_shape(div::Divergence, @nospecialize(sh::SU.ShapeT))
    if sh isa SU.Unknown
        isone(sh.ndims) || throw(ArgumentError(lazy"`Divergence` requires the argument to be a vector, or a matrix of known size. Got shape $sh."))
        return SU.ShapeVecT()
    end
    sh = sh::SU.ShapeVecT
    n = length(div.vars)
    if length(sh) == 2
        length(sh[1]) == length(sh[2]) == n || throw(DimensionMismatch(lazy"`Divergence` of a matrix requires one row and one column per independent variable. Got shape $sh for $n variables."))
        return SU.ShapeVecT((1:n,))
    end
    isone(length(sh)) || throw(ArgumentError(lazy"`Divergence` requires the argument to be a vector or a matrix. Got shape $sh."))
    length(only(sh)) == n || throw(_field_length_error(length(only(sh)), n))
    return SU.ShapeVecT()
end

(d::Divergence{false})(x::SymbolicT) = STerm(d, SArgsT((x,)); type = SU.promote_symtype(d, symtype(x)), shape = SU.promote_shape(d, SU.shape(x)))
# `sum(Differential(vars[i])(H / h[i] * x[idxs[i]])) / H`, or the plain sum without scale factors
function _div(d::Divergence, x, idxs)
    buffer = SArgsT()
    resize!(buffer, length(d.vars))
    for (i, xidx) in zip(eachindex(buffer), idxs)
        xi = unwrap(x[xidx])
        d.scale === nothing || (xi = _cofactor(d.scale, i) * xi)
        buffer[i] = unwrap(Differential(d.vars[i])(xi))
    end
    res = SU.add_worker(VartypeT, buffer)
    return d.scale === nothing ? res : res / prod(d.scale)
end
function (d::Divergence{true})(x::SymbolicT)
    # For validation
    SU.promote_shape(d, SU.shape(x))
    _is_matrix(x) && return _tensor_div(d, _matrix_components(x))
    x = _scalarized(x)
    return _div(d, x, x isa Vector ? eachindex(x) : SU.stable_eachindex(x))
end
(d::Divergence)(x::Arr{T, 1}) where {T} = T(d(unwrap(x)))
(d::Divergence{false})(x::Arr{T, 2}) where {T} = Arr{T, 1}(d(unwrap(x)))
(d::Divergence{true})(x::Arr{T, 2}) where {T} = T.(d(unwrap(x)))
(d::Divergence)(x::Num) = d(unwrap(x))
(d::Divergence)(x::Number) = d(SConst(x))
function (d::Divergence{E})(arr::AbstractArray) where {E}
    _has_complex(arr) && return _complex_out(d(real.(arr)), d(imag.(arr)))
    # Avoid hashconsing `arr` if the promotion throws
    SU.promote_shape(d, SU.shape(arr))
    if ndims(arr) == 2
        T = SymbolicT[SConst(unwrap(arr[i, j])) for i in axes(arr, 1), j in axes(arr, 2)]
        return _wrap_out(arr, E ? _tensor_div(d, T) : d(SConst(T)))
    end
    # Derivative of a constant is zero
    d.scale === nothing && !any(Base.Fix2(isa, SymbolicT) ∘ unwrap, arr) && return _wrap_out(arr, COMMON_ZERO)
    E || return _wrap_out(arr, d(SConst(arr)))
    # Avoids hashconsing `arr` if `E`
    return _wrap_out(arr, _div(d, arr, eachindex(arr)))
end

_is_matrix(x::SymbolicT) = (sh = SU.shape(x); sh isa SU.ShapeVecT && length(sh) == 2)

# The one-based matrix of the elements of the matrix-shaped `x`
function _matrix_components(x::SymbolicT)
    M = SU.scalarize(x)
    M isa AbstractMatrix || throw(ArgumentError(lazy"Cannot split the matrix field $x into components."))
    return SymbolicT[SConst(unwrap(M[i, j])) for i in axes(M, 1), j in axes(M, 2)]
end

# `∇ ⋅ ∇` with the same coordinates is the `Laplacian`
Base.:∘(d::Divergence{E}, g::Grad{E}) where {E} = _same_coords(d, g) ? Laplacian{E}(g, d) : ComposedFunction(d, g)
(d::Divergence)(g::Grad) = d ∘ g

function LinearAlgebra.dot(g1::Grad{E}, x::Union{Grad, SymbolicT, Num, AbstractArray}) where {E}
    return Divergence{E}(g1.vars; check = false, _coords(g1)...)(x)
end

function LinearAlgebra.cross(g::Grad{E}, x::Union{Grad, SymbolicT, Num, AbstractArray}) where {E}
    if !(2 <= length(g.vars) <= 3)
        throw(DimensionMismatch(lazy"`LinearAlgebra.cross` requires 2 or 3 independent variables. Got $(length(g.vars))."))
    end
    return Curl{E}(g.vars; check = false, _coords(g)...)(x)
end

@doc raw"""
    Laplacian{E}(vars; check = true, scale = nothing)
    Laplacian{E}(vars, cs::OrthogonalCoordinateSystem; check = true)
    Laplacian{E}(grad::Grad{E}, div::Divergence{E}; check = true)

The Laplacian ``\nabla^2 = \nabla \cdot \nabla`` with respect to `vars` ``= (q_1, \ldots, q_n)``,
with scale factors `h` and ``H = h_1 h_2 \cdots h_n``.

- **Scalar field** ``f``:
  ```math
  \nabla^2 f = \frac{1}{H} \sum_i \frac{\partial}{\partial q_i} \left( \frac{H}{h_i^2} \frac{\partial f}{\partial q_i} \right).
  ```
- **Vector field** ``v``: the vector Laplacian ``\nabla^2 v``, which includes the derivatives
  of the basis vectors; in Cartesian coordinates it is the Laplacian of each component. The
  result is one-based. Broadcasting, `lap.(v)`, takes the scalar Laplacian of each component
  instead.
- **Complex field:** the real and imaginary parts are differentiated separately.

`∇ ⋅ ∇` and `Divergence(vars) ∘ Grad(vars)` build it when the variables and scale factors
agree. `D * lap` and `lap * D` compose it with a [`Differential`](@ref) `D`, and `lap^n`
applies it `n` times. The three-argument form needs `grad` and `div` with the same variables
and scale factors; `check = false` skips that check. See [`Grad`](@ref) for `E`, the
keywords and the result types.

# Examples
```jldoctest
julia> @variables r θ;

julia> L = Laplacian([r, θ], Symbolics.Polar());

julia> expand_derivatives(L(r^2))
4

julia> expand_derivatives((L^2)(r^4))
64
```
"""
struct Laplacian{E}
    grad::Grad{E}
    div::Divergence{E}

    function Laplacian{E}(grad::Grad{E}, div::Divergence{E}; check = true) where {E}
        check && !(isequal(grad.vars, div.vars) && isequal(grad.scale, div.scale)) && throw(ArgumentError(lazy"`Laplacian` requires `Grad` and `Divergence` to have identical ordered variables and scale factors. Got [$(_list(grad.vars))] with scale factors $(_scale_text(grad.scale)) and [$(_list(div.vars))] with scale factors $(_scale_text(div.scale))."))
        return new{E}(grad, div)
    end
end

Laplacian{E}(vars; check = true, scale = nothing) where {E} = Laplacian{E}(Grad{E}(vars; check, scale), Divergence{E}(vars; check, scale); check = false)
Laplacian(vars; check = true, scale = nothing) = Laplacian{false}(vars; check, scale)

SU.promote_symtype(lap::Laplacian, T::SU.TypeT) = SU.promote_symtype(lap.div, SU.promote_symtype(lap.grad, T))
SU.promote_shape(lap::Laplacian, @nospecialize(sh::SU.ShapeT)) = SU.promote_shape(lap.div, SU.promote_shape(lap.grad, sh))

function (lap::Laplacian{E})(x::SymbolicT) where {E}
    shape = SU.shape(x)
    if SU.is_array_shape(shape)
        (shape isa SU.ShapeVecT && isone(length(shape))) ||
            throw(ArgumentError(lazy"`Laplacian` of an array field requires a vector field of known length. Got shape $shape."))
        if !E && lap.grad.scale !== nothing
            # the vector Laplacian in curvilinear coordinates is not componentwise, so it stays a
            # single lazy term and is expanded by `expand_derivatives`
            n = length(only(shape))
            n == length(lap.grad.vars) || throw(_field_length_error(n, length(lap.grad.vars)))
            return STerm(lap, SArgsT((x,)); type = symtype(x), shape = SU.ShapeVecT((1:n,)))
        end
        components = _vector_laplacian(lap, _scalarized(x)::Vector{SymbolicT})
        return E ? components : SConst(components)
    end
    E && return lap.div(lap.grad(x))
    return STerm(lap, SArgsT((x,)); type = SU.promote_symtype(lap, symtype(x)), shape = SU.promote_shape(lap, shape))
end
(lap::Laplacian)(x::Num) = Num(lap(unwrap(x)))
(lap::Laplacian)(x::Number) = lap(Num(x))
(lap::Laplacian)(x::Complex) = _complex_out(lap(real(x)), lap(imag(x)))
(lap::Laplacian{false})(x::Arr{T, 1}) where {T} = Arr{T, 1}(lap(unwrap(x)))
(lap::Laplacian{true})(x::Arr{T, 1}) where {T} = T.(lap(unwrap(x)))
function (lap::Laplacian{E})(x::AbstractArray) where {E}
    isone(ndims(x)) || throw(ArgumentError(lazy"`Laplacian` of an array field requires a vector field. Got an array with size $(size(x))."))
    length(x) == length(lap.grad.vars) || throw(_field_length_error(length(x), length(lap.grad.vars)))
    # iterating a `UnitRange` gives a one-based result whatever the axes of `x`
    lap.grad.scale === nothing && return [lap(x[i]) for i in firstindex(x):lastindex(x)]
    xs = [x[i] for i in firstindex(x):lastindex(x)]
    _has_complex(xs) && return _complex_out(lap(real.(xs)), lap(imag.(xs)))
    v = SymbolicT[SConst(unwrap(xi)) for xi in xs]
    return _wrap_out(x, E ? _vector_laplacian(lap, v) : lap(SConst(v)))
end

# `Laplacian` is not a `Function`, so it needs its own methods to be applied by `derivative`
derivative(lap::Laplacian, var::Union{SymbolicT, Num}; kwargs...) = derivative(lap(var), var; kwargs...)
derivative(::Laplacian, x::Any; kwargs...) = throw(TypeError(:derivative, "2nd argument", Union{Num, SymbolicT}, x))

# dh[k, i] = ∂ₖhᵢ
# (the diagonal ∂ᵢhᵢ is not used)
_dh(vars::SArgsT, h::SArgsT) = SymbolicT[k == i ? COMMON_ZERO : expand_derivatives(Differential(vars[k])(h[i])) for k in eachindex(vars), i in eachindex(h)]

# Components of ∂ⱼv including the derivatives of the unit vectors: ∂ⱼêᵢ = êⱼ ∂ᵢhⱼ / hᵢ (i ≠ j), ∂ⱼêⱼ = -Σₖ êₖ ∂ₖhⱼ / hₖ
function _dvec(vars::SArgsT, h::SArgsT, dh::Matrix{SymbolicT}, j::Int, v::Vector{SymbolicT})
    return SymbolicT[Differential(vars[j])(v[k]) + (k == j ? sum(v[i] * dh[i, j] / h[i] for i in eachindex(v) if i != j; init = COMMON_ZERO) : -v[j] * dh[k, j] / h[k]) for k in eachindex(v)]
end

_scaled(c::SymbolicT, v::Vector{SymbolicT}) = SymbolicT[c * x for x in v]

# ∇²v = Σⱼ ∂ⱼ((H / hⱼ²) ∂ⱼv) / H has no mixed partial derivatives, unlike ∇(∇ ⋅ v) - ∇ × (∇ × v).
# Without scale factors it is the componentwise Laplacian.
function _vector_laplacian(lap::Laplacian, v::Vector{SymbolicT})
    vars, h = lap.grad.vars, lap.grad.scale
    length(v) == length(vars) || throw(_field_length_error(length(v), length(vars)))
    h === nothing && return map(lap, v)
    dh = _dh(vars, h)
    res = sum(_dvec(vars, h, dh, j, _scaled(_hdiv(h, _cofactor(h, j), j), _dvec(vars, h, dh, j, v))) for j in eachindex(vars))
    H = prod(h)
    return SymbolicT[x / H for x in res]
end

# (v ⋅ ∇)w = Σⱼ (vⱼ / hⱼ) ∂ⱼw
function _advection(vars::SArgsT, h::SArgsT, v::Vector{SymbolicT}, w::Vector{SymbolicT})
    dh = _dh(vars, h)
    return sum(_scaled(_hdiv(h, v[j], j), _dvec(vars, h, dh, j, w)) for j in eachindex(vars))
end

function _vector_field(g::Grad, v::AbstractVector)
    sv = SU.scalarize(v)
    length(sv) == length(g.vars) || throw(_field_length_error(length(sv), length(g.vars)))
    vs = Vector{SymbolicT}(undef, length(g.vars))
    vs .= unwrap.(sv)
    return vs
end

# (∇v)ᵢⱼ = (∂ⱼv)ᵢ / hⱼ, the Jacobian `jacobian(v, vars)` without scale factors
function _vector_grad(g::Grad, v::Vector{SymbolicT})
    vars, h = g.vars, g.scale
    n = length(vars)
    length(v) == n || throw(_field_length_error(length(v), n))
    res = Matrix{SymbolicT}(undef, n, n)
    dh = h === nothing ? nothing : _dh(vars, h)
    for j in 1:n
        col = h === nothing ? SymbolicT[Differential(vars[j])(vi) for vi in v] : _dvec(vars, h, dh, j, v)
        for i in 1:n
            res[i, j] = _hdiv(h, col[i], j)
        end
    end
    return res
end

# (∇ ⋅ T)ᵢ = Σⱼ (∂ⱼT)ᵢⱼ / hⱼ, contracting the second index, so that ∇ ⋅ (∇v) = ∇²v:
# (1/H) Σⱼ ∂ⱼ((H/hⱼ) Tᵢⱼ) + Σ_{k≠i} (Tₖᵢ ∂ₖhᵢ - Tₖₖ ∂ᵢhₖ) / (hᵢhₖ)
function _tensor_div(d::Divergence, T::Matrix{SymbolicT})
    vars, h = d.vars, d.scale
    n = length(vars)
    res = Vector{SymbolicT}(undef, n)
    dh = h === nothing ? nothing : _dh(vars, h)
    for i in 1:n
        res[i] = _div(d, view(T, i, :), 1:n)
        h === nothing && continue
        terms = SArgsT((res[i],))
        for k in 1:n
            k == i && continue
            SU._iszero(dh[k, i]) || push!(terms, T[k, i] * dh[k, i] / (h[i] * h[k]))
            SU._iszero(dh[i, k]) || push!(terms, -T[k, k] * dh[i, k] / (h[i] * h[k]))
        end
        res[i] = SU.add_worker(VartypeT, terms)
    end
    return res
end

@doc raw"""
    Curl{E}(vars; check = true, scale = nothing)
    Curl{E}(vars, cs::OrthogonalCoordinateSystem; check = true)

The curl ``\nabla \times`` with respect to two or three variables `vars` ``= (q_1, \ldots)``,
with scale factors `h`.

- **3-vector field** ``v``: the vector with
  ```math
  (\nabla \times v)_1 = \frac{1}{h_2 h_3} \left( \frac{\partial (h_3 v_3)}{\partial q_2} - \frac{\partial (h_2 v_2)}{\partial q_3} \right)
  ```
  and the other components cyclically, `(D(vars[2])(h[3] * v[3]) - D(vars[3])(h[2] * v[2])) / (h[2] * h[3])`
  with `D = Differential`.
- **2-vector field** ``v``: the scalar curl
  ```math
  \nabla \times v = \frac{1}{h_1 h_2} \left( \frac{\partial (h_2 v_2)}{\partial q_1} - \frac{\partial (h_1 v_1)}{\partial q_2} \right).
  ```
- **Complex field:** the real and imaginary parts are differentiated separately.

The basis must be right-handed in the order of `vars`; swapping two variables changes the
sign. `∇ × v` with a [`Grad`](@ref) `∇` builds it. `Curl(vars) ∘ Grad(vars)`, and in three
dimensions `Divergence(vars) ∘ Curl(vars)`, are zero when the variables and scale factors
agree. Applying the operators one after the other, as in `Curl(vars)(Grad(vars)(f))`, can
leave mixed partial derivatives that do not cancel. See [`Grad`](@ref) for `E`, the keywords
and the result types.

# Examples
```jldoctest
julia> @variables x y z;

julia> collect(expand_derivatives(Curl([x, y, z])([-y, x, 0])))
3-element Vector{Num}:
 0
 0
 2

julia> expand_derivatives(Curl([x, y])([-y, x]))
2
```
"""
# `vars` is a tuple: there are always 2 or 3 of them, and the result type of `(::Curl)(x)`
# depends on `N` for wrapped or non-symbolic `x`. Building a `Curl` from a vector of
# variables is then type-unstable, but applying it is type-stable.
struct Curl{E, N}
    vars::NTuple{N, SymbolicT}
    scale::Union{Nothing, SArgsT}

    function Curl{E, N}(vars::NTuple{N, SymbolicT}; check = true, scale = nothing) where {E, N}
        2 <= N <= 3 || throw(ArgumentError(lazy"`Curl` is only defined for 2 or 3 independent variables. Got $N."))
        check && _multivariate_der_op_check(vars)
        h = _scale_vector(scale, vars)
        return new{E, N}(vars, h)
    end

    function Curl{E}(vars::AbstractVector{T}; check = true, scale = nothing) where {E, T <: Union{Num, SymbolicT}}
        2 <= length(vars) <= 3 || throw(ArgumentError(lazy"`Curl` is only defined for 2 or 3 independent variables. Got $(length(vars))."))
        if length(vars) == 2
            return Curl{E, 2}((unwrap(vars[1]), unwrap(vars[2])); check, scale)
        else
            return Curl{E, 3}((unwrap(vars[1]), unwrap(vars[2]), unwrap(vars[3])); check, scale)
        end
    end
end

Curl{E}(vars::NTuple{N, SymbolicT}; check = true, scale = nothing) where {E, N} = Curl{E, N}(vars; check, scale)
Curl{E}(vars::Tuple; check = true, scale = nothing) where {E} = Curl{E}(_tuple_vars(vars, "Curl"); check, scale)

function Curl{E}(vars::Arr{T, 1}; check = true, scale = nothing) where {E, T}
    vars = unwrap(vars)
    return Curl{E}(map(Base.Fix1(getindex, vars), SU.stable_eachindex(vars)); check, scale)
end

"""
$(TYPEDSIGNATURES)

Alias for `Curl{false}(vars)`.
"""
Curl(vars; check = true, scale = nothing) = Curl{false}(vars; check, scale)

function _curl(c::Curl{E, N}, x1, x2, x3) where {E, N}
    h = c.scale
    d1 = Differential(c.vars[1])
    d2 = Differential(c.vars[2])
    c3 = unwrap(_hdiv(h, d1(_hmul(h, 2, x2)) - d2(_hmul(h, 1, x1)), 1, 2))
    N == 2 && return c3
    d3 = Differential(c.vars[3])
    res = SArgsT()
    resize!(res, 3)
    res[1] = unwrap(_hdiv(h, d2(_hmul(h, 3, x3)) - d3(_hmul(h, 2, x2)), 2, 3))
    res[2] = unwrap(_hdiv(h, d3(_hmul(h, 1, x1)) - d1(_hmul(h, 3, x3)), 3, 1))
    res[3] = c3
    return res
end

SU.promote_symtype(::Curl{E, 2}, T::SU.TypeT) where {E} = eltype(T)::SU.TypeT
SU.promote_symtype(::Curl{E, 3}, T::SU.TypeT) where {E} = T

function SU.promote_shape(c::Curl{E, 2}, @nospecialize(sh::SU.ShapeT)) where {E}
    if sh isa SU.Unknown
        sh.ndims == 1 || throw(ArgumentError(lazy"`Curl` is only defined on vector arguments. Got shape $sh."))
        return SU.ShapeVecT()
    end
    sh = sh::SU.ShapeVecT
    length(sh) == 1 || throw(ArgumentError(lazy"`Curl` is only defined on vector arguments. Got shape $sh."))
    length(sh[1]) == 2 || throw(_field_length_error(length(sh[1]), 2))
    return SU.ShapeVecT()
end
function SU.promote_shape(c::Curl{E, 3}, @nospecialize(sh::SU.ShapeT)) where {E}
    if sh isa SU.Unknown
        sh.ndims == 1 || throw(ArgumentError(lazy"`Curl` is only defined on vector arguments. Got shape $sh."))
        return SU.ShapeVecT((1:3,))
    end
    sh = sh::SU.ShapeVecT
    length(sh) == 1 || throw(ArgumentError(lazy"`Curl` is only defined on vector arguments. Got shape $sh."))
    length(sh[1]) == 3 || throw(_field_length_error(length(sh[1]), 3))
    return SU.ShapeVecT((1:3,))
end

function (c::Curl{false})(x::SymbolicT)
    return STerm(c, SArgsT((x,)); type = SU.promote_symtype(c, symtype(x)), shape = SU.promote_shape(c, SU.shape(x)))
end
function (c::Curl{true, N})(x::SymbolicT) where {N}
    SU.promote_shape(c, SU.shape(x))
    x = _scalarized(x)
    return _curl(c, x[1], x[2], N == 3 ? x[3] : nothing)
end
(c::Curl{false, 2})(x::Arr{T, 1}) where {T} = T(c(unwrap(x)))
(c::Curl{false, 3})(x::Arr{T, 1}) where {T} = Arr{T, 1}(c(unwrap(x)))
(c::Curl{true, 2})(x::Arr{T, 1}) where {T} = T(c(unwrap(x)))
(c::Curl{true, 3})(x::Arr{T, 1}) where {T} = T.(c(unwrap(x)))
(c::Curl)(x::Num) = c(unwrap(x))
(c::Curl)(x::Number) = c(SConst(x))

# Compose them for `∇ × ∇` and `∇ ⋅ (∇ ×)`
(c::Curl)(g::Grad) = c ∘ g
(d::Divergence)(c::Curl) = d ∘ c

const CURL_ZERO_3VEC = SConst(fill(COMMON_ZERO, 3))
function (c::Curl{E, N})(arr::AbstractVector) where {E, N}
    _has_complex(arr) && return _complex_out(c(real.(arr)), c(imag.(arr)))
    # Avoid hashconsing `arr` if the promotion throws
    SU.promote_shape(c, SU.shape(arr))
    if c.scale === nothing && !any(Base.Fix2(isa, SymbolicT) ∘ unwrap, arr)
        N == 2 && return _wrap_out(arr, COMMON_ZERO)
        return _wrap_out(arr, E ? SArgsT((COMMON_ZERO, COMMON_ZERO, COMMON_ZERO)) : CURL_ZERO_3VEC)
    end
    E || return _wrap_out(arr, c(SConst(arr)))
    return _wrap_out(arr, _curl(c, unwrap(arr[1]), unwrap(arr[2]), N == 3 ? unwrap(arr[3]) : nothing))
end

@doc raw"""
    v ⋅ ∇
    DirectionalDerivative(v, ∇::Grad)

The directional derivative ``v \cdot \nabla`` along the real vector `v`, with the variables
`vars` ``= (q_1, \ldots, q_n)`` and scale factors `h` of `∇`. `v` has one component per
variable, in the orthonormal basis.

- **Scalar field** ``f``:
  ```math
  (v \cdot \nabla) f = \sum_i \frac{v_i}{h_i} \frac{\partial f}{\partial q_i},
  ```
  `sum(v[i] * Differential(vars[i])(f) / h[i] for i in eachindex(vars))`.
- **Vector field** ``w``: the advective derivative ``(v \cdot \nabla) w``, which includes the
  derivatives of the basis vectors. Broadcasting over `w` differentiates each component
  instead.

A complex `v` throws an `ArgumentError`. See [`Grad`](@ref) for `E` and the result types.

# Examples
```jldoctest
julia> using LinearAlgebra

julia> @variables r θ;

julia> ∇ = Grad([r, θ], Symbolics.Polar());

julia> expand_derivatives(([1, 0] ⋅ ∇)(r^2))
2r

julia> collect(expand_derivatives(([0, 1] ⋅ ∇)([1, 0])))
2-element Vector{Num}:
     0
 1 / r
```
"""
struct DirectionalDerivative{E}
    v::SArgsT
    grad::Grad{E}

    function DirectionalDerivative{E}(v::SArgsT, grad::Grad{E}) where {E}
        length(v) == length(grad.vars) || throw(DimensionMismatch(lazy"`v ⋅ ∇` requires the vector to have as many components as `Grad` has variables. Got $(length(v)) and $(length(grad.vars))."))
        return new{E}(v, grad)
    end
end

function DirectionalDerivative(v::AbstractVector, g::Grad{E}) where {E}
    length(v) == length(g.vars) || throw(DimensionMismatch(lazy"`v ⋅ ∇` requires the vector to have as many components as `Grad` has variables. Got $(length(v)) and $(length(g.vars))."))
    _has_complex(v) && throw(ArgumentError(lazy"`v ⋅ ∇` requires a real vector field `v`. Got $v."))
    return DirectionalDerivative{E}(SArgsT(_vector_field(g, v)), g)
end

LinearAlgebra.dot(v::AbstractVector, g::Grad) = DirectionalDerivative(v, g)
function LinearAlgebra.dot(v::SymbolicT, g::Grad)
    vs = _scalarized(v)
    vs isa AbstractVector || throw(ArgumentError(lazy"`v ⋅ ∇` requires a vector `v` of known length. Got $v."))
    return DirectionalDerivative(vs, g)
end

SU.promote_symtype(::DirectionalDerivative, T::SU.TypeT) = T
function SU.promote_shape(dd::DirectionalDerivative, @nospecialize(sh::SU.ShapeT))
    SU.is_array_shape(sh) || return SU.ShapeVecT()
    n = length(dd.v)
    (sh isa SU.ShapeVecT && isone(length(sh))) ||
        throw(ArgumentError(lazy"`v ⋅ ∇` applies to scalars and to vector fields. Got an argument with shape $sh."))
    length(only(sh)) == n || throw(_field_length_error(length(only(sh)), n))
    return SU.ShapeVecT((1:n,))
end

# Σᵢ vᵢ ∂ᵢf / hᵢ
function _directional(dd::DirectionalDerivative, f::SymbolicT)
    g = dd.grad
    buffer = SArgsT()
    for i in eachindex(g.vars)
        push!(buffer, _hdiv(g.scale, dd.v[i] * Differential(g.vars[i])(f), i))
    end
    return SU.add_worker(VartypeT, buffer)
end

function _directional(dd::DirectionalDerivative, w::Vector{SymbolicT})
    g = dd.grad
    g.scale === nothing && return SymbolicT[_directional(dd, wi) for wi in w]
    return _advection(g.vars, g.scale, collect(dd.v), w)
end

function (dd::DirectionalDerivative{false})(x::SymbolicT)
    return STerm(dd, SArgsT((x,)); type = SU.promote_symtype(dd, symtype(x)), shape = SU.promote_shape(dd, SU.shape(x)))
end
function (dd::DirectionalDerivative{true})(x::SymbolicT)
    # For validation
    SU.promote_shape(dd, SU.shape(x))
    SU.is_array_shape(SU.shape(x)) || return _directional(dd, x)
    return _directional(dd, _scalarized(x)::Vector{SymbolicT})
end
(dd::DirectionalDerivative)(x::Num) = Num(dd(unwrap(x)))
(dd::DirectionalDerivative)(x::Number) = dd(Num(x))
(dd::DirectionalDerivative)(z::Complex) = _complex_out(dd(real(z)), dd(imag(z)))
(dd::DirectionalDerivative{false})(x::Arr{T, 1}) where {T} = Arr{T, 1}(dd(unwrap(x)))
(dd::DirectionalDerivative{true})(x::Arr{T, 1}) where {T} = T.(dd(unwrap(x)))
function (dd::DirectionalDerivative{E})(w::AbstractArray) where {E}
    isone(ndims(w)) || throw(ArgumentError(lazy"`v ⋅ ∇` applies to scalars and to vector fields. Got an array with size $(size(w))."))
    _has_complex(w) && return _complex_out(dd(real.(w)), dd(imag.(w)))
    ws = _vector_field(dd.grad, w)
    return _wrap_out(w, E ? _directional(dd, ws) : dd(SConst(ws)))
end
Base.broadcastable(dd::DirectionalDerivative) = Ref(dd)

"""
    ZeroVectorOperator(outer, inner)

The composition of [`Curl`](@ref) with [`Grad`](@ref), or of [`Divergence`](@ref) with `Curl`,
over the same variables and scale factors, which vanishes. Its application checks the
argument like `outer ∘ inner` would, and returns zero of the shape of that result.
"""
struct ZeroVectorOperator{O, I}
    outer::O
    inner::I
end

_arg_shape(x::AbstractArray) = SU.shape(x)
_arg_shape(x::Complex) = _arg_shape(real(x))
_arg_shape(x) = SU.shape(unwrap(x))

function (z::ZeroVectorOperator)(x)
    sh = SU.promote_shape(z.outer, SU.promote_shape(z.inner, _arg_shape(x)))
    z0 = if x isa SymbolicT || x isa AbstractArray && eltype(x) <: SymbolicT
        COMMON_ZERO
    elseif x isa Complex || x isa AbstractArray && _has_complex(x)
        Complex{Num}(0, 0)
    else
        Num(0)
    end
    return SU.is_array_shape(sh) ? fill(z0, length(only(sh))) : z0
end

Base.:(==)(a::ZeroVectorOperator, b::ZeroVectorOperator) = a.outer == b.outer && a.inner == b.inner
Base.hash(a::ZeroVectorOperator, u::UInt) = hash(a.inner, hash(a.outer, u ⊻ (0x6b1d4e8a3f09c521 % UInt)))
Base.show(io::IO, z::ZeroVectorOperator) = print(io, z.outer, " ∘ ", z.inner)

function _same_coords(a, b)
    length(a.vars) == length(b.vars) || return false
    all(isequal(p, q) for (p, q) in zip(a.vars, b.vars)) || return false
    return isequal(_scale_of(a), _scale_of(b))
end
_compose_zero(outer, inner) = _same_coords(outer, inner) ? ZeroVectorOperator(outer, inner) : ComposedFunction(outer, inner)
Base.:∘(c::Curl{E}, g::Grad{E}) where {E} = _compose_zero(c, g)
Base.:∘(d::Divergence{E}, c::Curl{E, 3}) where {E} = _compose_zero(d, c)
LinearAlgebra.dot(g::Grad{E}, c::Curl{E}) where {E} = Divergence{E}(g.vars; check = false, _coords(g)...)(c)

for Op in (:Grad, :Divergence, :Curl, :Laplacian)
    # the variables are checked before `scale_factors` is called on them
    @eval $Op{E}(vars, cs::CoordinateSystem; check = true) where {E} = (check && _multivariate_der_op_check(vars); $Op{E}(vars; check, scale = _system_scale(cs, vars; check)))
    @eval $Op(vars, cs::CoordinateSystem; check = true) = $Op{false}(vars, cs; check)
end

const LazyVectorOperator = Union{Grad{false}, Divergence{false}, Curl{false}, Laplacian{false}, DirectionalDerivative{false}}

# The scale factors of a vector operator
_scale_of(op::Laplacian) = op.grad.scale
_scale_of(op::DirectionalDerivative) = op.grad.scale
_scale_of(op::Union{Grad, Divergence, Curl}) = op.scale

# The coefficients of a vector operator, its scale factors and the field `v` of `v ⋅ ∇`, through
# which it can depend on more variables than its argument does
_coefficients(op) = (h = _scale_of(op); h === nothing ? () : h)
_coefficients(dd::DirectionalDerivative) = (h = _scale_of(dd); h === nothing ? dd.v : [dd.v; h])

# `true` if `x` occurs in the coefficients of a lazy vector operator inside `expr`
function _occurs_in_coefficients(x::SymbolicT, expr::SymbolicT)
    return SU.query(expr) do t
        iscall(t) && operation(t) isa LazyVectorOperator || return false
        return any(hi -> SU.query(isequal(x), hi), _coefficients(operation(t)))
    end
end

# Adds the variables in the coefficients of the lazy vector operators in `ex` to `vs`
function _coefficient_variables!(vs, ex)
    ex isa SymbolicT && iscall(ex) || return vs
    f = operation(ex)
    f isa LazyVectorOperator && foreach(hi -> SU.search_variables!(vs, hi), _coefficients(f))
    foreach(a -> _coefficient_variables!(vs, a), arguments(ex))
    return vs
end

# Substitution reaches the scale factors, e.g. a parameter of the coordinate system
for Op in (:Grad, :Divergence, :Curl)
    @eval function (s::SymbolicUtils.Substituter)(op::$Op{E}) where {E}
        op.scale === nothing && return op
        return $Op{E}(collect(op.vars); check = false, scale = map(s, op.scale))
    end
end
(s::SymbolicUtils.Substituter)(lap::Laplacian{E}) where {E} = Laplacian{E}(s(lap.grad), s(lap.div); check = false)
(s::SymbolicUtils.Substituter)(dd::DirectionalDerivative{E}) where {E} =
    DirectionalDerivative{E}(SArgsT([SConst(unwrap(s(vi))) for vi in dd.v]), s(dd.grad))

_expanded_der_op(g::Grad{false}) = Grad{true}(g.vars; check = false, _coords(g)...)
_expanded_der_op(d::Divergence{false}) = Divergence{true}(d.vars; check = false, _coords(d)...)
_expanded_der_op(c::Curl{false}) = Curl{true}(c.vars; check = false, _coords(c)...)
_expanded_der_op(l::Laplacian{false}) = Laplacian{true}(_expanded_der_op(l.grad), _expanded_der_op(l.div); check = false)
_expanded_der_op(dd::DirectionalDerivative{false}) = DirectionalDerivative{true}(dd.v, _expanded_der_op(dd.grad))

# The eager operators index their argument, so a vector field of known length is split into its
# components here. Scalars and fields of unknown length are returned unchanged.
function _scalarized(arg::SymbolicT)
    shape = SU.shape(arg)
    (shape isa SU.ShapeVecT && isone(length(shape))) || return arg
    return _components(arg, 1:length(only(shape)))
end

# The components of the vector field `arg` at the one-based `positions`, with operands paired by
# position since their axes may differ. Sums, products with a single array factor and divisions of an
# array by a scalar are split operand by operand down to a leaf: an array for which `_is_elementwise`
# holds, indexed from its own first index, or an array that `scalarize` can split. A slice of an
# elementwise array is scalarized if it is complete and indexing it is correct, and otherwise is
# indexed through the array it slices. Anything else would leave an array expression for
# differentiation or select the wrong elements, so it is an error. A slice of such a sum, product or
# quotient is split through its parent if `_splits_through` holds for the parent; otherwise the slice
# itself is a leaf.
function _components(arg::SymbolicT, positions)
    _is_array(arg) || return fill(arg, length(positions))
    if iscall(arg)
        f = operation(arg)
        operands = arguments(arg)
        if f === (+) || f === (*) && count(_is_array, operands) == 1
            parts = [_components(operand, positions) for operand in operands]
            buffer = SymbolicT[]
            for k in eachindex(positions)
                terms = SArgsT()
                for part in parts
                    push!(terms, part[k])
                end
                push!(buffer, f === (+) ? SU.add_worker(VartypeT, terms) : SU.mul_worker(VartypeT, terms))
            end
            return buffer
        elseif f === (/) && !_is_array(operands[2])
            return SymbolicT[c / operands[2] for c in _components(operands[1], positions)]
        elseif f === getindex && length(operands) == 2 && _splits_through(operands[1])
            # scalarizing a slice of a computed vector leaves the whole vector in each element
            idxs = unwrap_const(operands[2])
            offset = first(only(SU.shape(operands[1]))) - 1
            selected = idxs isa Colon ? positions : (idxs .- offset)[positions]
            return _components(operands[1], selected)
        end
    end
    shape = SU.shape(arg)
    known = shape isa SU.ShapeVecT && isone(length(shape))
    sliced = known && _is_slice(arg) && _is_elementwise(arguments(arg)[1])
    # a slice of unknown shape cannot be indexed from its first index
    if _is_indexable_leaf(arg) || known && !sliced && _is_elementwise(arg)
        offset = known ? first(only(shape)) - 1 : 0
        return SymbolicT[arg[k + offset] for k in positions]
    end
    # `scalarize` caches the elements of a complete slice, but gets them by indexing the slice
    if known && (!sliced || positions == 1:length(only(shape))) && !_has_misindexed_slice(arg)
        scalarized = SU.scalarize(arg)
        # indexing the concrete vector allocates less than a view of an untyped one
        scalarized isa Vector{SymbolicT} && return scalarized[positions]
        scalarized isa AbstractVector && return SymbolicT[c isa SymbolicT ? c : SConst(c) for c in view(scalarized, positions)]
    end
    sliced && return _slice_components(arg, positions)
    throw(ArgumentError(lazy"Cannot split the vector field $arg into components."))
end

_is_array(x::SymbolicT) = SU.is_array_shape(SU.shape(x))
_is_arithmetic(x::SymbolicT) = iscall(x) && operation(x) in (+, *, /)
_is_range_index(index) = unwrap_const(index) isa Union{Colon, AbstractRange}
_is_slice(x::SymbolicT) =
    iscall(x) && operation(x) === getindex && any(_is_range_index, Iterators.drop(arguments(x), 1))

# The elements of the vector `slice` at the one-based `positions`, indexed from the unsliced array
function _slice_components(slice::SymbolicT, positions)
    array, indices = _unnest_slice(slice)
    d = findfirst(_is_range_index, indices)::Int
    axis = indices[d] isa Colon ? SU.shape(array)[d] : indices[d]
    return SymbolicT[(indices[d] = axis[p]; array[indices...]) for p in positions]
end

# The unsliced array under the slice `x` and the index into each of its dimensions, composed through
# the slices which a symbolic index leaves nested
function _unnest_slice(x::SymbolicT)
    parent, args... = arguments(x)
    indices = Any[unwrap_const(arg) for arg in args]
    _is_slice(parent) || return parent, indices
    array, parent_indices = _unnest_slice(parent)
    sliced = 0
    for (d, index) in enumerate(parent_indices)
        _is_range_index(index) || continue
        outer = indices[sliced += 1]
        # `:` keeps the axis of the parent, while a range is indexed from one
        parent_indices[d] = outer isa Colon ? index : index isa Colon ? outer :
            outer isa Union{Int, AbstractRange} ? index[outer] : SConst(index)[outer]
    end
    return array, parent_indices
end

# Whether `x` contains a slice whose own indexing may select other elements than it was sliced to.
# SymbolicUtils can lose the range of a slice that is sliced again, and mistranslates the indices of
# offset axes unless the slice has a range for them.
function _has_misindexed_slice(x::SymbolicT)
    # the arguments of a called function or lazy operator are not indexed with its elements
    iscall(x) && !_is_indexable_leaf(x) || return false
    if _is_slice(x)
        args = arguments(x)
        # the indices of `array` start after `skip`; composing those of a nested slice allocates
        array, indices, skip = _is_slice(args[1]) ? (_unnest_slice(x)..., 0) : (args[1], args, 1)
        @match x begin
            BSImpl.ArrayOp(; output_idx, ranges) => begin
                sliced = 0
                for d in 1:(length(indices) - skip)
                    index = unwrap_const(indices[d + skip])
                    index isa Union{Colon, AbstractRange} || continue
                    sliced += 1
                    _selects(get(ranges, output_idx[sliced], nothing), index, array, d) || return true
                end
            end
            _ => nothing
        end
        return _has_misindexed_slice(array)
    end
    for a in arguments(x)
        _is_array(a) && _has_misindexed_slice(a) && return true
    end
    return false
end

# Whether a slice with `range` for dimension `d` of `array` selects the elements at `index`
_selects(range::StepRange{Int, Int}, index, array::SymbolicT, d::Int) = range == index
function _selects(::Nothing, index, array::SymbolicT, d::Int)
    shape = SU.shape(array)
    # without a range, position `k` reaches the element at `k - first_index + 1`
    first_index = shape isa SU.ShapeVecT ? first(shape[d]) : 1
    return index isa Colon ? first_index == 1 : index == (1:length(index)) .+ (1 - first_index)
end

# Whether `_components` splits a slice of `x` through `x`
function _splits_through(x::SymbolicT)
    shape = SU.shape(x)
    return _is_arithmetic(x) && shape isa SU.ShapeVecT && isone(length(shape)) && _splits_by_component(x)
end

# Whether indexing `x` gives one of its elements without building the others: a variable, a constant,
# an array literal, a called function, a lazy vector operator or a slice of one of these.
function _is_elementwise(x::SymbolicT)
    (!iscall(x) || _is_indexable_leaf(x)) && return true
    f = operation(x)
    return f === SU.array_literal || f === getindex && _is_elementwise(arguments(x)[1])
end

# Whether `_components` can split `x` without reaching a computed array such as a matrix product,
# which it would have to expand in full, or could not split at all.
function _splits_by_component(x::SymbolicT)
    (!_is_array(x) || _is_elementwise(x)) && return true
    f = operation(x)
    operands = arguments(x)
    f === (+) && return all(_splits_by_component, operands)
    f === (*) && return count(_is_array, operands) == 1 && all(_splits_by_component, operands)
    f === (/) && return !_is_array(operands[2]) && _splits_by_component(operands[1])
    return f === getindex && length(operands) == 2 && _splits_through(operands[1])
end

function _is_indexable_leaf(x::SymbolicT)
    @match x begin
        BSImpl.Sym(;) => true
        BSImpl.Term(; f) && if f isa SymbolicT || f isa LazyVectorOperator end => true
        _ => false
    end
end

"""
$(TYPEDSIGNATURES)

Expand the lazy vector differential operator `op` applied to `arg` by applying
its `E = true` variant and expanding the `Differential`s this produces. Array
results, such as the gradient of a scalar, the vector gradient (a matrix) or the
divergence of a matrix (a vector), are wrapped as an `array_literal` so that the
expansion stays a single `SymbolicT`. `expand_derivatives` simplifies the result.
"""
function executediff(op::LazyVectorOperator, arg::SymbolicT; throw_no_derivative = false)
    res = _expanded_der_op(op)(arg)
    res isa AbstractArray || return expand_derivatives(res; throw_no_derivative)
    for i in eachindex(res)
        res[i] = expand_derivatives(res[i]; throw_no_derivative)
    end
    return SConst(res)
end
executediff(op::LazyVectorOperator, arg::Num; kw...) = executediff(op, unwrap(arg); kw...)
executediff(op::LazyVectorOperator, arg::Number; kw...) = executediff(op, SConst(arg); kw...)

# `ex` with its lazy vector operators expanded and other derivatives unchanged
function _expand_lazy_vector_ops(ex::SymbolicT)
    recursive_hasoperator(LazyVectorOperator, ex) || return ex
    iscall(ex) || return ex
    f = operation(ex)
    f isa LazyVectorOperator && return executediff(f, _expand_lazy_vector_ops(arguments(ex)[1]))
    newargs = SArgsT()
    for a in arguments(ex)
        push!(newargs, _expand_lazy_vector_ops(a))
    end
    return maketerm(SymbolicT, f, newargs, nothing; type = symtype(ex))
end
_expand_lazy_vector_ops(ex) = ex

@doc raw"""
    is_vector_operator(t)

Return `true` if the top-level operation of `t` is a lazy (`E = false`) [`Grad`](@ref),
[`Divergence`](@ref), [`Curl`](@ref), [`Laplacian`](@ref) or
[`Symbolics.DirectionalDerivative`](@ref). `Num` is unwrapped first. Eager results are
plain expressions, so this is `false` for them. Use [`Symbolics.hasnode`](@ref) to search
subexpressions.

```jldoctest
julia> @variables x y;

julia> Symbolics.is_vector_operator(Grad([x, y])(x * y))
true

julia> Symbolics.is_vector_operator(Grad{true}([x, y])(x * y)[1])
false
```

See also: [`is_laplacian`](@ref), [`is_derivative`](@ref).
"""
function is_vector_operator(t::SymbolicT)
    @match t begin
        BSImpl.Term(; f) && if f isa LazyVectorOperator end => true
        _ => false
    end
end
is_vector_operator(t) = iswrapped(t) && is_vector_operator(unwrap(t))

@doc raw"""
    is_laplacian(t)

Return `true` if the top-level operation of `t` is a lazy [`Laplacian`](@ref). `Num` is
unwrapped first. A lazy [`Divergence`](@ref) applied to a lazy [`Grad`](@ref) term is not a
`Laplacian`.

```jldoctest
julia> @variables x y;

julia> Symbolics.is_laplacian((Divergence([x, y]) ∘ Grad([x, y]))(x * y))
true

julia> Symbolics.is_laplacian(Divergence([x, y])(Grad([x, y])(x * y)))
false
```

See also: [`is_vector_operator`](@ref).
"""
function is_laplacian(t::SymbolicT)
    @match t begin
        BSImpl.Term(; f) && if f isa Laplacian{false} end => true
        _ => false
    end
end
is_laplacian(t) = iswrapped(t) && is_laplacian(unwrap(t))

for (Op, salt) in ((:Grad, 0x4a8d3b2c91e7f605), (:Divergence, 0x2f61c09d84b3ae17), (:Curl, 0x9c3e5a17d2b0f468))
    @eval Base.:(==)(a::$Op{E}, b::$Op{E}) where {E} = isequal(a.vars, b.vars) && isequal(a.scale, b.scale)
    @eval Base.hash(a::$Op{E}, u::UInt) where {E} = hash(a.scale, hash(a.vars, hash(E, u ⊻ ($salt % UInt))))
end
Base.:(==)(a::Laplacian{E}, b::Laplacian{E}) where {E} = a.grad == b.grad && a.div == b.div
Base.hash(a::Laplacian{E}, u::UInt) where {E} = hash(a.div, hash(a.grad, u))
Base.:(==)(a::DirectionalDerivative{E}, b::DirectionalDerivative{E}) where {E} = isequal(a.v, b.v) && a.grad == b.grad
Base.hash(a::DirectionalDerivative{E}, u::UInt) where {E} = hash(a.grad, hash(a.v, u ⊻ (0x7e41a9c5b2d8036f % UInt)))

# The built-in system with the scale factors of `op`, if there is one. Operators are equal
# when their variables and scale factors are, so a user system is shown by its scale factors.
function _coordinate_system(op)
    for cs in (Polar(), Cylindrical(), Spherical())
        _ncoords(cs) == length(op.vars) && isequal(_scale_vector(scale_factors(cs, op.vars), op.vars), op.scale) && return cs
    end
    return nothing
end

function _show_coords(io::IO, op)
    h = op.scale
    h === nothing && return nothing
    cs = _coordinate_system(op)
    cs === nothing || return print(io, "[", nameof(cs), "]")
    print(io, "[")
    join(io, h, ", ")
    print(io, "]")
    return nothing
end

for (Op, sym) in ((:Grad, ""), (:Divergence, "⋅"), (:Curl, "×"))
    @eval function Base.show(io::IO, op::$Op)
        warn_load_latexify()
        print(io, "∇")
        _show_coords(io, op)
        print(io, $sym)
    end
    @eval Base.nameof(::$Op) = Symbol("∇", $sym)
end

function Base.show(io::IO, lap::Laplacian)
    warn_load_latexify()
    print(io, "∇")
    _show_coords(io, lap.grad)
    print(io, "⋅∇")
end
Base.nameof(::Laplacian) = Symbol("∇⋅∇")

function Base.show(io::IO, dd::DirectionalDerivative)
    warn_load_latexify()
    print(io, "([")
    join(io, dd.v, ", ")
    print(io, "]⋅∇")
    _show_coords(io, dd.grad)
    print(io, ")")
end
Base.nameof(::DirectionalDerivative) = Symbol("v⋅∇")
const VectorOperator = Union{Grad, Divergence, Curl, Laplacian, DirectionalDerivative}

# The vector operators are not `Operator`s, which SymbolicUtils treats as elementwise:
# `Grad(vars)(f)[1]` is not `Grad(vars)(f[1])`
Base.:*(D::Differential, op::VectorOperator) = D ∘ op
Base.:*(op::VectorOperator, D::Differential) = op ∘ D
Base.:*(a::Laplacian, b::Laplacian) = a ∘ b

@doc raw"""
    ^(lap::Laplacian, n::Integer)

The [`Laplacian`](@ref) applied `n` times, ``\nabla^{2n}``, such as the biharmonic operator
`lap^2`. `lap^0` is `identity`, and a negative `n` throws a `DomainError`.

```jldoctest
julia> @variables x y;

julia> expand_derivatives((Laplacian([x, y])^2)(x^4))
24
```
"""
function Base.:^(lap::Laplacian, n::Integer)
    n < 0 && throw(DomainError(n, "A power of a `Laplacian` must be non-negative."))
    iszero(n) && return identity
    res = lap
    for _ in 2:n
        res = lap ∘ res
    end
    return res
end
Base.broadcastable(lap::Laplacian) = Ref(lap)
