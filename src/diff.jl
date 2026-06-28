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
            (isequal(expr, arr) || SymbolicUtils.query(isequal(x), expr)) && return true
            # `x` occurs only via `arr` inside a composite lazy array expression;
            # the derivative would need scalarization, which we do not do implicitly.
            SymbolicUtils.query(isequal(arr), expr) &&
                error("Differentiation of `$x` inside lazy array expressions is not supported; scalarize the expression with `Symbolics.scalarize` first")
            return false
        end
        return SymbolicUtils.query(isequal(x), expr)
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
        return SymbolicUtils.query(isequal(x), expr)
    end

    op = operation(expr)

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




const ifelse_rules = (
    (@acrule ~c*ifelse(~cond, ~a, ~b) => ifelse(~cond, ~c*~a, ~c*~b)),
    (@rule ifelse(~cond, ~a, ~b)/~c => ifelse(~cond, ~a/~c, ~b/~c)),
    (@acrule ifelse(~cond, ~a, ~b) + ifelse(~cond, ~c, ~d) => ifelse(~cond, ~a+~c, ~b+~d))
) # TODO: get rid of rules

const ifelse_rewriter = Fixpoint(Postwalk(Chain(ifelse_rules)))

function preprocess_vector_array_ops(expr::SymbolicT)
    return Postwalk(arg -> begin
        @match arg begin
        BSImpl.Term(; f, args, shape) && if f === (*) && length(args) == 2 && isempty(shape) end => begin
            @match args[1] begin
                BSImpl.Term(; f = f2, args = args2) && if f2 === adjoint end => begin
                    return LinearAlgebra.dot(
                        collect(args2[1])::Vector{SymbolicT},
                        collect(args[2])::Vector{SymbolicT}
                    )
                end
                _ => nothing
            end
        end
        BSImpl.Term(; f, args) && if f === LinearAlgebra.dot end => begin
            return LinearAlgebra.dot(
                collect(args[1])::Vector{SymbolicT}, collect(args[2])::Vector{SymbolicT}
            )
        end
        BSImpl.Term(; f, args) && if f === LinearAlgebra.norm end => begin
            add_buffer = SArgsT()
            arr = args[1]
            for i in SymbolicUtils.stable_eachindex(arr)
                push!(add_buffer, abs2(arr[i]))
            end
            return sqrt(SymbolicUtils.add_worker(VartypeT, add_buffer))
        end
        BSImpl.ArrayOp(; output_idx) && if isempty(output_idx) end => begin
            # Some sort of `mapreduce`
            return SymbolicUtils.scalarize(arg)::SymbolicT
        end
        _ => nothing
    end
    end)(expr)
end

function differentiate(arg::SymbolicT, vars::AbstractVector{SymbolicT}; throw_no_derivative=false)
    arg = preprocess_vector_array_ops(arg)
    
    any(occursin_info.(vars,arg)) || return COMMON_ZERO

    @match arg begin
        BSImpl.Term(; f) && if f isa Differential end => begin
            return [Differential(var)(arg) for var in vars]
        end
        _ => nothing
    end

    ir = IRStructure{VartypeT}()
    populate_ir!(ir, arg)

    # holds intermediate results for every node in the IRStructure
    result_ir = Vector{Union{SymbolicT, Vector{SymbolicT}}}(undef, length(ir))
    result = Vector{SymbolicT}(undef, length(vars))

    var_set = Set(vars)

    for node_idx in reverse(eachindex(ir))
        node = ir[node_idx]

        isassigned(result_ir, node_idx) || (result_ir[node_idx] = COMMON_ONE)
        node ∈ var_set && (result[findfirst(isequal(ir[node_idx]), vars)] = result_ir[node_idx])

        # get outneighbors of ir[node_idx] (ir indices of all arguments in the IRStructure)
        args = collect(SymbolicUtils.Graphs.outneighbors(ir.dependency_graph, node_idx))

        isempty(args) && continue

        for arg in args
            isassigned(result_ir, arg) || (result_ir[arg] = symtype(ir[arg])<:AbstractArray ? fill(COMMON_ZERO, length(ir[arg])) : COMMON_ZERO)
        end

        @match node begin
            BSImpl.Const(;) => continue
            BSImpl.AddMul(; variant) => begin
                if variant == SymbolicUtils.AddMulVariant.ADD
                    result_ir[args] .+= result_ir[node_idx] * COMMON_ONE
                else
                    for arg in args
                        result_ir[arg] += (result_ir[node_idx] * node) / ir[arg]
                    end
                end
                continue
            end
            BSImpl.Term(; f) => begin
                if f === getindex # node is element of an array
                    # let ∂xᵢ/∂x = eᵢ (standard basis vector) e.g. ∂x₂/∂x = [0,1,...0]
                    if symtype(result_ir[args[1]])<:AbstractArray
                        result_ir[args[1]][value(ir[args[2]])] += result_ir[node_idx]
                    else
                        result_ir[args[1]] += result_ir[node_idx]
                    end
                    continue
                elseif f isa BasicSymbolic{VartypeT}
                    # f is a symbolic function
                    # result_ir[args[1]] += result_ir[node_idx] # ∂x(t)/∂x = 1
                    for (i, arg) in enumerate(args[2:lastindex(args)])
                        # ∂x(t)/∂t
                        der_partial = collect(Differential(ir[arg])(node))
                        result_ir[arg] += symtype(node)<:AbstractArray ? LinearAlgebra.dot(result_ir[node_idx], der_partial) : result_ir[node_idx]*der_partial
                    end
                    continue
                elseif f isa Differential
                    # expand_derivatives couldn't remove nested differential
                    # try differentiating argument w.r.t. vars (i.e. reverse the order of differentiation)
                    filtered_vars = filter(in(keys(ir.definition)),vars)
                    innerdiffs = differentiate(ir[args[1]], filtered_vars)
                    for (innerdiff, var) in zip(innerdiffs, filtered_vars)
                        der = @match innerdiff begin
                            BSImpl.Term(; f = finner) && if finner isa Differential end => Differential(var)(node)
                            _ => differentiate(innerdiff, [f.x])
                        end
                        if isassigned(result_ir, ir.definition[var]) 
                            result_ir[ir.definition[var]] += result_ir[node_idx] * der
                        else
                            result_ir[ir.definition[var]] = result_ir[node_idx] * der
                        end
                    end
                    continue
                elseif f === ifelse
                    # for node = ifelse(cond, x, y), ∂node/∂x = ifelse(cond, 1, 0) and ∂node/∂y = ifelse(cond, 0, 1)
                    cond = ir[args[1]]
                    result_ir[args[2]] += result_ir[node_idx] * ifelse(cond, COMMON_ONE, COMMON_ZERO)
                    result_ir[args[3]] += result_ir[node_idx] * ifelse(cond, COMMON_ZERO, COMMON_ONE)
                    continue
                elseif f isa SymbolicUtils.Operator
                    continue
                end
            end
            _ => nothing
        end

        for (args_idx, ir_idx) in enumerate(args)
            # args_idx: index of argument in arguments(ir[node_idx]) (used in derivative_idx)
            # ir_idx: index of argument in the IRStructure
            @match ir[ir_idx] begin
                BSImpl.Const(;) => continue
                _ => nothing
            end
            
            der_partial = derivative_idx(node, args_idx) # ∂node/∂arg

            # if der_partial can't be determined, throw if throw_no_derivative else wrap in Differential
            throw_no_derivative && any(isnothing.(der_partial)) && throw(DerivativeNotDefinedError(arg, args_idx))
            isnothing(der_partial) && (der_partial = Differential(ir[ir_idx])(ir[node_idx]))

            # chain rule and product rule: ∂root/∂arg += ∂root/∂node * ∂node/∂arg
            # use dot product when multiplying vectors
            result_ir[ir_idx] += symtype(node)<:AbstractArray ? LinearAlgebra.dot(result_ir[node_idx], scalarize(der_partial)) : result_ir[node_idx]*der_partial
        end
    end

    return ifelse_rewriter.(result)
end

differentiate(arg::Union{SymbolicT, Num}, vars::Union{AbstractVector{SymbolicT}, AbstractVector{Num}}; kw...) = differentiate(unwrap(arg), unwrap.(vars))
differentiate(arg::Union{SymbolicT, Num}, vars::Union{SymbolicT, Num}; kw...) = differentiate(unwrap(arg), [unwrap(vars)])

function get_factorable_subgraphs(graph::SymbolicUtils.OrderedDiGraph{Int32}, root_idxs::AbstractVector{Int32}, var_idxs::AbstractVector{Int32})::Set{Tuple{Int32, Int32}}
    nodes = SymbolicUtils.Graphs.vertices(graph)
    
    doms = _get_dominators(graph, nodes, root_idxs)
    pdoms = _get_postdominators(graph, nodes, var_idxs)
    
    function is_factorable_subgraph(subgraph::Tuple{Int64, Union{Nothing, Int32}})
        !isnothing(subgraph[2]) && length(SymbolicUtils.Graphs.outneighbors(graph, max(subgraph...))) > 1 && length(SymbolicUtils.Graphs.inneighbors(graph, min(subgraph...))) > 1
    end

    dom_factorable_subgraphs = Set(filter(is_factorable_subgraph, Set(enumerate(doms))))
    pdom_factorable_subgraphs = Set(filter(is_factorable_subgraph, Set(enumerate(pdoms))))
    
    return union(dom_factorable_subgraphs, pdom_factorable_subgraphs)
end

function _get_dominators(graph::SymbolicUtils.OrderedDiGraph{Int32}, nodes::AbstractVector{Int32}, root_idxs::AbstractVector{Int32})
    doms = Vector{Union{Nothing, Int32}}(undef, length(nodes))
    doms[root_idxs] = root_idxs

    function get_common_parent(a::Int32, b::Int32)::Union{Nothing, Int32}
        # move a and b up the graph through their immediate dominators until they meet
        while a != b
            (isnothing(a) || isnothing(b)) && return nothing
            !(a < b && a != doms[a]) && !(b < a && b != doms[b]) && return nothing
            while !isnothing(a) && a < b && a != doms[a]
                a = doms[a]
            end
            while !isnothing(b) && b < a && b != doms[b]
                b = doms[b]
            end
        end
        return a
    end

    changed = true # keeps track of when changes stop happening
    while changed
        changed = false
        for node in reverse(nodes)
            node in root_idxs && continue
            
            parents = SymbolicUtils.Graphs.inneighbors(graph, node)
            
            new_idom = first(parents)

            for parent in parents
                parent == first(parents) && continue
                if isassigned(doms, parent)
                    new_idom = get_common_parent(parent, new_idom)
                    isnothing(new_idom) && break
                end
            end

            if doms[node] != new_idom
                doms[node] = new_idom
                changed = true
            end
        end
    end


    return doms
end

function _get_postdominators(graph::SymbolicUtils.OrderedDiGraph{Int32}, nodes::AbstractVector{Int32}, var_idxs::AbstractVector{Int32})
    pdoms = Vector{Union{Nothing, Int32}}(undef, length(nodes))
    pdoms[var_idxs] = var_idxs

    function get_common_child(a::Int32, b::Int32)::Union{Nothing, Int32}
        # move a and b up the graph through their immediate dominators until they meet
        (isnothing(pdoms[a]) || isnothing(pdoms[b])) && return nothing
        while a != b
            !(a > b && a != pdoms[a]) && !(b > a && b != pdoms[b]) && return nothing
            while a > b && a != pdoms[a]
                a = pdoms[a]
            end
            while b > a && b != pdoms[b]
                b = pdoms[b]
            end
        end
        return a
    end

    changed = true # keeps track of when changes stop happening
    while changed
        changed = false
        for node in nodes
            node in var_idxs && continue
            
            children = SymbolicUtils.Graphs.outneighbors(graph, node)
            if isempty(children)
                pdoms[node] = nothing
                continue
            end
            new_pidom = first(children)

            for child_idx in 2:length(children)
                if isassigned(pdoms, children[child_idx])
                    new_pidom = get_common_child(children[child_idx], new_pidom)
                    isnothing(new_pidom) && break
                end
            end

            if pdoms[node] != new_pidom
                pdoms[node] = new_pidom
                changed = true
            end
        end
    end


    return pdoms
end

function calculate_root_reachabilities(ir::IRStructure{VartypeT}, root_idxs::AbstractVector{Int32})
    reachabilities = Dict{Int32, BitVector}()

    for (i, root) in enumerate(root_idxs)
        reachable = get_reachability(ir, root)
        push!(reachable, root)
        for node in reachable
            if node ∉ keys(reachabilities)
                reachabilities[node] = falses(length(root_idxs))
            end
            reachabilities[node][i] = 1
        end
    end

    return reachabilities
end

function get_subgraph_reachability(ir::IRStructure{VartypeT}, subgraph::Tuple{Int32, Int32}, root_reachabilities::Dict{Int32, BitVector}, var_idxs::AbstractVector{Int32})::Tuple{BitVector, BitVector}
    top_vertex = max(subgraph...)
    bott_vertex = min(subgraph...)

    reachable = get_reachability(ir, bott_vertex)
    push!(reachable, bott_vertex)
    var_reachability = falses(length(var_idxs))
    for node in reachable
        if node in var_idxs
            var_reachability[findfirst(isequal(node), var_idxs)] = 1
        end
    end

    return root_reachabilities[top_vertex], var_reachability
end

count_subgraph_uses(reachability::Tuple{BitVector, BitVector}) = sum(reachability[1]) * sum(reachability[2])

function factor_subgraph(ir::IRStructure{VartypeT}, subgraph::Tuple{Int32, Int32})
    if subgraph[1] > subgraph[2]
        # top vertex dominates bottom vertex

    else
        # bottom vertex postdominates top vertex
    end
end

function factor_subgraphs(ir::IRStructure{VartypeT}, root_idxs::AbstractVector{Int32}, var_idxs::AbstractVector{Int32})
    graph = ir.dependency_graph
    root_reachabilities = calculate_root_reachabilities(ir, root_idxs)
    subgraphs = get_factorable_subgraphs(graph, root_idxs, var_idxs)

    # maps subgraphs to tuples storing root and var reachability bitvectors
    reachabilities = Dict{Tuple{Int32, Int32}, Tuple{BitVector, BitVector}}()
    subgraph_order = Base.By(g -> count_subgraph_uses(reachabilities[g]), Base.Reverse)
    heap = MutableBinaryHeap(subgraph_order, Tuple{Int32,Int32}[])
    heap_handles = Dict{Tuple{Int32, Int32}, Int}()

    for subgraph in subgraphs
        root_reachability, var_reachability = get_subgraph_reachability(ir, subgraph, root_reachabilities, var_idxs)
        reachabilities[subgraph] = (root_reachability, var_reachability)
        heap_handles[subgraph] = push!(heap, subgraph)
    end

    altered = Vector{Tuple{Int32, Int32}}()
    while !isempty(heap)
        max_subgraph = pop!(heap)
        println("factored $max_subgraph")

        for subgraph in subgraphs
            if any(reachabilities[subgraph][1] .& reachabilities[max_subgraph][1]) && any(reachabilities[subgraph][2] .& reachabilities[max_subgraph][2])
                push!(altered, subgraph)
            end
        end
        isempty(altered) || (root_reachabilities = calculate_root_reachabilities(ir, root_idxs))
        for subgraph in altered
            reachabilities[subgraph] = get_subgraph_reachability(ir, subgraph, root_reachabilities, var_idxs)
        end
    end
end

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
    return only(differentiate(arg, [D.x]; throw_no_derivative=throw_no_derivative))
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
        BSImpl.Term(; f, args) && if f isa Grad{false} end => begin
            res = Grad{true}(f.vars; check = false)(expand_derivatives(args[1]; throw_no_derivative))
            for (i, expr) in enumerate(res)
                res[i] = executediff(D, expand_derivatives(expr; throw_no_derivative); simplify, throw_no_derivative)
            end
            return SConst(res)
        end
        BSImpl.Term(; f, args) && if f isa Divergence{false} end => begin
            res = expand_derivatives(Divergence{true}(f.vars; check = false)(expand_derivatives(args[1]; throw_no_derivative)); throw_no_derivative)
            return executediff(D, res; simplify, throw_no_derivative)
        end
        BSImpl.Term(; f, args) && if f isa Curl{false, 2} end => begin
            res = expand_derivatives(Curl{true, 2}(f.vars; check = false)(expand_derivatives(args[1]; throw_no_derivative)); throw_no_derivative)
            return executediff(D, res; simplify, throw_no_derivative)
        end
        BSImpl.Term(; f, args) && if f isa Curl{false, 3} end => begin
            res = Curl{true, 3}(f.vars; check = false)(expand_derivatives(args[1]; throw_no_derivative))
            for (i, expr) in enumerate(res)
                res[i] = executediff(D, expand_derivatives(expr; throw_no_derivative); simplify, throw_no_derivative)
            end
            return SConst(res)
        end
        BSImpl.Term(; f, args) && if f isa Laplacian{false} end => begin
            # The second partials must be evaluated before `D` merges with them into a higher order.
            res = executediff(f, args[1]; throw_no_derivative)
            return executediff(D, res; simplify, throw_no_derivative)
        end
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

"""
$(SIGNATURES)

Expands derivatives within a symbolic expression `O`.

This function recursively traverses a symbolic expression, applying the chain rule
and other derivative rules to expand any derivatives it encounters. This includes
the lazy applications built by the vector calculus operators [`Grad`](@ref),
[`Divergence`](@ref), [`Curl`](@ref) and [`Laplacian`](@ref).

# Arguments
- `O::BasicSymbolic`: The symbolic expression to expand.
- `simplify::Bool=false`: Whether to simplify the resulting expression using
    [`SymbolicUtils.simplify`](https://symbolicutils.juliasymbolics.org/api/#SymbolicUtils.simplify).

# Keyword Arguments
- `throw_no_derivative=false`: Whether to throw if a function with unknown
   derivative is encountered.

# Examples
```jldoctest
julia> @variables x y z k;

julia> f = k*(abs(x-y)/y-z)^2
k*((-z + abs(x - y) / y)^2)

julia> Dx = Differential(x) # Differentiate wrt x
Differential(x, 1)

julia> dfx = expand_derivatives(Dx(f))
(2ifelse(signbit(x - y), -1, 1)*k*(-z + abs(x - y) / y)) / y
```
"""
function expand_derivatives(O::BasicSymbolic, simplify=false; throw_no_derivative=false)
    @match O begin
        BSImpl.Term(; f, args) && if f isa Union{Differential, LazyVectorOperator} end => begin
            if f isa Differential && iscall(args[1]) && operation(args[1]) isa LazyVectorOperator
                return executediff(f, args[1]; simplify, throw_no_derivative)
            end
            arg = expand_derivatives(args[1], false; throw_no_derivative)
            return executediff(f, arg; simplify, throw_no_derivative)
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
            return simplify ? SymbolicUtils.simplify(O1) : O1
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
    # Pre-compute variable sets to skip differentiating trivially zero Jacobian entries.
    op_varsets = map(op -> _augment_with_call_args!(SymbolicUtils.search_variables(op)), ops)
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
    for s in vs
        SymbolicUtils.iscall(s) || continue
        for arg in SymbolicUtils.arguments(s)
            push!(extra, arg)
        end
    end
    for e in extra
        push!(vs, e)
    end
    return vs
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
    expr = value(expr)
    u = map(value, vars)
    # element vars inside lazy array expressions are invisible to the linearity
    # analysis; `occursin_info` throws for those rather than returning a
    # silently wrong pattern
    for ui in u
        ui isa SymbolicT && is_scalar_indexed(ui) && occursin_info(ui, expr)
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

function _multivariate_der_op_check(x::Union{AbstractVector, Tuple})
    for var in x
        _check_der_wrt_const(var)
        _check_der_wrt_number(var)
    end
end

"""
$(TYPEDSIGNATURES)

The multivariate gradient operator `∇` with respect to the independent
variables `vars`.

Applying `Grad` to a scalar field `f` produces the vector of partial
derivatives `[Differential(vars[i])(f) for i in eachindex(vars)]`. With
`check = true` (default), `vars` are validated to be non-constant symbolic
scalars of numeric symtype.

The expansion parameter `E` controls evaluation. `Grad{false}` — the default,
constructed by `Grad(vars)` — produces a lazy symbolic term with the operator
as the head so the structure of the expression is retained;
[`expand_derivatives`](@ref) expands it to `Differential`s on demand.
`Grad{true}` expands eagerly at application, returning a `Vector{Num}`.

`Grad` composes through `LinearAlgebra`: `∇ ⋅ v` produces a
[`Divergence`](@ref), `∇ × v` a [`Curl`](@ref), `∇ ⋅ ∇` a [`Laplacian`](@ref)
and `v ⋅ ∇` a directional derivative which applies componentwise to vector
fields.
"""
struct Grad{E}
    vars::SArgsT

    function Grad{E}(vars::AbstractVector{T}; check = true) where {E, T <: Union{Num, SymbolicT}}
        check || return new{E}(SArgsT(unwrap.(vars)))
        _multivariate_der_op_check(vars)
        return new{E}(SArgsT(unwrap.(vars)))
    end
end

function Grad{E}(vars::Arr{T, 1}; check = true) where {E, T}
    vars = unwrap(vars)
    return Grad{E}(map(Base.Fix1(getindex, vars), SU.stable_eachindex(vars)); check)
end

"""
$(TYPEDSIGNATURES)

Alias for `Grad{false}(vars)`.
"""
Grad(vars; check = true) = Grad{false}(vars; check)

SU.promote_symtype(::Grad, T::SU.TypeT) = Vector{T}
function SU.promote_shape(g::Grad, @nospecialize(sh::SU.ShapeT))
    if SU.is_array_shape(sh)
        throw(ArgumentError(lazy"`Grad` only applies to scalars. Got expression with shape $sh. Use `LinearAlgebra.dot($g, u)` instead"))
    end
    return SU.ShapeVecT((1:length(g.vars),))
end

function (g::Grad{false})(x::SymbolicT)
    return STerm(g, SArgsT((x,)); type = SU.promote_symtype(g, symtype(x)), shape = SU.promote_shape(g, SU.shape(x)))
end
(g::Grad{false})(x::Num) = Arr{Num, 1}(g(unwrap(x)))
function (g::Grad{true})(x::SymbolicT)
    # For validation
    SU.promote_shape(g, SU.shape(x))

    res = SArgsT()
    resize!(res, length(g.vars))
    for i in eachindex(res)
        res[i] = Differential(g.vars[i])(x)
    end
    return res
end
(g::Grad{true})(x::Num) = Num.(g(unwrap(x)))
(g::Grad)(x::Number) = g(Num(x))
function (g::Grad)(x::AbstractArray)
    throw(ArgumentError(lazy"`Grad` only applies to scalars. Got $x. Use `LinearAlgebra.dot($g, $x)` instead"))
end

"""
$(TYPEDSIGNATURES)

The divergence operator `∇⋅` with respect to the independent variables `vars`.

Applying `Divergence` to a vector field `v` with as many components as `vars`
produces the scalar `sum(Differential(vars[i])(v[i]) for i in eachindex(vars))`.
`Divergence` is also produced by `LinearAlgebra.dot(∇, v)` for a
[`Grad`](@ref) `∇`, and composing it with `Grad` (`∇ ⋅ ∇`) produces a
[`Laplacian`](@ref). Constant vector fields have zero divergence.

See [`Grad`](@ref) for the meaning of `E`, the `check` keyword and the
interaction with [`expand_derivatives`](@ref).
"""
struct Divergence{E}
    vars::SArgsT

    function Divergence{E}(vars::AbstractVector{T}; check = true) where {E, T <: Union{Num, SymbolicT}}
        check || return new{E}(SArgsT(unwrap.(vars)))
        _multivariate_der_op_check(vars)
        return new{E}(SArgsT(unwrap.(vars)))
    end
end

function Divergence{E}(vars::Arr{T, 1}; check = true) where {E, T}
    vars = unwrap(vars)
    return Divergence{E}(map(Base.Fix1(getindex, vars), SU.stable_eachindex(vars)); check)
end

"""
$(TYPEDSIGNATURES)

Alias for `Divergence{false}(vars)`.
"""
Divergence(vars; check = true) = Divergence{false}(vars; check)

SU.promote_symtype(::Divergence, T::SU.TypeT) = eltype(T)::SU.TypeT
function SU.promote_shape(div::Divergence, @nospecialize(sh::SU.ShapeT))
    if sh isa SU.Unknown
        isone(sh.ndims) || throw(ArgumentError(lazy"`Divergence` requires the argument to be a vector. Got shape $sh."))
        return SU.ShapeVecT()
    end
    sh = sh::SU.ShapeVecT
    isone(length(sh)) || throw(ArgumentError(lazy"`Divergence` requires the argument to be a vector. Got shape $sh."))
    len = prod(length, sh; init = 1)
    length(div.vars) == len || throw(ArgumentError(lazy"`Divergence` requires the argument to have the same number of elements as the independent variables. Got shape $sh."))
    return SU.ShapeVecT()
end

(d::Divergence{false})(x::SymbolicT) = STerm(d, SArgsT((x,)); type = SU.promote_symtype(d, symtype(x)), shape = SU.promote_shape(d, SU.shape(x)))
function (d::Divergence{true})(x::SymbolicT)
    # For validation
    SU.promote_shape(d, SU.shape(x))
    x = _scalarized(x)
    buffer = SArgsT()
    resize!(buffer, length(d.vars))
    if x isa Vector
        for i in eachindex(buffer)
            buffer[i] = Differential(d.vars[i])(x[i])
        end
    else
        for (i, xidx) in zip(eachindex(buffer), SU.stable_eachindex(x))
            buffer[i] = Differential(d.vars[i])(x[xidx])
        end
    end
    return SU.add_worker(VartypeT, buffer)
end
(d::Divergence)(x::Arr{T}) where {T} = T(d(unwrap(x)))
(d::Divergence)(x::Num) = d(unwrap(x))
(d::Divergence)(x::Number) = d(SConst(x))
function (d::Divergence{E})(arr::AbstractArray) where {E}
    # Derivative of a constant is zero
    any(Base.Fix2(isa, SymbolicT) ∘ unwrap, arr) || return COMMON_ZERO

    sh = SU.shape(arr)
    # Avoid hashconsing `arr` if the promotion throws
    SU.promote_shape(d, sh)
    E || return d(SConst(arr))
    
    # Duplication, but avoids hashconsing `arr` if `E`
    buffer = SArgsT()
    resize!(buffer, length(d.vars))
    for (i, xidx) in zip(eachindex(buffer), eachindex(arr))
        buffer[i] = unwrap(Differential(d.vars[i])(arr[xidx]))
    end
    return SU.add_worker(VartypeT, buffer)
end

# Compose them for Laplacian
function (d::Divergence{E})(g::Grad{E}) where {E}
    isequal(d.vars, g.vars) && return Laplacian{E}(g, d)
    return d ∘ g
end
(d::Divergence)(g::Grad) = d ∘ g

function LinearAlgebra.dot(g1::Grad{E}, x::Union{Grad, SymbolicT, Num, AbstractArray}) where {E}
    return Divergence{E}(g1.vars; check = false)(x)
end

# To apply this to a vector variable, broadcast/`map` it.
function LinearAlgebra.dot(v::AbstractVector, g::Grad{E}) where {E}
    if length(v) != length(g.vars)
        throw(DimensionMismatch(lazy"`LinearAlgebra.dot` requires the vector to have as many components as `Grad` has variables. Got $(length(v)) and $(length(g.vars))."))
    end
    return Base.Fix1(LinearAlgebra.dot, v) ∘ g
end

function LinearAlgebra.cross(g::Grad{E}, x::Union{Grad, SymbolicT, Num, AbstractArray}) where {E}
    if !(2 <= length(g.vars) <= 3)
        throw(DimensionMismatch(lazy"`LinearAlgebra.cross` requires 2 or 3 independent variables. Got $(length(g.vars))."))
    end
    return Curl{E}(g.vars; check = false)(x)
end

"""
$(TYPEDSIGNATURES)

The Laplacian operator `∇ ⋅ ∇` with respect to the independent variables
`vars`.

`Laplacian{E}(vars)` stores a `Grad{E}(vars)` and a `Divergence{E}(vars)` and is also
produced by `LinearAlgebra.dot(∇, ∇)`. Applied to a scalar field it produces the sum of
second partial derivatives; applied to a vector field it acts componentwise and returns a
one-based vector, whatever the axes of the field. A `Laplacian` composes with a
[`Differential`](@ref) through `*` or `∘`.

`Laplacian{E}(grad, div; check = true)` throws an `ArgumentError` unless `grad` and `div` have
identical ordered variables; `check = false` skips this validation. Composing a `Divergence`
with a `Grad` over different variables, or in a different order, does not produce a
`Laplacian`; it is an ordinary composition.

See [`Grad`](@ref) for the meaning of `E`, the `check` keyword and the
interaction with [`expand_derivatives`](@ref).
"""
struct Laplacian{E}
    grad::Grad{E}
    div::Divergence{E}

    function Laplacian{E}(grad::Grad{E}, div::Divergence{E}; check = true) where {E}
        check && !isequal(grad.vars, div.vars) && throw(ArgumentError(lazy"`Laplacian` requires `Grad` and `Divergence` to have identical ordered variables. Got $(grad.vars) and $(div.vars)."))
        return new{E}(grad, div)
    end
end

Laplacian{E}(vars; check = true) where {E} = Laplacian{E}(Grad{E}(vars; check), Divergence{E}(vars; check); check = false)
Laplacian(vars; check = true) = Laplacian{false}(vars; check)

SU.promote_symtype(lap::Laplacian, T::SU.TypeT) = SU.promote_symtype(lap.div, SU.promote_symtype(lap.grad, T))
SU.promote_shape(lap::Laplacian, @nospecialize(sh::SU.ShapeT)) = SU.promote_shape(lap.div, SU.promote_shape(lap.grad, sh))

function (lap::Laplacian{E})(x::SymbolicT) where {E}
    shape = SU.shape(x)
    if SU.is_array_shape(shape)
        (shape isa SU.ShapeVecT && isone(length(shape))) ||
            throw(ArgumentError(lazy"`Laplacian` of an array field requires a vector field of known length. Got shape $shape."))
        components = map(lap, _scalarized(x)::Vector{SymbolicT})
        return E ? components : SConst(components)
    end
    E && return lap.div(lap.grad(x))
    return STerm(lap, SArgsT((x,)); type = SU.promote_symtype(lap, symtype(x)), shape = SU.promote_shape(lap, shape))
end
(lap::Laplacian)(x::Num) = Num(lap(unwrap(x)))
(lap::Laplacian)(x::Number) = lap(Num(x))
(lap::Laplacian)(x::Complex) = Complex{Num}(lap(real(x)), lap(imag(x)))
(lap::Laplacian{false})(x::Arr{T, 1}) where {T} = Arr{T, 1}(lap(unwrap(x)))
(lap::Laplacian{true})(x::Arr{T, 1}) where {T} = T.(lap(unwrap(x)))
function (lap::Laplacian)(x::AbstractArray)
    isone(ndims(x)) || throw(ArgumentError(lazy"`Laplacian` of an array field requires a vector field. Got an array with size $(size(x))."))
    # iterating a `UnitRange` gives a one-based result whatever the axes of `x`
    return [lap(x[i]) for i in firstindex(x):lastindex(x)]
end

# `Laplacian` is not a `Function`, so it needs its own methods to be applied by `derivative`
derivative(lap::Laplacian, var::Union{SymbolicT, Num}; kwargs...) = derivative(lap(var), var; kwargs...)
derivative(::Laplacian, x::Any; kwargs...) = throw(TypeError(:derivative, "2nd argument", Union{Num, SymbolicT}, x))

"""
$(TYPEDSIGNATURES)

The curl operator `∇×` with respect to two or three independent variables
`vars`.

Applying `Curl` to a 3-component vector field `v` produces the vector
`[D(vars[2])(v[3]) - D(vars[3])(v[2]), D(vars[3])(v[1]) - D(vars[1])(v[3]),
D(vars[1])(v[2]) - D(vars[2])(v[1])]` where `D = Differential`. Applying it
to a 2-component vector field produces the scalar (out-of-plane) curl
`D(vars[1])(v[2]) - D(vars[2])(v[1])`. `Curl` is also produced by
`LinearAlgebra.cross(∇, v)` (or `∇ × v`) for a 2- or 3-variable [`Grad`](@ref) `∇`, and
composing `Curl` with `Grad` (`∇ × ∇`) produces an operator whose application
to any scalar field vanishes.

See [`Grad`](@ref) for the meaning of `E`, the `check` keyword and the
interaction with [`expand_derivatives`](@ref).

`Curl` stores arguments in a tuple for two reasons
- It always stores either 2 or 3 independent variables
- The return of `(::Curl)(x)` depends on `N` if either `E` or `x` is a wrapped type or non-symbolic array.

This can make the construction of `Curl` type-unstable if it is given a vector of
independent variables as input, but allows calling the operation to be type-stable.
"""
struct Curl{E, N}
    vars::NTuple{N, SymbolicT}

    function Curl{E, N}(vars::NTuple{N, SymbolicT}; check = true) where {E, N}
        2 <= N <= 3 || throw(ArgumentError(lazy"`Curl` is only defined for 2 or 3 independent variables. Got $N."))
        check && _multivariate_der_op_check(vars)
        return new{E, N}(vars)
    end

    function Curl{E}(vars::AbstractVector{T}; check = true) where {E, T <: Union{Num, SymbolicT}}
        2 <= length(vars) <= 3 || throw(ArgumentError(lazy"`Curl` is only defined for 2 or 3 independent variables. Got $(length(vars))"))
        if length(vars) == 2
            return Curl{E, 2}((unwrap(vars[1]), unwrap(vars[2])); check)
        else
            return Curl{E, 3}((unwrap(vars[1]), unwrap(vars[2]), unwrap(vars[3])); check)
        end
    end
end

Curl{E}(vars::NTuple{N, SymbolicT}; check = true) where {E, N} = Curl{E, N}(vars; check)

function Curl{E}(vars::Arr{T, 1}; check = true) where {E, T}
    vars = unwrap(vars)
    return Curl{E}(map(Base.Fix1(getindex, vars), SU.stable_eachindex(vars)); check)
end

"""
$(TYPEDSIGNATURES)

Alias for `Curl{false}(vars)`.
"""
Curl(vars; check = true) = Curl{false}(vars; check)

SU.promote_symtype(::Curl{E, 2}, T::SU.TypeT) where {E} = eltype(T)::SU.TypeT
SU.promote_symtype(::Curl{E, 3}, T::SU.TypeT) where {E} = T

function SU.promote_shape(c::Curl{E, 2}, @nospecialize(sh::SU.ShapeT)) where {E}
    if sh isa SU.Unknown
        sh.ndims == 1 || throw(ArgumentError(lazy"`Curl` is only defined on vector arguments. Got shape $sh."))
        return SU.ShapeVecT()
    end
    sh = sh::SU.ShapeVecT
    length(sh) == 1 && length(sh[1]) == 2 || throw(ArgumentError(lazy"`Curl` requires 2-vector arguments. Got shape $sh."))
    return SU.ShapeVecT()
end
function SU.promote_shape(c::Curl{E, 3}, @nospecialize(sh::SU.ShapeT)) where {E}
    if sh isa SU.Unknown
        sh.ndims == 1 || throw(ArgumentError(lazy"`Curl` is only defined on vector arguments. Got shape $sh."))
        return SU.ShapeVecT((1:3,))
    end
    sh = sh::SU.ShapeVecT
    length(sh) == 1 && length(sh[1]) == 3 || throw(ArgumentError(lazy"`Curl` requires 3-vector arguments. Got shape $sh."))
    return SU.ShapeVecT((1:3,))
end

function (c::Curl{false})(x::SymbolicT)
    return STerm(c, SArgsT((x,)); type = SU.promote_symtype(c, symtype(x)), shape = SU.promote_shape(c, SU.shape(x)))
end
function (c::Curl{true, N})(x::SymbolicT) where {N}
    SU.promote_shape(c, SU.shape(x))
    x = _scalarized(x)
    d1 = Differential(c.vars[1])
    d2 = Differential(c.vars[2])
    x1 = x[1]
    x2 = x[2]
    if N == 2
        return d1(x2) - d2(x1)
    end
    res = SArgsT()
    resize!(res, 3)
    d3 = Differential(c.vars[3])
    x3 = x[3]
    res[1] = d2(x3) - d3(x2)
    res[2] = -d1(x3) + d3(x1)
    res[3] = d1(x2) - d2(x1)
    return res
end
(c::Curl{false, 2})(x::Arr{T, 1}) where {T} = T(c(unwrap(x)))
(c::Curl{false, 3})(x::Arr{T, 1}) where {T} = Arr{T, 1}(c(unwrap(x)))
(c::Curl{true, 2})(x::Arr{T, 1}) where {T} = T(c(unwrap(x)))
(c::Curl{true, 3})(x::Arr{T, 1}) where {T} = T.(c(unwrap(x)))
(c::Curl)(x::Num) = c(unwrap(x))
(c::Curl)(x::Number) = c(SConst(x))

# Compose them for `∇ × ∇`
(c::Curl)(g::Grad) = c ∘ g

const CURL_ZERO_3VEC = SConst(fill(COMMON_ZERO, 3))
function (c::Curl{E, N})(arr::AbstractVector) where {E, N}
    if !any(Base.Fix2(isa, SymbolicT) ∘ unwrap, arr)
        N == 2 && return COMMON_ZERO
        E || return CURL_ZERO_3VEC
        return SArgsT((COMMON_ZERO, COMMON_ZERO, COMMON_ZERO))
    end
    
    sh = SU.shape(arr)
    # Avoid hashconsing `arr` if the promotion throws
    SU.promote_shape(c, sh)
    E || return c(SConst(arr))

    d1 = Differential(c.vars[1])
    d2 = Differential(c.vars[2])
    x1 = unwrap(arr[1])
    x2 = unwrap(arr[2])
    if N == 2
        return d1(x2) - d2(x1)
    end
    res = SArgsT()
    resize!(res, 3)
    d3 = Differential(c.vars[3])
    x3 = unwrap(arr[3])
    res[1] = unwrap(d2(x3) - d3(x2))
    res[2] = unwrap(-d1(x3) + d3(x1))
    res[3] = unwrap(d1(x2) - d2(x1))

    return res
end

const LazyVectorOperator = Union{Grad{false}, Divergence{false}, Curl{false}, Laplacian{false}}

_expanded_der_op(g::Grad{false}) = Grad{true}(g.vars; check = false)
_expanded_der_op(d::Divergence{false}) = Divergence{true}(d.vars; check = false)
_expanded_der_op(c::Curl{false}) = Curl{true}(c.vars; check = false)
_expanded_der_op(l::Laplacian{false}) = Laplacian{true}(_expanded_der_op(l.grad), _expanded_der_op(l.div); check = false)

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
its `E = true` variant and expanding the `Differential`s this produces. Vector
results (`Grad`, `Curl`) are wrapped as an `array_literal` so expansion stays a
single `SymbolicT`.
"""
function executediff(op::LazyVectorOperator, arg::SymbolicT; simplify = false, throw_no_derivative = false)
    res = _expanded_der_op(op)(arg)
    res isa AbstractVector || return expand_derivatives(res, simplify; throw_no_derivative)
    for i in eachindex(res)
        res[i] = expand_derivatives(res[i], simplify; throw_no_derivative)
    end
    return SConst(res)
end

executediff(op::LazyVectorOperator, arg::Num; kw...) = executediff(op, unwrap(arg); kw...)
executediff(op::LazyVectorOperator, arg::Number; kw...) = executediff(op, SConst(arg); kw...)

"""
$(TYPEDSIGNATURES)

Return `true` if `t` is a symbolic term whose operation is a lazy [`Grad`](@ref),
[`Divergence`](@ref), [`Curl`](@ref) or [`Laplacian`](@ref) (`E = false`), such as
`Grad(vars)(u)`. Wrapped values such as `Num` are unwrapped first. Eager (`E = true`)
results are plain expressions and `Differential`s, so this is `false` for them and for
[`is_derivative`](@ref) terms. Only the top-level operation of `t` is checked; use
[`Symbolics.hasnode`](@ref) to search subexpressions.

See also: [`is_laplacian`](@ref), [`is_derivative`](@ref).
"""
function is_vector_operator(t::SymbolicT)
    @match t begin
        BSImpl.Term(; f) && if f isa LazyVectorOperator end => true
        _ => false
    end
end
is_vector_operator(t) = iswrapped(t) && is_vector_operator(unwrap(t))

"""
$(TYPEDSIGNATURES)

Return `true` if `t` is a symbolic term whose operation is a lazy [`Laplacian`](@ref),
such as `Laplacian(vars)(u)`. Wrapped values such as `Num` are unwrapped first. A lazy
[`Divergence`](@ref) applied to a lazy [`Grad`](@ref) term is not a `Laplacian`, and neither is
the composition of a `Divergence` and a `Grad` over different or differently ordered variables.

See also: [`is_vector_operator`](@ref).
"""
function is_laplacian(t::SymbolicT)
    @match t begin
        BSImpl.Term(; f) && if f isa Laplacian{false} end => true
        _ => false
    end
end
is_laplacian(t) = iswrapped(t) && is_laplacian(unwrap(t))

Base.:(==)(a::Grad{E}, b::Grad{E}) where {E} = isequal(a.vars, b.vars)
Base.hash(a::Grad{E}, u::UInt) where {E} = hash(a.vars, u)
Base.:(==)(a::Divergence{E}, b::Divergence{E}) where {E} = isequal(a.vars, b.vars)
Base.hash(a::Divergence{E}, u::UInt) where {E} = hash(a.vars, u)
Base.:(==)(a::Curl{E}, b::Curl{E}) where {E} = isequal(a.vars, b.vars)
Base.hash(a::Curl{E}, u::UInt) where {E} = hash(a.vars, u)
Base.:(==)(a::Laplacian{E}, b::Laplacian{E}) where {E} = a.grad == b.grad && a.div == b.div
Base.hash(a::Laplacian{E}, u::UInt) where {E} = hash(a.div, hash(a.grad, u))

function Base.show(io::IO, ::Grad)
    warn_load_latexify()
    print(io, "∇")
end
Base.nameof(::Grad) = :∇

function Base.show(io::IO, ::Divergence)
    warn_load_latexify()
    print(io, "∇⋅")
end
Base.nameof(::Divergence) = Symbol("∇⋅")

function Base.show(io::IO, ::Laplacian)
    warn_load_latexify()
    print(io, "∇⋅∇")
end
Base.nameof(::Laplacian) = Symbol("∇⋅∇")
Base.:*(lap::Laplacian, D::Differential) = lap ∘ D
Base.:*(D::Differential, lap::Laplacian) = D ∘ lap
Base.broadcastable(lap::Laplacian) = Ref(lap)

function Base.show(io::IO, ::Curl)
    warn_load_latexify()
    print(io, "∇×")
end
Base.nameof(::Curl) = Symbol("∇×")
