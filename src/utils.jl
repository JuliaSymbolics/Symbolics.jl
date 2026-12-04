isblock(x) = length(x) == 1 && x[1] isa Expr && x[1].head == :block
function flatten_expr!(x)
    isblock(x) || return x
    x = MacroTools.striplines(x[1])
    filter!(z -> z isa Symbol || z.head != :line, x.args)
    xs = []
    for ex in x.args
        if Meta.isexpr(ex, :tuple)
            append!(xs, ex.args)
        else
            push!(xs, ex)
        end
    end
    xs
end

"""
    $(TYPEDSIGNATURES)

Equivalent to `unwrap_const ∘ unwrap`.
"""
value(x) = unwrap_const(unwrap(x))

function is_singleton(e)
    if iscall(e)
        op = operation(e)
        op === getindex && return true
        iscall(op) && return is_singleton(op) # recurse to reach getindex for array element variables
        return issym(op) && !SymbolicUtils.is_function_symbolic(op)
    else
        return issym(e)
    end
end

"""
    get_variables(e, varlist = nothing; kw...)

Return a vector of variables appearing in e, optionally restricting to variables in varlist.
Takes the same keyword arguments as `SymbolicUtils.search_variables`.

Note that the returned variables are not wrapped in the Num type.

Examples
≡≡≡≡≡≡≡≡

```julia
julia> @variables t x y z(t);

julia> Symbolics.get_variables(x + y + sin(z))
3-element Vector{SymbolicUtils.BasicSymbolic}:
 x
 y
 z(t)

julia> Symbolics.get_variables(x - y)
2-element Vector{SymbolicUtils.BasicSymbolic}:
 x
 y
```
"""
function get_variables(e; kw...)
    return search_variables(unwrap(e); kw...)
end

"""
    get_variables!(buffer, e; kwargs...)
    get_variables!(buffer, e, varlist; is_atomic = SymbolicUtils.default_is_atomic, kwargs...)

Append the symbolic variables found in `e` to the supplied mutable `buffer` and
return `buffer`. The expression is unwrapped before traversal, so the returned
variables are not wrapped in `Num`.

# Arguments

- `buffer`: a mutable collection accepted by
  [`SymbolicUtils.search_variables!`](https://symbolicutils.juliasymbolics.org/api/#SymbolicUtils.search_variables!).
- `e`: the symbolic expression to traverse.
- `varlist`: an optional collection restricting which expressions are treated
  as atomic variables.

# Keywords

- `is_atomic`: predicate used with the `varlist` form to select variables.
- `kwargs...`: keyword arguments forwarded to
  [`SymbolicUtils.search_variables!`](https://symbolicutils.juliasymbolics.org/api/#SymbolicUtils.search_variables!).

# Examples

```julia
julia> using Symbolics

julia> @variables x y

julia> buffer = Set{SymbolicUtils.BasicSymbolic}()
Set{SymbolicUtils.BasicSymbolic}()

julia> Symbolics.get_variables!(buffer, x + y) === buffer
true

julia> sort!(collect(buffer), by = string)
2-element Vector{SymbolicUtils.BasicSymbolic}:
 x
 y
```
"""
function get_variables!(buffer, e; kw...)
    return search_variables!(buffer, unwrap(e); kw...)
end

function _get_is_atomic(varlist, prev_atomic)
    let vars = Set(varlist), prev_atomic = prev_atomic
        function _is_atomic(ex)
            prev_atomic(ex) && ex in vars
        end
    end
end

function get_variables(e, varlist; is_atomic = SymbolicUtils.default_is_atomic, kw...)
    search_variables(unwrap(e); kw..., is_atomic = _get_is_atomic(varlist, is_atomic))
end

function get_variables!(buffer, e, varlist; is_atomic = SymbolicUtils.default_is_atomic, kw...)
    search_variables!(buffer, unwrap(e); kw..., is_atomic = _get_is_atomic(varlist, is_atomic))
end

"""
    get_differential_vars(e, varlist = nothing; sort::Bool = false)

Return a vector of differential variables appearing in `e`, optionally restricting to variables in `varlist`.

A differential variable is an expression where the operation is a `Differential`, such as `D(u)` where `D = Differential(x)`.

Note that the returned differential variables are not wrapped in the `Num` type.

# Examples
```jldoctest
julia> using Symbolics

julia> vars = @variables t x u(x, t); length(vars)
3

julia> D = Differential(x)
Differential(x, 1)

julia> Dt = Differential(t)
Differential(t, 1)

julia> expr = D(u) + Dt(u) + u + sin(D(u));

julia> Symbolics.get_differential_vars(expr; sort = true)
2-element Vector{SymbolicUtils.BasicSymbolicImpl.var"typeof(BasicSymbolicImpl)"{T} where T}:
 Differential(t, 1)(u(x, t))
 Differential(x, 1)(u(x, t))
```
"""
function get_differential_vars(e::Num, varlist = nothing; sort::Bool = false)
    get_differential_vars(unwrap(e), varlist; sort)
end
function get_differential_vars(e, varlist = nothing; sort::Bool = false)
    vars = Vector{BasicSymbolic}()
    get_differential_vars!(vars, e, varlist)
    if sort
        sort!(vars; by = string)
    end
    vars
end

get_differential_vars!(vars, e::Num, varlist=nothing) = get_differential_vars!(vars, value(e), varlist)
get_differential_vars!(vars, e, varlist=nothing) = vars

get_differential_vars!(vars, e::Number, varlist=nothing) = vars

function get_differential_vars!(vars, e::BasicSymbolic, varlist=nothing)
    if is_derivative(e)
        if isnothing(varlist) || any(isequal(e), varlist)
            push!(vars, e)
        end
    end
    
    if iscall(e)
        get_differential_vars!(vars, operation(e), varlist)
        foreach(x -> get_differential_vars!(vars, x, varlist), arguments(e))
    end
    
    unique!(vars)
    return vars
end

function get_differential_vars!(vars, e::Equation, varlist=nothing)
    get_differential_vars!(vars, e.lhs, varlist)
    get_differential_vars!(vars, e.rhs, varlist)
end

# Sym / Term --> Symbol
Base.Symbol(x::Num) = Symbol(unwrap(x))
tosymbol(t::Num; kwargs...) = tosymbol(value(t); kwargs...)

"""
    diff2term(x)

Convert a differentiated variable to a named symbolic variable, preserving field
and index accesses. Scalar and array wrappers are preserved.

```jldoctest
julia> using Symbolics

julia> vars = @variables x t u(x, t) z(t)[1:2]; length(vars)
4

julia> Dt = Differential(t)
Differential(t, 1)

julia> Dx = Differential(x)
Differential(x, 1)

julia> Symbolics.diff2term(Symbolics.value(Dx(Dt(u))))
uˍxt(x, t)

julia> Symbolics.diff2term(Symbolics.value(Dt(z[1])))
(zˍt(t))[1]

julia> isequal(Symbolics.diff2term(Dt(z[1:1])), Symbolics.diff2term(Dt(z))[1:1])
true
```
"""
function diff2term(O::SymbolicT)
    opchain = Differential[]
    inner = O
    while true
        @match inner begin
            BSImpl.Term(; f, args) && if f isa Differential end => begin
                isinteger(f.order) || throw(ArgumentError("`diff2term` only supports integer order derivatives."))
                push!(opchain, f)
                inner = args[1]
            end
            _ => break
        end
    end
    isempty(opchain) && return O

    # Array slices need not have a name, so rename their base variable.
    # References to SymbolicGetproperty / field_name / SymStruct are late-bound (from symstruct.jl).
    access_ops = Union{Symbol, SymbolicT}[]
    cur = inner
    while iscall(cur)
        f = operation(cur)
        args = arguments(cur)
        if f isa SymbolicGetproperty
            push!(access_ops, field_name(f))              # Symbol (field name)
            cur = args[1]
        elseif f === getindex
            push!(access_ops, cur)
            cur = args[1]
        else
            break
        end
    end

    if !isempty(access_ops)
        # Reconstruct D^n(cur) and apply diff2term to the base variable.
        diff_cur = cur
        for d in Iterators.reverse(opchain)    # opchain is outer→inner; reverse to build inside-out
            diff_cur = d(diff_cur)
        end
        result = diff2term(diff_cur)
        # Re-apply access ops (collected outer→inner, so reverse to apply inner-first).
        for op in Iterators.reverse(access_ops)
            if op isa Symbol
                T = symtype(result)
                result = unwrap(getproperty(SymStruct{T}(result), op))
            else
                result = result[unwrap_const.(arguments(op)[2:end])...]
            end
        end
        return result
    end

    if !hasname(inner)
        throw(ArgumentError("`diff2term` expects the derivative of a variable, got $O; call `expand_derivatives` first"))
    end
    return rename(inner, diff2term_name(inner, opchain))
end
diff2term(O::Num) = Num(diff2term(unwrap(O)))
diff2term(O::Arr{T, N}) where {T, N} = Arr{T, N}(diff2term(unwrap(O)))

const DIFF2TERM_SEPARATOR = 'ˍ'

function diff2term_name(x::SymbolicT, oplist::Vector)
    isempty(oplist) && return getname(x)
    io = IOBuffer()
    write(io, getname(x))
    seekstart(io)
    has_sep = false
    for c in readeach(io, Char)
        has_sep = c == DIFF2TERM_SEPARATOR
        has_sep && break
    end
    seekend(io)
    has_sep || write(io, DIFF2TERM_SEPARATOR)
    for op in oplist
        iv = getname(op.x)
        for _ in 1:floor(Int, op.order)
            write(io, iv)
        end
    end
    return Symbol(take!(io))
end

setname(v, name) = setmetadata(v, Symbolics.VariableSource, (:variables, name))

"""
    tosymbol(x::Union{Num,BasicSymbolic}; states=nothing, escape=true) -> Symbol

Convert `x` to a symbol. `states` are the states of a system, and `escape`
means if the target has escapes like `val"y(t)"`. If `escape` is false, then
it will only output `y` instead of `y(t)`.

# Examples

```jldoctest
julia> @variables t z(t)
2-element Vector{Num}:
    t
 z(t)

julia> Symbolics.tosymbol(z)
Symbol("z(t)")

julia> Symbolics.tosymbol(z; escape=false)
:z
```
"""
function tosymbol(t; states=nothing, escape=true)
    if issym(t)
        return nameof(t)
    elseif iscall(t)
        if issym(operation(t))
            if states !== nothing && !(t in states)
                return nameof(operation(t))
            end
            op = nameof(operation(t))
            args = arguments(t)
        elseif operation(t) isa Differential
            term = diff2term(t)
            if issym(term)
                return nameof(term)
            else
                op = Symbol(operation(term))
                args = arguments(term)
            end
        else
            op = Symbol(repr(operation(t)))
            args = arguments(t)
        end

        return escape ? Symbol(op, "(", join(args, ", "), ")") : op
    else
        return t
    end
end

function lower_varname(var::BasicSymbolic, idv, order)
    order == 0 && return var
    D = Differential(idv)
    for _ in 1:order
        var = D(var)
    end
    return diff2term(var)
end

function var_from_nested_derivative(x,i=0)
    x = unwrap(x)
    if issym(x)
        (x, i)
    elseif iscall(x)
        operation(x) isa Differential ?
            var_from_nested_derivative(first(arguments(x)), i + 1) : (x, i)
    else
        error("Not a well formed derivative expression $x")
    end
end

"""
    degree(p, sym=nothing)

Extract the degree of `p` with respect to `sym`.

# Examples

```jldoctest
julia> @variables x;

julia> Symbolics.degree(x^0)
0

julia> Symbolics.degree(x)
1

julia> Symbolics.degree(x^2)
2
```
"""
function degree(p, sym=nothing)
    p = value(p)
    sym = value(sym)
    if SymbolicUtils.isconst(p) || p isa Number
        return 0
    end
    if isequal(p, sym)
        return 1
    end
    if isterm(p)
        if operation(p) === (^)
            base, exp = arguments(p)
            return unwrap_const(exp) * degree(base, sym)
        elseif sym === nothing
            return 1
        else
            return Int(isequal(p, sym))
        end
    elseif ismul(p)
        return sum(degree(k^v, sym) for (k, v) in zip(keys(p.dict), values(p.dict)))
    elseif isadd(p)
        return maximum(degree(key, sym) for key in keys(p.dict))
    elseif isdiv(p)
        return degree(p.num, sym) - degree(p.den, sym)
    elseif issym(p)
        if sym === nothing
            return 1
        else
            return Int(isequal(p, sym))
        end
    end
    throw(DomainError(p, "Datatype $(typeof(p)) not accepted."))
end

"""
    coeff(p, sym=nothing)

Extract the coefficient of `p` with respect to `sym`.
Note that `p` might need to be expanded and/or simplified with `expand` and/or `simplify`.

For a nonconstant `sym`, throws a `DomainError` if more than one factor of an
unexpanded product has a nonzero coefficient with respect to `sym` (expand first),
if `sym` itself is a quotient, or if `sym` is a literal subexpression of the denominator.
For `sym = (n/d)^k` with a positive integer `k`, a fraction with zero coefficient in
its numerator raises a `DomainError` when its denominator has degree `k` in `d`,
or when `d` occurs in both its numerator and denominator. Functions and powers
with quotients in their arguments can be used as intact symbolic terms.

# Examples

```jldoctest
julia> @variables a x y;

julia> Symbolics.coeff(2a, x)
0

julia> Symbolics.coeff(3x + 2y, y)
2

julia> Symbolics.coeff(x^2 + y, x^2)
1

julia> Symbolics.coeff(2*x*y + y, x*y)
2
```
"""
function coeff(p, sym=nothing)
    # if `sym` is a product, iteratively compute the coefficient w.r.t. each term in `sym`
    if iscall(value(sym)) && operation(value(sym)) === (*)
        for t in arguments(value(sym))
            @assert !(t isa Number || SymbolicUtils.isconst(t)) "`coeff(p, sym)` does not allow `sym` containing numerical factors"
            p = coeff(p, t)
        end
        return p
    end
            
    p, sym = value(p), value(sym)

    if _isone(sym)
        sym = nothing
    end

    if isdiv(sym)
        throw(DomainError(sym, "coeff with a quotient as the symbolic term is not yet implemented."))
    end

    if issym(p) || SymbolicUtils.isconst(p) || isterm(p)
        sym === nothing ? 0 : Int(isequal(p, sym))
    elseif isadd(p)
        if sym===nothing
            p.coeff
        else
            sum(coeff(k, sym) * v for (k, v) in p.dict)
        end
    elseif ismul(p)
        args = arguments(p)
        coeffs = map(a -> coeff(a, sym), args)
        nonzero = findall(!_iszero, coeffs)
        if isempty(nonzero)
            return 0
        elseif sym !== nothing && length(nonzero) > 1
            throw(DomainError(p, "coeff cannot extract coefficient from unexpanded product where $sym appears in multiple factors; call expand first."))
        else
            @views prod(Iterators.flatten((coeffs[nonzero], args[findall(_iszero, coeffs)])))
        end
    elseif isdiv(p)
        numerator, denominator = arguments(p)
        if !SymbolicUtils.query(isequal(sym), denominator)
            c = coeff(numerator, sym)
            if _iszero(c) && ispow(sym)
                base, exponent = arguments(sym)
                exponent = unwrap_const(exponent)
                if isdiv(base) && exponent isa Real && isinteger(exponent) && exponent > 0
                    d = arguments(base)[2]
                    if isequal(degree(denominator, d), exponent) ||
                            all(p -> SymbolicUtils.query(isequal(d), p), (numerator, denominator))
                        throw(DomainError(sym, "coeff with negative powers is not yet implemented."))
                    end
                end
            end
            c / denominator
        else
            throw(DomainError(p, "coeff on fractions is not yet implemented."))
        end
    else
        p isa Number && return sym === nothing ? p : 0
        p isa BasicSymbolic && return coeff(p, sym)
        throw(DomainError(p, "Datatype $(typeof(p)) not accepted."))
    end
end

### Nums <--> Polys

const DP = DynamicPolynomials
# extracting underlying polynomial and coefficient type from Polyforms
underlyingpoly(x::Number) = x
coefftype(x::Number) = typeof(x)
coefftype(x::DP.Polynomial) = eltype(MP.coefficients(x))

as_concrete_polynomial(x::Number) = x
function as_concrete_polynomial(x::DP.Polynomial)
    coeffs = MP.coefficients(x)
    isconcretetype(eltype(coeffs)) && return x
    isempty(coeffs) && return poly_to_coefftype(Int, x)
    T = typeof(coeffs[1])
    for coeff in coeffs
        T = promote_type(T, typeof(coeff))
    end
    poly_to_coefftype(T, x)
end

function as_concrete_polynomial(x::SymbolicUtils.PolyVarT)
    mv = DP.MonomialVector{SymbolicUtils.PolyVarOrder, SymbolicUtils.MonomialOrder}([x], [Int[1]])
    return DP.Polynomial(Int[1], mv)
end

function poly_to_coefftype(::Type{T}, x::DP.Polynomial) where {T}
    DP.Polynomial(Vector{T}(MP.coefficients(x)), MP.monomials(x))
end

#=
Converts an array of symbolic polynomials
into an array of DynamicPolynomials.Polynomials
=#
function symbol_to_poly(sympolys::AbstractArray)
    @assert !isempty(sympolys) "Empty input."

    # standardize input
    stdsympolys = map(unwrap, sympolys)
    sort!(stdsympolys, lt = (<ₑ))

    symidx = findfirst(x -> x isa BasicSymbolic, stdsympolys)
    varT = vartype(stdsympolys[symidx])

    poly_to_bs = Bijections.Bijection{SymbolicUtils.PolyVarT, BasicSymbolic{varT}}()
    bs_to_poly = Bijections.active_inv(poly_to_bs)

    vars = BasicSymbolic{varT}[]
    for f in stdsympolys
        append!(vars, get_variables(f))
    end
    unique!(vars)
    sort!(vars, lt = (<ₑ))
    for var in vars
        SymbolicUtils.to_poly!(poly_to_bs, bs_to_poly, var)
    end

    polyforms = map(f -> as_concrete_polynomial(SymbolicUtils.to_poly!(poly_to_bs, bs_to_poly, f)), stdsympolys)
    # Discover common coefficient type
    commontype = mapreduce(coefftype, promote_type, polyforms, init = Int)
    @assert commontype <: Union{Integer, Rational} "Only integer and rational coefficients are supported as input."

    polynoms = map(Base.Fix1(poly_to_coefftype, commontype), polyforms)

    return polynoms, poly_to_bs
end

#=
Converts an array of AbstractPolynomialLike`s into an array of
symbolic expressions mapping variables w.r.t pvar2sym
=#
function poly_to_symbol(polys, poly_to_bs)
    map(Base.Fix1(SymbolicUtils.from_poly, poly_to_bs), polys)
end

"""
    symbolic_to_float(x::Union{Num, BasicSymbolic})::Union{AbstractFloat, BasicSymbolic}

If the symbolic value is exactly equal to a number, converts the symbolic value
to a floating point number. Otherwise retains the symbolic value.

## Examples

```julia
symbolic_to_float((1//2 * x)/x) # 0.5
symbolic_to_float((1/2 * x)/x) # 0.5
symbolic_to_float((1//2)*√(279//4)) # 4.175823272122517
```
"""
function symbolic_to_float end
symbolic_to_float(x::Num) = symbolic_to_float(unwrap(x))
symbolic_to_float(x::Number) = x
function symbolic_to_float(x::SymbolicUtils.BasicSymbolic)
    unwrap_const(SymbolicUtils.evaluate(x))
end

"""
    numerator(x)

Return the numerator of the symbolic expression `x`.

Examples
========
```julia-repl
julia> numerator(x/y)
x
```
"""
function Base.numerator(x::Union{Num, BasicSymbolic})
    x = unwrap(x)
    if iscall(x) && operation(x) == /
        x = arguments(x)[1] # get numerator
    end
    return wrap(x)
end

"""
    denominator(x)

Return the denominator of the symbolic expression `x`.

Examples
========
```julia-repl
julia> denominator(x/y)
y
```
"""
function Base.denominator(x::Union{Num, BasicSymbolic})
    x = unwrap(x)
    if iscall(x) && operation(x) == /
        x = arguments(x)[2] # get denominator
    else
        x = 1
    end
    return wrap(x)
end

"""
    arguments(x, op::Function)

Get the arguments of the symbolic expression `x` with respect to the operation or function `op`.
"""
function arguments(x, op::Function)
    x = unwrap(x)
    if iscall(x) && operation(x) == op
        args = [arguments(arg, op) for arg in arguments(x)] # recurse into each argument and obtain its factors
        args = reduce(vcat, args) # concatenate array of arrays into one array
    else
        args = [wrap(x)] # base case
    end
    return args
end

"""
    terms(x)

Get the terms of the symbolic expression `x`.

Examples
========
```julia-repl
julia> terms(-x + y - z)
3-element Vector{Num}:
 -z
  y
 -x
```
"""
terms(x) = arguments(x, +)

"""
    factors(x)

Get the factors of the symbolic expression `x`.

Examples
========
```julia-repl
julia> factors(2 * x * y)
3-element Vector{Num}:
 2
 y
 x
```
"""
factors(x) = arguments(x, *)

"""
    evaluate(eq::Equation, subs)
    evaluate(ineq::Inequality, subs)

Evaluate the equation `eq` or inequality `ineq`. `subs` is a dictionary of variable to numerical value substitutions. 
If both sides of the equation or inequality are numeric, then the result is a boolean.
An array-valued inequality is `true` if it holds for every element.
                    
Both inequalities include equality and use `isless` and `isequal` for ordered values.
Positive and negative zero compare equal for Julia's built-in floating-point types.
Either inequality returns false when comparable operands include an unordered value such as `NaN`.

# Examples
```julia-repl
julia> @variables x y
julia> eq = x ~ y
julia> evaluate(eq, Dict(x => 1, y => 1))
true

julia> ltr = x ≲ y
julia> evaluate(ltr, Dict(x => 1, y => 2))
true

julia> gtr = x ≳ y
julia> evaluate(gtr, Dict(x => 1, y => 2))
false
```
"""
function evaluate end

function evaluate(eq::Equation, subs)
    lhs = substitute(eq.lhs, subs)
    rhs = substitute(eq.rhs, subs)
    return isequal(lhs, rhs)
end

_unordered_before_promotion(x, other) = false

function _evaluate_leq(a, b)
    (isunordered(a) || isunordered(b)) && return false
    # An applicable scalar comparison can require promotion of a wrapped NaN.
    if _unordered_before_promotion(a, b) || _unordered_before_promotion(b, a)
        applicable(isless, a, b) && return false
    end
    normalize_zero(x) = x
    normalize_zero(x::Union{Float16, Float32, Float64, BigFloat}) = iszero(x) ? zero(x) : x
    lhs, rhs = normalize_zero(a), normalize_zero(b)
    ordered = isless(lhs, rhs) || isequal(lhs, rhs)
    numeric_nan(x) = x isa Number && isnan(x)
    return ordered && !numeric_nan(a) && !numeric_nan(b)
end

function evaluate(ineq::Inequality, subs)
    if is_array_operand(ineq.lhs) || is_array_operand(ineq.rhs)
        return all(i -> evaluate(i, subs), scalarize(ineq))
    end
    lhs = substitute(ineq.lhs, subs)
    rhs = substitute(ineq.rhs, subs)
    if (ineq.relational_op == geq)
        return if SymbolicUtils.isconst(rhs) && SymbolicUtils.isconst(lhs)
            _evaluate_leq(unwrap_const(rhs), unwrap_const(lhs))::Bool
        else
            isless(rhs, lhs)
        end
    elseif (ineq.relational_op == leq)
        return if SymbolicUtils.isconst(lhs) && SymbolicUtils.isconst(rhs)
            _evaluate_leq(unwrap_const(lhs), unwrap_const(rhs))::Bool
        else
            isless(lhs, rhs)
        end
    else
        throw(ArgumentError("Inequality $ineq not supported"))
    end
end

function evaluate(x, subs)
    unwrap_const(substitute(x, subs; fold = Val(true)))
end

vartype_from_args(::BasicSymbolic{T}, args...) where {T} = T
vartype_from_args(_, args...) = vartype_from_args(args...)
vartype_from_args() = error("Cannot infer `vartype`.")

# Returns (pow, rest) such that term = sym^pow * rest.
# `rest` is a Number when sym^pow accounts for all symbolic content; otherwise a Num.
function _gather_split(term, sym)
    isequal(term, sym) && return 1, 1
    if !ismul(term)
        return 0, wrap(term)
    end
    pow = 0
    for (k, v) in term.dict
        if isequal(k, sym)
            pow = v
            break
        end
    end
    iszero(pow) && return 0, wrap(term)
    # Reconstruct the factor that remains after cancelling sym^pow.
    rest = term.coeff
    for (k, v) in term.dict
        isequal(k, sym) && continue
        rest = rest * wrap(k)^v   # promotes to Num on first symbolic factor
    end
    return pow, rest
end

"""
    gather_factor(expr, sym)
    gather_factor(expr, syms::AbstractArray)

Collect the additive terms of `expr` by grouping them according to the powers
of `sym` that they contain. Equivalent to SymPy's `collect`.

Operates directly on the `dict`-based representation of the `Add` / `Mul`
IR nodes for efficiency.

For multiple symbols, collection is applied sequentially left-to-right.

# Examples

```jldoctest
julia> @variables a b x;

julia> gather_factor(a*b*x + a*b + b*x, x)
a*b + (b + a*b)*x

julia> gather_factor(a*b*x + a*b + b*x, b)
(a + x + a*x)*b

julia> gather_factor(x^2 + 2x + 1, x)
1 + 2x + x^2
```
"""
function gather_factor(expr, sym)
    expr = expand(unwrap(expr))
    sym  = unwrap(sym)

    # power-of-sym => accumulated symbolic coefficient
    powers = Dict{Number, Any}()

    function _accum!(pow, contrib)
        prev = get(powers, pow, nothing)
        powers[pow] = prev === nothing ? contrib : prev + contrib
    end

    if isadd(expr)
        if !iszero(expr.coeff)
            _accum!(0, expr.coeff)
        end
        for (term, num_coeff) in expr.dict
            pow, rest = _gather_split(term, sym)
            _accum!(pow, num_coeff * rest)
        end
    else
        pow, rest = _gather_split(expr, sym)
        _accum!(pow, rest)
    end

    # Reconstruct: Σ coeff_n * sym^n
    sym_w  = wrap(sym)
    result = nothing
    for (pow, c) in powers
        term_part = if iszero(pow)
            c isa Num ? c : wrap(c)
        elseif isone(pow)
            c * sym_w
        else
            c * sym_w^pow
        end
        result = result === nothing ? term_part : result + term_part
    end
    return result === nothing ? wrap(0) : result
end

"""
    gather_factor(expr, syms::AbstractArray)

Apply [`gather_factor`](@ref) sequentially for each element of `syms`.
"""
function gather_factor(expr, syms::AbstractArray)
    for sym in syms
        expr = gather_factor(expr, sym)
    end
    return expr
end
