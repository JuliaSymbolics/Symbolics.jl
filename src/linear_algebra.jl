function nterms(t::SymbolicT, cache::Base.IdDict{SymbolicT, Int} = Base.IdDict{SymbolicT, Int}())
    closure = let t = t, cache = cache
        function __closure()
            iscall(t) || return 1
            return sum(Base.Fix2(nterms, cache), arguments(t))
        end
    end
    return get!(closure, cache, t)
end
const _SymScalar = Union{SymbolicScalar, Complex{Num}}

nterms(t::SymbolicScalar) = nterms(unwrap(t))
nterms(t::SymbolicScalar, cache) = nterms(unwrap(t), cache)
nterms(t::Complex{Num}) = nterms(real(t)) + nterms(imag(t))
nterms(t::Complex{Num}, cache) = nterms(real(t), cache) + nterms(imag(t), cache)

"""
    sym_lu(A; check = true)

LU factorization of a symbolic matrix with soft (expression-size) pivoting.

At each column `k`, the pivot row is chosen as the eligible entry with the fewest
symbolic terms (`nterms`). A pivot that is symbolically nonzero can evaluate to zero
after substitution, producing nested `0/0`-style fractions and `NaN`.

For a closed-form solve, the Laplace expansion paths `inv(A) * b` and Cramer's rule
via `det` avoid division by individual symbolic pivots. With defined coefficients
and `det(A) ≠ 0`, these formulas give the solution in exact arithmetic.
Floating-point evaluation can lose accuracy or range. Laplace expansion costs grow
factorially with matrix size. For a numeric result, substitute into `A` and `b`
first and solve the resulting numeric system with backslash.
"""
function sym_lu(A::AbstractMatrix{T}; check = true) where {T <: _SymScalar}
    nterms_cache = Base.IdDict{SymbolicT, Int}()
    SINGULAR = typemax(Int)
    m, n = size(A)
    F = Matrix{T}(undef, size(A)...)
    copyto!(F, A)
    minmn = min(m, n)
    p = Vector{LinearAlgebra.BlasInt}(undef, minmn)
    info = 0
    for k in 1:minmn
        kp = k
        amin = SINGULAR
        for i in k:m
            absi = _iszero(F[i, k]) ? SINGULAR : nterms(F[i, k], nterms_cache)
            if absi < amin
                kp = i
                amin = absi
            end
        end

        p[k] = kp

        if amin == SINGULAR && iszero(info)
            info = k
        end

        # swap
        for j in 1:n
            F[k, j], F[kp, j] = F[kp, j], F[k, j]
        end

        for i in (k + 1):m
            F[i, k] = F[i, k] / F[k, k]
        end
        for j in (k + 1):n
            for i in (k + 1):m
                F[i, j] = F[i, j] - F[i, k] * F[k, j]
            end
        end
    end
    check && LinearAlgebra.checknonsingular(info)
    return LU(F, p, convert(LinearAlgebra.BlasInt, info))
end

"""
    solve_for(eqs, vars; simplify = false, check = true)

Deprecated. Use [`Symbolics.symbolic_linear_solve`](@ref) instead, which takes the same
arguments and returns the same result.

`solve_for` was the original name for Symbolics' linear equation solver. It was renamed to
`symbolic_linear_solve` when [`Symbolics.symbolic_solve`](@ref) was added, so that the two
solvers have names that say how they differ: `symbolic_solve` handles nonlinear (polynomial)
systems and returns all roots, while `symbolic_linear_solve` solves a linear system by
factorization and returns the single solution.

Calling `solve_for` forwards to `symbolic_linear_solve` and emits a deprecation warning. It
will be removed in the next breaking release.
"""
function solve_for(eq::Any, var::Any; simplify = false, check = true)
    Base.depwarn("solve_for is deprecated, please use symbolic_linear_solve instead.", :solve_for)
    return symbolic_linear_solve(eq, var; simplify = simplify, check = check)
end

"""
$(TYPEDSIGNATURES)

Solve equation(s) `eqs` for a set of variables `vars`.

Assumes `length(eqs) == length(vars)`

Currently only works if all equations are linear. `check` if the expr is linear
w.r.t `vars`.

# Examples
```jldoctest
julia> @variables x y
2-element Vector{Num}:
 x
 y

julia> Symbolics.symbolic_linear_solve(x + y ~ 0, x)
-y

julia> all(Symbolics.value.(Symbolics.symbolic_linear_solve([x + y ~ 0, x - y ~ 2], [x, y])) .== [1, -1])
true
```
"""
function symbolic_linear_solve(eq, var; simplify = false, check = true) # scalar case
    # simplify defaults for `false` as canonicalization should handle most of
    # the cases.
    a, b, islinear = linear_expansion(eq, var)
    check && @assert islinear
    islinear || return nothing
    # a * x + b = 0
    x = __solve(a, b, simplify)
    simplify || return x
    if x isa Union{SymbolicT, SymbolicScalar}
        return SymbolicUtils.simplify(x)
    end
    map!(SymbolicUtils.simplify, x, x)
    return x
end

function __solve(a::AbstractArray{SymbolicT}, b::AbstractArray{SymbolicT}, simplify::Bool)
    @inbounds for i in eachindex(b)
        b[i] = -b[i]
    end
    return _solve(a, b, simplify)
end
function __solve(a::SymbolicT, b::SymbolicT, simplify::Bool)
    if (a === COMMON_ZERO) || _iszero(a)
        return SymbolicUtils.Const{VartypeT}(NaN)
    end
    return a \ -b
end
function __solve(a::T, b::S, simplify::Bool) where {T <: SymbolicScalar, S <: SymbolicScalar}
    return wrap_as(result_wrapper(T, S), __solve(unwrap(a), unwrap(b), simplify))
end

symbolic_linear_solve(eq::Equation, var::T; x...) where {T <: AbstractArray} = symbolic_linear_solve([eq], var; x...)
function symbolic_linear_solve(eq::AbstractArray, var::SymbolicScalar; x...)
    res = symbolic_linear_solve(eq, [var]; x...)
    return res === nothing ? nothing : first(res)
end


function _solve(A::AbstractMatrix{SymbolicT}, b, do_simplify)
    if all(_is_real_symtype, A) && all(_is_real_symtype, b)
        return _solve(Num.(A, Val(false)), Num.(b, Val(false)), do_simplify)
    else
        return _solve(CNum.(A, Val(false)), CNum.(b, Val(false)), do_simplify)
    end
end
function _solve(
        A::AbstractMatrix{T}, b::Union{AbstractArray{T}, AbstractArray{SymbolicT}}, do_simplify
    ) where {T <: SymbolicScalar}
    for i in eachindex(A)
        A[i] = T(SymbolicUtils.quick_cancel(unwrap(A[i])))
    end
    for i in eachindex(b)
        b[i] = b isa AbstractArray{T} ? T(SymbolicUtils.quick_cancel(unwrap(b[i]))) : SymbolicUtils.quick_cancel(b[i])
    end
    sol = sym_lu(A) \ b
    return do_simplify ? SymbolicUtils.simplify_fractions.(sol) : sol
end

function symsub!(A::UpperTriangular, b::AbstractVector, x::AbstractVector = b)
    Base.require_one_based_indexing(A, b, x)
    n = size(A, 2)
    if !(n == length(b) == length(x))
        throw(DimensionMismatch("second dimension of left hand side A, $n, length of output x, $(length(x)), and length of right hand side b, $(length(b)), must be equal"))
    end
    @inbounds for j in n:-1:1
        _iszero(A.data[j, j]) && throw(SingularException(j))
        xj = x[j] = b[j] / A.data[j, j]
        for i in (j - 1):-1:1
            sub = _isone(xj) ? A.data[i, j] : A.data[i, j] * xj
            if !_iszero(sub)
                b[i] -= sub
            end
        end
    end
    return x
end

function symsub!(A::UnitLowerTriangular, b::AbstractVector, x::AbstractVector = b)
    Base.require_one_based_indexing(A, b, x)
    n = size(A, 2)
    if !(n == length(b) == length(x))
        throw(DimensionMismatch("second dimension of left hand side A, $n, length of output x, $(length(x)), and length of right hand side b, $(length(b)), must be equal"))
    end
    @inbounds for j in 1:n
        xj = x[j] = b[j]
        for i in (j + 1):n
            sub = _isone(xj) ? A.data[i, j] : A.data[i, j] * xj
            if !_iszero(sub)
                b[i] -= sub
            end
        end
    end
    return x
end

# Restricting the storage types avoids ambiguities with LinearAlgebra's strided `lu`.
function LinearAlgebra.lu(
        A::Union{Adjoint{<:_SymScalar}, Transpose{<:_SymScalar}, Array{<:_SymScalar}};
        check = true, kw...
    )
    return sym_lu(A; check = check)
end

const _SymEltype = Union{BasicSymbolic, _SymScalar}
# The two-argument methods mirror LinearAlgebra's own signatures so that its strided and
# sparse `ldiv!` methods do not take precedence over the symbolic substitution.
for T in (UpperTriangular, UnitLowerTriangular)
    @eval begin
        LinearAlgebra.ldiv!(A::$T{<:_SymEltype}, b::StridedVector{<:_SymEltype}) = symsub!(A, b, b)
        LinearAlgebra.ldiv!(A::$T{<:_SymEltype}, b::AbstractVector{<:_SymEltype}, x::AbstractVector{<:_SymEltype}) = symsub!(A, b, x)
    end
    for S in (:(StridedMatrix{E}), :(Adjoint{E, <:StridedMatrix{E}}), :(Transpose{E, <:StridedMatrix{E}}))
        @eval LinearAlgebra.ldiv!(A::$T{E, <:$S}, b::SparseVector{<:_SymEltype}) where {E <: _SymEltype} = symsub!(A, b, b)
    end
end

minor(B, j) = @view B[2:end, 1:size(B, 2) .!= j]
minor(B, i, j) = @view B[1:size(B, 1) .!= i, 1:size(B, 2) .!= j]
function LinearAlgebra.det(A::AbstractMatrix{<:_SymScalar}; laplace = true)
    if laplace
        n = LinearAlgebra.checksquare(A)
        if n == 1
            return A[1, 1]
        elseif n == 2
            return A[1, 1] * A[2, 2] - A[1, 2] * A[2, 1]
        else
            return sum(
                (-1)^(1 + j) * A[1, j] * det(minor(A, j), laplace = true)
                    for j in axes(A, 2)
            )
        end
    else
        if istriu(A) || istril(A)
            return det(UpperTriangular(A))
        end
        return det(lu(A; check = false))
    end
end

Base.inv(A::AbstractMatrix{<:_SymScalar}; laplace = true) = _invl(A; laplace = laplace)
Base.inv(A::StridedMatrix{<:_SymScalar}; laplace = true) = _invl(A; laplace = laplace)

function _invl(A::AbstractMatrix{<:_SymScalar}; laplace = true)
    if laplace
        n = LinearAlgebra.checksquare(A)
        A⁻¹ = similar(A)
        idet = 1 / det(A; laplace = true)
        if n == 1
            A⁻¹[1, 1] = idet
            return A⁻¹
        end
        for i in 1:size(A, 1)
            for j in 1:size(A, 1)
                A⁻¹[i, j] = (-1)^(i + j) * det(minor(A, j, i); laplace = true) * idet
            end
        end
        return A⁻¹
    else
        if istriu(A) || istril(A)
            return inv(UpperTriangular(A))
        end
        return inv(lu(A; check = false))
    end
end

"""
    (a, b, islinear) = linear_expansion(t, x)

When `islinear`, return `a` and `b` such that `a * x + b == t`. Instead of calling
`linear_expansion` multiple times with the same `x`, prefer using
[`Symbolics.LinearExpander`](@ref).
"""
function linear_expansion(t, x::Num)
    a, b, islin = linear_expansion(t, unwrap(x))
    return wrap_expansion(t, a), wrap_expansion(t, b), islin
end

# The coefficients have the domain of `t`, which an `Equation` or `SymbolicT` only knows by value.
wrap_expansion(::T, coeff) where {T <: Number} = wrap_as(result_wrapper(T), coeff)
wrap_expansion(t, coeff) = wrap_scalar(coeff)

@inline function linear_expansion(t, x::SymbolicT)
    return LinearExpander(x)(unwrap(t))
end

"""
    (A, b, islinear) = linear_expansion(t, x; get_linear_expander_of = LinearExpander)

When `islinear`, return a matrix `A` and vector `b` such that `A * x + b == t`.
`islinear` means that `t` is linear in all of `x` jointly, so a product of two of the variables
in `x` is not linear.

`get_linear_expander_of` must be a function accepting a single `SymbolicT` variable,
and returning a [`Symbolics.LinearExpander`](@ref) for it. This is to allow the method to utilize
a pre-constructed cache of `LinearExpander`s maintained by the user.
"""
function linear_expansion(
        ts::AbstractArray{T}, xs::AbstractArray{S}; get_linear_expander_of = LinearExpander
    ) where {T <: Union{SymbolicScalar, Complex{Num}, SymbolicT, Equation}, S <: Union{SymbolicT, SymbolicScalar}}
    ts = vec(ts)
    xs = vec(xs)
    A = Matrix{SymbolicT}(undef, length(ts), length(xs))
    bvec = Vector{SymbolicT}(undef, length(ts))
    # To avoid `#undef` entries in case of an early exit `return`
    fill!(A, COMMON_ZERO)
    fill!(bvec, COMMON_ZERO)
    map!(bvec, ts) do t
        if t isa Equation
            return t.rhs - t.lhs
        elseif t isa SymbolicScalar
            return unwrap(t)
        elseif t isa Complex{Num}
            return unwrap(CNum(t))
        else
            return t
        end
    end
    lexes = Vector{LinearExpander}(undef, length(xs))
    map!(get_linear_expander_of, lexes, xs)
    # What the expanders look for: the variables, and the array `u` of an element `u[i]`
    vars = Set{SymbolicT}()
    for lex in lexes
        push!(vars, lex.x)
        lex.arr isa SymbolicT && push!(vars, lex.arr)
    end
    for (j, lex) in enumerate(lexes)
        for (i, t) in enumerate(bvec)
            a, resid, islin = lex(t)
            islin || return A, bvec, false
            # The variables are expanded one at a time, so `a` can still contain the ones
            # not expanded yet (`x * y` gives `y` as the coefficient of `x`). Then `ts` is
            # not linear in `xs` jointly.
            if !SymbolicUtils.isconst(a) && SymbolicUtils.query(in(vars), a)
                for later in @view lexes[(j + 1):end]
                    c, _, islin = later(a)
                    (islin && _iszero(c)) || return A, bvec, false
                end
            end
            A[i, j] = a
            bvec[i] = resid
        end
    end
    return A, bvec, true
end
@inline trivial_linear_expansion(t, x) = isequal(t, x) ? (COMMON_ONE, COMMON_ZERO, true) : (COMMON_ZERO, t, true)

is_expansion_leaf(t) = !iscall(t) || (operation(t) isa Operator)
@noinline throw_bad_expansion() = error("The operation is an Operator. This should never happen.")

const LinearExpansionResultT = Tuple{SymbolicT, SymbolicT, Bool}
"""
    $TYPEDEF

A functor which acts as the workhorse for [`Symbolics.linear_expansion`](@ref). The operation
`linear_expansion(t::Symbolics.SymbolicT, x::Symbolics.SymbolicT)` can equivalently be
phrased as `LinearExpander(x)(t)`. This functor caches data during processing, and thus
several `linear_expansion` calls with the same `x` can be rephrased as multiple calls to
`LinearExpansion(x)`. This can help avoid repeated computation and allocations.
"""
struct LinearExpander
    x::SymbolicT
    arr::Union{SymbolicT, Nothing}
    occursin_cache::Dict{SymbolicT, Bool}
    result_cache::Dict{SymbolicT, LinearExpansionResultT}
    strict::Bool
end

"""
    $TYPEDSIGNATURES

Create a `LinearExpander`. If `strict == true`, `ex` occurring in the condition of `ifelse`
will not be considered linear.

Expansion in a compound coordinate is structural. Use an atomic complex variable if the
coordinate must be recognized after sums have been flattened.
"""
function LinearExpander(ex::SymbolicT; strict = false)
    return @match ex begin
        BSImpl.Term(; f, args) && if f === getindex end => begin
            LinearExpander(ex, args[1], Dict{SymbolicT, Bool}(ex => true, args[1] => true), Dict{SymbolicT, LinearExpansionResultT}(), strict)
        end
        _ => LinearExpander(ex, nothing, Dict{SymbolicT, Bool}(ex => true), Dict{SymbolicT, LinearExpansionResultT}(), strict)
    end
end
LinearExpander(ex::SymbolicScalar; kw...) = LinearExpander(unwrap(ex); kw...)
LinearExpander(ex::Complex{Num}; kw...) = LinearExpander(unwrap(CNum(ex)); kw...)

@inline function _linear_expansion_predicate(lex::LinearExpander, t::SymbolicT)
    (; x, arr) = lex
    isequal(t, x) && return true
    return arr isa SymbolicT && isequal(t, arr) && return true
end

function _linear_expansion_occursin(lex::LinearExpander, t::SymbolicT)
    (; x, arr, occursin_cache) = lex
    cached = get(occursin_cache, t, nothing)
    if cached isa Bool
        return cached
    end
    _linear_expansion_predicate(lex, t) && return true
    iscall(t) || return false
    return occursin_cache[t] = any(Base.Fix1(_linear_expansion_occursin, lex), arguments(t))
end

function _linear_expansion_recurse(lex::LinearExpander, t::SymbolicT)
    result = get(lex.result_cache, t, nothing)
    if result isa LinearExpansionResultT
        return result
    end
    result = lex(t)
    lex.result_cache[t] = result
    return result
end

# _linear_expansion always returns `SymbolicT`
(lex::LinearExpander)(t) = (COMMON_ZERO, SConst(t), true)

function (lex::LinearExpander)(t::Equation)
    a₂, b₂, islinear = lex(t.rhs)
    islinear || return (COMMON_ZERO, COMMON_ZERO, false)
    a₁, b₁, islinear = lex(t.lhs)
    # t.rhs - t.lhs = 0
    return (a₂ - a₁, b₂ - b₁, islinear)
end

(lex::LinearExpander)(t::SymbolicScalar) = lex(unwrap(t))
(lex::LinearExpander)(t::Complex{Num}) = lex(unwrap(CNum(t)))

const SUPPORTS_LINEAR_EXPANDER_NEED_REMAINDER = true

function (lex::LinearExpander)(t::SymbolicT; need_remainder::Bool = true)
    (; x) = lex
    is_expansion_leaf(t) && return trivial_linear_expansion(t, x)
    isequal(t, x) && return (COMMON_ONE, COMMON_ZERO, true)
    _linear_expansion_occursin(lex, t) || return (COMMON_ZERO, t, true)

    return @match t begin
        BSImpl.Term(; f) && if f isa Operator end => throw_bad_expansion()
        BSImpl.AddMul(; coeff, dict, variant, type, shape) => begin
            if variant === SymbolicUtils.AddMulVariant.ADD
                # `t = coeff + Σ v*k` with each `k = a_k*x + b_k`. Addends free of
                # `x` have `a_k == 0` and `b_k === k`, so keep them in the original
                # dict and only splice in the ones that change, instead of re-summing
                # (re-hashconsing) every addend.
                a_buffer = SArgsT()
                b_newdict = dict
                b_extras = SArgsT()
                b_dirty = false
                for (k, v) in dict
                    a, b, islin = _linear_expansion_recurse(lex, k)
                    islin || return (COMMON_ZERO, COMMON_ZERO, false)
                    if _iszero(a) && isequal(b, k)
                        continue
                    end
                    _iszero(a) || push!(a_buffer, a * v)
                    # When the caller doesn't need the remainder skip rebuilding it:
                    need_remainder || continue
                    if !b_dirty
                        b_newdict = copy(dict)
                        b_dirty = true
                    end
                    delete!(b_newdict, k)
                    _iszero(b) || push!(b_extras, b * v)
                end
                a = isempty(a_buffer) ? COMMON_ZERO : SymbolicUtils.add_worker(VartypeT, a_buffer)
                need_remainder || return (a, COMMON_ZERO, true)
                if !b_dirty
                    return a, t, true
                end
                b_type = _is_real_symtype(type) ? type :
                    foldl(b_newdict; init = typeof(coeff)) do T, (term, c)
                        SymbolicUtils.promote_symtype(+, T, SymbolicUtils.promote_symtype(*, symtype(term), typeof(c)))
                end
                b = SymbolicUtils.Add{VartypeT}(coeff, b_newdict; type = b_type, shape)
                if !isempty(b_extras)
                    push!(b_extras, b)
                    b = SymbolicUtils.add_worker(VartypeT, b_extras)
                end
                return a, b, true
            else
                a = COMMON_ZERO
                b = COMMON_ZERO
                k = COMMON_ZERO
                newdict = dict
                dirty = false
                extras = SArgsT()
                for (_k, _v) in dict
                    _a, _b, islin = _linear_expansion_recurse(lex, _k)
                    islin || return (COMMON_ZERO, COMMON_ZERO, false)
                    _a_zero = _iszero(_a)
                    if _a_zero
                        isequal(_b, _k) && continue
                        if !dirty
                            newdict = copy(dict)
                            dirty = true
                        end
                        delete!(newdict, _k)
                        if SymbolicUtils.ismul(_b)
                            push!(extras, _b^_v)
                        else
                            newdict[_b] = _v
                        end
                        continue
                    end
                    _a_zero && continue
                    a === COMMON_ZERO || return (COMMON_ZERO, COMMON_ZERO, false)
                    _isone(_v) || return (COMMON_ZERO, COMMON_ZERO, false)
                    a = _a
                    b = _b
                    k = _k
                end
                if a === COMMON_ZERO
                    dirty || return (COMMON_ZERO, t, true)
                    b_type = _is_real_symtype(type) ? type :
                        foldl((T, (kk, vv)) -> promote_type(T, SymbolicUtils.promote_symtype(^, symtype(kk), typeof(vv))), newdict; init = typeof(coeff))
                    b = SymbolicUtils.Mul{VartypeT}(coeff, newdict; type = b_type, shape)
                    if !isempty(extras)
                        push!(extras, b)
                        b = SymbolicUtils.mul_worker(VartypeT, extras)
                    end
                    return (COMMON_ZERO, b, true)
                end
                if !dirty
                    newdict = copy(dict)
                end
                delete!(newdict, k)
                tmp_type = _is_real_symtype(type) ? type :
                    foldl((T, (kk, vv)) -> promote_type(T, SymbolicUtils.promote_symtype(^, symtype(kk), typeof(vv))), newdict; init = typeof(coeff))
                tmp = SymbolicUtils.Mul{VartypeT}(coeff, newdict; type = tmp_type, shape)
                if !isempty(extras)
                    push!(extras, tmp)
                    tmp = SymbolicUtils.mul_worker(VartypeT, extras)
                end
                return (a * tmp, b * tmp, true)
            end
        end
        BSImpl.Term(; f, args) => begin
            if f === (-)
                @assert length(args) == 1
                a, b, islin = _linear_expansion_recurse(lex, args[1])
                islin || return (COMMON_ZERO, COMMON_ZERO, false)
                return -a, -b, islin
            elseif f === (^)
                # If we are here, then both the base and exponent are non-trivial yet the
                # expression contains `x`. Thus `t` cannot be linear in `x`
                return (COMMON_ZERO, COMMON_ZERO, false)
            elseif f === getindex
                # This is a `getindex` expression that somehow contains `x`. It is not
                # identical to `x`, otherwise we would have exited earlier.
                #
                # Case 1: `x` is an indexed array and `t` is another element of the same
                # array
                arrt = args[1]
                @match x begin
                    BSImpl.Term(; f = fx, args = argsx) && if fx === getindex end => begin
                        isequal(arrt, argsx[1]) && return (COMMON_ZERO, t, true)
                    end
                    _ => nothing
                end

                indexed_t = scalarize(t)
                # when indexing a registered function/callable symbolic
                # scalarizing and indexing leads to the same symbolic variable
                # which causes a StackOverflowError without this
                isequal(t, indexed_t) && return (COMMON_ZERO, COMMON_ZERO, false)
                return _linear_expansion_recurse(lex, indexed_t)
            elseif f === ifelse
                cond, iftrue, iffalse = args
                if lex.strict && _linear_expansion_occursin(lex, cond)
                    return (COMMON_ZERO, COMMON_ZERO, false)
                end
                truea, trueb, istruelinear = _linear_expansion_recurse(lex, iftrue)
                istruelinear || return (COMMON_ZERO, t, false)
                falsea, falseb, isfalselinear = _linear_expansion_recurse(lex, iffalse)
                isfalselinear || return (COMMON_ZERO, t, false)
                a = isequal(truea, falsea) ? truea : ifelse(cond, truea, falsea)
                b = isequal(trueb, falseb) ? trueb : ifelse(cond, trueb, falseb)
                return (a, b, true)
            elseif f === complex
                if length(args) == 2
                    a1, b1, l1 = _linear_expansion_recurse(lex, args[1])
                    l1 || return (COMMON_ZERO, COMMON_ZERO, false)
                    a2, b2, l2 = _linear_expansion_recurse(lex, args[2])
                    l2 || return (COMMON_ZERO, COMMON_ZERO, false)
                    return (a1 + im * a2, b1 + im * b2, true)
                end
                return _linear_expansion_recurse(lex, args[1])
            elseif (f === conj || f === real || f === imag) && _is_real_symtype(x)
                a, b, islin = _linear_expansion_recurse(lex, args[1])
                islin || return (COMMON_ZERO, COMMON_ZERO, false)
                return (f(a), f(b), true)
            elseif f === LinearAlgebra.dot
                a, b = args
                sh = SymbolicUtils.shape(a)
                if !SymbolicUtils.is_array_shape(sh)
                    return _linear_expansion_recurse(lex, conj(a) * b)
                end
                if sh isa SymbolicUtils.Unknown
                    return (COMMON_ZERO, t, false)
                end
                sh = sh::SymbolicUtils.ShapeVecT
                add_buffer = SymbolicUtils.ArgsT{VartypeT}()
                sizehint!(add_buffer, length(a))
                for i in SymbolicUtils.stable_eachindex(a)
                    push!(add_buffer, LinearAlgebra.dot(a[i], b[i]))
                end
                res = SymbolicUtils.add_worker(VartypeT, add_buffer)
                return _linear_expansion_recurse(lex, res)
            else
                newargs = args
                dirty = false
                for (i, arg) in enumerate(args)
                    _linear_expansion_predicate(lex, arg) && return (COMMON_ZERO, COMMON_ZERO, false)
                    a, b, islin = _linear_expansion_recurse(lex, arg)
                    (_iszero(a) && islin) || return (COMMON_ZERO, COMMON_ZERO, false)
                    # Keep rewritten arguments so the opaque call remainder is x-free.
                    if need_remainder && !isequal(b, arg)
                        if !dirty
                            newargs = copy(args)
                            dirty = true
                        end
                        newargs[i] = b
                    end
                end
                if dirty
                    t = BSImpl.Term{VartypeT}(
                        f, newargs; metadata = metadata(t), type = symtype(t), shape = shape(t)
                    )
                end
                return (COMMON_ZERO, t, true)
            end
        end
        BSImpl.Div(; num, den, type, shape) => begin
            if _linear_expansion_occursin(lex, den)
                return (COMMON_ZERO, COMMON_ZERO, false)
            end
            a, b, islin = _linear_expansion_recurse(lex, num)
            islin || return (COMMON_ZERO, COMMON_ZERO, false)
            a_type = _is_real_symtype(type) ? type : SymbolicUtils.promote_symtype(/, symtype(a), symtype(den))
            b_type = _is_real_symtype(type) ? type : SymbolicUtils.promote_symtype(/, symtype(b), symtype(den))
            a = SymbolicUtils.Div{VartypeT}(a, den, false; type = a_type, shape)
            b = SymbolicUtils.Div{VartypeT}(b, den, false; type = b_type, shape)
            return a, b, true
        end
        BSImpl.ArrayOp(; output_idx) => begin
            if isempty(output_idx)
                # is scalar
                scal = SymbolicUtils.scalarize(t, Val{true}())::SymbolicT
                return _linear_expansion_recurse(lex, scal)
            else
                # TODO: call `_linear_expansion(t.expr, x)` and parse the result
                return COMMON_ZERO, COMMON_ZERO, false
            end
        end
    end
end

###
### Utilities
###

# Pretty much just copy-pasted from stdlib
function _sparse(::Type{Tv}, ::Type{Ti}, M) where {Tv, Ti}
    nz = count(!_iszero, M)
    colptr = zeros(Ti, size(M, 2) + 1)
    nzval = Vector{Tv}(undef, nz)
    rowval = Vector{Ti}(undef, nz)
    colptr[1] = 1
    cnt = 1
    @inbounds for j in 1:size(M, 2)
        for i in 1:size(M, 1)
            v = M[i, j]
            if !_iszero(v)
                rowval[cnt] = i
                nzval[cnt] = v
                cnt += 1
            end
        end
        colptr[j + 1] = cnt
    end
    return SparseMatrixCSC(size(M, 1), size(M, 2), colptr, rowval, nzval)
end
