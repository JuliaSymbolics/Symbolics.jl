function nterms(t::SymbolicT, cache::Base.IdDict{SymbolicT, Int} = Base.IdDict{SymbolicT, Int}())
    closure = let t = t, cache = cache
        function __closure()
            iscall(t) || return 1
            return sum(Base.Fix2(nterms, cache), arguments(t))
        end
    end
    return get!(closure, cache, t)
end
nterms(t::Num) = nterms(unwrap(t))
nterms(t::Num, cache) = nterms(unwrap(t), cache)
function nterms(t::Complex{Num})
    return _iszero(imag(t)) ? nterms(real(t)) : nterms(real(t)) + nterms(imag(t))
end
function nterms(t::Complex{Num}, cache)
    return _iszero(imag(t)) ? nterms(real(t), cache) : nterms(real(t), cache) + nterms(imag(t), cache)
end

@inline is_structural_zero(x) = _iszero(x)
@inline is_structural_zero(x::Num) = _iszero(unwrap(x))
@inline is_structural_zero(x::Complex{Num}) = _iszero(unwrap(real(x))) && _iszero(unwrap(imag(x)))

"""
    sym_lu(A; check = true)

LU factorization of a matrix of [`Num`](@ref) or `Complex{Num}` with soft
(expression-size) pivoting.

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
function sym_lu(A::AbstractMatrix{T}; check = true) where {T <: RCNum}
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
            absi = is_structural_zero(F[i, k]) ? SINGULAR : nterms(F[i, k], nterms_cache)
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
w.r.t `vars`. Decoupled systems are automatically partitioned into independent
subsystems before factorization.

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
    if x isa SymbolicT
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
__solve(a::Num, b::Num, simplify::Bool) = Num(__solve(unwrap(a), unwrap(b), simplify))

symbolic_linear_solve(eq::Equation, var::T; x...) where {T <: AbstractArray} = symbolic_linear_solve([eq], var; x...)
symbolic_linear_solve(eq::T, var::Num; x...) where {T <: AbstractArray} = first(symbolic_linear_solve(eq, [var]; x...))


function union_find_root!(parent::Vector{Int}, index::Int)
    root = index
    @inbounds while parent[root] != root
        root = parent[root]
    end
    @inbounds while parent[index] != root
        next_index = parent[index]
        parent[index] = root
        index = next_index
    end
    return root
end

function system_blocks(A::AbstractMatrix)
    Base.require_one_based_indexing(A)
    n = LinearAlgebra.checksquare(A)
    blocks = Tuple{Vector{Int}, Vector{Int}}[]
    n == 0 && return blocks, true
    if n == 1
        is_structural_zero(A[1, 1]) && return blocks, false
        push!(blocks, ([1], [1]))
        return blocks, true
    end
    parent = Vector{Int}(undef, 2n)
    @inbounds for i in 1:(2n)
        parent[i] = i
    end
    @inbounds for col in 1:n
        for row in 1:n
            is_structural_zero(A[row, col]) && continue
            row_root = union_find_root!(parent, row)
            col_root = union_find_root!(parent, n + col)
            row_root == col_root || (parent[row_root] = col_root)
        end
    end

    root_to_block = zeros(Int, 2n)
    block_rows = Vector{Vector{Int}}()
    @inbounds for row in 1:n
        root = union_find_root!(parent, row)
        block_id = root_to_block[root]
        if block_id == 0
            push!(block_rows, Int[row])
            root_to_block[root] = length(block_rows)
        else
            push!(block_rows[block_id], row)
        end
    end

    nblocks = length(block_rows)
    block_cols = [Int[] for _ in 1:nblocks]
    @inbounds for col in 1:n
        root = union_find_root!(parent, n + col)
        block_id = root_to_block[root]
        block_id == 0 && return blocks, false
        push!(block_cols[block_id], col)
    end

    @inbounds for i in 1:nblocks
        length(block_rows[i]) == length(block_cols[i]) || return blocks, false
    end

    sizehint!(blocks, nblocks)
    @inbounds for i in 1:nblocks
        push!(blocks, (block_rows[i], block_cols[i]))
    end
    return blocks, true
end

function permutation_sign!(visited::BitVector, perm::Vector{Int})
    n = length(perm)
    sign = 1
    @inbounds for i in 1:n
        visited[i] && continue
        j = i
        cycle_len = 0
        while !visited[j]
            visited[j] = true
            j = perm[j]
            cycle_len += 1
        end
        if iseven(cycle_len)
            sign = -sign
        end
    end
    return sign
end

function block_permutation_sign(blocks::Vector{Tuple{Vector{Int}, Vector{Int}}}, n::Int)
    perm = Vector{Int}(undef, n)
    visited = falses(n)
    k = 0
    @inbounds for (br, _) in blocks
        for r in br
            k += 1
            perm[k] = r
        end
    end
    sign = permutation_sign!(visited, perm)
    k = 0
    @inbounds for (_, bc) in blocks
        for c in bc
            k += 1
            perm[k] = c
        end
    end
    fill!(visited, false)
    return sign * permutation_sign!(visited, perm)
end

@inline function solve_scalar_entry(a::Num, rhs::Num, do_simplify::Bool)
    _iszero(unwrap(rhs)) && return Num(COMMON_ZERO)
    val = _isone(unwrap(a)) ? rhs : rhs / a
    return do_simplify ? SymbolicUtils.simplify_fractions(val) : val
end

@inline function solve_scalar_entry(a::Num, rhs::SymbolicT, do_simplify::Bool)
    _iszero(rhs) && return COMMON_ZERO
    au = unwrap(a)
    val = _isone(au) ? rhs : rhs / au
    return do_simplify ? SymbolicUtils.simplify_fractions(val) : val
end

function solve_blocks(
        A::AbstractMatrix{Num},
        b::AbstractVector{T},
        blocks::Vector{Tuple{Vector{Int}, Vector{Int}}},
        do_simplify::Bool,
    ) where {T <: Union{Num, SymbolicT}}
    n = size(A, 1)
    sol = Vector{T}(undef, n)
    for (br, bc) in blocks
        if length(br) == 1
            r = @inbounds br[1]
            c = @inbounds bc[1]
            a = @inbounds A[r, c]
            is_structural_zero(a) && throw(SingularException(r))
            @inbounds sol[c] = solve_scalar_entry(a, b[r], do_simplify)
        else
            block_sol = sym_lu(@view(A[br, bc])) \ b[br]
            if do_simplify
                map!(SymbolicUtils.simplify_fractions, block_sol, block_sol)
            end
            @inbounds for (k, c) in enumerate(bc)
                sol[c] = block_sol[k]
            end
        end
    end
    return sol
end

function solve_blocks(
        A::AbstractMatrix{Num},
        b::AbstractMatrix{T},
        blocks::Vector{Tuple{Vector{Int}, Vector{Int}}},
        do_simplify::Bool,
    ) where {T <: Union{Num, SymbolicT}}
    n = size(A, 1)
    ncols = size(b, 2)
    sol = Matrix{T}(undef, n, ncols)
    for (br, bc) in blocks
        if length(br) == 1
            r = @inbounds br[1]
            c = @inbounds bc[1]
            a = @inbounds A[r, c]
            is_structural_zero(a) && throw(SingularException(r))
            @inbounds for j in 1:ncols
                sol[c, j] = solve_scalar_entry(a, b[r, j], do_simplify)
            end
        else
            block_sol = sym_lu(@view(A[br, bc])) \ b[br, :]
            if do_simplify
                map!(SymbolicUtils.simplify_fractions, block_sol, block_sol)
            end
            @inbounds for j in 1:ncols
                for (k, c) in enumerate(bc)
                    sol[c, j] = block_sol[k, j]
                end
            end
        end
    end
    return sol
end

function _solve(A::AbstractMatrix{SymbolicT}, b, do_simplify)
    return _solve(Num.(A), b, do_simplify)
end
function _solve(A::AbstractMatrix{Num}, b::Union{AbstractArray{Num}, AbstractArray{SymbolicT}}, do_simplify)
    for i in eachindex(A)
        A[i] = SymbolicUtils.quick_cancel(A[i])
    end
    for i in eachindex(b)
        b[i] = SymbolicUtils.quick_cancel(b[i])
    end
    if size(A, 1) == size(A, 2) > 1 && size(b, 1) == size(A, 1) && (b isa AbstractVector || b isa AbstractMatrix)
        Base.require_one_based_indexing(A, b)
        blocks, balanced = system_blocks(A)
        if balanced && length(blocks) > 1
            return solve_blocks(A, b, blocks, Bool(do_simplify))
        end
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

const _SymEltype = Union{BasicSymbolic, RCNum}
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
function det_laplace(A::AbstractMatrix{T})::T where {T <: RCNum}
    n = size(A, 1)
    if n == 1
        return A[1, 1]
    elseif n == 2
        return A[1, 1] * A[2, 2] - A[1, 2] * A[2, 1]
    else
        return sum(
            (-1)^(1 + j) * A[1, j] * det_laplace(minor(A, j))
                for j in axes(A, 2)
        )
    end
end

det_lu(A::AbstractMatrix{<:RCNum}) = det(sym_lu(A; check = false))

function multiply_block_dets(::Type{Num}, block_dets::Vector{Num}, sign::Int)
    factors = SArgsT()
    sizehint!(factors, length(block_dets))
    for d in block_dets
        push!(factors, unwrap(d))
    end
    res = SymbolicUtils.mul_worker(VartypeT, factors)
    return sign < 0 ? Num(-res) : Num(res)
end

function multiply_block_dets(::Type{T}, block_dets::Vector{T}, sign::Int) where {T <: RCNum}
    acc = block_dets[1]
    for i in 2:length(block_dets)
        acc = acc * block_dets[i]
    end
    return sign < 0 ? -acc : acc
end

function det_blocks(
        A::AbstractMatrix{T},
        blocks::Vector{Tuple{Vector{Int}, Vector{Int}}},
        laplace::Bool,
    ) where {T <: RCNum}
    block_dets = Vector{T}(undef, length(blocks))
    for (idx, (br, bc)) in enumerate(blocks)
        k = length(br)
        d = if k == 1
            @inbounds A[br[1], bc[1]]
        elseif k == 2 && laplace
            @inbounds A[br[1], bc[1]] * A[br[2], bc[2]] - A[br[1], bc[2]] * A[br[2], bc[1]]
        else
            sub = @view A[br, bc]
            if istriu(sub) || istril(sub)
                det(UpperTriangular(sub))
            else
                laplace ? det_laplace(sub) : det_lu(sub)
            end
        end
        is_structural_zero(d) && return zero(d)
        @inbounds block_dets[idx] = d
    end
    sign = block_permutation_sign(blocks, size(A, 1))
    return multiply_block_dets(T, block_dets, sign)
end

function LinearAlgebra.det(A::AbstractMatrix{<:RCNum}; laplace = true)
    Base.require_one_based_indexing(A)
    n = LinearAlgebra.checksquare(A)
    if n == 0
        return eltype(A) === Complex{Num} ? one(Complex{Num}) : one(Num)
    elseif n == 1
        return A[1, 1]
    elseif istriu(A) || istril(A)
        return det(UpperTriangular(A))
    elseif n == 2 && laplace
        return A[1, 1] * A[2, 2] - A[1, 2] * A[2, 1]
    end
    if n > 2
        blocks, balanced = system_blocks(A)
        balanced || return zero(A[1, 1])
        if length(blocks) > 1
            return det_blocks(A, blocks, Bool(laplace))
        end
    end
    return laplace ? det_laplace(A) : det_lu(A)
end

Base.inv(A::AbstractMatrix{<:RCNum}; laplace = true) = _invl(A; laplace = laplace)
Base.inv(A::StridedMatrix{<:RCNum}; laplace = true) = _invl(A; laplace = laplace)

function _invl(A::AbstractMatrix{<:RCNum}; laplace = true)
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
    return Num(a), Num(b), islin
end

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
function linear_expansion(ts::AbstractArray{T}, xs::AbstractArray{S}; get_linear_expander_of = LinearExpander) where {T <: Union{Num, SymbolicT, Equation}, S <: Union{SymbolicT, Num}}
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
        elseif t isa Num
            return unwrap(t)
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
"""
function LinearExpander(ex::SymbolicT; strict = false)
    return @match ex begin
        BSImpl.Term(; f, args) && if f === getindex end => begin
            LinearExpander(ex, args[1], Dict{SymbolicT, Bool}(ex => true, args[1] => true), Dict{SymbolicT, LinearExpansionResultT}(), strict)
        end
        _ => LinearExpander(ex, nothing, Dict{SymbolicT, Bool}(ex => true), Dict{SymbolicT, LinearExpansionResultT}(), strict)
    end
end
LinearExpander(ex::Num; kw...) = LinearExpander(unwrap(ex); kw...)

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

(lex::LinearExpander)(t::Num) = lex(unwrap(t))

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
                b = SymbolicUtils.Add{VartypeT}(coeff, b_newdict; type, shape)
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
                    b = SymbolicUtils.Mul{VartypeT}(coeff, newdict; type, shape)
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
                tmp = SymbolicUtils.Mul{VartypeT}(coeff, newdict; type, shape)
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
            elseif f === LinearAlgebra.dot
                a, b = args
                sh = SymbolicUtils.shape(a)
                if !SymbolicUtils.is_array_shape(sh)
                    return _linear_expansion_recurse(lex, a * b)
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
            a = SymbolicUtils.Div{VartypeT}(a, den, false; type, shape)
            b = SymbolicUtils.Div{VartypeT}(b, den, false; type, shape)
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
