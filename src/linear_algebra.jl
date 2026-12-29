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
function nterms(t::Complex{Num}, cache::Base.IdDict{SymbolicT, Int} = Base.IdDict{SymbolicT, Int}())
    return nterms(unwrap(real(t)), cache) + nterms(unwrap(imag(t)), cache)
end

"""
    sym_lu(A; check = true)

LU factorization of a matrix of [`Num`](@ref) with soft (expression-size) pivoting.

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
function sym_lu(A::AbstractMatrix{Num}; check = true)
    nterms_cache = Base.IdDict{SymbolicT, Int}()
    SINGULAR = typemax(Int)
    m, n = size(A)
    F = Matrix{Num}(undef, size(A)...)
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
function LinearAlgebra.det(A::AbstractMatrix{<:RCNum}; laplace = true)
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

const SymbolicMatrixEltype = Union{RCNum, SymbolicT}

@inline function sum_symbolic_terms(terms::SArgsT)::SymbolicT
    isempty(terms) && return COMMON_ZERO
    return SymbolicUtils.add_worker(VartypeT, terms)
end

@inline function push_complex_product!(
        re_terms::SArgsT, im_terms::SArgsT,
        ar::SymbolicT, ai::SymbolicT, br::SymbolicT, bi::SymbolicT,
    )
    ar_z = _iszero(ar)
    ai_z = _iszero(ai)
    br_z = _iszero(br)
    bi_z = _iszero(bi)
    (ar_z || br_z) || push!(re_terms, ar * br)
    (ai_z || bi_z) || push!(re_terms, -(ai * bi))
    (ar_z || bi_z) || push!(im_terms, ar * bi)
    (ai_z || br_z) || push!(im_terms, ai * br)
    return nothing
end

function to_symbolic_matrix(A::AbstractMatrix{<:Union{Num, SymbolicT}})
    rows, cols = axes(A)
    M = Matrix{SymbolicT}(undef, length(rows), length(cols))
    @inbounds for (j, cj) in enumerate(cols), (i, ri) in enumerate(rows)
        M[i, j] = unwrap(A[ri, cj])
    end
    return M
end

function to_complex_num_matrix(A::AbstractMatrix{Complex{Num}})
    rows, cols = axes(A)
    M = Matrix{Complex{Num}}(undef, length(rows), length(cols))
    @inbounds for (j, cj) in enumerate(cols), (i, ri) in enumerate(rows)
        M[i, j] = A[ri, cj]
    end
    return M
end

function to_complex_symbolic_matrices(A::AbstractMatrix{Complex{Num}})
    rows, cols = axes(A)
    m, n = length(rows), length(cols)
    mat_r = Matrix{SymbolicT}(undef, m, n)
    mat_i = Matrix{SymbolicT}(undef, m, n)
    @inbounds for (j, cj) in enumerate(cols), (i, ri) in enumerate(rows)
        v = A[ri, cj]
        mat_r[i, j] = unwrap(real(v))
        mat_i[i, j] = unwrap(imag(v))
    end
    return mat_r, mat_i
end

@inline to_symbolic_scalar(x::SymbolicT)::SymbolicT = x
@inline to_symbolic_scalar(x::Num)::SymbolicT = unwrap(x)
@inline to_symbolic_scalar(x::Real)::SymbolicT = SConst(x)

function charpoly_symbolic(mat::Matrix{SymbolicT})::Vector{SymbolicT}
    n = LinearAlgebra.checksquare(mat)
    n == 0 && return SymbolicT[COMMON_ONE]
    n == 1 && return SymbolicT[_iszero(mat[1, 1]) ? COMMON_ZERO : -mat[1, 1], COMMON_ONE]

    # Maintain coefficients in descending degree order [c_m, c_{m-1}, ..., c_0].
    p = Vector{SymbolicT}(undef, n + 1)
    new_p = Vector{SymbolicT}(undef, n + 1)
    tcol = Vector{SymbolicT}(undef, n + 1)
    v = Vector{SymbolicT}(undef, n - 1)
    next_v = Vector{SymbolicT}(undef, n - 1)
    terms = SArgsT()

    p[1] = COMMON_ONE
    p[2] = _iszero(mat[n, n]) ? COMMON_ZERO : -mat[n, n]
    tcol[1] = COMMON_ONE

    for k in (n - 1):-1:1
        m = n - k
        tcol[2] = _iszero(mat[k, k]) ? COMMON_ZERO : -mat[k, k]
        @inbounds for i in 1:m
            v[i] = mat[k + i, k]
        end
        for s in 1:m
            empty!(terms)
            @inbounds for i in 1:m
                r_i = mat[k, k + i]
                vi = v[i]
                (_iszero(r_i) || _iszero(vi)) && continue
                push!(terms, r_i * vi)
            end
            dot_rv = sum_symbolic_terms(terms)
            tcol[s + 2] = _iszero(dot_rv) ? COMMON_ZERO : -dot_rv
            if s < m
                @inbounds for i in 1:m
                    empty!(terms)
                    for j in 1:m
                        vj = v[j]
                        _iszero(vj) && continue
                        m_ij = mat[k + i, k + j]
                        _iszero(m_ij) && continue
                        push!(terms, m_ij * vj)
                    end
                    next_v[i] = sum_symbolic_terms(terms)
                end
                v, next_v = next_v, v
            end
        end
        @inbounds for i in 1:(m + 2)
            empty!(terms)
            for j in 1:min(i, m + 1)
                tij = tcol[i - j + 1]
                pj = p[j]
                (_iszero(tij) || _iszero(pj)) && continue
                push!(terms, tij * pj)
            end
            new_p[i] = sum_symbolic_terms(terms)
        end
        p, new_p = new_p, p
    end
    return reverse!(p)
end

function charpoly_complex_parts(A::AbstractMatrix{Complex{Num}})::Tuple{Vector{SymbolicT}, Vector{SymbolicT}}
    n = LinearAlgebra.checksquare(A)
    n == 0 && return SymbolicT[COMMON_ONE], SymbolicT[COMMON_ZERO]
    mat_r, mat_i = to_complex_symbolic_matrices(A)
    if n == 1
        c0_r = _iszero(mat_r[1, 1]) ? COMMON_ZERO : -mat_r[1, 1]
        c0_i = _iszero(mat_i[1, 1]) ? COMMON_ZERO : -mat_i[1, 1]
        return SymbolicT[c0_r, COMMON_ONE], SymbolicT[c0_i, COMMON_ZERO]
    end

    pr = Vector{SymbolicT}(undef, n + 1)
    pi = Vector{SymbolicT}(undef, n + 1)
    new_pr = Vector{SymbolicT}(undef, n + 1)
    new_pi = Vector{SymbolicT}(undef, n + 1)
    tcol_r = Vector{SymbolicT}(undef, n + 1)
    tcol_i = Vector{SymbolicT}(undef, n + 1)
    vr = Vector{SymbolicT}(undef, n - 1)
    vi = Vector{SymbolicT}(undef, n - 1)
    next_vr = Vector{SymbolicT}(undef, n - 1)
    next_vi = Vector{SymbolicT}(undef, n - 1)
    re_terms = SArgsT()
    im_terms = SArgsT()

    pr[1], pi[1] = COMMON_ONE, COMMON_ZERO
    pr[2] = _iszero(mat_r[n, n]) ? COMMON_ZERO : -mat_r[n, n]
    pi[2] = _iszero(mat_i[n, n]) ? COMMON_ZERO : -mat_i[n, n]
    tcol_r[1], tcol_i[1] = COMMON_ONE, COMMON_ZERO

    for k in (n - 1):-1:1
        m = n - k
        tcol_r[2] = _iszero(mat_r[k, k]) ? COMMON_ZERO : -mat_r[k, k]
        tcol_i[2] = _iszero(mat_i[k, k]) ? COMMON_ZERO : -mat_i[k, k]
        @inbounds for i in 1:m
            vr[i] = mat_r[k + i, k]
            vi[i] = mat_i[k + i, k]
        end
        for s in 1:m
            empty!(re_terms)
            empty!(im_terms)
            @inbounds for i in 1:m
                push_complex_product!(
                    re_terms, im_terms,
                    mat_r[k, k + i], mat_i[k, k + i],
                    vr[i], vi[i],
                )
            end
            dot_r = sum_symbolic_terms(re_terms)
            dot_i = sum_symbolic_terms(im_terms)
            tcol_r[s + 2] = _iszero(dot_r) ? COMMON_ZERO : -dot_r
            tcol_i[s + 2] = _iszero(dot_i) ? COMMON_ZERO : -dot_i
            if s < m
                @inbounds for i in 1:m
                    empty!(re_terms)
                    empty!(im_terms)
                    for j in 1:m
                        push_complex_product!(
                            re_terms, im_terms,
                            mat_r[k + i, k + j], mat_i[k + i, k + j],
                            vr[j], vi[j],
                        )
                    end
                    next_vr[i] = sum_symbolic_terms(re_terms)
                    next_vi[i] = sum_symbolic_terms(im_terms)
                end
                vr, next_vr = next_vr, vr
                vi, next_vi = next_vi, vi
            end
        end
        @inbounds for i in 1:(m + 2)
            empty!(re_terms)
            empty!(im_terms)
            for j in 1:min(i, m + 1)
                idx = i - j + 1
                push_complex_product!(
                    re_terms, im_terms,
                    tcol_r[idx], tcol_i[idx],
                    pr[j], pi[j],
                )
            end
            new_pr[i] = sum_symbolic_terms(re_terms)
            new_pi[i] = sum_symbolic_terms(im_terms)
        end
        pr, new_pr = new_pr, pr
        pi, new_pi = new_pi, pi
    end
    return reverse!(pr), reverse!(pi)
end

function eval_charpoly_symbolic(coeffs::Vector{SymbolicT}, v::SymbolicT)::SymbolicT
    _iszero(v) && return coeffs[1]
    terms = SArgsT()
    @inbounds for k in 0:(length(coeffs) - 1)
        c = coeffs[k + 1]
        _iszero(c) && continue
        if k == 0
            push!(terms, c)
        elseif k == 1
            push!(terms, _isone(c) ? v : c * v)
        else
            vk = v^k
            push!(terms, _isone(c) ? vk : c * vk)
        end
    end
    return sum_symbolic_terms(terms)
end

function eval_charpoly_complex(
        coeffs_r::Vector{SymbolicT}, coeffs_i::Vector{SymbolicT},
        vr::SymbolicT, vi::SymbolicT,
    )::Complex{Num}
    if _iszero(vi)
        return Complex{Num}(
            Num(eval_charpoly_symbolic(coeffs_r, vr)),
            Num(eval_charpoly_symbolic(coeffs_i, vr)),
        )
    end
    re_terms = SArgsT()
    im_terms = SArgsT()
    tmp_r = SArgsT()
    tmp_i = SArgsT()
    pow_r = COMMON_ONE
    pow_i = COMMON_ZERO
    n = length(coeffs_r) - 1
    @inbounds for k in 0:n
        cr = coeffs_r[k + 1]
        ci = coeffs_i[k + 1]
        if !(_iszero(cr) && _iszero(ci))
            if k == 0
                _iszero(cr) || push!(re_terms, cr)
                _iszero(ci) || push!(im_terms, ci)
            else
                push_complex_product!(re_terms, im_terms, cr, ci, pow_r, pow_i)
            end
        end
        if k < n
            if k == 0
                pow_r, pow_i = vr, vi
            else
                empty!(tmp_r)
                empty!(tmp_i)
                push_complex_product!(tmp_r, tmp_i, pow_r, pow_i, vr, vi)
                pow_r = sum_symbolic_terms(tmp_r)
                pow_i = sum_symbolic_terms(tmp_i)
            end
        end
    end
    return Complex{Num}(Num(sum_symbolic_terms(re_terms)), Num(sum_symbolic_terms(im_terms)))
end

"""
    Symbolics.charpoly(A) -> Vector
    Symbolics.charpoly(A, var)

Compute the characteristic polynomial ``\\det(\\lambda I - A) = \\sum_{k=0}^{n} c_k \\lambda^k``
of a square symbolic matrix `A` using the ``O(n^4)`` division-free Samuelson-Berkowitz algorithm.

Because the algorithm performs only additions and multiplications, it requires no divisions and
makes no nonzero-pivot assumptions. The one-argument form returns the coefficient vector
`[c_0, c_1, ..., c_n]` in ascending degree order, matching `eltype(A)` (`Vector{Num}`,
`Vector{Complex{Num}}`, or `Vector{BasicSymbolic}`). The two-argument form evaluates the
characteristic polynomial at `var`.

# Examples

```jldoctest
julia> @variables a b λ
3-element Vector{Num}:
 a
 b
 λ

julia> A = [a b; b -a];

julia> Symbolics.charpoly(A)
3-element Vector{Num}:
 -(a^2) - (b^2)
              0
              1

julia> Symbolics.charpoly(A, λ)
-(a^2) - (b^2) + λ^2
```

See also [`Symbolics.rref`](@ref).
"""
function charpoly(A::AbstractMatrix{SymbolicT})
    LinearAlgebra.checksquare(A)
    return charpoly_symbolic(to_symbolic_matrix(A))
end

function charpoly(A::AbstractMatrix{Num})
    LinearAlgebra.checksquare(A)
    coeffs = charpoly_symbolic(to_symbolic_matrix(A))
    out = Vector{Num}(undef, length(coeffs))
    @inbounds for i in eachindex(coeffs)
        out[i] = Num(coeffs[i])
    end
    return out
end

function charpoly(A::AbstractMatrix{Complex{Num}})
    re, im_part = charpoly_complex_parts(A)
    out = Vector{Complex{Num}}(undef, length(re))
    @inbounds for i in eachindex(re)
        out[i] = Complex{Num}(Num(re[i]), Num(im_part[i]))
    end
    return out
end

function charpoly(A::AbstractMatrix{<:SymbolicMatrixEltype})
    if any(x -> x isa Complex{Num}, A)
        return charpoly(Complex{Num}.(A))
    end
    return charpoly(Num.(A))
end

function charpoly(A::AbstractMatrix{SymbolicT}, var::SymbolicT)
    LinearAlgebra.checksquare(A)
    return eval_charpoly_symbolic(charpoly_symbolic(to_symbolic_matrix(A)), var)
end

function charpoly(A::AbstractMatrix{SymbolicT}, var::Num)
    LinearAlgebra.checksquare(A)
    return Num(eval_charpoly_symbolic(charpoly_symbolic(to_symbolic_matrix(A)), unwrap(var)))
end

function charpoly(A::AbstractMatrix{SymbolicT}, var::Real)
    LinearAlgebra.checksquare(A)
    return eval_charpoly_symbolic(charpoly_symbolic(to_symbolic_matrix(A)), to_symbolic_scalar(var))
end

function charpoly(A::AbstractMatrix{Num}, var::Union{Real, SymbolicT})
    LinearAlgebra.checksquare(A)
    return Num(eval_charpoly_symbolic(charpoly_symbolic(to_symbolic_matrix(A)), to_symbolic_scalar(var)))
end

function charpoly(A::AbstractMatrix{Complex{Num}}, var::Union{Real, SymbolicT})
    re, im_part = charpoly_complex_parts(A)
    v = to_symbolic_scalar(var)
    return Complex{Num}(Num(eval_charpoly_symbolic(re, v)), Num(eval_charpoly_symbolic(im_part, v)))
end

function charpoly(A::AbstractMatrix{Complex{Num}}, var::Complex)
    re, im_part = charpoly_complex_parts(A)
    return eval_charpoly_complex(re, im_part, to_symbolic_scalar(real(var)), to_symbolic_scalar(imag(var)))
end

function charpoly(A::AbstractMatrix{<:Union{Num, SymbolicT}}, var::Complex)
    LinearAlgebra.checksquare(A)
    re = charpoly_symbolic(to_symbolic_matrix(A))
    im_part = fill(COMMON_ZERO, length(re))
    return eval_charpoly_complex(re, im_part, to_symbolic_scalar(real(var)), to_symbolic_scalar(imag(var)))
end

function charpoly(A::AbstractMatrix{<:SymbolicMatrixEltype}, var::Union{Real, Complex, SymbolicT})
    if any(x -> x isa Complex{Num}, A)
        return charpoly(Complex{Num}.(A), var)
    end
    return charpoly(Num.(A), var)
end

@inline is_const_entry(v::SymbolicT)::Bool = SymbolicUtils.isconst(v)
@inline is_const_entry(v::Complex{Num})::Bool =
    SymbolicUtils.isconst(unwrap(real(v))) && SymbolicUtils.isconst(unwrap(imag(v)))

function normalize_rref_pivot(v::SymbolicT, cache::Base.IdDict{SymbolicT, Int})::SymbolicT
    _iszero(v) && return COMMON_ZERO
    iscall(v) || return v
    s = SymbolicUtils.simplify_fractions(v)
    _iszero(s) && return COMMON_ZERO
    if isadd(s) || isdiv(s) || ismul(s) || ispow(s)
        e = SymbolicUtils.expand(s)
        _iszero(e) && return COMMON_ZERO
        s2 = SymbolicUtils.simplify_fractions(e)
        _iszero(s2) && return COMMON_ZERO
        return nterms(s2, cache) < nterms(s, cache) ? s2 : s
    end
    return s
end

@inline normalize_rref_entry(v::SymbolicT, cache::Base.IdDict{SymbolicT, Int})::SymbolicT =
    normalize_rref_pivot(v, cache)

function normalize_rref_entry(v::Complex{Num}, cache::Base.IdDict{SymbolicT, Int})::Complex{Num}
    re = normalize_rref_pivot(unwrap(real(v)), cache)
    im_part = normalize_rref_pivot(unwrap(imag(v)), cache)
    return Complex{Num}(Num(re), Num(im_part))
end

function swap_matrix_rows!(M::Matrix{T}, r1::Int, r2::Int) where {T}
    r1 == r2 && return M
    @inbounds for j in axes(M, 2)
        M[r1, j], M[r2, j] = M[r2, j], M[r1, j]
    end
    return M
end

function find_rref_pivot_row!(
        M::Matrix{T}, start_row::Int, col::Int, zero_val::T, nterms_cache::Base.IdDict{SymbolicT, Int},
    )::Int where {T <: Union{SymbolicT, Complex{Num}}}
    nrows = size(M, 1)
    best_row = 0
    best_score = typemax(Int)
    @inbounds for r in start_row:nrows
        v = M[r, col]
        if _iszero(v)
            M[r, col] = zero_val
            continue
        end
        v = normalize_rref_entry(v, nterms_cache)
        M[r, col] = v
        _iszero(v) && continue
        if _isone(v)
            return r
        end
        sc = is_const_entry(v) ? 1 : 1 + nterms(v, nterms_cache)
        if sc < best_score
            best_score = sc
            best_row = r
        end
    end
    return best_row
end

function rref_work!(
        M::Matrix{T}, zero_val::T, one_val::T, do_simplify::Bool,
    )::Tuple{Matrix{T}, Vector{Int}, Vector{T}} where {T <: Union{SymbolicT, Complex{Num}}}
    nrows, ncols = size(M)
    nterms_cache = Base.IdDict{SymbolicT, Int}()
    pivot_cols = Int[]
    assumed = Vector{T}()
    row = 1
    for col in 1:ncols
        row > nrows && break
        piv_row = find_rref_pivot_row!(M, row, col, zero_val, nterms_cache)
        piv_row == 0 && continue
        swap_matrix_rows!(M, row, piv_row)
        piv = M[row, col]
        if !is_const_entry(piv) && !any(Base.Fix1(isequal, piv), assumed)
            push!(assumed, piv)
        end
        if !_isone(piv)
            M[row, col] = one_val
            @inbounds for j in (col + 1):ncols
                v = M[row, j]
                if _iszero(v)
                    M[row, j] = zero_val
                    continue
                end
                q = v / piv
                M[row, j] = do_simplify ? normalize_rref_entry(q, nterms_cache) : q
            end
        else
            M[row, col] = one_val
        end
        @inbounds for r in 1:nrows
            r == row && continue
            if _iszero(M[r, col])
                M[r, col] = zero_val
                continue
            end
            factor = M[r, col]
            M[r, col] = zero_val
            for j in (col + 1):ncols
                mrj = M[row, j]
                _iszero(mrj) && continue
                val = M[r, j] - factor * mrj
                M[r, j] = if _iszero(val)
                    zero_val
                elseif do_simplify
                    normalize_rref_entry(val, nterms_cache)
                else
                    val
                end
            end
        end
        push!(pivot_cols, col)
        row += 1
    end
    @inbounds for idx in eachindex(M)
        v = M[idx]
        if _iszero(v)
            M[idx] = zero_val
        elseif do_simplify && !_isone(v)
            M[idx] = normalize_rref_entry(v, nterms_cache)
        end
    end
    return M, pivot_cols, assumed
end

"""
    Symbolics.rref(A; simplify = false) -> (R, pivot_cols, assumed_nonzero)

Compute the reduced row echelon form `R` of a rectangular symbolic matrix `A` via
Gauss-Jordan elimination with expression-size pivoting (`nterms`).

Returns a 3-tuple `(R, pivot_cols, assumed_nonzero)`:
- `R`: the reduced row echelon matrix with the same element type as `A` (`Matrix{Num}`,
  `Matrix{Complex{Num}}`, or `Matrix{BasicSymbolic}`).
- `pivot_cols::Vector{Int}`: the 1-based column indices of the pivots.
- `assumed_nonzero`: deduplicated vector of non-constant symbolic pivots assumed nonzero
  during elimination.

Because symbolic pivots are treated as generically nonzero, the computed RREF and rank
hold for parameter values where every expression in `assumed_nonzero` is nonzero; at
special parameter values where an entry in `assumed_nonzero` vanishes, the matrix rank
may drop. Constant numeric pivots are preferred over symbolic pivots and are omitted from
`assumed_nonzero`.

Pass `simplify = true` to apply fraction simplification (`SymbolicUtils.simplify_fractions`)
to entries of `R`.

`LinearAlgebra.rank(A)` and `LinearAlgebra.nullspace(A)` use `rref` on symbolic matrices
under the same generic-rank semantics.

# Examples

```jldoctest
julia> @variables a b
2-element Vector{Num}:
 a
 b

julia> A = [a b; 2a 2b];

julia> R, pivots, assumed = Symbolics.rref(A);

julia> pivots
1-element Vector{Int64}:
 1

julia> assumed
1-element Vector{Num}:
 a

julia> R
2×2 Matrix{Num}:
 1  b / a
 0      0
```

See also [`Symbolics.charpoly`](@ref).
"""
function rref(A::AbstractMatrix{SymbolicT}; simplify::Bool = false)
    return rref_work!(to_symbolic_matrix(A), COMMON_ZERO, COMMON_ONE, simplify)
end

function rref(A::AbstractMatrix{Num}; simplify::Bool = false)
    M, pivot_cols, assumed_sym = rref_work!(to_symbolic_matrix(A), COMMON_ZERO, COMMON_ONE, simplify)
    R = Matrix{Num}(undef, size(M))
    @inbounds for i in eachindex(M)
        R[i] = Num(M[i])
    end
    assumed = Vector{Num}(undef, length(assumed_sym))
    @inbounds for i in eachindex(assumed_sym)
        assumed[i] = Num(assumed_sym[i])
    end
    return R, pivot_cols, assumed
end

function rref(A::AbstractMatrix{Complex{Num}}; simplify::Bool = false)
    zero_val = Complex{Num}(Num(COMMON_ZERO), Num(COMMON_ZERO))
    one_val = Complex{Num}(Num(COMMON_ONE), Num(COMMON_ZERO))
    return rref_work!(to_complex_num_matrix(A), zero_val, one_val, simplify)
end

function rref(A::AbstractMatrix{<:SymbolicMatrixEltype}; simplify::Bool = false)
    if any(x -> x isa Complex{Num}, A)
        return rref(Complex{Num}.(A); simplify = simplify)
    end
    return rref(Num.(A); simplify = simplify)
end

function nullspace_from_rref(
        R::Matrix{T}, pivot_cols::Vector{Int}, ncols::Int, zero_val::T, one_val::T,
    )::Matrix{T} where {T}
    npiv = length(pivot_cols)
    N = fill(zero_val, ncols, ncols - npiv)
    piv_idx = 1
    k = 0
    @inbounds for col in 1:ncols
        if piv_idx <= npiv && pivot_cols[piv_idx] == col
            piv_idx += 1
            continue
        end
        k += 1
        N[col, k] = one_val
        for row in 1:npiv
            v = R[row, col]
            _iszero(v) || (N[pivot_cols[row], k] = -v)
        end
    end
    return N
end

function symbolic_rank(A::AbstractMatrix{<:Union{Num, SymbolicT}})::Int
    return length(rref_work!(to_symbolic_matrix(A), COMMON_ZERO, COMMON_ONE, false)[2])
end

function symbolic_rank(A::AbstractMatrix{Complex{Num}})::Int
    zero_val = Complex{Num}(Num(COMMON_ZERO), Num(COMMON_ZERO))
    one_val = Complex{Num}(Num(COMMON_ONE), Num(COMMON_ZERO))
    return length(rref_work!(to_complex_num_matrix(A), zero_val, one_val, false)[2])
end

function symbolic_rank(A::AbstractMatrix{<:SymbolicMatrixEltype})::Int
    return length(rref(A)[2])
end

@inline function check_exact_tolerance(fname::Symbol, atol::Real, rtol::Real)
    if !iszero(atol) || !iszero(rtol)
        throw(
            ArgumentError(
                lazy"`$fname` on symbolic matrices is exact and does not support nonzero `atol` or `rtol` tolerances (got `atol = $atol`, `rtol = $rtol`)."
            )
        )
    end
    return nothing
end

function LinearAlgebra.rank(A::AbstractMatrix{<:SymbolicMatrixEltype}; atol::Real = 0, rtol::Real = 0)
    check_exact_tolerance(:rank, atol, rtol)
    return symbolic_rank(A)
end

function LinearAlgebra.rank(A::SparseMatrixCSC{<:SymbolicMatrixEltype}; atol::Real = 0, rtol::Real = 0, tol::Real = 0)
    check_exact_tolerance(:rank, atol, rtol)
    if !iszero(tol)
        throw(
            ArgumentError(
                lazy"`rank` on symbolic sparse matrices is exact and does not support nonzero `tol` tolerance (got `tol = $tol`)."
            )
        )
    end
    return symbolic_rank(A)
end

function LinearAlgebra.nullspace(A::AbstractMatrix{SymbolicT}; atol::Real = 0, rtol::Real = 0)
    check_exact_tolerance(:nullspace, atol, rtol)
    R, pivot_cols, _ = rref_work!(to_symbolic_matrix(A), COMMON_ZERO, COMMON_ONE, true)
    return nullspace_from_rref(R, pivot_cols, size(A, 2), COMMON_ZERO, COMMON_ONE)
end

function LinearAlgebra.nullspace(A::AbstractMatrix{Num}; atol::Real = 0, rtol::Real = 0)
    check_exact_tolerance(:nullspace, atol, rtol)
    R, pivot_cols, _ = rref_work!(to_symbolic_matrix(A), COMMON_ZERO, COMMON_ONE, true)
    N_sym = nullspace_from_rref(R, pivot_cols, size(A, 2), COMMON_ZERO, COMMON_ONE)
    N = Matrix{Num}(undef, size(N_sym))
    @inbounds for i in eachindex(N_sym)
        N[i] = Num(N_sym[i])
    end
    return N
end

function LinearAlgebra.nullspace(A::AbstractMatrix{Complex{Num}}; atol::Real = 0, rtol::Real = 0)
    check_exact_tolerance(:nullspace, atol, rtol)
    zero_val = Complex{Num}(Num(COMMON_ZERO), Num(COMMON_ZERO))
    one_val = Complex{Num}(Num(COMMON_ONE), Num(COMMON_ZERO))
    R, pivot_cols, _ = rref_work!(to_complex_num_matrix(A), zero_val, one_val, true)
    return nullspace_from_rref(R, pivot_cols, size(A, 2), zero_val, one_val)
end

function LinearAlgebra.nullspace(A::AbstractMatrix{<:SymbolicMatrixEltype}; atol::Real = 0, rtol::Real = 0)
    check_exact_tolerance(:nullspace, atol, rtol)
    if any(x -> x isa Complex{Num}, A)
        return LinearAlgebra.nullspace(Complex{Num}.(A))
    end
    return LinearAlgebra.nullspace(Num.(A))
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
