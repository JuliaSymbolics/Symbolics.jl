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
nterms(t::Complex{Num}) = nterms(real(t)) + nterms(imag(t))
nterms(t::Complex{Num}, cache) = nterms(real(t), cache) + nterms(imag(t), cache)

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
    SymbolicLDLT{T}

Square-root-free symmetric or Hermitian Bunch-Kaufman factorization
`A[p, p] == L * D * L'` returned by `LinearAlgebra.ldlt(A; simplify = false)`.

`LinearAlgebra.ldlt` supports `StridedMatrix{Num}`, `StridedMatrix{Complex{Num}}`,
`LinearAlgebra.Symmetric{Num}`, `LinearAlgebra.Hermitian{Num}`, and
`LinearAlgebra.Hermitian{Complex{Num}}`. Dense and strided inputs are checked for
symmetry or Hermiticity and throw an `ArgumentError` otherwise; `Symmetric` and
`Hermitian` wrappers materialize from their stored triangle (`:U` or `:L`).

At each step, the algorithm first applies Bunch-Kaufman magnitude pivoting (with threshold
``\\alpha = (1 + \\sqrt{17}) / 8``) among numeric-constant pivots, selecting either a stable
1x1 diagonal pivot or a general Hermitian 2x2 block `[d11 b; conj(b) d22]`. When no stable
numeric pivot is available, it selects a block `[d11 b; conj(b) 0]` with numeric `b`, whose
determinant does not depend on `d11`, then the simplest nonzero symbolic diagonal pivot (by
bounded expression term count) or a general Hermitian 2x2 block with nonzero determinant.
No square roots are introduced. Passing `simplify = true` applies
`SymbolicUtils.simplify_fractions` to intermediate and resulting entries.

Linear systems `A * x = b` and `A * X = B` can be solved directly with `F \\ b` or
`F \\ B`, throwing a `LinearAlgebra.SingularException` if `D` has a singular pivot block.
Note that factors containing symbolic pivots remain valid only at parameter values where
all expressions in `assumed_nonzero` are nonzero (and well-scaled numerically); when
evaluating at a specific numeric point, substituting into `A` and `b` before factoring is
more accurate than substituting into a symbolic factor near a pivot zero.

# Fields

- `L::Matrix{T}`: Unit lower-triangular factor.
- `D::Matrix{T}`: Block-diagonal symmetric or Hermitian factor with 1x1 real diagonal
  pivots and 2x2 Hermitian blocks `[d11 b; conj(b) d22]`.
- `p::Vector{Int}`: Symmetric row and column permutation such that
  `A[p, p] == L * D * L'`.
- `block_sizes::Vector{Int}`: Sequence of diagonal block sizes (`1` or `2`).
- `assumed_nonzero::Vector{T}`: Non-constant symbolic pivot expressions (1x1 pivots,
  off-diagonal entries of 2x2 blocks with `d22 == 0`, or general 2x2 block determinants)
  assumed nonzero during factorization, deduplicated with `isequal`.

# Examples

```jldoctest
julia> using Symbolics, LinearAlgebra

julia> @variables a b
2-element Vector{Num}:
 a
 b

julia> A = [a b; b 0]
2×2 Matrix{Num}:
 a  b
 b  0

julia> F = ldlt(A);

julia> F.block_sizes
2-element Vector{Int64}:
 1
 1

julia> all(isequal.(simplify.(F.L * F.D * F.L'), A[F.p, F.p]))
true

julia> B = [0 b; b 0]
2×2 Matrix{Num}:
 0  b
 b  0

julia> G = ldlt(B);

julia> G.block_sizes
1-element Vector{Int64}:
 2

julia> all(isequal.(G.L * G.D * G.L', B[G.p, G.p]))
true
```
"""
struct SymbolicLDLT{T}
    L::Matrix{T}
    D::Matrix{T}
    p::Vector{Int}
    block_sizes::Vector{Int}
    assumed_nonzero::Vector{T}
end

const BUNCH_KAUFMAN_ALPHA = (1.0 + sqrt(17.0)) / 8.0
const BUNCH_KAUFMAN_2X2_DET_MIN = (1.0 - BUNCH_KAUFMAN_ALPHA^2) * (1.0 - 1.0e-12)
const BUNCH_KAUFMAN_2X2_MULT_MAX = (1.0 + 1.0e-12) / (1.0 - BUNCH_KAUFMAN_ALPHA)
const LDLTStandardReal = Union{Float16, Float32, Float64, BigFloat, Integer, Rational, Irrational}
const LDLTStandardNumeric = Union{LDLTStandardReal, Complex{<:LDLTStandardReal}}

@inline is_symbolic_constant(x::Num) = SymbolicUtils.isconst(unwrap(x))
@inline function is_symbolic_constant(x::Complex{Num})
    return SymbolicUtils.isconst(unwrap(real(x))) && SymbolicUtils.isconst(unwrap(imag(x)))
end

@inline function standard_numeric_value(x::Num)
    u = unwrap(x)
    SymbolicUtils.isconst(u) || return nothing
    v = SymbolicUtils.unwrap_const(u)
    return v isa LDLTStandardNumeric ? v : nothing
end
@inline function standard_numeric_value(x::Complex{Num})
    ur = unwrap(real(x))
    ui = unwrap(imag(x))
    (SymbolicUtils.isconst(ur) && SymbolicUtils.isconst(ui)) || return nothing
    vr = SymbolicUtils.unwrap_const(ur)
    vi = SymbolicUtils.unwrap_const(ui)
    return (vr isa LDLTStandardReal && vi isa LDLTStandardReal) ? complex(vr, vi) : nothing
end

@inline is_inexact_float(v::Number) = v isa Union{AbstractFloat, Complex{<:AbstractFloat}}

@inline function is_inexact_tiny_float(v::Number)
    is_inexact_float(v) || return false
    av = abs(v)
    return iszero(av) || av < sqrt(eps(float(real(typeof(v)))))
end

@inline sat_add(a::Int, b::Int) = a > typemax(Int) - b ? typemax(Int) : a + b

function ldlt_term_count(t::SymbolicT, cache::Base.IdDict{SymbolicT, Int})
    cached = get(cache, t, 0)
    cached > 0 && return cached
    count = @match t begin
        BSImpl.AddMul(; coeff, dict, variant) => begin
            acc = if variant === SymbolicUtils.AddMulVariant.ADD
                _iszero(coeff) ? 0 : 1
            else
                _isone(coeff) ? 0 : 1
            end
            for (k, v) in dict
                term_c = ldlt_term_count(k, cache)
                if !_isone(v)
                    term_c = sat_add(term_c, 1)
                end
                acc = sat_add(acc, term_c)
                acc == typemax(Int) && break
            end
            max(acc, 1)
        end
        BSImpl.Div(; num, den) => sat_add(ldlt_term_count(num, cache), ldlt_term_count(den, cache))
        BSImpl.Term(; args) => begin
            acc = 0
            for arg in args
                acc = sat_add(acc, ldlt_term_count(arg, cache))
                acc == typemax(Int) && break
            end
            max(acc, 1)
        end
        _ => if iscall(t)
            acc = 0
            for arg in arguments(t)
                acc = sat_add(acc, ldlt_term_count(arg, cache))
                acc == typemax(Int) && break
            end
            max(acc, 1)
        else
            1
        end
    end
    return cache[t] = count
end
ldlt_term_count(x::Num, cache::Base.IdDict{SymbolicT, Int}) = ldlt_term_count(unwrap(x), cache)
function ldlt_term_count(x::Complex{Num}, cache::Base.IdDict{SymbolicT, Int})
    return sat_add(ldlt_term_count(real(x), cache), ldlt_term_count(imag(x), cache))
end

@inline function ldlt_pivot_score(x, cache::Base.IdDict{SymbolicT, Int})
    is_symbolic_constant(x) && return 0
    return ldlt_term_count(x, cache)
end

@inline ldlt_2x2_det(d11::Num, b::Num, d22::Num) = d11 * d22 - b * b
@inline function ldlt_2x2_det(d11::Complex{Num}, b::Complex{Num}, d22::Complex{Num})
    br, bi = real(b), imag(b)
    return Complex{Num}(real(d11) * real(d22) - (br * br + bi * bi), Num(COMMON_ZERO))
end

function scaled_float_2x2_block(d11::T, b::T, d22::T) where {T <: Union{Num, Complex{Num}}}
    d11_v = standard_numeric_value(d11)
    b_v = standard_numeric_value(b)
    d22_v = standard_numeric_value(d22)
    (d11_v === nothing || b_v === nothing || d22_v === nothing) && return nothing
    (is_inexact_float(d11_v) || is_inexact_float(b_v) || is_inexact_float(d22_v)) || return nothing
    s = max(abs(real(d11_v)), abs(b_v), abs(real(d22_v)))
    (iszero(s) || !isfinite(s)) && return nothing
    d1 = real(d11_v) / s
    bn = b_v / s
    d2 = real(d22_v) / s
    det_n = d1 * d2 - abs2(bn)
    return (s, d1, bn, d2, det_n)
end

@inline function ldlt_2x2_solve_row_scaled(s, d1, bn, bnc, d2, det_n, w1, w2)
    u1 = w1 / s
    u2 = w2 / s
    num1 = u1 * d2 - u2 * bnc
    num2 = u2 * d1 - u1 * bn
    return (_iszero(num1) ? zero(w1) : num1 / det_n, _iszero(num2) ? zero(w2) : num2 / det_n)
end

@inline function ldlt_2x2_solve_col_scaled(s, d1, bn, bnc, d2, det_n, z1, z2, z0)
    z1s = z1 / s
    z2s = z2 / s
    num1 = d2 * z1s - bn * z2s
    num2 = d1 * z2s - bnc * z1s
    return (_iszero(num1) ? z0 : num1 / det_n, _iszero(num2) ? z0 : num2 / det_n)
end

@inline simplify_ldlt_entry(x::Num) = SymbolicUtils.simplify_fractions(x)
@inline function simplify_ldlt_entry(x::Complex{Num})
    return Complex{Num}(
        SymbolicUtils.simplify_fractions(real(x)),
        SymbolicUtils.simplify_fractions(imag(x)),
    )
end

@inline ldlt_div(a, b::Num) = a / b
@inline function ldlt_div(a::Complex{Num}, b::Complex{Num})
    if _iszero(imag(b))
        br = real(b)
        return Complex{Num}(real(a) / br, imag(a) / br)
    end
    return a / b
end

function check_hermitian_matrix!(A::Matrix{Num})
    n = LinearAlgebra.checksquare(A)
    @inbounds for j in 1:n, i in 1:(j - 1)
        aij = A[i, j]
        aji = A[j, i]
        (isequal(aij, aji) || _iszero(aij - aji)) && continue
        throw(ArgumentError(lazy"ldlt requires a symmetric matrix; entries ($i, $j) and ($j, $i) are not equal"))
    end
    return n
end

function check_hermitian_matrix!(A::Matrix{Complex{Num}})
    n = LinearAlgebra.checksquare(A)
    @inbounds for j in 1:n
        if !_iszero(imag(A[j, j]))
            throw(ArgumentError(lazy"ldlt requires a Hermitian matrix; diagonal entry ($j, $j) is not real"))
        end
        A[j, j] = Complex{Num}(real(A[j, j]), Num(COMMON_ZERO))
        for i in 1:(j - 1)
            aij = A[i, j]
            caji = conj(A[j, i])
            (isequal(aij, caji) || _iszero(aij - caji)) && continue
            throw(ArgumentError(lazy"ldlt requires a Hermitian matrix; entries ($i, $j) and ($j, $i) are not conjugates"))
        end
    end
    return n
end

@inline function set_hermitian_entry!(W::Matrix{Num}, i::Int, j::Int, val::Num, simplify::Bool)
    v = simplify ? simplify_ldlt_entry(val) : val
    @inbounds W[i, j] = v
    if i != j
        @inbounds W[j, i] = v
    end
    return nothing
end

@inline function set_hermitian_entry!(
        W::Matrix{Complex{Num}}, i::Int, j::Int, val::Complex{Num}, simplify::Bool
    )
    if i == j
        re = simplify ? simplify_ldlt_entry(real(val)) : real(val)
        @inbounds W[i, i] = Complex{Num}(re, Num(COMMON_ZERO))
    else
        v = simplify ? simplify_ldlt_entry(val) : val
        @inbounds W[i, j] = v
        @inbounds W[j, i] = conj(v)
    end
    return nothing
end

function record_assumed_nonzero!(assumed::Vector{T}, pivot::T) where {T}
    is_symbolic_constant(pivot) && return assumed
    any(Base.Fix1(isequal, pivot), assumed) || push!(assumed, pivot)
    return assumed
end

function swap_symmetric_rows_cols!(
        W::Matrix{T}, L::Matrix{T}, p::Vector{Int}, i::Int, j::Int, k_done::Int
    ) where {T}
    i == j && return nothing
    @inbounds for c in axes(W, 2)
        W[i, c], W[j, c] = W[j, c], W[i, c]
    end
    @inbounds for r in axes(W, 1)
        W[r, i], W[r, j] = W[r, j], W[r, i]
    end
    @inbounds p[i], p[j] = p[j], p[i]
    @inbounds for c in 1:k_done
        L[i, c], L[j, c] = L[j, c], L[i, c]
    end
    return nothing
end

# Fill the active block of `N` with the standard-numeric entries of `W`, using `NaN` for all
# other entries. Values are divided by the largest magnitude when it is outside the normal
# `Float64` range, so that `BigFloat`, `Integer`, and `Rational` pivots keep their ratios.
function load_numeric_entries!(N::Matrix{ComplexF64}, W::Matrix, k::Int, n::Int)
    scale = 0.0
    underflow = false
    @inbounds for j in k:n, i in k:j
        v = standard_numeric_value(W[i, j])
        x = v === nothing ? ComplexF64(NaN) : ComplexF64(v)
        N[i, j] = x
        N[j, i] = conj(x)
        v === nothing && continue
        scale = max(scale, abs(x))
        underflow |= iszero(x) && !iszero(v)
    end
    (iszero(scale) ? !underflow : floatmin(Float64) <= scale < Inf) && return N

    big_scale = big(0.0)
    @inbounds for j in k:n, i in k:j
        v = standard_numeric_value(W[i, j])
        (v === nothing || !isfinite(v)) && continue
        big_scale = max(big_scale, abs(Complex{BigFloat}(v)))
    end
    iszero(big_scale) && return N
    @inbounds for j in k:n, i in k:j
        v = standard_numeric_value(W[i, j])
        v === nothing && continue
        x = ComplexF64(Complex{BigFloat}(v) / big_scale)
        N[i, j] = x
        N[j, i] = conj(x)
    end
    return N
end

# Largest elimination multiplier of the normalized block `[d1 bn; conj(bn) d2]` over the
# numeric couplings in `N`, or `Inf` when it exceeds the Bunch-Kaufman bound.
function ldlt_2x2_multiplier(
        N::Matrix{ComplexF64}, i::Int, j::Int, k::Int, n::Int, s::Float64,
        d1::Float64, bn::ComplexF64, d2::Float64, adet_n::Float64, tiny::Bool
    )
    max_mult = 0.0
    @inbounds for m in k:n
        (m == i || m == j) && continue
        w1 = N[m, i] / s
        w2 = N[m, j] / s
        if isnan(w1) || isnan(w2)
            tiny && return Inf
            isnan(w1) && (w1 = 0.0im)
            isnan(w2) && (w2 = 0.0im)
        end
        m1 = abs(w1 * d2 - w2 * conj(bn)) / adet_n
        m2 = abs(w2 * d1 - w1 * bn) / adet_n
        max_mult = max(max_mult, m1, m2)
        max_mult > BUNCH_KAUFMAN_2X2_MULT_MAX && return Inf
    end
    return max_mult
end

function ldlt_select_pivot(
        W::Matrix{T}, N::Matrix{ComplexF64}, k::Int, n::Int, cache::Base.IdDict{SymbolicT, Int}
    ) where {T}
    load_numeric_entries!(N, W, k, n)

    # 1. Stable standard-numeric 1x1 pivot (Bunch-Kaufman threshold against numeric
    #    off-diagonals; reject tiny inexact floats when coupled to non-standard entries).
    best_num_r = 0
    best_num_mag = -1.0
    fallback_num1_r = 0
    fallback_num1_mag = -1.0
    @inbounds for r in k:n
        ad = abs(N[r, r])
        (isnan(ad) || iszero(ad)) && continue
        if ad > fallback_num1_mag
            fallback_num1_mag = ad
            fallback_num1_r = r
        end
        ad > best_num_mag || continue
        max_num_off = 0.0
        has_nonnum_off = false
        for j in k:n
            j == r && continue
            ao = abs(N[j, r])
            if isnan(ao)
                has_nonnum_off = true
            else
                max_num_off = max(max_num_off, ao)
            end
        end
        ad >= BUNCH_KAUFMAN_ALPHA * max_num_off || continue
        has_nonnum_off && is_inexact_tiny_float(standard_numeric_value(W[r, r])) && continue
        best_num_mag = ad
        best_num_r = r
    end
    best_num_r != 0 && return (1, best_num_r, 0)

    # 2. Stable standard-numeric 2x2 Bunch-Kaufman block: screen the strongest coupling of
    #    each row by normalized determinant and elimination multipliers.
    best_n2_i = 0
    best_n2_j = 0
    best_n2_mult = Inf
    best_n2_mag = -1.0
    fallback_n2_i = 0
    fallback_n2_j = 0
    fallback_n2_adet = -1.0
    fallback_n2_mag = -1.0
    @inbounds for r in k:n
        isnan(N[r, r]) && continue
        c = 0
        s_b = 0.0
        for m in k:n
            (m == r || isnan(N[m, m])) && continue
            ab = abs(N[m, r])
            if ab > s_b
                s_b = ab
                c = m
            end
        end
        c == 0 && continue
        i, j = minmax(r, c)
        s = max(abs(N[i, i]), s_b, abs(N[j, j]))
        isfinite(s) || continue
        d1 = real(N[i, i]) / s
        d2 = real(N[j, j]) / s
        bn = N[i, j] / s
        adet_n = abs(d1 * d2 - abs2(bn))
        if adet_n == 0.0
            if any(is_inexact_float ∘ standard_numeric_value, (W[i, i], W[i, j], W[j, j]))
                continue
            end
            _iszero(ldlt_2x2_det(W[i, i], W[i, j], W[j, j])) && continue
        end
        if adet_n > fallback_n2_adet || (adet_n == fallback_n2_adet && s_b > fallback_n2_mag)
            fallback_n2_adet = adet_n
            fallback_n2_mag = s_b
            fallback_n2_i = i
            fallback_n2_j = j
        end
        adet_n < BUNCH_KAUFMAN_2X2_DET_MIN && continue
        tiny = is_inexact_tiny_float(standard_numeric_value(W[i, j]))
        mult = ldlt_2x2_multiplier(N, i, j, k, n, s, d1, bn, d2, adet_n, tiny)
        isfinite(mult) || continue
        if mult < best_n2_mult || (mult == best_n2_mult && s_b > best_n2_mag)
            best_n2_mult = mult
            best_n2_mag = s_b
            best_n2_i = i
            best_n2_j = j
        end
    end
    best_n2_i != 0 && return (2, best_n2_i, best_n2_j)

    # 3. Mixed 2x2 block `[d11 b; conj(b) 0]` with symbolic `d11` and numeric `b`. Its
    #    determinant is a nonzero constant, so no assumption on `d11` is needed.
    best_mix_i = 0
    best_mix_j = 0
    best_mix_mag = 0.0
    @inbounds for j in k:n
        _iszero(W[j, j]) || continue
        i = 0
        s_b = 0.0
        max_off = 0.0
        for m in k:n
            ab = abs(N[m, j])
            isnan(ab) && continue
            max_off = max(max_off, ab)
            if isnan(N[m, m]) && ab > s_b
                s_b = ab
                i = m
            end
        end
        (i == 0 || s_b <= best_mix_mag || !isfinite(s_b)) && continue
        for m in k:n
            ab = abs(N[m, i])
            isnan(ab) || (max_off = max(max_off, ab))
        end
        max_off > BUNCH_KAUFMAN_2X2_MULT_MAX * s_b && continue
        is_inexact_tiny_float(standard_numeric_value(W[i, j])) && continue
        best_mix_mag = s_b
        best_mix_i = i
        best_mix_j = j
    end
    best_mix_i != 0 && return (2, best_mix_i, best_mix_j)

    # 4. Simplest nonzero symbolic or non-standard-numeric (e.g. Dual) 1x1 diagonal pivot.
    best_sym_r = 0
    best_sym_score = typemax(Int)
    @inbounds for r in k:n
        v = W[r, r]
        (isnan(N[r, r]) && !_iszero(v)) || continue
        sc = ldlt_pivot_score(v, cache)
        if best_sym_r == 0 || sc < best_sym_score
            best_sym_score = sc
            best_sym_r = r
        end
    end
    best_sym_r != 0 && return (1, best_sym_r, 0)

    # 5. Simplest nonzero symbolic/mixed or non-standard-numeric 2x2 Hermitian pivot block.
    #    Skip all-standard-numeric blocks already rejected as unstable in stage 2.
    best_i = 0
    best_j = 0
    best_off = typemax(Int)
    best_diag_zero = false
    @inbounds for j in (k + 1):n, i in k:(j - 1)
        v = W[i, j]
        _iszero(v) && continue
        d11 = W[i, i]
        d22 = W[j, j]
        (isnan(N[i, j]) || isnan(N[i, i]) || isnan(N[j, j])) || continue
        diag_zero = _iszero(d11) && _iszero(d22)
        if !diag_zero
            _iszero(ldlt_2x2_det(d11, v, d22)) && continue
        end
        sc = ldlt_pivot_score(v, cache)
        if best_i == 0 || sc < best_off || (sc == best_off && diag_zero && !best_diag_zero)
            best_off = sc
            best_i = i
            best_j = j
            best_diag_zero = diag_zero
        end
    end
    best_i != 0 && return (2, best_i, best_j)

    # 6. Last resort: best remaining rejected standard-numeric pivot if nothing else is nonzero.
    if fallback_n2_i != 0 && fallback_n2_adet >= BUNCH_KAUFMAN_2X2_DET_MIN
        return (2, fallback_n2_i, fallback_n2_j)
    end
    fallback_num1_r != 0 && return (1, fallback_num1_r, 0)
    fallback_n2_i != 0 && return (2, fallback_n2_i, fallback_n2_j)
    return (0, 0, 0)
end

function ldlt_work!(W::Matrix{T}; simplify::Bool = false) where {T <: Union{Num, Complex{Num}}}
    n = check_hermitian_matrix!(W)
    z = zero(T)
    o = one(T)
    L = fill(z, n, n)
    @inbounds for i in 1:n
        L[i, i] = o
    end
    D = fill(z, n, n)
    p = collect(1:n)
    block_sizes = Int[]
    assumed = T[]
    if n == 0
        return SymbolicLDLT{T}(L, D, p, block_sizes, assumed)
    end
    if simplify
        @inbounds for j in 1:n, i in j:n
            set_hermitian_entry!(W, i, j, W[i, j], true)
        end
    end
    nterms_cache = Base.IdDict{SymbolicT, Int}()
    N = Matrix{ComplexF64}(undef, n, n)
    k = 1
    while k <= n
        bs, piv1, piv2 = ldlt_select_pivot(W, N, k, n, nterms_cache)
        if bs == 0
            for _ in k:n
                push!(block_sizes, 1)
            end
            break
        elseif bs == 1
            swap_symmetric_rows_cols!(W, L, p, k, piv1, k - 1)
            d = W[k, k]
            record_assumed_nonzero!(assumed, d)
            @inbounds D[k, k] = d
            @inbounds for i in (k + 1):n
                wik = W[i, k]
                if !_iszero(wik)
                    l_ik = ldlt_div(wik, d)
                    L[i, k] = simplify ? simplify_ldlt_entry(l_ik) : l_ik
                end
            end
            @inbounds for j in (k + 1):n
                wkj = W[k, j]
                _iszero(wkj) && continue
                for i in j:n
                    l_ik = L[i, k]
                    if !_iszero(l_ik)
                        set_hermitian_entry!(W, i, j, W[i, j] - l_ik * wkj, simplify)
                    end
                end
            end
            push!(block_sizes, 1)
            k += 1
            continue
        end

        swap_symmetric_rows_cols!(W, L, p, k, piv1, k - 1)
        # The first swap moved row `k` to `piv1`.
        swap_symmetric_rows_cols!(W, L, p, k + 1, piv2 == k ? piv1 : piv2, k - 1)
        d11 = W[k, k]
        b = W[k, k + 1]
        bc = conj(b)
        d22 = W[k + 1, k + 1]
        @inbounds D[k, k] = d11
        @inbounds D[k, k + 1] = b
        @inbounds D[k + 1, k] = bc
        @inbounds D[k + 1, k + 1] = d22
        if _iszero(d22)
            record_assumed_nonzero!(assumed, b)
            @inbounds for i in (k + 2):n
                wik1 = W[i, k + 1]
                wik = W[i, k]
                if !_iszero(wik1)
                    l_ik = ldlt_div(wik1, b)
                    L[i, k] = simplify ? simplify_ldlt_entry(l_ik) : l_ik
                    if !_iszero(d11)
                        wik = wik - L[i, k] * d11
                    end
                end
                if !_iszero(wik)
                    l_ik1 = ldlt_div(wik, bc)
                    L[i, k + 1] = simplify ? simplify_ldlt_entry(l_ik1) : l_ik1
                end
            end
        else
            scaled = scaled_float_2x2_block(d11, b, d22)
            if scaled !== nothing
                s, d1, bn, d2, det_n = scaled
                bnc = conj(bn)
                @inbounds for i in (k + 2):n
                    wik = W[i, k]
                    wik1 = W[i, k + 1]
                    (_iszero(wik) && _iszero(wik1)) && continue
                    l_ik, l_ik1 = ldlt_2x2_solve_row_scaled(s, d1, bn, bnc, d2, det_n, wik, wik1)
                    if !_iszero(l_ik)
                        L[i, k] = simplify ? simplify_ldlt_entry(l_ik) : l_ik
                    end
                    if !_iszero(l_ik1)
                        L[i, k + 1] = simplify ? simplify_ldlt_entry(l_ik1) : l_ik1
                    end
                end
            else
                det_B = ldlt_2x2_det(d11, b, d22)
                if simplify
                    det_B = simplify_ldlt_entry(det_B)
                end
                record_assumed_nonzero!(assumed, det_B)
                @inbounds for i in (k + 2):n
                    wik = W[i, k]
                    wik1 = W[i, k + 1]
                    (_iszero(wik) && _iszero(wik1)) && continue
                    num1 = wik * d22 - wik1 * bc
                    num2 = wik1 * d11 - wik * b
                    if !_iszero(num1)
                        l_ik = ldlt_div(num1, det_B)
                        L[i, k] = simplify ? simplify_ldlt_entry(l_ik) : l_ik
                    end
                    if !_iszero(num2)
                        l_ik1 = ldlt_div(num2, det_B)
                        L[i, k + 1] = simplify ? simplify_ldlt_entry(l_ik1) : l_ik1
                    end
                end
            end
        end
        @inbounds for j in (k + 2):n
            wkj = W[k, j]
            wk1j = W[k + 1, j]
            (_iszero(wkj) && _iszero(wk1j)) && continue
            for i in j:n
                val = W[i, j]
                changed = false
                if !_iszero(wkj) && !_iszero(L[i, k])
                    val = val - L[i, k] * wkj
                    changed = true
                end
                if !_iszero(wk1j) && !_iszero(L[i, k + 1])
                    val = val - L[i, k + 1] * wk1j
                    changed = true
                end
                if changed
                    set_hermitian_entry!(W, i, j, val, simplify)
                end
            end
        end
        push!(block_sizes, 2)
        k += 2
    end
    return SymbolicLDLT{T}(L, D, p, block_sizes, assumed)
end

LinearAlgebra.ldlt(A::StridedMatrix{Num}; simplify::Bool = false) = ldlt_work!(Matrix{Num}(A); simplify)
function LinearAlgebra.ldlt(A::StridedMatrix{Complex{Num}}; simplify::Bool = false)
    return ldlt_work!(Matrix{Complex{Num}}(A); simplify)
end
function LinearAlgebra.ldlt(A::LinearAlgebra.Symmetric{Num, <:AbstractMatrix}; simplify::Bool = false)
    return ldlt_work!(Matrix{Num}(A); simplify)
end
function LinearAlgebra.ldlt(A::LinearAlgebra.Hermitian{Num, <:AbstractMatrix}; simplify::Bool = false)
    return ldlt_work!(Matrix{Num}(A); simplify)
end
function LinearAlgebra.ldlt(A::LinearAlgebra.Hermitian{Complex{Num}, <:AbstractMatrix}; simplify::Bool = false)
    return ldlt_work!(Matrix{Complex{Num}}(A); simplify)
end
# Disambiguate against SparseArrays.CHOLMOD.ldlt on Symmetric/Hermitian{..., <:SparseMatrixCSC}.
function LinearAlgebra.ldlt(A::LinearAlgebra.Symmetric{Num, <:SparseMatrixCSC{Num}}; simplify::Bool = false)
    return ldlt_work!(Matrix{Num}(A); simplify)
end
function LinearAlgebra.ldlt(A::LinearAlgebra.Hermitian{Num, <:SparseMatrixCSC{Num}}; simplify::Bool = false)
    return ldlt_work!(Matrix{Num}(A); simplify)
end
function LinearAlgebra.ldlt(A::LinearAlgebra.Hermitian{Complex{Num}, <:SparseMatrixCSC{Complex{Num}}}; simplify::Bool = false)
    return ldlt_work!(Matrix{Complex{Num}}(A); simplify)
end

function ldlt_solve_permuted!(F::SymbolicLDLT{T}, y::AbstractVector{T_out}) where {T, T_out}
    n = size(F.L, 1)
    # Forward substitution: L * z = y
    @inbounds for j in 1:n
        yj = y[j]
        _iszero(yj) && continue
        for i in (j + 1):n
            lij = F.L[i, j]
            if !_iszero(lij)
                y[i] = y[i] - lij * yj
            end
        end
    end
    # Block-diagonal solve: D * w = z
    k = 1
    z0 = zero(T_out)
    @inbounds for bs in F.block_sizes
        if bs == 1
            d = F.D[k, k]
            _iszero(d) && throw(SingularException(k))
            if !_iszero(y[k])
                y[k] = ldlt_div(y[k], d)
            end
        else
            d11 = F.D[k, k]
            b_val = F.D[k, k + 1]
            bc_val = F.D[k + 1, k]
            d22 = F.D[k + 1, k + 1]
            z1, z2 = y[k], y[k + 1]
            if _iszero(d22)
                (_iszero(b_val) || _iszero(bc_val)) && throw(SingularException(k))
                y[k] = _iszero(z2) ? z0 : ldlt_div(z2, bc_val)
                if !(_iszero(d11) || _iszero(y[k]))
                    z1 = z1 - d11 * y[k]
                end
                y[k + 1] = _iszero(z1) ? z0 : ldlt_div(z1, b_val)
            else
                scaled = scaled_float_2x2_block(d11, b_val, d22)
                if scaled !== nothing
                    s, d1, bn, d2, det_n = scaled
                    iszero(det_n) && throw(SingularException(k))
                    y[k], y[k + 1] = ldlt_2x2_solve_col_scaled(s, d1, bn, conj(bn), d2, det_n, z1, z2, z0)
                else
                    det_B = ldlt_2x2_det(d11, b_val, d22)
                    _iszero(det_B) && throw(SingularException(k))
                    num1 = d22 * z1 - b_val * z2
                    num2 = d11 * z2 - bc_val * z1
                    y[k] = _iszero(num1) ? z0 : ldlt_div(num1, det_B)
                    y[k + 1] = _iszero(num2) ? z0 : ldlt_div(num2, det_B)
                end
            end
        end
        k += bs
    end
    # Backward substitution: L' * u = w
    @inbounds for j in n:-1:1
        yj = y[j]
        _iszero(yj) && continue
        for i in 1:(j - 1)
            lji = F.L[j, i]
            if !_iszero(lji)
                y[i] = y[i] - conj(lji) * yj
            end
        end
    end
    return y
end

function Base.:\(F::SymbolicLDLT{T}, b::AbstractVector) where {T}
    Base.require_one_based_indexing(b)
    n = size(F.L, 1)
    if length(b) != n
        throw(DimensionMismatch(lazy"factorization has dimension $n, but right-hand side has length $(length(b))"))
    end
    T_out = promote_type(T, eltype(b))
    y = Vector{T_out}(undef, n)
    @inbounds for i in 1:n
        y[i] = convert(T_out, b[F.p[i]])
    end
    ldlt_solve_permuted!(F, y)
    x = Vector{T_out}(undef, n)
    @inbounds for i in 1:n
        x[F.p[i]] = y[i]
    end
    return x
end

function Base.:\(F::SymbolicLDLT{T}, B::AbstractMatrix) where {T}
    Base.require_one_based_indexing(B)
    n = size(F.L, 1)
    if size(B, 1) != n
        throw(DimensionMismatch(lazy"factorization has dimension $n, but right-hand side has $(size(B, 1)) rows"))
    end
    T_out = promote_type(T, eltype(B))
    ncols = size(B, 2)
    X = Matrix{T_out}(undef, n, ncols)
    y = Vector{T_out}(undef, n)
    @inbounds for col in 1:ncols
        for i in 1:n
            y[i] = convert(T_out, B[F.p[i], col])
        end
        ldlt_solve_permuted!(F, y)
        for i in 1:n
            X[F.p[i], col] = y[i]
        end
    end
    return X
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
