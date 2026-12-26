# `ifelse_eager` and `ifelse_branching` are defined in SymbolicUtils (alongside `ifelse`),
# including their symbolic term construction, type/shape promotion, code generation and
# `simplify` rules. Here we only add the `Num`/`CNum`/`Arr` wrappers, mirroring `ifelse`
# in `num.jl`, `cnum.jl`, and `arrays.jl`. Differentiation and linearity/sparsity rules live in `diff.jl`.
for op in (:ifelse_eager, :ifelse_branching)
    @eval begin
        $op(c::Num, x, y) = $op(unwrap(c), unwrap(x), unwrap(y))
        $op(c::Num, x::Num, y) = wrap($op(unwrap(c), unwrap(x), unwrap(y)))
        $op(c::Num, x, y::Num) = wrap($op(unwrap(c), unwrap(x), unwrap(y)))
        $op(c::Num, x::Num, y::Num) = Num($op(unwrap(c), unwrap(x), unwrap(y)))
        $op(c::Num, x::CNum, y) = CNum($op(unwrap(c), unwrap(x), unwrap(y)))
        $op(c::Num, x, y::CNum) = CNum($op(unwrap(c), unwrap(x), unwrap(y)))
        $op(c::Num, x::CNum, y::CNum) = CNum($op(unwrap(c), unwrap(x), unwrap(y)))
        $op(c::Num, x::CNum, y::Num) = CNum($op(unwrap(c), unwrap(x), unwrap(y)))
        $op(c::Num, x::Num, y::CNum) = CNum($op(unwrap(c), unwrap(x), unwrap(y)))
        $op(c::Num, x::CNum, y::Complex{Num}) = $op(c, x, CNum(y))
        $op(c::Num, x::Complex{Num}, y::CNum) = $op(c, CNum(x), y)
        $op(c::Num, x::Complex{Num}, y::Complex{Num}) =
            Complex{Num}($op(c, real(x), real(y)), $op(c, imag(x), imag(y)))
        $op(c::Num, x::Complex{Num}, y::Num) =
            Complex{Num}($op(c, real(x), y), $op(c, imag(x), COMMON_ZERO_NUM))
        $op(c::Num, x::Num, y::Complex{Num}) =
            Complex{Num}($op(c, x, real(y)), $op(c, COMMON_ZERO_NUM, imag(y)))
        $op(c::Num, x::Complex{Num}, y::Real) =
            Complex{Num}($op(c, real(x), y), $op(c, imag(x), COMMON_ZERO_NUM))
        $op(c::Num, x::Real, y::Complex{Num}) =
            Complex{Num}($op(c, x, real(y)), $op(c, COMMON_ZERO_NUM, imag(y)))
        $op(c::Num, x::Complex{Num}, y::Complex) =
            Complex{Num}($op(c, real(x), real(y)), $op(c, imag(x), imag(y)))
        $op(c::Num, x::Complex, y::Complex{Num}) =
            Complex{Num}($op(c, real(x), real(y)), $op(c, imag(x), imag(y)))

        $op(c::Num, x::Arr{T, N}, y) where {T, N} = wrap($op(unwrap(c), unwrap(x), unwrap(y)))
        $op(c::Num, x, y::Arr{T, N}) where {T, N} = wrap($op(unwrap(c), unwrap(x), unwrap(y)))
        function $op(c::Num, x::Arr, y::Arr)
            size(x) == size(y) || error("Both branches of `ifelse` must have the same shape.")
            return Arr($op(unwrap(c), unwrap(x), unwrap(y)))
        end
        # Disambiguate mixed scalar/array branches (intersections of the methods above).
        $op(c::Num, x::Num, y::Arr{T, N}) where {T, N} =
            T <: SymbolicScalar ? Arr{T, N}($op(unwrap(c), unwrap(x), unwrap(y))) : wrap($op(unwrap(c), unwrap(x), unwrap(y)))
        $op(c::Num, x::Arr{T, N}, y::Num) where {T, N} =
            T <: SymbolicScalar ? Arr{T, N}($op(unwrap(c), unwrap(x), unwrap(y))) : wrap($op(unwrap(c), unwrap(x), unwrap(y)))
        $op(c::Num, x::CNum, y::Arr{T, N}) where {T, N} =
            T <: SymbolicScalar ? Arr{CNum, N}($op(unwrap(c), unwrap(x), unwrap(y))) : wrap($op(unwrap(c), unwrap(x), unwrap(y)))
        $op(c::Num, x::Arr{T, N}, y::CNum) where {T, N} =
            T <: SymbolicScalar ? Arr{CNum, N}($op(unwrap(c), unwrap(x), unwrap(y))) : wrap($op(unwrap(c), unwrap(x), unwrap(y)))
    end
end
