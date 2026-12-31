# used to represent linear or irreducible quadratic factors
struct Factor
    expr
    root
    multiplicity
    x
end

function Factor(expr, multiplicity, x)
    fac_rule = @rule x + ~r => -~r
    return Factor(expr, fac_rule(expr), multiplicity, x)
end

function Base.isequal(a::Factor, b::Factor)
    return isequal(a.expr, b.expr) && a.multiplicity == b.multiplicity
end

# https://math.mit.edu/~hrm/18.031/pf-coverup.pdf
"""
    partial_frac_decomposition(expr, x)

Performs partial fraction decomposition for expressions with linear, repeated, or irreducible quadratic factors in the denominator. Can't currently handle irrational roots. If `x` or the denominator is complex, the denominator is split into linear factors only.

When leading coefficient of the denominator is not 1, it will be factored out and then put back in at the end, often leading to non-integer coefficients in the result. Will return `nothing` if the expression is not a valid polynomial fraction, or if it has irrational roots.

# Examples

```jldoctest
julia> using Symbolics

julia> import Groebner

julia> @variables x
1-element Vector{Num}:
 x

julia> partial_frac_decomposition((3x-1) / (x^2 + x - 6), x)
(1//1) / (-2 + x) + (2//1) / (3 + x)

julia> partial_frac_decomposition((4x^3 + 16x + 7)/(x^2 + 4)^2, x)
((4//1)*x) / ((4//1) + x^2) + (7//1) / (((4//1) + x^2)^2)

julia> partial_frac_decomposition((4x^2 - 22x + 7)/((2x+3)*(x-2)^2), x)
2 / ((3//2) + x) + -3 / ((-2 + x)^2)
```

!!! note that irreducible quadratic and repeated linear factors require the `Groebner` package to solve a system of equations
"""
function partial_frac_decomposition(expr, x; warns = true)
    A, B = numerator(expr), denominator(expr)

    # check if both numerator and denominator are polynomials
    if !_iszero(polynomial_coeffs(A, [x])[2]) || !_iszero(polynomial_coeffs(B, [x])[2])
        return nothing
    end

    if degree(A) >= degree(B)
        return nothing
    end

    facs = factorize(B, x, warns = warns)
    if facs === nothing
        return nothing
    end

    leading_coeff = coeff_vector(expand(B), x)[end] # of denominator

    # already in partial fraction form
    if length(facs) == 1 && only(facs).multiplicity == 1 && degree(A) <= 1
        return expr
    end

    if splits_over_complex(B, x)
        return linear_factor_decomposition(A, collect(facs), leading_coeff, x)
    end

    result = []
    c_idx = 0 # index to keep track of which C subscript to use
    if length(facs) == 1
        fac = only(facs)

        if fac.root === nothing # irreducible quadratic factor
            for i in 1:fac.multiplicity
                push!(result, (variable(:𝒞, c_idx += 1) * x + variable(:𝒞, c_idx += 1)) / (fac.expr^i)) # (Ax + B)/(x-r)^i
            end
        else
            append!(result, variables(:𝒞, (c_idx + 1):(c_idx += fac.multiplicity)) ./ fac.expr .^ (1:fac.multiplicity)) # C1/(x-r) + C2/(x-2)^2 ...
        end
    else
        for fac in facs
            if fac.root === nothing # irreducible quadratic factor
                for i in 1:fac.multiplicity
                    push!(result, (variable(:𝒞, c_idx += 1) * x + variable(:𝒞, c_idx += 1)) / (fac.expr^i)) # (Ax + B)/(x-r)^i
                end
                continue
            end

            # cover up method
            other_facs = filter(f -> !isequal(f, fac), facs)
            numerator = rationalize(value(substitute(A / prod((f -> f.expr^f.multiplicity).(other_facs)), Dict(x => fac.root)))) # plug in root to expression without its factor in denominator
            push!(result, numerator / fac.expr^fac.multiplicity)

            if fac.multiplicity > 1
                append!(result, variables(:𝒞, (c_idx + 1):(c_idx += fac.multiplicity - 1)) ./ fac.expr .^ (1:(fac.multiplicity - 1))) # C1/(x-r) + C2/(x-2)^2 ...
            end
        end
    end

    # no unknowns, so just return
    if isequal(collect(get_variables(sum(result))), [unwrap(x)])
        return sum(result ./ leading_coeff)
    end

    lhs = numerator(expr)
    rhs = expand(sum(simplify.(numerator.(result) .* ((B / leading_coeff) ./ denominator.(result))))) # multiply each numerator by the common denominator/its denominator, and sum to get numerator of whole expression

    solution = solve_interms_ofvar(lhs - rhs, x)[1] # solve for unknowns (C's) by looking at coefficients of the polynomial

    # single unknown
    if !(solution isa Dict)
        solution = Dict(variable(:𝒞, 1) => solution)
    end

    return sum(substitute.(result, Ref(solution)) ./ leading_coeff) # substitute solutions back in and sum
end

# increasing from 0 to degree n. doesn't skip powers of x like polynomial_coeffs
function coeff_vector(poly, x, n)
    coeff_dict = polynomial_coeffs(poly, [x])[1]
    vec = []
    for i in 0:n
        if x^i in keys(coeff_dict)
            push!(vec, coeff_dict[x^i])
        else
            push!(vec, 0)
        end
    end

    return vec
end

# increasing from 0 to degree of poly
function coeff_vector(poly, x)
    return coeff_vector(poly, x, degree(poly))
end

function count_multiplicities(facs)
    counts = Dict()
    for fac in facs
        if haskey(counts, fac)
            counts[fac] += 1
        else
            counts[fac] = 1
        end
    end

    return counts
end

# Over the complex numbers every factor is linear.
splits_over_complex(expr, x) = !_is_real_symtype(unwrap(expr)) || !_is_real_symtype(unwrap(x))

# Roots with multiplicity. Keeps the given factors, as `symbolic_solve` only factors over the rationals.
function factored_roots(expr::SymbolicT, x::SymbolicT)
    any(isequal(x), get_variables(expr)) || return []
    if iscall(expr) && operation(expr) === (*)
        return reduce(vcat, [factored_roots(arg, x) for arg in arguments(expr)])
    elseif iscall(expr) && operation(expr) === (^)
        base, exponent = arguments(expr)
        return repeat(factored_roots(base, x), unwrap_const(exponent))
    end
    return symbolic_solve(wrap(expr), wrap(x), dropmultiplicity = false)
end

# With `f = g / (x - r)^m`, the coefficient of `1 / (x - r)^(m - k)` is `g^(k)(r) / k!`.
function linear_factor_decomposition(A, facs, leading_coeff, x)
    result = []
    for fac in facs
        others = [f.expr^f.multiplicity for f in facs if f !== fac]
        g = A / prod(others; init = leading_coeff)
        for k in 0:(fac.multiplicity - 1)
            coeff = value(substitute(g, Dict(x => fac.root)) / factorial(k))
            coeff = coeff isa Number ? rationalize(coeff) : wrap(coeff)
            push!(result, coeff / fac.expr^(fac.multiplicity - k))
            g = derivative(g, x)
        end
    end
    return sum(result)
end

# for partial fractions, into linear and irreducible quadratic factors
function factorize(expr, x; warns = true)
    over_complex = splits_over_complex(expr, x)
    roots = over_complex ? factored_roots(unwrap(expr), unwrap(x)) : symbolic_solve(expr, x, dropmultiplicity = false)

    counts = count_multiplicities(roots)
    facs = Set()

    for (root, multiplicity) in counts
        if over_complex
            push!(facs, Factor(x - wrap(root), wrap(root), multiplicity, x))
            continue
        end

        wrapped_root = wrap(root)
        real_root, imag_root = reim(wrapped_root)
        if !_iszero(imag_root)
            fac_expr = if _iszero(real_root)
                wrap(postprocess_root(unwrap(imag_root^2))) + x^2
            else
                expand((x - wrapped_root) * (x - conj(wrapped_root)))
            end

            if !_iszero(imag(fac_expr))
                warns && @warn "Encountered issue with complex irrational roots. Returning nothing."
                return nothing
            end
            push!(facs, Factor(real(fac_expr), multiplicity, x))
            continue
        end

        push!(facs, Factor(x - root, root, multiplicity, x))
    end

    return facs
end
