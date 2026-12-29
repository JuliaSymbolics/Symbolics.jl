module SymbolicsNemoExt
using Nemo
import Symbolics.PrecompileTools
import Symbolics.Bijections

if isdefined(Base, :get_extension)
    using Symbolics
    using Symbolics: Num, symtype
else
    using ..Symbolics
    using ..Symbolics: Num, symtype
end

# Map each variable of the given poly.
# Can be used to transform Nemo polynomial to expression.
function nemo_crude_evaluate(poly::Nemo.MPolyRingElem, varmap)
    new_poly = 0
    for (i, term) in enumerate(Nemo.terms(poly))
        new_term = nemo_crude_evaluate(Nemo.coeff(poly, i), varmap)
        for var in Nemo.vars(term)
            exp = Nemo.degree(term, var)
            exp == 0 && continue
            new_var = varmap[var]
            new_term *= new_var^exp
        end
        new_poly += new_term
    end
    return new_poly
end

function nemo_crude_evaluate(poly::Nemo.FracElem, varmap)
    return nemo_crude_evaluate(numerator(poly), varmap) // nemo_crude_evaluate(denominator(poly), varmap)
end

function nemo_crude_evaluate(poly::Nemo.ZZRingElem, varmap)
    return Rational(poly)
end

# factor(x^2*y + b*x*y - a*x - a*b)  ->  (x*y - a)*(x + b)
function Symbolics.factor_use_nemo(poly::Symbolics.SymbolicScalar)
    Symbolics.check_polynomial(poly)
    Symbolics.degree(poly) == 0 && return poly, typeof(poly)[]
    mp_polys, poly_to_bs = Symbolics.symbol_to_poly([poly])
    mp_poly = only(mp_polys)
    vars = collect(Symbolics.get_variables(poly))
    bs_to_poly = Bijections.active_inv(poly_to_bs)
    poly_vars = map(Base.Fix1(getindex, bs_to_poly), vars)
    nemo_ring, nemo_vars = Nemo.polynomial_ring(Nemo.QQ, map(string, vars))
    nemo_poly = mp_poly(poly_vars => nemo_vars)
    nemo_fac = Nemo.factor(nemo_poly)
    nemo_unit = Nemo.unit(nemo_fac)
    nemo_factors = collect(keys(nemo_fac.fac))
    sym_unit = Rational(Nemo.coeff(nemo_unit, 1))
    nemo_to_sym = Dict(nemo_vars .=> vars)
    sym_factors = map(f -> Symbolics.wrap(nemo_crude_evaluate(f, nemo_to_sym)), nemo_factors)
    for (i, fac) in enumerate(sym_factors)
        sym_factors[i] = fac^(collect(values(nemo_fac.fac))[i])
    end

    return sym_unit, sym_factors
end

# Below this, `Primes.factor` is faster than FLINT and allocates less.
const FLINT_FACTOR_MIN = 2^16

function flint_factor(n::BigInt)
    # `Nemo.factor` of an integer reads and grows an unsynchronised global cache of large
    # primes. Factoring `n` as a constant polynomial goes straight to FLINT instead.
    R, _ = Nemo.polynomial_ring(Nemo.ZZ, [:x]; cached = false)
    return Dict(BigInt(Nemo.coeff(p, 1)) => e for (p, e) in Nemo.factor(R(n)))
end

# FLINT can throw, e.g. when its quadratic sieve cannot create a file in `/tmp`.
# `factorize` is an argument so that tests can make it fail.
function factor_with_fallback(n::BigInt, factorize = flint_factor)
    try
        return factorize(n)
    catch err
        err isa InterruptException && rethrow()
        return invoke(Symbolics._factor_integer, Tuple{Integer}, n)
    end
end

function Symbolics._factor_integer(n::BigInt)
    n < FLINT_FACTOR_MIN && return invoke(Symbolics._factor_integer, Tuple{Integer}, n)
    return factor_with_fallback(n)
end

# Helps with precompilation time
# PrecompileTools.@setup_workload begin
#     @variables a b c x y z
#     expr_with_params = expand((x + b)*(x^2 + 2x + 1)*(x^2 - a))
#     equation1 = a*log(x)^b + c ~ 0
#     equation_polynomial = 9^x + 3^x + 2
#     exp_eq = 5*2^(x+1) + 7^(x+3)
#     PrecompileTools.@compile_workload begin
#         symbolic_solve(equation1, x)
#         symbolic_solve(equation_polynomial, x)
#         symbolic_solve(exp_eq)
#         symbolic_solve(expr_with_params, x, dropmultiplicity=false)
#         symbolic_solve(x^10 - a^10, x, dropmultiplicity=false)
#     end
# end

end # module
