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
    new_poly
end

function nemo_crude_evaluate(poly::Nemo.FracElem, varmap)
    nemo_crude_evaluate(numerator(poly), varmap) // nemo_crude_evaluate(denominator(poly), varmap)
end

function nemo_crude_evaluate(poly::Nemo.ZZRingElem, varmap)
    Rational(poly)
end

# factor(x^2*y + b*x*y - a*x - a*b)  ->  (x*y - a)*(x + b)
function Symbolics.factor_use_nemo(poly::Num)
    Symbolics.check_polynomial(poly)
    Symbolics.degree(poly) == 0 && return poly, Num[]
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

function Symbolics._exact_sign(c::Symbolics.SymbolicT)
    Symbolics.iscall(c) || return nothing
    try
        a = _calcium_constant(Nemo.CalciumField(), c)
        (a === nothing || !isreal(a)) && return nothing
        iszero(a) && return 0
        return isless(a, zero(a)) ? -1 : 1
    catch err
        # Calcium signals undecidable predicates and non-numeric results with exceptions.
        err isa Union{ErrorException, DomainError} || rethrow()
        return nothing
    end
end

function Symbolics._drop_exact_zeros!(s::Symbolics.TruncatedSeries; leading_only = true)
    if !leading_only
        filter!(p -> Symbolics._exact_sign(last(p)) !== 0, s.coeffs)
        return s
    end
    while !isempty(s)
        e = Symbolics._series_valuation(s)
        Symbolics._exact_sign(s.coeffs[e]) === 0 || break
        delete!(s.coeffs, e)
    end
    return s
end

function _calcium_constant(C, expr)
    u = Symbolics.unwrap_const(Symbolics.unwrap(expr))
    u === π && return Nemo.const_pi(C)
    u isa Int && return C(u)
    u isa Integer && return C(Nemo.ZZ(u))
    u isa Rational && return isfinite(u) ? C(Nemo.QQ(u)) : nothing
    u isa Symbolics.SymbolicT && Symbolics.iscall(u) || return nothing

    op, args = Symbolics.operation(u), Symbolics.arguments(u)
    nargs = length(args)
    if op in (+, *)
        nargs >= 1 || return nothing
    elseif op === (-)
        nargs in (1, 2) || return nothing
    elseif op in (/, ^)
        nargs == 2 || return nothing
    elseif op in (identity, exp, log, sqrt, sin, cos, tan, atan, asin, acos)
        nargs == 1 || return nothing
    else
        return nothing
    end

    vals = map(a -> _calcium_constant(C, a), args)
    any(isnothing, vals) && return nothing
    op in (+, *) && return foldl(op, vals)
    r = op === (/) ? (//)(vals...) : op(vals...)
    return op in (log, sqrt, ^, asin, acos) && !isreal(r) ? nothing : r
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
