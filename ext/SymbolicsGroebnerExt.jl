module SymbolicsGroebnerExt

using Groebner
const Nemo = Groebner.Nemo
using Symbolics
using Symbolics: Num, symtype, BasicSymbolic
import Symbolics.PrecompileTools
import Symbolics.Bijections
import Symbolics: SymbolicUtils
import Symbolics: DP, MP

function Symbolics.groebner_basis(polynomials::Vector{Num}; ordering=InputOrdering(), kwargs...)
    polynoms, poly_to_bs = Symbolics.symbol_to_poly(polynomials)
    basis = groebner_basis_poly(polynoms, poly_to_bs; ordering, kwargs...)
    Symbolics.poly_to_symbol(basis, poly_to_bs)
end

function groebner_basis_poly(polynoms::Vector{<:MP.AbstractPolynomial}, poly_to_bs::Bijections.Bijection; ordering=InputOrdering(), kwargs...)
    bs_to_poly = Bijections.active_inv(poly_to_bs)
    ordering = Groebner.ordering_transform(ordering, bs_to_poly)
    return Groebner.groebner(polynoms; ordering=ordering, kwargs...)
end

"""
    is_groebner_basis(polynomials; kwargs...)

Checks whether the given `polynomials` forms a Groebner basis using Groebner.jl
as the backend.

## Optional Arguments

The Groebner.jl backend provides a number of useful keyword arguments, which are
also available for this function. See `?Groebner.isgroebner`.

## Example

```jldoctest
julia> using Symbolics, Groebner

julia> @variables x y;

julia> is_groebner_basis([x^2 - y^2, x*y^2 + x, y^3 + y])
```
"""
function Symbolics.is_groebner_basis(polynomials::Vector{<:Union{Num, BasicSymbolic}}; kwargs...)
    polynoms, _ = Symbolics.symbol_to_poly(polynomials)
    Groebner.isgroebner(polynoms; kwargs...)
end

### Solver ###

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
    num = nemo_crude_evaluate(numerator(poly), varmap)
    den = nemo_crude_evaluate(denominator(poly), varmap)
    if num isa Num || den isa Num
        num / den
    else
        num // den
    end
end

function nemo_crude_evaluate(poly::Nemo.ZZRingElem, varmap)
    BigInt(poly)
end

function gen_separating_var(vars)
    n = 1
    new_var = (Symbolics.@variables _T)[1]
    present = any(isequal(new_var, var) for var in vars)
    while present
        new_var = Symbolics.variables(repeat("_", n) * "_T")[1]
        present = any(isequal(new_var, var) for var in vars)
        n += 1
    end
    return new_var
end

# Given a GB in k[params][vars] produces a GB in k(params)[vars]
function demote(gb, gb_as_poly, bs_to_poly, vars::Vector{Num}, params::Vector{Num})
    length(gb) == 1 && SymbolicUtils._isone(gb[1]) && return gb
    isequal(gb, [1]) && return gb
    # gb = Symbolics.wrap.(SymbolicUtils.toterm.(gb))
    Symbolics.check_polynomial.(gb)

    all_vars = [vars..., params...]
    nemo_ring, nemo_all_vars = Nemo.polynomial_ring(Nemo.QQ, map(string, all_vars))

    sym_to_nemo = Dict(all_vars .=> nemo_all_vars)
    nemo_to_sym = Dict(v => k for (k, v) in sym_to_nemo)
    pvar_to_nemo = [bs_to_poly[v] for v in all_vars] => nemo_all_vars
    nemo_gb = [poly(pvar_to_nemo) for poly in gb_as_poly]

    nemo_vars = view(nemo_all_vars, 1:length(vars))
    nemo_params = view(nemo_all_vars, length(vars)+1:length(all_vars))

    ring_flat = parent(nemo_vars[1])
    ring_param, params_demoted = Nemo.polynomial_ring(Nemo.base_ring(ring_flat), map(string, nemo_params))
    ring_demoted, vars_demoted = Nemo.polynomial_ring(Nemo.fraction_field(ring_param), map(string, nemo_vars), internal_ordering=:lex)
    varmap = Dict(vcat(nemo_vars .=> vars_demoted, nemo_params .=> params_demoted))
    gb_demoted = map(f -> ring_demoted(nemo_crude_evaluate(f, varmap)), nemo_gb)
    result = empty(gb_demoted)
    while true
        gb_demoted = map(f -> Nemo.map_coefficients(c -> c // Nemo.leading_coefficient(f), f), gb_demoted)
        for i in 1:length(gb_demoted)
            f = gb_demoted[i]
            f_nf = Nemo.normal_form(f, result)
            if !iszero(f_nf)
                push!(result, f_nf)
            end
        end
        isequal(gb_demoted, result) && break
        gb_demoted = result
        result = empty(result)
    end
    @assert all(f -> isone(Nemo.leading_coefficient(f)), result)

    sym_to_nemo = Dict(all_vars .=> [vars_demoted; params_demoted])
    nemo_to_sym = Dict(v => k for (k, v) in sym_to_nemo)

    final_result = Num[]

    for i in eachindex(result)

        monoms = collect(Nemo.monomials(result[i]))
        coeffs = collect(Nemo.coefficients(result[i]))

        poly = 0
        for j in eachindex(monoms)
            poly += nemo_crude_evaluate(coeffs[j], nemo_to_sym) * nemo_crude_evaluate(monoms[j], nemo_to_sym)
        end
        push!(final_result, poly)
    end
        
    final_result
end

function solve_zerodim(eqs, vars; dropmultiplicity = true, warns = true, tentative = false)
    # Reference: Rouillier, F. Solving Zero-Dimensional Systems
    # Through the Rational Univariate Representation.
    # AAECC 9, 433–461 (1999). https://doi.org/10.1007/s002000050114
    
    rng = Groebner.Random.Xoshiro(42)
    all_indeterminates = collect(reduce(union!, map(Symbolics.get_variables, eqs)))
    if tentative && (isempty(vars) || !issubset(Symbolics.unwrap.(vars), Set(all_indeterminates)))
        return nothing
    end
    params = map(Symbolics.Num, setdiff(all_indeterminates, vars))

    # Use a new variable to separate the input polynomials (Reference above)
    new_var = gen_separating_var(vcat(vars, params))
    old_len = length(vars)
    old_vars = deepcopy(vars)
    vars = vcat(vars, new_var)

    new_eqs = []
    generating = true
    n_iterations = 1
    separating_form = new_var
    eqs = Symbolics.wrap.(eqs)

    while generating
        new_eqs = copy(eqs)
        separating_form = new_var
        for i = 1:(old_len)
            separating_form += BigInt(rand(rng, -n_iterations:n_iterations))*vars[i]
        end

        if isequal(separating_form, new_var)
            continue
        end

        push!(new_eqs, separating_form)

        polynoms, poly_to_bs = Symbolics.symbol_to_poly(new_eqs)
        basis = groebner_basis_poly(polynoms, poly_to_bs; ordering = Lex(vcat(vars, params)))
        new_eqs = Symbolics.poly_to_symbol(basis, poly_to_bs)

        # handle "unsolvable" case
        if SymbolicUtils._iszero(new_eqs[1])
            return []
        end

        for i in reverse(eachindex(new_eqs))
            all_present = Symbolics.get_variables(new_eqs[i])
            if length(intersect(all_present, vars)) < 1
                deleteat!(new_eqs, i)
                deleteat!(basis, i)
            end
        end
        new_eqs = demote(new_eqs, basis, Bijections.active_inv(poly_to_bs), vars, params)
        new_eqs = map(Symbolics.unwrap, new_eqs)
        # condition for positive dimensionality, i.e. infinite solutions
        if length(new_eqs) < length(vars)
            warns && @warn("Infinite number of solutions")
            return nothing
        end

        # Exit in the Shape Lemma case:
        # g(T, params) = 0
        # x1 - f1(T, params) = 0
        # ...
        # xn - fn(T, params) = 0
        generating = !(length(new_eqs) == length(vars))
        if length(new_eqs) == length(vars)
            vars_in_1 = Symbolics.get_variables(new_eqs[1])
            setdiff!(vars_in_1, params)
            generating |= !(length(vars_in_1) == 1 && isequal(first(vars_in_1), new_var))
            solved_vars = Set()
            for i in eachindex(new_eqs)[2:end]
                present_vars = setdiff(Symbolics.get_variables(new_eqs[i]), new_var)
                present_vars = setdiff(present_vars, params)
                if length(present_vars) != 1 || first(present_vars) in solved_vars
                    generating = true
                    break
                end
                var_i = first(present_vars)
                push!(solved_vars, var_i)
                generating |= !(
                    Symbolics.degree(new_eqs[i], var_i) == 1 &&
                        SymbolicUtils._isone(Symbolics.coeff(new_eqs[i], var_i))
                )
            end
        end

        # non-cyclic case
        if n_iterations > 10 
            warns && @warn("symbolic_solve can not currently solve this system of polynomials.")
            return nothing
        end

        n_iterations += 1
    end

    # first, solve the first minimal polynomial
    @assert length(new_eqs) == length(vars)
    vars_in_1 = Symbolics.get_variables(new_eqs[1])
    setdiff!(vars_in_1, params)
    @assert length(vars_in_1) == 1 && isequal(first(vars_in_1), new_var)
    minpoly = Symbolics.wrap(new_eqs[1])
    minpoly_sols = if Symbolics.degree(minpoly, new_var) == 1
        [-Symbolics.substitute(minpoly, Dict(new_var => 0); fold = Val(false))]
    else
        if tentative && !isempty(params)
            _, filtered = Symbolics.filter_poly(minpoly, new_var)
            Symbolics.check_polynomial(filtered; strict = false) || return nothing
        end
        Symbolics.symbolic_solve(minpoly, new_var; dropmultiplicity, warns)
    end
    solutions = [Dict{Num, Any}(new_var => sol) for sol in minpoly_sols]

    new_eqs = new_eqs[2:end]

    # second, iterate over eqs and sub each found solution
    # then add the roots of the remaining unknown variables 
    for eq in new_eqs
        present_vars = setdiff!(Symbolics.get_variables(eq), params)
        present_vars = setdiff!(present_vars, new_var)
        @assert length(present_vars) == 1
        var_tosolve = first(present_vars)
        @assert Symbolics.degree(eq, var_tosolve) == 1
        @assert !isempty(solutions)
        var_at_zero = Dict(var_tosolve => 0)
        for roots in solutions
            substitution = Dict(new_var => roots[new_var])
            substituted_eq = Symbolics.substitute(eq, substitution; fold = Val(false))
            constant = Symbolics.substitute(substituted_eq, var_at_zero; fold = Val(false))
            roots[var_tosolve] = -constant
        end
    end

    vars = vars[1:end-1]
    for roots in solutions
        delete!(roots, new_var)
    end

    return solutions
end

function _rand_nonzero_int(bound = 1 << 20)
    r = rand(1:bound)
    return ifelse(rand(Bool), r, -r)
end

function transendence_basis(sys, vars; ntrials = 3)
    J = Symbolics.jacobian(sys, vars)
    symbols = Symbolics.get_variables(sys)
    best_pivots = Int[]
    best_rank = -1
    for _ in 1:ntrials
        x0 = Dict(v => _rand_nonzero_int() for v in symbols)
        J_x0 = map(Symbolics.value, substitute(J, x0))
        rk, rref = Nemo.rref(Nemo.matrix(Nemo.QQ, J_x0))
        pivots = Int[]
        for i in 1:length(sys)
            col = findfirst(!iszero, rref[i, :])
            !isnothing(col) && push!(pivots, col)
        end
        if length(pivots) > best_rank
            best_rank = length(pivots)
            best_pivots = pivots
        end
    end
    return vars[setdiff(collect(1:length(vars)), best_pivots)]
end

function component_basis(eqs, vars)
    polynomials, poly_to_bs = Symbolics.symbol_to_poly(eqs)
    bs_to_poly = Bijections.active_inv(poly_to_bs)
    indeterminates = collect(keys(bs_to_poly))
    if isempty(indeterminates) && any(!iszero, polynomials)
        return (nothing, false)
    end
    active_vars = intersect(Symbolics.unwrap.(vars), indeterminates)
    params = setdiff(indeterminates, active_vars)
    basis = groebner_basis_poly(polynomials, poly_to_bs; ordering = Lex(vcat(active_vars, params)))
    poly_vars = [bs_to_poly[v] for v in active_vars]
    pure_powers = falses(length(poly_vars))
    for polynomial in basis
        iszero(polynomial) && continue
        # Over the parameter field, an empty leading support means the unit ideal
        # and a pure power for each solve variable means a zero-dimensional ideal.
        leading_degrees = maximum(m -> Tuple(MP.degree(m, v) for v in poly_vars), MP.monomials(polynomial))
        support = findall(!iszero, leading_degrees)
        isempty(support) && return (nothing, false)
        length(support) == 1 && (pure_powers[only(support)] = true)
    end
    symbolic_basis = Symbolics.wrap.(Symbolics.poly_to_symbol(basis, poly_to_bs))
    return (symbolic_basis, count(pure_powers) < length(vars))
end

function Symbolics.solve_multivar(eqs::Vector, vars::Vector{Num}; dropmultiplicity = true, warns = true)
    allunique(vars) || throw(DomainError(vars, "Solve variables must be unique."))
    return solve_components(eqs, vars; dropmultiplicity, warns, tentative = false)
end

function solve_components(eqs, vars; dropmultiplicity, warns, tentative)
    sol = solve_zerodim(eqs, vars; dropmultiplicity, warns = false, tentative = true)
    isnothing(sol) || return sol

    basis, positive_dimensional = component_basis(eqs, vars)
    if !positive_dimensional
        return tentative ? nothing : solve_zerodim(eqs, vars; dropmultiplicity, warns)
    end
    warns && @warn("Infinite number of solutions")
    # Factoring preserves components where a coefficient in the free variables vanishes.
    for (i, eq) in enumerate(basis)
        _, factors = Symbolics.factor_use_nemo(eq)
        filter!(f -> !isempty(intersect(Symbolics.get_variables(f), vars)), factors)
        length(factors) > 1 || continue
        solutions = []
        for factor in factors
            branch = copy(basis)
            branch[i] = factor
            branch, _ = component_basis(branch, vars)
            isnothing(branch) && continue
            branch_vars = Symbolics.get_variables(branch)
            active_vars = filter(v -> Symbolics.unwrap(v) in branch_vars, vars)
            free_vars = setdiff(vars, active_vars)
            branch_solutions = solve_components(
                branch, active_vars; dropmultiplicity, warns = false, tentative = true
            )
            if isnothing(branch_solutions)
                solutions = nothing
                break
            end
            for roots in branch_solutions
                for x in free_vars
                    roots[x] = x
                end
            end
            append!(solutions, branch_solutions)
        end
        isnothing(solutions) && break
        return dropmultiplicity ? unique(solutions) : solutions
    end
    tr_basis = transendence_basis(eqs, vars)
    isempty(tr_basis) && return nothing
    vars_gen = setdiff(vars, tr_basis)
    # Empty vars_gen would send solve_zerodim into an infinite separating-form loop.
    isempty(vars_gen) && return nothing
    sol = solve_zerodim(eqs, vars_gen; dropmultiplicity, warns, tentative)
    sol === nothing && return nothing
    for roots in sol
        for x in tr_basis
            roots[x] = x
        end
    end

    return sol
end

end # module
