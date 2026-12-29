using Symbolics

const SAFE_ALTERNATIVES = Dict(log => slog, sqrt => ssqrt, cbrt => scbrt)

const ASSUMPTION_FOLD_OPERATIONS = (
    +, -, *, !=, ssqrt, scbrt, slog, exp,
)

function assumption_substitute_filter(ex, input_calls)
    iscall(ex) || return true
    ex in input_calls && return false
    op = operation(ex)
    if op === (^)
        exponent = value(arguments(ex)[2])
        return exponent isa Integer && exponent >= 0
    elseif op === (/)
        denominator = value(arguments(ex)[2])
        return denominator isa Number && !iszero(denominator)
    end
    return any(isequal(op), ASSUMPTION_FOLD_OPERATIONS)
end

function isolate(lhs, var; warns = true, conditions = [], complex_roots = true, periodic_roots = true)
    rhs = Vector{Any}([0])
    lhs = unwrap(lhs)
    original_lhs = lhs

    old_lhs = nothing

    while !isequal(lhs, var)
        subs, poly = filter_poly(lhs, var)

        if check_polynomial(poly, strict = false)
            roots = []
            new_var = gensym()
            new_var = (@variables $new_var)[1]
            local_assumptions = Any[]
            if Base.get_extension(Symbolics, :SymbolicsNemoExt) !== nothing
                lhs_roots = task_local_storage(SOLVE_ASSUMPTIONS_KEY, local_assumptions) do
                    solve_univar(lhs - new_var, var)
                end
            else
                a, b, islin = linear_expansion(lhs - new_var, var)
                if islin
                    lhs_roots = [-b / a]
                else
                    lhs_roots = [RootsOf(lhs - new_var, var)]
                    if warns
                        @warn "Nemo is required to properly solve this expression. Execute `using Nemo` to enable this functionality."
                    end
                end
            end

            for i in eachindex(lhs_roots)
                for j in eachindex(rhs)
                    if iscall(lhs_roots[i]) && operation(lhs_roots[i]) === RootsOf
                        _args = copy(parent(arguments(lhs_roots[i])))
                        _args[1] = substitute(_args[1], Dict(new_var => rhs[j]), fold = Val(false))
                        T = typeof(lhs_roots[i])
                        _op = operation(lhs_roots[i])
                        _meta = metadata(lhs_roots[i])
                        lhs_roots[i] = maketerm(T, _op, _args, _meta)
                        push!(roots, lhs_roots[i])
                    else
                        push!(roots, substitute(lhs_roots[i], Dict(new_var => rhs[j]), fold = Val(false)))
                    end
                end
            end

            isempty(local_assumptions) && return roots, conditions

            input_calls = Set{SymbolicT}()
            fold_assumptions = isempty(subs)
            if fold_assumptions
                SymbolicUtils.query(original_lhs) do ex
                    iscall(ex) && push!(input_calls, ex)
                    return false
                end
            end
            filterer = Base.Fix2(assumption_substitute_filter, input_calls)
            resolved_assumptions = Any[]
            for branch in rhs
                branch_substitution = Dict(new_var => branch)
                for condition in local_assumptions
                    resolved = substitute(condition, branch_substitution; fold = Val(false))
                    if fold_assumptions
                        resolved = SymbolicUtils.evaluate(resolved; filterer)
                    end
                    resolved = SymbolicUtils.unwrap_const(resolved)
                    isequal(resolved, true) && continue
                    if !any(c -> isequal(c, resolved), resolved_assumptions)
                        push!(resolved_assumptions, resolved)
                    end
                end
            end
            for condition in resolved_assumptions
                record_assumption(condition)
            end
            return roots, conditions
        end

        if isequal(old_lhs, lhs)
            warns && @warn("This expression cannot be solved with the methods available to ia_solve. Try a numerical method instead.")
            return nothing, conditions
        end

        old_lhs = lhs

        oper = operation(lhs)
        args = arguments(lhs)

        if oper === (+)
            for arg in args
                vars = get_variables(arg)
                if any(isequal(x, var) for x in vars)
                    continue
                end
                lhs = lhs - arg
                rhs = map(sol -> sol - arg, rhs)
            end

        elseif oper === (*)
            for arg in args
                vars = get_variables(arg)
                if any(isequal(x, var) for x in vars)
                    continue
                end
                lhs = lhs / arg
                rhs = map(sol -> sol / arg, rhs)
            end

        elseif oper === (/)
            var_innumerator = any(isequal(x, var) for x in get_variables(numerator(lhs)))
            if var_innumerator
                # x / 2 = y
                rhs = map(sol -> sol * denominator(lhs), rhs)
                lhs = unwrap(numerator(lhs))
            else
                # 2 / x = y
                rhs = map(sol -> /(numerator(lhs), sol), rhs)
                lhs = unwrap(denominator(lhs))
            end

        elseif oper === (^)
            var_in_base = any(isequal(x, var) for x in get_variables(args[1]))
            var_in_pow = n_occurrences(args[2], var) != 0
            a2 = unwrap_const(args[2])
            if var_in_base && !var_in_pow && a2 isa Integer
                lhs = args[1]
                power = a2
                new_roots = []

                if complex_roots
                    for i in eachindex(rhs)
                        for k in 0:(a2 - 1)
                            r = ^(rhs[i], (1 // power))
                            c = *(2 * (k), pi) * im / power
                            root = r * Base.MathConstants.e^c
                            push!(new_roots, root)
                        end
                    end
                else
                    for i in eachindex(rhs)
                        push!(new_roots, ^(rhs[i], (1 // power)))
                        if iseven(power)
                            push!(new_roots, -new_roots[end])
                        end
                    end
                end
                rhs = []
                append!(rhs, new_roots)
            elseif var_in_base && !var_in_pow
                lhs = args[1]
                s, power = filter_stuff(args[2])
                rhs = map(sol -> ^(sol, 1 / power), rhs)
            else
                lhs = args[2]
                rhs = map(sol -> /(slog(sol), slog(args[1])), rhs)
            end
        elseif has_left_inverse(oper)
            lhs = args[1]
            ia_conditions!(oper, lhs, rhs, conditions)
            invop = left_inverse(oper)
            invop = get(SAFE_ALTERNATIVES, invop, invop)
            if is_periodic(oper) && periodic_roots
                new_var = gensym()
                new_var = (@variables $new_var)[1]
                period = fundamental_period(oper)
                rhs = map(
                    sol -> invop(sol) +
                        *(period, new_var),
                    rhs
                )
                record_assumption(
                    SymbolicUtils.term(isinteger, unwrap(new_var); type = Bool),
                    string(new_var) * " ϵ" * " Ζ"
                )
            else
                rhs = map(sol -> invop(sol), rhs)
            end
        end

        lhs = simplify(lhs)
    end

    return rhs, conditions
end

function attract(lhs, var; warns = true, complex_roots = true, periodic_roots = true)
    if n_func_occ(simplify(lhs), var) <= n_func_occ(lhs, var)
        lhs = simplify(lhs)
    end
    conditions = []

    if detect_exponential(lhs, var)
        lhs = attract_exponential(lhs, var)
    end
    if detect_addlogs(lhs, var)
        lhs, new_conds = attract_logs(lhs, var)
        append!(conditions, new_conds)
    end
    lhs = attract_trig(lhs, var)

    if n_func_occ(lhs, var) == 1
        return isolate(lhs, var; warns, conditions, complex_roots, periodic_roots)
    end

    lhs, sub = turn_to_poly(lhs, var)

    if (isequal(sub, Dict()) || n_func_occ(lhs, collect(keys(sub))[1]) != 1)
        sqrt_poly = detect_sqrtpoly(lhs, var)
        if sqrt_poly
            return attract_and_solve_sqrtpoly(lhs, var), conditions
        else
            warns && @warn("This expression cannot be solved with the methods available to ia_solve. Try \
            a numerical method instead.")
            return nothing, conditions
        end
    end

    new_var = collect(keys(sub))[1]
    new_var_val = collect(values(sub))[1]

    roots, new_conds = isolate(lhs, new_var; warns = warns, complex_roots, periodic_roots)
    append!(conditions, new_conds)
    new_roots = []

    for root in roots
        iscall(root) && operation(root) == RootsOf && continue
        new_sol, new_conds = isolate(new_var_val - root, var; warns = warns, complex_roots, periodic_roots)
        append!(conditions, new_conds)
        push!(new_roots, new_sol)
    end
    new_roots = collect(Iterators.flatten(new_roots))

    return new_roots, conditions
end

"""
    ia_solve(lhs, var; kwargs...)
This function attempts to solve transcendental functions by first checking
the "smart" number of occurrences in the input LHS. By smart here we mean
that polynomials are counted as 1 occurrence. for example `x^2 + 2x` is 1
occurrence of x. So we abstract all occurrences of x's as polynomials.
Say: `log(x+1) + x^2` is seen as `log(f(x)) + g(x)` so there are 2 occurrences
of x. If there is only 1 occurrence of x in an input expression, isolate is called.

Isolate reverses all operations applied on the occurrence of x until we have
`f(x) = some constant` then we can solve this using our polynomial solvers.

If more than 1 occurrence of x is found, `ia_solve` attempts to attract the
occurrences of x in order to reduce these occurrences to 1. For example,
`log(x+1) + log(x-1)` can be converted to `log(x^2 - 1)` which now could be
isolated using Isolate.

`attract(lhs, var)` currently uses 4 techniques for attraction.
- Log addition: `log(f(x)) + log(g(x)) => log(h(x))`
- Exponential simplification: `a*b^(f(x)) + c*d^(g(x)) => f(x) * log(b) - g(x) * log(d) + log(-a/c)`. And now this is actually 1 occurrence of x since `f(x)` and `g(x)` are just multiplied by constants not wrapped in some operation.
- Trig simplification: this bruteforces multiple trig identities and doesn't detect them before hand.
- Polynomialization: as a last resort, attract attempts to polynomialize the expression. Say `sin(x+2)^2 + sin(x+2) + 10` is converted to `X^2 + X + 10`, we then solve this using our polynomial solver, and afterwards, isolate `sin(x+2) = the roots found by solve for X^2 + X + 10`

After attraction, we check the number of occurrences again, and if its 1, we isolate, if not,
we throw an error to tell the user that this is currently unsolvable by our covered techniques.

# Arguments
- lhs: a Num/SymbolicUtils.BasicSymbolic
- var: variable to solve for.

# Keyword arguments
- `warns = true`: Whether to emit warnings for unsolvable expressions.
- `complex_roots = true`: Whether to consider complex roots of `x ^ n ~ y`, where `n` is an integer.
- `periodic_roots = true`: If `true`, isolate `f(x) ~ y` as `x ~ finv(y) + n * period` where
   `is_periodic(f) == true`, `finv = left_inverse(f)` and `period = fundamental_period(f)`. `n`
   is a new anonymous symbolic variable.

# Examples
```julia
julia> using Symbolics

julia> a = only(@variables a)
a

julia> b = only(@variables b)
b

julia> c = only(@variables c)
c

julia> x = only(@variables x)
x

julia> typeof(Symbolics.ia_solve(a*x^b + c, x)) <: AbstractVector
true
```

```jldoctest
julia> using Symbolics

julia> x = only(@variables x)
x

julia> length(Symbolics.ia_solve(2^(x+1) + 5^(x+3), x))
1
```

```julia
julia> using Symbolics

julia> x = only(@variables x)
x

julia> Symbolics.ia_solve(log(x+1)+log(x-1), x)
1-element Vector{Any}:
 (1//2)*√(8.0)
```

```julia
julia> using Symbolics

julia> x = only(@variables x)
x

julia> expr = sin(x+2)^2 + sin(x+2) + 10
10 + sin(2 + x) + sin(2 + x)^2

julia> length(Symbolics.ia_solve(expr, x))
2
```

All transcendental functions for which `left_inverse` is defined are supported.
To enable `ia_solve` to handle custom transcendental functions, define an inverse or
left inverse. If the function is periodic, `is_periodic` and `fundamental_period` must
be defined. If the function imposes certain conditions on its input or output (for
example, `log` requires that its input be positive) define `ia_conditions!`.

See also: [`left_inverse`](@ref), [`inverse`](@ref), [`is_periodic`](@ref),
[`fundamental_period`](@ref), [`ia_conditions!`](@ref).

# References
[^1]: [R. W. Hamming, *Coding and Information Theory*, 1980](https://books.google.com/books/about/Coding_and_information_theory.html?hl=en&id=0d5QAAAAMAAJ).
"""
function ia_solve(lhs, var; warns = true, complex_roots = true, periodic_roots = true)
    nx = n_func_occ(lhs, var)
    sols = []
    conditions = []
    if nx == 0
        warns && @warn("Var not present in given expression")
        return nothing
    elseif nx == 1
        sols, conditions = isolate(lhs, var; warns = warns, complex_roots, periodic_roots)
    elseif nx > 1
        sols, conditions = attract(lhs, var; warns = warns, complex_roots, periodic_roots)
    end

    isequal(sols, nothing) && return nothing


    filtered_sols = []
    for i in eachindex(sols)
        if length(get_variables(sols[i])) > 0
            push!(filtered_sols, sols[i])
            continue
        end
        domain_error = false
        for j in eachindex(conditions)
            condition, t = conditions[j]
            cond_val = unwrap_const(substitute(condition, Dict(var => eval(toexpr(sols[i]))); fold = Val(true)))
            cond_val isa Complex && continue
            domain_error |= !t(cond_val, 0)
        end
        !domain_error && push!(filtered_sols, sols[i])
    end

    return filtered_sols
end
