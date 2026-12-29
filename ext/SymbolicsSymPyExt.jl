module SymbolicsSymPyExt

if isdefined(Base, :get_extension)
    using Symbolics
    using SymPy
else
    using ..Symbolics
    using ..SymPy
end

using Symbolics: value, symbolics_to_sympy, sympy_to_symbolics, Differential, Num, SymbolicT
import SymbolicUtils
using SymbolicUtils: iscall, operation, arguments, symtype, FnType, Term, unwrap_const
using LinearAlgebra

function Symbolics.symbolics_to_sympy(expr)
    expr = value(expr)
    expr isa SymbolicT || return expr
    if iscall(expr)
        op = operation(expr)
        args = arguments(expr)

        if op isa Differential
            @assert length(args) == 1 "Differential operator must have exactly one argument."
            @assert isinteger(op.order) "Only integer derivative order is supported"
            order = floor(Int, op.order) - 1
            wrt_sympy = symbolics_to_sympy(op.x)
            val = SymPy.sympy.Derivative(symbolics_to_sympy(args[1]), wrt_sympy)
            for _ in 1:order
                val = SymPy.sympy.Derivative(val, wrt_sympy)
            end
            return val
        end

        # Array element variables have no SymPy analogue; flatten to a named symbol.
        # Use sympy.Symbol (not sympy.symbols via Sym) so names like "M[1, 2]" stay one symbol.
        if op === getindex && symtype(args[1]) <: AbstractArray
            return SymPy.sympy.Symbol(string(Symbol(expr)))
        end

        sop = symbolics_to_sympy(op)
        sargs = map(symbolics_to_sympy, args)
        return sop === (^) && length(sargs) == 2 ? sargs[1]^sargs[2] : sop(sargs...)
    elseif SymbolicUtils.isconst(expr)
        return unwrap_const(expr)
    else
        name = string(Symbol(expr))
        return symtype(expr) <: FnType ? SymPy.SymFunction(name) : SymPy.Sym(name)
    end
end

function Symbolics.sympy_to_symbolics(sympy_expr, vars)
    if sympy_expr == SymPy.oo
        return Inf
    elseif sympy_expr == -SymPy.oo
        return -Inf
    end
    dict = Dict{Symbol, Any}(:I => im, :conjugate => conj, :re => real, :im => imag)
    for v in vars
        dict[Symbol(v)] = v
    end

    # Convert Python/SymPy notation to Julia notation
    expr_str = string(sympy_expr)
    expr_str = replace(expr_str, "**" => "^")  # Convert exponentiation
    return Symbolics.parse_expr_to_symbolic(Meta.parse(expr_str), dict)
end

function Symbolics.sympy_linear_solve(A, b)
    A_sympy = map(symbolics_to_sympy, A)
    b_sympy = map(symbolics_to_sympy, b)
    A_mat = SymPy.Matrix(A_sympy)
    b_vec = SymPy.Matrix(reshape(b_sympy, length(b_sympy), 1))
    sol_sympy = A_mat \ b_vec
    all_expressions = vcat(vec(A), b)
    vars = Symbolics.get_variables(all_expressions)
    return [sympy_to_symbolics(s, vars) for s in sol_sympy]
end

function Symbolics.sympy_algebraic_solve(expr, var)
    expr_sympy = expr isa AbstractVector ? map(symbolics_to_sympy, expr) :
        symbolics_to_sympy(expr)
    var_sympy = var isa AbstractVector ? map(symbolics_to_sympy, var) :
        symbolics_to_sympy(var)
    sol_sympy = SymPy.solve(expr_sympy, var_sympy, dict = true)
    vars = var isa AbstractVector ? var : [var]
    if expr isa AbstractVector
        varmap = Dict(string(Symbol(v)) => v for v in vars)
        return [
            Dict(varmap[string(k)] => sympy_to_symbolics(v, vars) for (k, v) in s)
                for s in sol_sympy
        ]
    else
        return [sympy_to_symbolics(s[var_sympy], vars) for s in sol_sympy]
    end
end

function Symbolics.sympy_integrate(expr, var)
    expr_sympy = symbolics_to_sympy(expr)
    var_sympy = symbolics_to_sympy(var)
    result_sympy = SymPy.integrate(expr_sympy, var_sympy)
    return sympy_to_symbolics(result_sympy, Symbolics.get_variables(expr))
end

function Symbolics.sympy_limit(expr, var, val)
    expr_sympy = symbolics_to_sympy(expr)
    var_sympy = symbolics_to_sympy(var)
    val_sympy = symbolics_to_sympy(val)
    result_sympy = SymPy.limit(expr_sympy, var_sympy => val_sympy)
    return sympy_to_symbolics(result_sympy, Symbolics.get_variables(expr))
end

function Symbolics.sympy_simplify(expr)
    expr_sympy = symbolics_to_sympy(expr)
    result_sympy = SymPy.simplify(expr_sympy)
    return sympy_to_symbolics(result_sympy, Symbolics.get_variables(expr))
end

function Symbolics.sympy_ode_solve(expr, func, var)
    expr_sympy = symbolics_to_sympy(expr)
    func_sympy = symbolics_to_sympy(func)
    var_sympy = symbolics_to_sympy(var)
    sol_sympy = SymPy.dsolve(expr_sympy, func_sympy)
    sol_expr = sol_sympy.rhs
    parsing_vars = Vector{SymbolicUtils.BasicSymbolic}()
    vars_in_expr = Symbolics.get_variables(value(expr))
    func_val = value(func)
    for v in vars_in_expr
        if !isequal(v, func_val)
            push!(parsing_vars, v)
        end
    end
    push!(parsing_vars, value(var))
    push!(parsing_vars, operation(func_val))
    unwrapped_vars = unique(parsing_vars)
    return sympy_to_symbolics(sol_expr, unwrapped_vars)
end

end
