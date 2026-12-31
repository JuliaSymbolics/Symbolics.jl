export semipolynomial_form, semilinear_form, semiquadratic_form, polynomial_coeffs

const SemipolyDictT = Dict{BasicSymbolic{VartypeT}, BasicSymbolic{VartypeT}}

# Flatten fractions in the rational algebraic structure without recursing into
# opaque terms (such as function calls or array literals), whose `type`/`shape`
# would be dropped when `SymbolicUtils.flatten_fractions` rebuilds them via
# `maketerm`.
function _semipoly_flatten_fractions(x::SymbolicT, cache::Dict{SymbolicT, SymbolicT})::SymbolicT
    cached = get(cache, x, nothing)
    cached !== nothing && return cached
    res = @match x begin
        BSImpl.Div(; num, den) => begin
            fnum = _semipoly_flatten_fractions(num, cache)
            fden = _semipoly_flatten_fractions(den, cache)
            if fnum === num && fden === den
                x
            else
                combined = fnum / fden
                @match combined begin
                    BSImpl.Div(; num = n, den = d) => begin
                        n2, d2 = SymbolicUtils.quick_cancel(n, d)
                        (n2 === n && d2 === d) ? combined : (n2 / d2)
                    end
                    _ => combined
                end
            end
        end
        BSImpl.AddMul(; coeff, dict, variant) => begin
            changed = false
            isadd_v = variant === SymbolicUtils.AddMulVariant.ADD
            dens = SArgsT()
            keys_flat = SArgsT()
            vals = Number[]
            sizehint!(keys_flat, length(dict))
            sizehint!(vals, length(dict))
            for (k, v) in dict
                fk = _semipoly_flatten_fractions(k, cache)
                changed |= fk !== k
                if isadd_v
                    @match fk begin
                        BSImpl.Div(; den) => push!(dens, den)
                        _ => nothing
                    end
                end
                push!(keys_flat, fk)
                push!(vals, v)
            end
            if isadd_v && !isempty(dens)
                den = SymbolicUtils.mul_worker(VartypeT, dens)
                nums = SArgsT()
                sizehint!(nums, length(keys_flat) + 1)
                _iszero(coeff) || push!(nums, den * Const{VartypeT}(coeff))
                div_idx = 1
                for (fk, v) in zip(keys_flat, vals)
                    @match fk begin
                        BSImpl.Div(; num = fn) => begin
                            _den = dens[div_idx]
                            dens[div_idx] = _isone(v) ? fn : v * fn
                            push!(nums, SymbolicUtils.mul_worker(VartypeT, dens))
                            dens[div_idx] = _den
                            div_idx += 1
                        end
                        _ => push!(nums, _isone(v) ? den * fk : den * (v * fk))
                    end
                end
                num = SymbolicUtils.add_worker(VartypeT, nums)
                num, den = SymbolicUtils.quick_cancel(num, den)
                num / den
            elseif !changed
                x
            elseif isadd_v
                terms = SArgsT()
                sizehint!(terms, length(keys_flat) + 1)
                _iszero(coeff) || push!(terms, Const{VartypeT}(coeff))
                for (fk, v) in zip(keys_flat, vals)
                    push!(terms, _isone(v) ? fk : v * fk)
                end
                SymbolicUtils.add_worker(VartypeT, terms)
            else
                terms = SArgsT()
                sizehint!(terms, length(keys_flat) + 1)
                _isone(coeff) || push!(terms, Const{VartypeT}(coeff))
                for (fk, v) in zip(keys_flat, vals)
                    push!(terms, _isone(v) ? fk : fk^v)
                end
                SymbolicUtils.mul_worker(VartypeT, terms)
            end
        end
        BSImpl.Term(; f, args) && if f === (^) && length(args) == 2 end => begin
            fbase = _semipoly_flatten_fractions(args[1], cache)
            fbase === args[1] ? x : fbase^args[2]
        end
        _ => x
    end
    cache[x] = res
    return res
end

function canonicalize_poly(poly_to_bs, bs_to_poly, poly, degree, vars::AbstractSet)
    subskeys = SymbolicUtils.PolyVarT[]
    subsvals = SymbolicUtils.PolynomialT[]
    flatten_cache = Dict{SymbolicT, SymbolicT}()
    for pvar in MP.variables(poly)
        var = poly_to_bs[pvar]
        if isdiv(var)
            var = _semipoly_flatten_fractions(var, flatten_cache)
        end
        @match var begin
            BSImpl.Div(; num, den) => begin
                den_has_vars = SymbolicUtils.query(in(vars), den)
                # We only care about terms up to degree `degree`. So we only care about
                # numerators with degree <= `2degree + 1`, since if the denominator is
                # degree `degree` this entire variable goes in the residual anyway. The +1
                # is in case `degree == 0`.
                result, resid = semipolynomial_form(num, vars, 2degree + 1; consts = false)
                newpoly = SymbolicUtils.to_poly!(poly_to_bs, bs_to_poly, resid / den)
                if newpoly isa SymbolicUtils.PolyVarT
                    newpoly = MP.polynomial(newpoly, SymbolicUtils.PolyCoeffT)
                end
                for (monomial, coeff) in result
                    if den_has_vars
                        monomial = monomial / den
                        @match monomial begin
                            BSImpl.Div(; num = n2, den = d2) => begin
                                den_has_vars2 = isequal(den, d2) || SymbolicUtils.query(in(vars), den)
                                if den_has_vars2
                                    coeff *= monomial
                                    monomial = 1
                                end
                            end
                            _ => nothing
                        end
                    else
                        coeff = coeff / den
                    end
                    mono = SymbolicUtils.to_poly!(poly_to_bs, bs_to_poly, monomial, false)
                    coeff = if SymbolicUtils.isconst(coeff)
                        unwrap_const(coeff)
                    else
                        SymbolicUtils.basicsymbolic_to_polyvar(bs_to_poly, coeff)
                    end
                    MA.operate!(+, newpoly, mono * coeff)
                end
                push!(subskeys, pvar)
                push!(subsvals, newpoly)
            end
            _ => nothing
        end
    end
    return MP.subs(poly, subskeys => subsvals)
end

function _semipoly_query_recurse(ex::SymbolicT)
    return @match ex begin
        BSImpl.Term(; f, args) && if f === getindex && hasmetadata(args[1], VariableSource) end => false
        _ => true
    end
end

"""
$(TYPEDSIGNATURES)

Returns a tuple of two objects:

1. A dictionary of coefficients keyed by monomials in `vars` upto the given `degree`,
2. A residual expression which has all terms not represented as a product of monomial and a coefficient

`degree` should be a nonnegative number.

If  `consts` is set to `true`, then the returned dictionary will contain
a key `1` and the corresponding value will be the constant term. If `false`, the constant term will be part of the residual.
"""
function semipolynomial_form(expr, vars, degree::Real; consts = true)
    if degree < 0
        @warn "Degree for semi-polynomial form should be ≥ 0"
        return SemipolyDictT(), expr
    end
    vars = Set([unwrap(x) for x in vars])
    for v in vars
        v isa BasicSymbolic{VartypeT} || continue
        @match v begin
            BSImpl.Term(; f, args) && if f === getindex end => push!(vars, args[1])
            _ => nothing
        end
    end
    expr = unwrap(expr)
    expr = expand(expr, false)
    poly_to_bs = Bijections.Bijection{SymbolicUtils.PolyVarT, BasicSymbolic{VartypeT}}()
    bs_to_poly = Bijections.active_inv(poly_to_bs)
    poly = SymbolicUtils.to_poly!(poly_to_bs, bs_to_poly, expr, false)
    poly = canonicalize_poly(poly_to_bs, bs_to_poly, poly, degree, vars)
    pvars = MP.variables(poly)
    nonpoly_mask = falses(length(pvars))
    in_vars_mask = falses(length(pvars))
    for (i, pvar) in enumerate(pvars)
        var = poly_to_bs[pvar]
        in_vars_mask[i] = var in vars
        in_vars_mask[i] && continue
        nonpoly_mask[i] = SymbolicUtils.query(in(vars), var; recurse = _semipoly_query_recurse)
    end
    result = SemipolyDictT()
    constant = SymbolicUtils.zeropoly()
    residual = SymbolicUtils.zeropoly()
    for t in MP.terms(poly)
        is_monomial_in_vars = true
        monomial_degree = 0
        true_monomial = MP.constant_monomial(SymbolicUtils.MonomialT)
        coeff_monomial = MP.constant_monomial(SymbolicUtils.MonomialT)
        for (i, exp) in enumerate(MP.exponents(t))
            iszero(exp) && continue
            monomial_degree += in_vars_mask[i] * exp
            if in_vars_mask[i]
                true_monomial = MA.operate!!(*, true_monomial, MP.variables(t)[i]^exp)
            else
                coeff_monomial = MA.operate!!(*, coeff_monomial, MP.variables(t)[i]^exp)
            end
            is_monomial_in_vars &= !nonpoly_mask[i]
        end
        if is_monomial_in_vars && monomial_degree <= degree
            if monomial_degree == 0
                MA.operate!(+, constant, t)
            else
                mono = SymbolicUtils.from_poly(poly_to_bs, true_monomial)
                result[mono] = get(result, mono, 0) + MP.coefficient(t) * SymbolicUtils.from_poly(poly_to_bs, coeff_monomial)
            end
        else
            MA.operate!(+, residual, t)
        end
    end

    if consts && !iszero(constant)
        result[Const{VartypeT}(1)] = SymbolicUtils.from_poly(poly_to_bs, constant)
    else
        MA.operate!(+, residual, constant)
    end
    residual = SymbolicUtils.from_poly(poly_to_bs, residual)
    return result, residual
end

"""
$(TYPEDSIGNATURES)

For every expression in `exprs` computes the semi-polynomial form and
returns a tuple of two objects -- a vector of coefficient dictionaries,
and a vector of residual terms.

If  `consts` is set to `true`, then the returned dictionary will contain
a key `1` and the corresponding value will be the constant term. If `false`, the constant term will be part of the residual.
"""
function semipolynomial_form(exprs::AbstractArray, vars, degree::Real; consts = true)
    if degree < 0
        @warn "Degree for semi-polynomial form should be ≥ 0"
        return fill(SemipolyDictT(), size(exprs)), exprs
    end
    if any(iswrapped, vars)
        vars = map(unwrap, vars)
    end
    if !(vars isa AbstractSet)
        vars = Set(vars)
    end
    results = similar(exprs, SemipolyDictT)
    residuals = similar(exprs, BasicSymbolic{VartypeT})

    for (i, expr) in enumerate(exprs)
        results[i], residuals[i] = semipolynomial_form(expr, vars, degree; consts)
    end
    return results, residuals
end

"""
$(SIGNATURES)

Find coefficients of a polynomial in `vars`.

Returns a tuple of two elements:
1. A dictionary of coefficients keyed by monomials in `vars`
2. A residual expression which is the constant term

(Same as `semipolynomial_form(expr, vars, Inf)`)
"""
polynomial_coeffs(expr, vars) = semipolynomial_form(expr, vars, Inf)

"""
$(TYPEDSIGNATURES)

Returns a tuple of a sparse matrix `A`, and a residual vector `c` such that,
`A * vars + c` is the same as `exprs`.
"""
function semilinear_form(exprs::AbstractArray, vars)
    ds, nls = semipolynomial_form(exprs, vars, 1; consts = false)

    idxmap = Dict(v => i for (i, v) in enumerate(vars))

    I = Int[]
    J = Int[]
    V = Num[]

    for (i, d) in enumerate(ds)
        for (k, v) in d
            push!(I, i)
            push!(J, idxmap[k])
            push!(V, v)
        end
    end

    return sparse(I, J, V, length(exprs), length(vars)), wrap.(nls)
end

"""
$(TYPEDSIGNATURES)

Returns a tuple of 4 objects:

1. a matrix `A` of dimensions (m x n)
2. a matrix `B` of dimensions (m x (n+1)*n/2)
3. a vector `v2` of length (n+1)*n/2 containing monomials of `vars` upto degree 2 and zero where they are not required.
4. a residual vector `c` of length m.

where `n == length(exprs)` and `m == length(vars)`.


The result is arranged such that, `A * vars + B * v2 + c` is the same as `exprs`.
"""
function semiquadratic_form(exprs, vars)
    ds, nls = semipolynomial_form(exprs, vars, 2; consts = false)

    idxmap = Dict(v => i for (i, v) in enumerate(vars))

    m, n = length(exprs), length(vars)
    I1 = Int[]
    J1 = Int[]
    V1 = Num[]

    I2 = Int[]
    J2 = Int[]
    V2 = Num[]

    v2_I = Int[]
    v2_V = Num[]

    for (i, d) in enumerate(ds)
        for (k, v) in d
            if pdegree(k) == 1
                push!(I1, i)
                push!(J1, idxmap[k])
                push!(V1, v)
            elseif pdegree(k) == 2
                push!(I2, i)
                if isop(k, ^)
                    b, e = arguments(k)
                    e = unwrap_const(e)
                    @assert e == 2
                    q = idxmap[b]
                    j = div(q * (q + 1), 2)
                    push!(J2, j) # or div(q*(q-1), 2) + q
                    push!(V2, v)
                else
                    @assert isop(k, *)
                    a, b = arguments(k)
                    p, q = extrema((idxmap[a], idxmap[b]))
                    j = div(q * (q - 1), 2) + p
                    push!(J2, j)
                    push!(V2, v)
                end
                push!(v2_I, j)
                push!(v2_V, k)
            else
                error("This should never happen")
            end
        end
    end


    #v2 = SparseVector(div(n * (n + 1), 2), v2_I, v2_V) # When it works in the future
    # until then
    v2 = zeros(Num, div(n * (n + 1), 2))
    v2[v2_I] .= v2_V

    return tuple(
        sparse(I1, J1, V1, m, n),
        sparse(I2, J2, V2, m, div(n * (n + 1), 2)),
        v2,
        wrap.(nls)
    )
end

isop(x, op) = iscall(x) && operation(x) === op
isop(op) = Base.Fix2(isop, op)

function pdegrees(x)
    x = unwrap(x)
    if ismul(x)
        return x.dict
    elseif isdiv(x)
        num_dict = pdegrees(x.num)
        den_dict = pdegrees(x.den)
        inv_den_dict = Dict(keys(den_dict) .=> map(-, values(den_dict)))
        mergewith(+, num_dict, inv_den_dict)
    elseif ispow(x)
        base, exp = arguments(x)
        dict = pdegrees(base)
        degrees = map(degree -> degree * unwrap_const(exp), values(dict))
        Dict(keys(dict) .=> degrees)
    elseif issym(x) || iscall(x)
        return Dict(x => 1)
    elseif SymbolicUtils.isconst(x) || x isa Number
        return Dict()
    else
        error("pdegrees for $x unknown")
    end
end

pdegree(x::Number) = 0
function pdegree(x)
    degree_dict = pdegrees(x)
    if isempty(degree_dict)
        return 0
    end
    return sum(values(degree_dict))
end

struct PolynomialCache
    vars::Set{SymbolicT}
    parent_arrays::Set{SymbolicT}
    slice_specs::Dict{SymbolicT, Vector{SArgsT}}
    depends::IdDict{SymbolicT, Bool}
    ispoly::IdDict{SymbolicT, Bool}
    visited::IdDict{SymbolicT, Bool}
end

function PolynomialCache()
    return PolynomialCache(
        Set{SymbolicT}(),
        Set{SymbolicT}(),
        Dict{SymbolicT, Vector{SArgsT}}(),
        IdDict{SymbolicT, Bool}(),
        IdDict{SymbolicT, Bool}(),
        IdDict{SymbolicT, Bool}(),
    )
end

struct PolynomialQuery end

struct NonPolynomialCollector
    terms::Vector{SymbolicT}
    seen::Set{SymbolicT}
end

short_circuit(::PolynomialQuery) = true
short_circuit(::NonPolynomialCollector) = false

record_nonpoly!(::PolynomialQuery, ::SymbolicT) = false
function record_nonpoly!(collector::NonPolynomialCollector, ex::SymbolicT)
    if !(ex in collector.seen)
        push!(collector.seen, ex)
        push!(collector.terms, ex)
    end
    return false
end

function is_const_integer_arg(arg::SymbolicT)::Bool
    return SymbolicUtils.isconst(arg) && unwrap_const(arg) isa Integer
end

function is_nonneg_int_exponent(@nospecialize(v))::Bool
    v isa Int && return v >= 0
    v isa Rational{Int} && return isone(denominator(v)) && numerator(v) >= 0
    v isa Float64 && return isinteger(v) && v >= 0
    v isa Integer && return v >= 0
    v isa Real && return isinteger(v) && v >= 0
    v isa Complex && return iszero(imag(v)) && is_nonneg_int_exponent(real(v))
    return false
end

function is_polynomial_reduce(@nospecialize(r))::Bool
    (r === nothing || r === (+) || r === (*)) && return true
    return r isa Function && parentmodule(r) === Base &&
        (nameof(r) === :add_sum || nameof(r) === :mul_prod)
end

function power_factor(k::SymbolicT, @nospecialize(v))::SymbolicT
    v isa Int && return (k^v)::SymbolicT
    v isa Rational{Int} && return (k^v)::SymbolicT
    v isa Float64 && return (k^v)::SymbolicT
    return (k^v)::SymbolicT
end

function all_const_integer_indices(args::SArgsT)::Bool
    for i in 2:length(args)
        is_const_integer_arg(args[i]) || return false
    end
    return true
end

function index_in_slice(slice_arg::SymbolicT, query_val::Int)::Bool
    SymbolicUtils.isconst(slice_arg) || return true
    sv = unwrap_const(slice_arg)
    sv isa Colon && return true
    sv isa Int && return query_val == sv
    sv isa UnitRange{Int} && return query_val in sv
    sv isa StepRange{Int, Int} && return query_val in sv
    sv isa Integer && return query_val == sv
    (sv isa AbstractRange || sv isa AbstractArray) && return query_val in sv
    return true
end

function index_in_slice_generic(slice_arg::SymbolicT, @nospecialize(query_val))::Bool
    SymbolicUtils.isconst(slice_arg) || return true
    sv = unwrap_const(slice_arg)
    sv isa Colon && return true
    sv isa Integer && return query_val == sv
    (sv isa AbstractRange || sv isa AbstractArray) && return query_val in sv
    return true
end

function matches_slice(cache::PolynomialCache, arr::SymbolicT, query_args::SArgsT)::Bool
    haskey(cache.slice_specs, arr) || return false
    for sargs in cache.slice_specs[arr]
        length(sargs) == length(query_args) || return true
        matched = true
        for i in 2:length(query_args)
            qv = unwrap_const(query_args[i])
            ok = qv isa Int ? index_in_slice(sargs[i], qv) : index_in_slice_generic(sargs[i], qv)
            if !ok
                matched = false
                break
            end
        end
        matched && return true
    end
    return false
end

function record_indexed_var!(cache::PolynomialCache, v::SymbolicT)
    cur = v
    while true
        cur = @match cur begin
            BSImpl.ArrayOp(; term) && if term isa SymbolicT end => term
            _ => cur
        end
        @match cur begin
            BSImpl.Term(; f, args) && if f === getindex end => begin
                arr = args[1]
                push!(cache.parent_arrays, arr)
                for i in 2:length(args)
                    if !is_const_integer_arg(args[i])
                        push!(get!(Vector{SArgsT}, cache.slice_specs, arr), args)
                        break
                    end
                end
                cur = arr
            end
            _ => return nothing
        end
    end
    return nothing
end

function add_polynomial_vars!(cache::PolynomialCache, v::SymbolicT)
    SymbolicUtils.isconst(v) && return nothing
    push!(cache.vars, v)
    record_indexed_var!(cache, v)
    return nothing
end
add_polynomial_vars!(cache::PolynomialCache, v::Union{Num, Complex{Num}, Arr}) =
    add_polynomial_vars!(cache, unwrap(v))
add_polynomial_vars!(::PolynomialCache, ::Number) = nothing
function add_polynomial_vars!(cache::PolynomialCache, vs)
    for v in vs
        add_polynomial_vars!(cache, v)
    end
    return nothing
end

function build_polynomial_cache(vars)
    cache = PolynomialCache()
    add_polynomial_vars!(cache, vars)
    return cache
end

function depends_on_vars(cache::PolynomialCache, ex::SymbolicT)::Bool
    haskey(cache.depends, ex) && return cache.depends[ex]
    result = compute_depends_on_vars(cache, ex)
    cache.depends[ex] = result
    return result
end

function depends_on_vars_ignoring_parent(cache::PolynomialCache, arr::SymbolicT)::Bool
    return @match arr begin
        BSImpl.Const() || BSImpl.Sym() => false
        BSImpl.Term(; f, args) => begin
            f isa SymbolicT && depends_on_vars(cache, f) && return true
            for i in eachindex(args)
                depends_on_vars(cache, args[i]) && return true
            end
            return false
        end
        _ => depends_on_vars(cache, arr)
    end
end

function ranges_depend_on_vars(cache::PolynomialCache, ranges)::Bool
    for r in values(ranges)
        r isa SymbolicT && depends_on_vars(cache, r) && return true
    end
    return false
end

function compute_depends_on_vars(cache::PolynomialCache, ex::SymbolicT)::Bool
    (ex in cache.vars || ex in cache.parent_arrays) && return true
    return @match ex begin
        BSImpl.Const() || BSImpl.Sym() => false
        BSImpl.AddMul(; dict) => begin
            for k in keys(dict)
                depends_on_vars(cache, k) && return true
            end
            return false
        end
        BSImpl.Div(; num, den) => depends_on_vars(cache, num) || depends_on_vars(cache, den)
        BSImpl.Term(; f, args) => begin
            if f === getindex
                arr = args[1]
                # A constant-integer scalar index of an array whose other scalar elements
                # or slices are in `vars` does not depend on them unless matched by a slice
                # or through `arr`'s own arguments (e.g. `t` in `v(t)[2]`).
                if arr in cache.parent_arrays && !(arr in cache.vars) && all_const_integer_indices(args)
                    return matches_slice(cache, arr, args) ||
                        depends_on_vars_ignoring_parent(cache, arr)
                end
            end
            f isa SymbolicT && depends_on_vars(cache, f) && return true
            for i in eachindex(args)
                depends_on_vars(cache, args[i]) && return true
            end
            return false
        end
        BSImpl.ArrayMaker(; values) => begin
            for i in eachindex(values)
                depends_on_vars(cache, values[i]) && return true
            end
            return false
        end
        BSImpl.ArrayOp(; expr, term, ranges) => begin
            depends_on_vars(cache, expr) && return true
            term isa SymbolicT && depends_on_vars(cache, term) && return true
            return ranges_depend_on_vars(cache, ranges)
        end
    end
end

function is_polynomial_atom(cache::PolynomialCache, ex::SymbolicT)::Bool
    ex in cache.vars && return true
    ex in cache.parent_arrays && !depends_on_vars_ignoring_parent(cache, ex) && return true
    return @match ex begin
        BSImpl.Term(; f, args) && if f === getindex end =>
            all_const_integer_indices(args) && matches_slice(cache, args[1], args)
        _ => false
    end
end

function walk_polynomial!(mode::PolynomialQuery, cache::PolynomialCache, ex::SymbolicT)::Bool
    haskey(cache.ispoly, ex) && return cache.ispoly[ex]
    res = walk_polynomial_uncached!(mode, cache, ex)
    cache.ispoly[ex] = res
    return res
end

function walk_polynomial!(mode::NonPolynomialCollector, cache::PolynomialCache, ex::SymbolicT)::Bool
    haskey(cache.visited, ex) && return true
    cache.visited[ex] = true
    walk_polynomial_uncached!(mode, cache, ex)
    return true
end

function walk_args_polynomial!(mode, cache::PolynomialCache, args::SArgsT)::Bool
    ok = true
    for i in eachindex(args)
        if !walk_polynomial!(mode, cache, args[i])
            short_circuit(mode) && return false
            ok = false
        end
    end
    return ok
end

function walk_polynomial_uncached!(mode, cache::PolynomialCache, ex::SymbolicT)::Bool
    is_polynomial_atom(cache, ex) && return true
    depends_on_vars(cache, ex) || return true
    return @match ex begin
        BSImpl.Const() || BSImpl.Sym() => true
        BSImpl.AddMul(; dict, variant) => begin
            ok = true
            if variant === SymbolicUtils.AddMulVariant.ADD
                for k in keys(dict)
                    if !walk_polynomial!(mode, cache, k)
                        short_circuit(mode) && return false
                        ok = false
                    end
                end
            else
                for (k, v) in dict
                    depends_on_vars(cache, k) || continue
                    if is_nonneg_int_exponent(v)
                        if !walk_polynomial!(mode, cache, k)
                            short_circuit(mode) && return false
                            ok = false
                        end
                    else
                        short_circuit(mode) && return false
                        record_nonpoly!(mode, power_factor(k, v))
                        ok = false
                    end
                end
            end
            return ok
        end
        BSImpl.Div(; num, den) => begin
            depends_on_vars(cache, den) && return record_nonpoly!(mode, ex)
            return walk_polynomial!(mode, cache, num)
        end
        BSImpl.Term(; f, args) => begin
            if f === (^)
                base, exponent = args[1], args[2]
                if SymbolicUtils.isconst(exponent) && is_nonneg_int_exponent(unwrap_const(exponent))
                    return walk_polynomial!(mode, cache, base)
                end
                return record_nonpoly!(mode, ex)
            elseif f === (+) || f === (-) || f === (*) || f === complex ||
                    f === real || f === imag || f === conj
                # Avoid leaking array-shaped children when `ex` itself is scalar.
                if !SymbolicUtils.is_array_shape(shape(ex)) &&
                        any(a -> SymbolicUtils.is_array_shape(shape(a)), args)
                    return walk_args_polynomial!(PolynomialQuery(), cache, args) ||
                        record_nonpoly!(mode, ex)
                end
                return walk_args_polynomial!(mode, cache, args)
            elseif f === (/)
                depends_on_vars(cache, args[2]) && return record_nonpoly!(mode, ex)
                return walk_polynomial!(mode, cache, args[1])
            elseif f === (\)
                depends_on_vars(cache, args[1]) && return record_nonpoly!(mode, ex)
                return walk_polynomial!(mode, cache, args[2])
            elseif f === getindex
                for i in 2:length(args)
                    depends_on_vars(cache, args[i]) && return record_nonpoly!(mode, ex)
                end
                return walk_polynomial!(PolynomialQuery(), cache, args[1]) ||
                    record_nonpoly!(mode, ex)
            elseif f in _LINEARITY_IFELSE_OPS && length(args) == 3
                depends_on_vars(cache, args[1]) && return record_nonpoly!(mode, ex)
                ok = walk_polynomial!(mode, cache, args[2])
                (short_circuit(mode) && !ok) && return false
                return walk_polynomial!(mode, cache, args[3]) && ok
            else
                return record_nonpoly!(mode, ex)
            end
        end
        BSImpl.ArrayMaker(; values) => walk_args_polynomial!(mode, cache, values)
        BSImpl.ArrayOp(; expr, reduce, ranges) => begin
            if is_polynomial_reduce(reduce) &&
                    !ranges_depend_on_vars(cache, ranges) &&
                    walk_polynomial!(PolynomialQuery(), cache, expr)
                return true
            end
            return record_nonpoly!(mode, ex)
        end
    end
end

walk_polynomial_input!(mode, cache::PolynomialCache, ex::SymbolicT)::Bool =
    walk_polynomial!(mode, cache, ex)
walk_polynomial_input!(mode, cache::PolynomialCache, ex::Union{Num, Arr})::Bool =
    walk_polynomial!(mode, cache, unwrap(ex))
function walk_polynomial_input!(mode, cache::PolynomialCache, ex::Complex{Num})::Bool
    ok = walk_polynomial!(mode, cache, unwrap(real(ex)))
    (short_circuit(mode) && !ok) && return false
    return walk_polynomial!(mode, cache, unwrap(imag(ex))) && ok
end
walk_polynomial_input!(mode, ::PolynomialCache, ::Number)::Bool = true
function walk_polynomial_input!(mode, cache::PolynomialCache, ex::Equation)::Bool
    ok = walk_polynomial!(mode, cache, ex.lhs)
    (short_circuit(mode) && !ok) && return false
    return walk_polynomial!(mode, cache, ex.rhs) && ok
end
function walk_polynomial_input!(mode, cache::PolynomialCache, ex::AbstractArray)::Bool
    ok = true
    for item in ex
        if !walk_polynomial_input!(mode, cache, item)
            short_circuit(mode) && return false
            ok = false
        end
    end
    return ok
end

function collect_nonpolynomial_terms(ex, vars)::Vector{SymbolicT}
    cache = build_polynomial_cache(vars)
    terms = SymbolicT[]
    isempty(cache.vars) && return terms
    walk_polynomial_input!(NonPolynomialCollector(terms, Set{SymbolicT}()), cache, ex)
    return terms
end

wrap_array_nonpolynomial_terms(::Type{<:Union{Num, Complex{Num}}}, terms::Vector{SymbolicT}) =
    map(Num, terms)
wrap_array_nonpolynomial_terms(::Type, terms::Vector{SymbolicT}) = terms

"""
    ispolynomial(ex, vars) -> Bool

Check structurally whether `ex` is a polynomial in `vars` with coefficients that do not
depend on `vars`.

`ex` may be a symbolic expression (`Num`, `Complex{Num}`, `Arr`, `BasicSymbolic`), an
[`Equation`](@ref), an `AbstractArray` of expressions or equations, or a plain `Number`.
`vars` may be a single variable or any iterable of variables, including indexed array
variables (such as `u[1]`), array slices (such as `u[1:2]`), or whole array variables
(such as `u`).

Subexpressions free of `vars` are treated as polynomial coefficients. Addition,
subtraction, multiplication, division by a `vars`-independent denominator, exponentiation
by a constant nonnegative integer, `real`/`imag`/`conj`/`complex`, `ifelse` with a
`vars`-independent condition, indexing into a polynomial array at `vars`-independent
indices, and polynomial array operations preserve polynomiality. All other operations
depending on `vars` (including `Differential`, unless the derivative itself is listed in
`vars`, matching [`islinear`](@ref), [`isaffine`](@ref), and [`semipolynomial_form`](@ref))
are non-polynomial.

This is a structural DAG-memoized check that runs in time linear in the number of unique
subexpressions of `ex` and does not perform algebraic simplification or cancellation (so
`(x^2 - 1) / (x - 1)` returns `false`).

See also [`nonpolynomial_terms`](@ref), [`islinear`](@ref), [`isaffine`](@ref).

# Examples

```jldoctest
julia> using Symbolics

julia> @variables a b x y;

julia> Symbolics.ispolynomial(a * x^2 + sin(b) * y / a, [x, y])
true

julia> Symbolics.ispolynomial(x^2 + sin(x), [x])
false

julia> Symbolics.ispolynomial(x / y, [x])
true

julia> Symbolics.ispolynomial(x / y, [x, y])
false
```
"""
ispolynomial(::Number, vars)::Bool = true
function ispolynomial(ex::Union{SymbolicT, Num, Complex{Num}, Equation, Arr, AbstractArray}, vars)::Bool
    cache = build_polynomial_cache(vars)
    isempty(cache.vars) && return true
    return walk_polynomial_input!(PolynomialQuery(), cache, ex)
end

"""
    nonpolynomial_terms(ex, vars)

Return a deduplicated vector of the outermost subexpressions of `ex` that prevent `ex`
from being a polynomial in `vars`. The result is empty if and only if
`ispolynomial(ex, vars)` is `true`. The order of returned terms is unspecified.

Returns `Vector{Num}` when `ex` is a scalar wrapped expression (`Num`, `Complex{Num}`, or
an `AbstractArray` whose element type is `Num`, `Complex{Num}`, or their union), and
`Vector{BasicSymbolic{VartypeT}}` for all other inputs (including `BasicSymbolic`,
[`Equation`](@ref), [`Arr`](@ref), plain `Number`, and arrays of those or heterogeneous
element types, whose non-polynomial subexpressions may be array-valued).

Like [`ispolynomial`](@ref), this performs a structural DAG-memoized traversal without
algebraic simplification, and treats `Differential` terms as opaque unless included in
`vars`.

See also [`ispolynomial`](@ref), [`semipolynomial_form`](@ref).

# Examples

```jldoctest
julia> using Symbolics

julia> @variables a x y;

julia> isempty(Symbolics.nonpolynomial_terms(a * x^2 + y / a, [x, y]))
true

julia> Symbolics.nonpolynomial_terms(x^2 + sin(x) + 2sin(x)^3, [x])
1-element Vector{Num}:
 sin(x)

julia> issetequal(Symbolics.nonpolynomial_terms(x^2 + sin(x) + 1 / y, [x, y]), [sin(x), 1 / y])
true
```
"""
nonpolynomial_terms(::Number, vars)::Vector{SymbolicT} = SymbolicT[]
function nonpolynomial_terms(ex::Union{Num, Complex{Num}}, vars)::Vector{Num}
    return map(Num, collect_nonpolynomial_terms(ex, vars))
end
function nonpolynomial_terms(ex::Union{SymbolicT, Equation, Arr}, vars)::Vector{SymbolicT}
    return collect_nonpolynomial_terms(ex, vars)
end
function nonpolynomial_terms(ex::AbstractArray, vars)
    terms = collect_nonpolynomial_terms(ex, vars)
    return wrap_array_nonpolynomial_terms(eltype(ex), terms)
end
