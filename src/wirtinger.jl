# Wirtinger (CR-calculus) differentiation for non-holomorphic complex expressions.
# Standard `Differential` / `derivative` / `jacobian` remain strictly holomorphic by default.

function _unwrap_wirtinger_var(var)::SymbolicT
    var isa CallAndWrap && throw(
        ArgumentError(lazy"Cannot take Wirtinger derivative with respect to a symbolic function: $var")
    )
    v = unwrap(var)
    if !(v isa SymbolicT) || SymbolicUtils.isconst(v)
        throw(ArgumentError(lazy"Cannot take Wirtinger derivative with respect to constant or non-symbolic value: $var"))
    end
    if !isempty(shape(v)) || !(symtype(v) <: Number)
        throw(ArgumentError(lazy"Cannot take Wirtinger derivative with respect to non-scalar or non-numeric variable: $var"))
    end
    if iscall(v) && operation(v) === complex
        throw(ArgumentError(lazy"Cannot take Wirtinger derivative with respect to composite complex expression: $var"))
    end
    return v
end

@inline function _maybe_simplify(x::SymbolicT, do_simplify::Bool)::SymbolicT
    return (do_simplify && !_iszero(x)) ? SymbolicUtils.simplify(x) : x
end

function _wirtinger_div(num::SymbolicT, den::SymbolicT, num_d::SymbolicT, den_d::SymbolicT)::SymbolicT
    zn = _iszero(num_d)
    zd = _iszero(den_d)
    zn && zd && return COMMON_ZERO
    zd && return num_d / den
    zn && return (-num * den_d) / (den^2)
    return num_d / den - (num * den_d) / (den^2)
end

function _wirtinger_real_term(g_d::SymbolicT, g_dother::SymbolicT)::SymbolicT
    z1 = _iszero(g_d)
    z2 = _iszero(g_dother)
    z1 && z2 && return COMMON_ZERO
    s = z1 ? conj(g_dother) : (z2 ? g_d : g_d + conj(g_dother))
    return (1 // 2) * s
end

function _wirtinger_imag_term(g_d::SymbolicT, g_dother::SymbolicT)::SymbolicT
    z1 = _iszero(g_d)
    z2 = _iszero(g_dother)
    z1 && z2 && return COMMON_ZERO
    d = z1 ? -conj(g_dother) : (z2 ? g_d : g_d - conj(g_dother))
    return (-im // 2) * d
end

function _wirtinger_abs2_term(g::SymbolicT, g_d::SymbolicT, g_dother::SymbolicT)::SymbolicT
    z1 = _iszero(g_d)
    z2 = _iszero(g_dother)
    z1 && z2 && return COMMON_ZERO
    t1 = z1 ? COMMON_ZERO : (_isone(g_d) ? conj(g) : conj(g) * g_d)
    z2 && return t1
    cg = conj(g_dother)
    t2 = _isone(cg) ? g : g * cg
    return z1 ? t2 : t1 + t2
end

# Re(conj(g) * dg) = Re(g)*Re(dg) + Im(g)*Im(dg), staying real-typed.
function _wirtinger_real_inner_prod(g::SymbolicT, dg::SymbolicT)::SymbolicT
    _iszero(dg) && return COMMON_ZERO
    if _is_real_symtype(dg)
        rg = real(g)
        return _isone(dg) ? rg : rg * dg
    end
    return real(g) * real(dg) + imag(g) * imag(dg)
end

# Im(conj(g) * dg) = Re(g)*Im(dg) - Im(g)*Re(dg), staying real-typed.
function _wirtinger_imag_inner_prod(g::SymbolicT, dg::SymbolicT)::SymbolicT
    _iszero(dg) && return COMMON_ZERO
    if _is_real_symtype(dg)
        ig = imag(g)
        return _isone(dg) ? -ig : -ig * dg
    end
    return real(g) * imag(dg) - imag(g) * real(dg)
end

function _wirtinger_angle_term(g::SymbolicT, g_d::SymbolicT, g_dother::SymbolicT, denom::SymbolicT)::SymbolicT
    z1 = _iszero(g_dother)
    z2 = _iszero(g_d)
    z1 && z2 && return COMMON_ZERO
    t1 = z1 ? COMMON_ZERO : begin
            cg = conj(g_dother)
            _isone(cg) ? g : g * cg
        end
    t2 = z2 ? COMMON_ZERO : (_isone(g_d) ? conj(g) : conj(g) * g_d)
    diff = z1 ? -t2 : (z2 ? t1 : t1 - t2)
    return (im * diff) / denom
end

function _wirtinger_sign_term(g::SymbolicT, g_d::SymbolicT, g_dother::SymbolicT, ag::SymbolicT)::SymbolicT
    z1 = _iszero(g_d)
    z2 = _iszero(g_dother)
    z1 && z2 && return COMMON_ZERO
    t1 = z1 ? COMMON_ZERO : g_d / (2 * ag)
    z2 && return t1
    cg = conj(g_dother)
    num2 = _isone(cg) ? g^2 : (g^2) * cg
    t2 = num2 / (2 * ag^3)
    return z1 ? -t2 : t1 - t2
end

function _wirtinger_complex_combine(a_d::SymbolicT, b_d::SymbolicT)::SymbolicT
    za = _iszero(a_d)
    zb = _iszero(b_d)
    za && zb && return COMMON_ZERO
    zb && return a_d
    ib = im * b_d
    return za ? ib : a_d + ib
end

function _wirtinger_ifelse(f, cond::SymbolicT, a::SymbolicT, b::SymbolicT, sh)::SymbolicT
    _iszero(a) && _iszero(b) && return COMMON_ZERO
    isequal(a, b) && return a
    T = promote_type(symtype(a), symtype(b))
    return BSImpl.Term{VartypeT}(f, SArgsT((cond, a, b)); type = T, shape = sh)
end

function _wirtinger_lower_dot(a::SymbolicT, b::SymbolicT)::SymbolicT
    if isempty(shape(a)) && isempty(shape(b))
        return conj(a) * b
    end
    terms = SArgsT()
    for (ia, ib) in zip(SymbolicUtils.stable_eachindex(a), SymbolicUtils.stable_eachindex(b))
        push!(terms, conj(a[ia]) * b[ib])
    end
    return isempty(terms) ? COMMON_ZERO : SymbolicUtils.add_worker(VartypeT, terms)
end

function _wirtinger_lower_adjoint_product(arg::SymbolicT)::Union{Nothing, SymbolicT}
    return @match arg begin
        BSImpl.Term(; f, args, shape) && if f === (*) && length(args) == 2 && isempty(shape) end => begin
            @match args[1] begin
                BSImpl.Term(; f = f2, args = args2) && if f2 === adjoint end => begin
                    return _wirtinger_lower_dot(args2[1], args[2])
                end
                _ => nothing
            end
        end
        _ => nothing
    end
end

function _is_l2_norm_args(args)::Bool
    return length(args) == 1 ||
        (length(args) == 2 && SymbolicUtils.isconst(args[2]) && unwrap_const(args[2]) == 2)
end

function _is_scalar_pnorm_args(args)::Bool
    return length(args) == 2 && isempty(shape(args[1])) &&
        SymbolicUtils.isconst(args[2]) && !iszero(unwrap_const(args[2]))
end

function _is_integral_bound_var(var::SymbolicT, domainvars)::Bool
    if domainvars isa AbstractArray || domainvars isa Tuple
        return any(dv -> isequal(var, unwrap(dv)), domainvars)
    end
    return isequal(var, unwrap(domainvars))
end

function _wirtinger_varset(expr::SymbolicT)
    vs = Set{SymbolicT}()
    seen = IdDict{SymbolicT, Nothing}()
    _wirtinger_collect_vars!(vs, seen, expr)
    return vs
end

function _wirtinger_collect_vars!(vs::Set{SymbolicT}, seen::IdDict{SymbolicT, Nothing}, expr::SymbolicT)
    haskey(seen, expr) && return
    seen[expr] = nothing
    @match expr begin
        BSImpl.Const() => return
        BSImpl.Sym() => begin
            push!(vs, expr)
            return
        end
        BSImpl.AddMul(; dict) => begin
            for k in keys(dict)
                _wirtinger_collect_vars!(vs, seen, k)
            end
            return
        end
        BSImpl.Div(; num, den) => begin
            _wirtinger_collect_vars!(vs, seen, num)
            _wirtinger_collect_vars!(vs, seen, den)
            return
        end
        BSImpl.Term(; f, args) => begin
            if f === getindex
                push!(vs, expr)
                if !(SymbolicUtils.issym(args[1]) && all(_is_literal_index, @view args[2:end]))
                    for a in args
                        _wirtinger_collect_vars!(vs, seen, a)
                    end
                end
                return
            elseif f isa SymbolicT || f isa SymbolicGetproperty
                push!(vs, expr)
            elseif f isa Integral && f.domain.domain isa AbstractInterval
                a, b = _diff_raw.(IntervalSets.endpoints(f.domain.domain))
                _wirtinger_collect_vars!(vs, seen, a)
                _wirtinger_collect_vars!(vs, seen, b)
            end
            for a in args
                _wirtinger_collect_vars!(vs, seen, a)
            end
            return
        end
        BSImpl.ArrayOp(; expr = inner, term) => begin
            _wirtinger_collect_vars!(vs, seen, inner)
            term === nothing || _wirtinger_collect_vars!(vs, seen, term)
            return
        end
        BSImpl.ArrayMaker(; values) => begin
            for val in values
                _wirtinger_collect_vars!(vs, seen, val)
            end
            return
        end
    end
    return
end

function _wirtinger_apply_outer_diff(
        f::Differential, inner::SymbolicT, orig::SymbolicT, outer_var::SymbolicT,
        throw_no_derivative::Bool,
    )::SymbolicT
    _iszero(inner) && return COMMON_ZERO
    iscall(inner) && operation(inner) isa Differential && return Differential(outer_var)(orig)
    isinteger(f.order) || return f(inner)
    return executediff(f, inner; throw_no_derivative)
end

function _wirtinger_diff(
        expr::SymbolicT,
        var::SymbolicT,
        cache::IdDict{SymbolicT, Tuple{SymbolicT, SymbolicT}};
        throw_no_derivative::Bool = true,
    )::Tuple{SymbolicT, SymbolicT}
    if _is_real_symtype(var)
        return (_wirtinger_diff_real(expr, var, cache, throw_no_derivative), COMMON_ZERO)
    end
    return _wirtinger_diff_complex(expr, var, cache, throw_no_derivative)
end

function _wirtinger_diff_real(
        expr::SymbolicT,
        var::SymbolicT,
        cache::IdDict{SymbolicT, Tuple{SymbolicT, SymbolicT}},
        throw_no_derivative::Bool,
    )::SymbolicT
    isequal(expr, var) && return COMMON_ONE
    iscall(expr) || return COMMON_ZERO
    cached = get(cache, expr, nothing)
    cached === nothing || return cached[1]
    res = _wirtinger_diff_real_uncached(expr, var, cache, throw_no_derivative)
    cache[expr] = (res, COMMON_ZERO)
    return res
end

function _wirtinger_diff_real_uncached(
        expr::SymbolicT,
        var::SymbolicT,
        cache::IdDict{SymbolicT, Tuple{SymbolicT, SymbolicT}},
        throw_no_derivative::Bool,
    )::SymbolicT
    lowered = _wirtinger_lower_adjoint_product(expr)
    lowered === nothing || return _wirtinger_diff_real(lowered, var, cache, throw_no_derivative)

    return @match expr begin
        BSImpl.ArrayOp(; output_idx) && if isempty(output_idx) end => begin
            return _wirtinger_diff_real(_diff_raw(SymbolicUtils.scalarize(expr)), var, cache, throw_no_derivative)
        end
        BSImpl.AddMul(; coeff, dict, variant) => begin
            if variant == SymbolicUtils.AddMulVariant.ADD
                dx_terms = SArgsT()
                for (k, c) in dict
                    kx = _wirtinger_diff_real(k, var, cache, throw_no_derivative)
                    if !_iszero(kx)
                        push!(dx_terms, isone(c) ? kx : c * kx)
                    end
                end
                return isempty(dx_terms) ? COMMON_ZERO : SymbolicUtils.add_worker(VartypeT, dx_terms)
            else
                dx_terms = SArgsT()
                rest_factors = SArgsT()
                for (k, v) in dict
                    kx = _wirtinger_diff_real(k, var, cache, throw_no_derivative)
                    _iszero(kx) && continue
                    rest_coeff = coeff * v
                    iszero(rest_coeff) && continue
                    empty!(rest_factors)
                    isone(rest_coeff) || push!(rest_factors, SConst(rest_coeff))
                    for (k2, v2) in dict
                        if isequal(k2, k)
                            vnew = v2 - 1
                            iszero(vnew) || push!(rest_factors, isone(vnew) ? k2 : k2^vnew)
                        else
                            push!(rest_factors, isone(v2) ? k2 : k2^v2)
                        end
                    end
                    rest = isempty(rest_factors) ? COMMON_ONE : SymbolicUtils.mul_worker(VartypeT, rest_factors)
                    push!(dx_terms, _isone(kx) ? rest : rest * kx)
                end
                return isempty(dx_terms) ? COMMON_ZERO : SymbolicUtils.add_worker(VartypeT, dx_terms)
            end
        end
        BSImpl.Div(; num, den) => begin
            num_x = _wirtinger_diff_real(num, var, cache, throw_no_derivative)
            den_x = _wirtinger_diff_real(den, var, cache, throw_no_derivative)
            return _wirtinger_div(num, den, num_x, den_x)
        end
        BSImpl.Term(; f, args) => begin
            if f === LinearAlgebra.dot && length(args) == 2
                return _wirtinger_diff_real(_wirtinger_lower_dot(args[1], args[2]), var, cache, throw_no_derivative)
            elseif f === LinearAlgebra.norm
                arr = args[1]
                if _is_l2_norm_args(args)
                    isempty(shape(arr)) && return _wirtinger_diff_real(abs(arr), var, cache, throw_no_derivative)
                    if !(shape(arr) isa SymbolicUtils.Unknown)
                        num_terms = SArgsT()
                        for i in SymbolicUtils.stable_eachindex(arr)
                            g = arr[i]
                            g_x = _wirtinger_diff_real(g, var, cache, throw_no_derivative)
                            _iszero(g_x) && continue
                            if _is_real_symtype(g)
                                push!(num_terms, _isone(g_x) ? g : g * g_x)
                            else
                                push!(num_terms, _wirtinger_real_inner_prod(g, g_x))
                            end
                        end
                        return isempty(num_terms) ? COMMON_ZERO : SymbolicUtils.add_worker(VartypeT, num_terms) / expr
                    end
                elseif _is_scalar_pnorm_args(args)
                    return _wirtinger_diff_real(abs(arr), var, cache, throw_no_derivative)
                end
                arr_dep = if isempty(shape(arr))
                    !_iszero(_wirtinger_diff_real(arr, var, cache, throw_no_derivative))
                elseif shape(arr) isa SymbolicUtils.Unknown
                    occursin_info(var, arr, false)
                else
                    any(i -> !_iszero(_wirtinger_diff_real(arr[i], var, cache, throw_no_derivative)), SymbolicUtils.stable_eachindex(arr))
                end
                if arr_dep
                    throw_no_derivative && throw(DerivativeNotDefinedError(expr, 1))
                    return Differential(var)(expr)
                end
                if length(args) >= 2 && !_iszero(_wirtinger_diff_real(args[2], var, cache, throw_no_derivative))
                    throw_no_derivative && throw(DerivativeNotDefinedError(expr, 2))
                    return Differential(var)(expr)
                end
                return COMMON_ZERO
            elseif f === conj
                g_x = _wirtinger_diff_real(args[1], var, cache, throw_no_derivative)
                _iszero(g_x) && return COMMON_ZERO
                _is_real_symtype(g_x) && return g_x
                return conj(g_x)
            elseif f === real
                g = args[1]
                g_x = _wirtinger_diff_real(g, var, cache, throw_no_derivative)
                _iszero(g_x) && return COMMON_ZERO
                (_is_real_symtype(g) || _is_real_symtype(g_x)) && return g_x
                return real(g_x)
            elseif f === imag
                g = args[1]
                _is_real_symtype(g) && return COMMON_ZERO
                g_x = _wirtinger_diff_real(g, var, cache, throw_no_derivative)
                (_iszero(g_x) || _is_real_symtype(g_x)) && return COMMON_ZERO
                return imag(g_x)
            elseif f === abs2 && !_is_real_symtype(args[1])
                g = args[1]
                g_x = _wirtinger_diff_real(g, var, cache, throw_no_derivative)
                _iszero(g_x) && return COMMON_ZERO
                return 2 * _wirtinger_real_inner_prod(g, g_x)
            elseif f === abs && !_is_real_symtype(args[1])
                g = args[1]
                g_x = _wirtinger_diff_real(g, var, cache, throw_no_derivative)
                _iszero(g_x) && return COMMON_ZERO
                return _wirtinger_real_inner_prod(g, g_x) / expr
            elseif f === angle
                g = args[1]
                _is_real_symtype(g) && return COMMON_ZERO
                g_x = _wirtinger_diff_real(g, var, cache, throw_no_derivative)
                _iszero(g_x) && return COMMON_ZERO
                return _wirtinger_imag_inner_prod(g, g_x) / abs2(g)
            elseif f === sign && !_is_real_symtype(args[1])
                g = args[1]
                g_x = _wirtinger_diff_real(g, var, cache, throw_no_derivative)
                _iszero(g_x) && return COMMON_ZERO
                return _wirtinger_sign_term(g, g_x, g_x, abs(g))
            elseif f === hypot
                h = expr
                dx_terms = SArgsT()
                for g in args
                    g_x = _wirtinger_diff_real(g, var, cache, throw_no_derivative)
                    _iszero(g_x) && continue
                    if _is_real_symtype(g)
                        push!(dx_terms, (_isone(g_x) ? g : g * g_x) / h)
                    else
                        push!(dx_terms, _wirtinger_real_inner_prod(g, g_x) / h)
                    end
                end
                return isempty(dx_terms) ? COMMON_ZERO : SymbolicUtils.add_worker(VartypeT, dx_terms)
            elseif f === complex
                if length(args) == 1
                    return _wirtinger_diff_real(args[1], var, cache, throw_no_derivative)
                end
                a_x = _wirtinger_diff_real(args[1], var, cache, throw_no_derivative)
                b_x = _wirtinger_diff_real(args[2], var, cache, throw_no_derivative)
                return _wirtinger_complex_combine(a_x, b_x)
            elseif f === ifelse || f === ifelse_eager || f === ifelse_branching
                cond, a, b = args
                a_x = _wirtinger_diff_real(a, var, cache, throw_no_derivative)
                b_x = _wirtinger_diff_real(b, var, cache, throw_no_derivative)
                return _wirtinger_ifelse(f, cond, a_x, b_x, shape(expr))
            elseif f === (^) && SymbolicUtils.isconst(args[2])
                base = args[1]
                exp_val = unwrap_const(args[2])
                iszero(exp_val) && return COMMON_ZERO
                g_x = _wirtinger_diff_real(base, var, cache, throw_no_derivative)
                _iszero(g_x) && return COMMON_ZERO
                p = isone(exp_val) ? COMMON_ONE :
                    (isone(exp_val - 1) ? exp_val * base : exp_val * (base^(exp_val - 1)))
                return _isone(g_x) ? p : p * g_x
            elseif f isa Integral
                domain = f.domain.domain
                domainvars = f.domain.variables
                inner_function = args[1]
                is_bound = _is_integral_bound_var(var, domainvars)
                if domain isa AbstractInterval
                    a, b = _diff_raw.(IntervalSets.endpoints(domain))
                    dx_terms = SArgsT()
                    a_x = _wirtinger_diff_real(a, var, cache, throw_no_derivative)
                    if !_iszero(a_x)
                        t1 = substitute_in_deriv_and_depvar(inner_function, Dict(domainvars => a))
                        push!(dx_terms, -t1 * a_x)
                    end
                    b_x = _wirtinger_diff_real(b, var, cache, throw_no_derivative)
                    if !_iszero(b_x)
                        t1 = substitute_in_deriv_and_depvar(inner_function, Dict(domainvars => b))
                        push!(dx_terms, t1 * b_x)
                    end
                    if !is_bound
                        in_x = _wirtinger_diff_real(inner_function, var, cache, throw_no_derivative)
                        !_iszero(in_x) && push!(dx_terms, f(in_x))
                    end
                    return isempty(dx_terms) ? COMMON_ZERO : SymbolicUtils.add_worker(VartypeT, dx_terms)
                else
                    is_bound && return COMMON_ZERO
                    in_x = _wirtinger_diff_real(inner_function, var, cache, throw_no_derivative)
                    return _iszero(in_x) ? COMMON_ZERO : f(in_x)
                end
            elseif f isa Differential
                inner_x = _wirtinger_diff_real(args[1], var, cache, throw_no_derivative)
                _iszero(inner_x) && return COMMON_ZERO
                isequal(f.x, var) && return Differential(var)(expr)
                return _wirtinger_apply_outer_diff(f, inner_x, expr, var, throw_no_derivative)
            elseif f isa NormalDerivative
                inner_x = _wirtinger_diff_real(args[1], var, cache, false)
                return _iszero(inner_x) ? COMMON_ZERO : Differential(var)(expr)
            elseif f isa LazyVectorOperator
                expanded = executediff(
                    f, expand_derivatives(args[1]; throw_no_derivative); throw_no_derivative
                )
                return _wirtinger_diff_real(expanded, var, cache, throw_no_derivative)
            elseif f isa SymbolicUtils.Operator
                return COMMON_ZERO
            elseif f isa BasicSymbolic{VartypeT}
                dx_terms = SArgsT()
                has_callable = fntype_callable_type(symtype(f)) !== Nothing
                for (i, iarg) in enumerate(args)
                    g_x = _wirtinger_diff_real(iarg, var, cache, throw_no_derivative)
                    _iszero(g_x) && continue
                    p = has_callable ? derivative_idx(expr, i)::Union{Nothing, SymbolicT} : nothing
                    if p === nothing
                        p = Differential(iarg)(expr)
                    end
                    _iszero(p) && continue
                    push!(dx_terms, _isone(g_x) ? p : p * g_x)
                end
                return isempty(dx_terms) ? COMMON_ZERO : SymbolicUtils.add_worker(VartypeT, dx_terms)
            elseif is_symstruct_projection(expr)
                root = symstruct_projection_root(expr)
                iscall(root) || return COMMON_ZERO
                inner_args = arguments(root)
                dx_terms = SArgsT()
                for (i, a) in enumerate(inner_args)
                    g_x = _wirtinger_diff_real(a, var, cache, throw_no_derivative)
                    _iszero(g_x) && continue
                    der = derivative_idx(root, i)::Union{Nothing, SymbolicT}
                    p = der === nothing ? Differential(a)(expr) : reproject_symstruct(expr, root, der)
                    _iszero(p) && continue
                    push!(dx_terms, _isone(g_x) ? p : p * g_x)
                end
                return isempty(dx_terms) ? COMMON_ZERO : SymbolicUtils.add_worker(VartypeT, dx_terms)
            elseif f === getindex
                arr = args[1]
                if iscall(arr)
                    arr_op = operation(arr)
                    if arr_op === ifelse || arr_op === ifelse_eager || arr_op === ifelse_branching
                        cond, iftrue, iffalse = arguments(arr)
                        idxs = map(unwrap_const, @view args[2:end])
                        return _wirtinger_diff_real(
                            arr_op(cond, iftrue[idxs...], iffalse[idxs...]),
                            var, cache, throw_no_derivative,
                        )
                    elseif arr_op isa LazyVectorOperator
                        expanded_arr = executediff(
                            arr_op, expand_derivatives(arguments(arr)[1]; throw_no_derivative);
                            throw_no_derivative,
                        )
                        idxs = map(unwrap_const, @view args[2:end])
                        return _wirtinger_diff_real(
                            _diff_raw(expanded_arr[idxs...]), var, cache, throw_no_derivative
                        )
                    elseif arr_op === SymbolicUtils.array_literal
                        slice, idxs = indexed_literal_slice(arr, @view args[2:end])
                        if !(slice isa AbstractArray)
                            return _wirtinger_diff_real(_diff_raw(slice), var, cache, throw_no_derivative)
                        end
                        dx_arr = Array{SymbolicT}(undef, size(slice))
                        for k in eachindex(slice, dx_arr)
                            dx_arr[k] = _wirtinger_diff_real(_diff_raw(slice[k]), var, cache, throw_no_derivative)
                        end
                        return all(_iszero, dx_arr) ? COMMON_ZERO : SConst(dx_arr)[idxs...]
                    else
                        inner_args = arguments(arr)
                        idx = SymbolicUtils.StableIndex(@views args[2:end])
                        dx_terms = SArgsT()
                        for (i, iarg) in enumerate(inner_args)
                            g_x = _wirtinger_diff_real(iarg, var, cache, throw_no_derivative)
                            _iszero(g_x) && continue
                            der = derivative_idx(arr, i)::Union{Nothing, SymbolicT}
                            if der === nothing
                                throw_no_derivative && throw(DerivativeNotDefinedError(arr, i))
                                return Differential(var)(expr)
                            end
                            p = der[idx]
                            _iszero(p) && continue
                            push!(dx_terms, _isone(g_x) ? p : p * g_x)
                        end
                        return isempty(dx_terms) ? COMMON_ZERO : SymbolicUtils.add_worker(VartypeT, dx_terms)
                    end
                end
                return COMMON_ZERO
            else
                dx_terms = SArgsT()
                for (i, iarg) in enumerate(args)
                    g_x = _wirtinger_diff_real(iarg, var, cache, throw_no_derivative)
                    _iszero(g_x) && continue
                    p = derivative_idx(expr, i)::Union{Nothing, SymbolicT}
                    if p === nothing
                        throw_no_derivative && throw(DerivativeNotDefinedError(expr, i))
                        return Differential(var)(expr)
                    end
                    _iszero(p) && continue
                    push!(dx_terms, _isone(g_x) ? p : p * g_x)
                end
                return isempty(dx_terms) ? COMMON_ZERO : SymbolicUtils.add_worker(VartypeT, dx_terms)
            end
        end
        _ => COMMON_ZERO
    end
end

function _wirtinger_diff_complex(
        expr::SymbolicT,
        var::SymbolicT,
        cache::IdDict{SymbolicT, Tuple{SymbolicT, SymbolicT}},
        throw_no_derivative::Bool,
    )::Tuple{SymbolicT, SymbolicT}
    isequal(expr, var) && return (COMMON_ONE, COMMON_ZERO)
    iscall(expr) || return (COMMON_ZERO, COMMON_ZERO)
    cached = get(cache, expr, nothing)
    cached === nothing || return cached
    res = _wirtinger_diff_complex_uncached(expr, var, cache, throw_no_derivative)
    cache[expr] = res
    return res
end

function _wirtinger_diff_complex_uncached(
        expr::SymbolicT,
        var::SymbolicT,
        cache::IdDict{SymbolicT, Tuple{SymbolicT, SymbolicT}},
        throw_no_derivative::Bool,
    )::Tuple{SymbolicT, SymbolicT}
    lowered = _wirtinger_lower_adjoint_product(expr)
    lowered === nothing || return _wirtinger_diff_complex(lowered, var, cache, throw_no_derivative)

    return @match expr begin
        BSImpl.ArrayOp(; output_idx) && if isempty(output_idx) end => begin
            return _wirtinger_diff_complex(_diff_raw(SymbolicUtils.scalarize(expr)), var, cache, throw_no_derivative)
        end
        BSImpl.AddMul(; coeff, dict, variant) => begin
            if variant == SymbolicUtils.AddMulVariant.ADD
                dz_terms = SArgsT()
                dzbar_terms = SArgsT()
                for (k, c) in dict
                    kz, kzbar = _wirtinger_diff_complex(k, var, cache, throw_no_derivative)
                    if !_iszero(kz)
                        push!(dz_terms, isone(c) ? kz : c * kz)
                    end
                    if !_iszero(kzbar)
                        push!(dzbar_terms, isone(c) ? kzbar : c * kzbar)
                    end
                end
                dz = isempty(dz_terms) ? COMMON_ZERO : SymbolicUtils.add_worker(VartypeT, dz_terms)
                dzbar = isempty(dzbar_terms) ? COMMON_ZERO : SymbolicUtils.add_worker(VartypeT, dzbar_terms)
                return (dz, dzbar)
            else
                dz_terms = SArgsT()
                dzbar_terms = SArgsT()
                rest_factors = SArgsT()
                for (k, v) in dict
                    kz, kzbar = _wirtinger_diff_complex(k, var, cache, throw_no_derivative)
                    (_iszero(kz) && _iszero(kzbar)) && continue
                    rest_coeff = coeff * v
                    iszero(rest_coeff) && continue
                    empty!(rest_factors)
                    isone(rest_coeff) || push!(rest_factors, SConst(rest_coeff))
                    for (k2, v2) in dict
                        if isequal(k2, k)
                            vnew = v2 - 1
                            iszero(vnew) || push!(rest_factors, isone(vnew) ? k2 : k2^vnew)
                        else
                            push!(rest_factors, isone(v2) ? k2 : k2^v2)
                        end
                    end
                    rest = isempty(rest_factors) ? COMMON_ONE : SymbolicUtils.mul_worker(VartypeT, rest_factors)
                    if !_iszero(kz)
                        push!(dz_terms, _isone(kz) ? rest : rest * kz)
                    end
                    if !_iszero(kzbar)
                        push!(dzbar_terms, _isone(kzbar) ? rest : rest * kzbar)
                    end
                end
                dz = isempty(dz_terms) ? COMMON_ZERO : SymbolicUtils.add_worker(VartypeT, dz_terms)
                dzbar = isempty(dzbar_terms) ? COMMON_ZERO : SymbolicUtils.add_worker(VartypeT, dzbar_terms)
                return (dz, dzbar)
            end
        end
        BSImpl.Div(; num, den) => begin
            num_z, num_zbar = _wirtinger_diff_complex(num, var, cache, throw_no_derivative)
            den_z, den_zbar = _wirtinger_diff_complex(den, var, cache, throw_no_derivative)
            return (_wirtinger_div(num, den, num_z, den_z), _wirtinger_div(num, den, num_zbar, den_zbar))
        end
        BSImpl.Term(; f, args) => begin
            if f === LinearAlgebra.dot && length(args) == 2
                return _wirtinger_diff_complex(_wirtinger_lower_dot(args[1], args[2]), var, cache, throw_no_derivative)
            elseif f === LinearAlgebra.norm
                arr = args[1]
                if _is_l2_norm_args(args)
                    isempty(shape(arr)) && return _wirtinger_diff_complex(abs(arr), var, cache, throw_no_derivative)
                    if !(shape(arr) isa SymbolicUtils.Unknown)
                        dz_terms = SArgsT()
                        dzbar_terms = SArgsT()
                        for i in SymbolicUtils.stable_eachindex(arr)
                            g = arr[i]
                            g_z, g_zbar = _wirtinger_diff_complex(g, var, cache, throw_no_derivative)
                            (_iszero(g_z) && _iszero(g_zbar)) && continue
                            if _is_real_symtype(g)
                                !_iszero(g_z) && push!(dz_terms, _isone(g_z) ? 2 * g : 2 * g * g_z)
                                !_iszero(g_zbar) && push!(dzbar_terms, _isone(g_zbar) ? 2 * g : 2 * g * g_zbar)
                            else
                                num_z = _wirtinger_abs2_term(g, g_z, g_zbar)
                                num_zbar = _wirtinger_abs2_term(g, g_zbar, g_z)
                                !_iszero(num_z) && push!(dz_terms, num_z)
                                !_iszero(num_zbar) && push!(dzbar_terms, num_zbar)
                            end
                        end
                        denom = 2 * expr
                        dz = isempty(dz_terms) ? COMMON_ZERO : SymbolicUtils.add_worker(VartypeT, dz_terms) / denom
                        dzbar = isempty(dzbar_terms) ? COMMON_ZERO : SymbolicUtils.add_worker(VartypeT, dzbar_terms) / denom
                        return (dz, dzbar)
                    end
                elseif _is_scalar_pnorm_args(args)
                    return _wirtinger_diff_complex(abs(arr), var, cache, throw_no_derivative)
                end
                arr_dep = if isempty(shape(arr))
                    g_z, g_zbar = _wirtinger_diff_complex(arr, var, cache, throw_no_derivative)
                    !(_iszero(g_z) && _iszero(g_zbar))
                elseif shape(arr) isa SymbolicUtils.Unknown
                    occursin_info(var, arr, false)
                else
                    any(SymbolicUtils.stable_eachindex(arr)) do i
                        g_z, g_zbar = _wirtinger_diff_complex(arr[i], var, cache, throw_no_derivative)
                        !(_iszero(g_z) && _iszero(g_zbar))
                    end
                end
                if arr_dep
                    throw_no_derivative && throw(DerivativeNotDefinedError(expr, 1))
                    return (Differential(var)(expr), Differential(conj(var))(expr))
                end
                if length(args) >= 2
                    p_z, p_zbar = _wirtinger_diff_complex(args[2], var, cache, throw_no_derivative)
                    if !(_iszero(p_z) && _iszero(p_zbar))
                        throw_no_derivative && throw(DerivativeNotDefinedError(expr, 2))
                        return (Differential(var)(expr), Differential(conj(var))(expr))
                    end
                end
                return (COMMON_ZERO, COMMON_ZERO)
            elseif f === conj
                g = args[1]
                g_z, g_zbar = _wirtinger_diff_complex(g, var, cache, throw_no_derivative)
                return (conj(g_zbar), conj(g_z))
            elseif f === real
                g = args[1]
                g_z, g_zbar = _wirtinger_diff_complex(g, var, cache, throw_no_derivative)
                _is_real_symtype(g) && return (g_z, g_zbar)
                return (_wirtinger_real_term(g_z, g_zbar), _wirtinger_real_term(g_zbar, g_z))
            elseif f === imag
                g = args[1]
                _is_real_symtype(g) && return (COMMON_ZERO, COMMON_ZERO)
                g_z, g_zbar = _wirtinger_diff_complex(g, var, cache, throw_no_derivative)
                return (_wirtinger_imag_term(g_z, g_zbar), _wirtinger_imag_term(g_zbar, g_z))
            elseif f === abs2 && !_is_real_symtype(args[1])
                g = args[1]
                g_z, g_zbar = _wirtinger_diff_complex(g, var, cache, throw_no_derivative)
                return (_wirtinger_abs2_term(g, g_z, g_zbar), _wirtinger_abs2_term(g, g_zbar, g_z))
            elseif f === abs && !_is_real_symtype(args[1])
                g = args[1]
                g_z, g_zbar = _wirtinger_diff_complex(g, var, cache, throw_no_derivative)
                (_iszero(g_z) && _iszero(g_zbar)) && return (COMMON_ZERO, COMMON_ZERO)
                denom = 2 * expr
                num_z = _wirtinger_abs2_term(g, g_z, g_zbar)
                num_zbar = _wirtinger_abs2_term(g, g_zbar, g_z)
                dz = _iszero(num_z) ? COMMON_ZERO : num_z / denom
                dzbar = _iszero(num_zbar) ? COMMON_ZERO : num_zbar / denom
                return (dz, dzbar)
            elseif f === angle
                g = args[1]
                _is_real_symtype(g) && return (COMMON_ZERO, COMMON_ZERO)
                g_z, g_zbar = _wirtinger_diff_complex(g, var, cache, throw_no_derivative)
                (_iszero(g_z) && _iszero(g_zbar)) && return (COMMON_ZERO, COMMON_ZERO)
                denom = 2 * abs2(g)
                return (
                    _wirtinger_angle_term(g, g_z, g_zbar, denom),
                    _wirtinger_angle_term(g, g_zbar, g_z, denom),
                )
            elseif f === sign && !_is_real_symtype(args[1])
                g = args[1]
                g_z, g_zbar = _wirtinger_diff_complex(g, var, cache, throw_no_derivative)
                (_iszero(g_z) && _iszero(g_zbar)) && return (COMMON_ZERO, COMMON_ZERO)
                ag = abs(g)
                return (
                    _wirtinger_sign_term(g, g_z, g_zbar, ag),
                    _wirtinger_sign_term(g, g_zbar, g_z, ag),
                )
            elseif f === hypot
                h = expr
                two_h = 2 * h
                dz_terms = SArgsT()
                dzbar_terms = SArgsT()
                for g in args
                    g_z, g_zbar = _wirtinger_diff_complex(g, var, cache, throw_no_derivative)
                    (_iszero(g_z) && _iszero(g_zbar)) && continue
                    if _is_real_symtype(g)
                        !_iszero(g_z) && push!(dz_terms, (g * g_z) / h)
                        !_iszero(g_zbar) && push!(dzbar_terms, (g * g_zbar) / h)
                    else
                        num_z = _wirtinger_abs2_term(g, g_z, g_zbar)
                        num_zbar = _wirtinger_abs2_term(g, g_zbar, g_z)
                        !_iszero(num_z) && push!(dz_terms, num_z / two_h)
                        !_iszero(num_zbar) && push!(dzbar_terms, num_zbar / two_h)
                    end
                end
                dz = isempty(dz_terms) ? COMMON_ZERO : SymbolicUtils.add_worker(VartypeT, dz_terms)
                dzbar = isempty(dzbar_terms) ? COMMON_ZERO : SymbolicUtils.add_worker(VartypeT, dzbar_terms)
                return (dz, dzbar)
            elseif f === complex
                if length(args) == 1
                    return _wirtinger_diff_complex(args[1], var, cache, throw_no_derivative)
                end
                a_z, a_zbar = _wirtinger_diff_complex(args[1], var, cache, throw_no_derivative)
                b_z, b_zbar = _wirtinger_diff_complex(args[2], var, cache, throw_no_derivative)
                return (_wirtinger_complex_combine(a_z, b_z), _wirtinger_complex_combine(a_zbar, b_zbar))
            elseif f === ifelse || f === ifelse_eager || f === ifelse_branching
                cond, a, b = args
                a_z, a_zbar = _wirtinger_diff_complex(a, var, cache, throw_no_derivative)
                b_z, b_zbar = _wirtinger_diff_complex(b, var, cache, throw_no_derivative)
                sh = shape(expr)
                return (
                    _wirtinger_ifelse(f, cond, a_z, b_z, sh),
                    _wirtinger_ifelse(f, cond, a_zbar, b_zbar, sh),
                )
            elseif f === (^) && SymbolicUtils.isconst(args[2])
                base = args[1]
                exp_val = unwrap_const(args[2])
                iszero(exp_val) && return (COMMON_ZERO, COMMON_ZERO)
                g_z, g_zbar = _wirtinger_diff_complex(base, var, cache, throw_no_derivative)
                (_iszero(g_z) && _iszero(g_zbar)) && return (COMMON_ZERO, COMMON_ZERO)
                p = isone(exp_val) ? COMMON_ONE :
                    (isone(exp_val - 1) ? exp_val * base : exp_val * (base^(exp_val - 1)))
                dz = _iszero(g_z) ? COMMON_ZERO : (_isone(g_z) ? p : p * g_z)
                dzbar = _iszero(g_zbar) ? COMMON_ZERO : (_isone(g_zbar) ? p : p * g_zbar)
                return (dz, dzbar)
            elseif f isa Integral
                domain = f.domain.domain
                domainvars = f.domain.variables
                inner_function = args[1]
                is_bound = _is_integral_bound_var(var, domainvars)
                if domain isa AbstractInterval
                    a, b = _diff_raw.(IntervalSets.endpoints(domain))
                    dz_terms = SArgsT()
                    dzbar_terms = SArgsT()
                    a_z, a_zbar = _wirtinger_diff_complex(a, var, cache, throw_no_derivative)
                    if !_iszero(a_z) || !_iszero(a_zbar)
                        t1 = substitute_in_deriv_and_depvar(inner_function, Dict(domainvars => a))
                        !_iszero(a_z) && push!(dz_terms, -t1 * a_z)
                        !_iszero(a_zbar) && push!(dzbar_terms, -t1 * a_zbar)
                    end
                    b_z, b_zbar = _wirtinger_diff_complex(b, var, cache, throw_no_derivative)
                    if !_iszero(b_z) || !_iszero(b_zbar)
                        t1 = substitute_in_deriv_and_depvar(inner_function, Dict(domainvars => b))
                        !_iszero(b_z) && push!(dz_terms, t1 * b_z)
                        !_iszero(b_zbar) && push!(dzbar_terms, t1 * b_zbar)
                    end
                    if !is_bound
                        in_z, in_zbar = _wirtinger_diff_complex(inner_function, var, cache, throw_no_derivative)
                        !_iszero(in_z) && push!(dz_terms, f(in_z))
                        !_iszero(in_zbar) && push!(dzbar_terms, f(in_zbar))
                    end
                    dz = isempty(dz_terms) ? COMMON_ZERO : SymbolicUtils.add_worker(VartypeT, dz_terms)
                    dzbar = isempty(dzbar_terms) ? COMMON_ZERO : SymbolicUtils.add_worker(VartypeT, dzbar_terms)
                    return (dz, dzbar)
                else
                    is_bound && return (COMMON_ZERO, COMMON_ZERO)
                    in_z, in_zbar = _wirtinger_diff_complex(inner_function, var, cache, throw_no_derivative)
                    dz = _iszero(in_z) ? COMMON_ZERO : f(in_z)
                    dzbar = _iszero(in_zbar) ? COMMON_ZERO : f(in_zbar)
                    return (dz, dzbar)
                end
            elseif f isa Differential
                inner_z, inner_zbar = _wirtinger_diff_complex(args[1], var, cache, throw_no_derivative)
                (_iszero(inner_z) && _iszero(inner_zbar)) && return (COMMON_ZERO, COMMON_ZERO)
                if isequal(f.x, var)
                    dz = _iszero(inner_z) ? COMMON_ZERO : Differential(var)(expr)
                    dzbar = _iszero(inner_zbar) ? COMMON_ZERO : Differential(conj(var))(expr)
                    return (dz, dzbar)
                end
                dz = _wirtinger_apply_outer_diff(f, inner_z, expr, var, throw_no_derivative)
                dzbar = _wirtinger_apply_outer_diff(f, inner_zbar, expr, conj(var), throw_no_derivative)
                return (dz, dzbar)
            elseif f isa NormalDerivative
                inner_z, inner_zbar = _wirtinger_diff_complex(args[1], var, cache, false)
                (_iszero(inner_z) && _iszero(inner_zbar)) && return (COMMON_ZERO, COMMON_ZERO)
                return (Differential(var)(expr), Differential(conj(var))(expr))
            elseif f isa LazyVectorOperator
                expanded = executediff(
                    f, expand_derivatives(args[1]; throw_no_derivative); throw_no_derivative
                )
                return _wirtinger_diff_complex(expanded, var, cache, throw_no_derivative)
            elseif f isa SymbolicUtils.Operator
                return (COMMON_ZERO, COMMON_ZERO)
            elseif f isa BasicSymbolic{VartypeT}
                dz_terms = SArgsT()
                dzbar_terms = SArgsT()
                has_callable = fntype_callable_type(symtype(f)) !== Nothing
                for (i, iarg) in enumerate(args)
                    g_z, g_zbar = _wirtinger_diff_complex(iarg, var, cache, throw_no_derivative)
                    (_iszero(g_z) && _iszero(g_zbar)) && continue
                    p = has_callable ? derivative_idx(expr, i)::Union{Nothing, SymbolicT} : nothing
                    if p === nothing
                        p = Differential(iarg)(expr)
                    end
                    _iszero(p) && continue
                    !_iszero(g_z) && push!(dz_terms, _isone(g_z) ? p : p * g_z)
                    !_iszero(g_zbar) && push!(dzbar_terms, _isone(g_zbar) ? p : p * g_zbar)
                end
                dz = isempty(dz_terms) ? COMMON_ZERO : SymbolicUtils.add_worker(VartypeT, dz_terms)
                dzbar = isempty(dzbar_terms) ? COMMON_ZERO : SymbolicUtils.add_worker(VartypeT, dzbar_terms)
                return (dz, dzbar)
            elseif is_symstruct_projection(expr)
                root = symstruct_projection_root(expr)
                iscall(root) || return (COMMON_ZERO, COMMON_ZERO)
                inner_args = arguments(root)
                dz_terms = SArgsT()
                dzbar_terms = SArgsT()
                for (i, a) in enumerate(inner_args)
                    g_z, g_zbar = _wirtinger_diff_complex(a, var, cache, throw_no_derivative)
                    (_iszero(g_z) && _iszero(g_zbar)) && continue
                    der = derivative_idx(root, i)::Union{Nothing, SymbolicT}
                    p = der === nothing ? Differential(a)(expr) : reproject_symstruct(expr, root, der)
                    _iszero(p) && continue
                    !_iszero(g_z) && push!(dz_terms, _isone(g_z) ? p : p * g_z)
                    !_iszero(g_zbar) && push!(dzbar_terms, _isone(g_zbar) ? p : p * g_zbar)
                end
                dz = isempty(dz_terms) ? COMMON_ZERO : SymbolicUtils.add_worker(VartypeT, dz_terms)
                dzbar = isempty(dzbar_terms) ? COMMON_ZERO : SymbolicUtils.add_worker(VartypeT, dzbar_terms)
                return (dz, dzbar)
            elseif f === getindex
                arr = args[1]
                if iscall(arr)
                    arr_op = operation(arr)
                    if arr_op === ifelse || arr_op === ifelse_eager || arr_op === ifelse_branching
                        cond, iftrue, iffalse = arguments(arr)
                        idxs = map(unwrap_const, @view args[2:end])
                        return _wirtinger_diff_complex(
                            arr_op(cond, iftrue[idxs...], iffalse[idxs...]),
                            var, cache, throw_no_derivative,
                        )
                    elseif arr_op isa LazyVectorOperator
                        expanded_arr = executediff(
                            arr_op, expand_derivatives(arguments(arr)[1]; throw_no_derivative);
                            throw_no_derivative,
                        )
                        idxs = map(unwrap_const, @view args[2:end])
                        return _wirtinger_diff_complex(
                            _diff_raw(expanded_arr[idxs...]), var, cache, throw_no_derivative
                        )
                    elseif arr_op === SymbolicUtils.array_literal
                        slice, idxs = indexed_literal_slice(arr, @view args[2:end])
                        if !(slice isa AbstractArray)
                            return _wirtinger_diff_complex(_diff_raw(slice), var, cache, throw_no_derivative)
                        end
                        dz_arr = Array{SymbolicT}(undef, size(slice))
                        dzbar_arr = Array{SymbolicT}(undef, size(slice))
                        for k in eachindex(slice, dz_arr, dzbar_arr)
                            dz_arr[k], dzbar_arr[k] = _wirtinger_diff_complex(
                                _diff_raw(slice[k]), var, cache, throw_no_derivative
                            )
                        end
                        dz = all(_iszero, dz_arr) ? COMMON_ZERO : SConst(dz_arr)[idxs...]
                        dzbar = all(_iszero, dzbar_arr) ? COMMON_ZERO : SConst(dzbar_arr)[idxs...]
                        return (dz, dzbar)
                    else
                        inner_args = arguments(arr)
                        idx = SymbolicUtils.StableIndex(@views args[2:end])
                        dz_terms = SArgsT()
                        dzbar_terms = SArgsT()
                        for (i, iarg) in enumerate(inner_args)
                            g_z, g_zbar = _wirtinger_diff_complex(iarg, var, cache, throw_no_derivative)
                            (_iszero(g_z) && _iszero(g_zbar)) && continue
                            der = derivative_idx(arr, i)::Union{Nothing, SymbolicT}
                            if der === nothing
                                throw_no_derivative && throw(DerivativeNotDefinedError(arr, i))
                                return (Differential(var)(expr), Differential(conj(var))(expr))
                            end
                            p = der[idx]
                            _iszero(p) && continue
                            !_iszero(g_z) && push!(dz_terms, _isone(g_z) ? p : p * g_z)
                            !_iszero(g_zbar) && push!(dzbar_terms, _isone(g_zbar) ? p : p * g_zbar)
                        end
                        dz = isempty(dz_terms) ? COMMON_ZERO : SymbolicUtils.add_worker(VartypeT, dz_terms)
                        dzbar = isempty(dzbar_terms) ? COMMON_ZERO : SymbolicUtils.add_worker(VartypeT, dzbar_terms)
                        return (dz, dzbar)
                    end
                end
                return (COMMON_ZERO, COMMON_ZERO)
            else
                dz_terms = SArgsT()
                dzbar_terms = SArgsT()
                for (i, iarg) in enumerate(args)
                    g_z, g_zbar = _wirtinger_diff_complex(iarg, var, cache, throw_no_derivative)
                    (_iszero(g_z) && _iszero(g_zbar)) && continue
                    p = derivative_idx(expr, i)::Union{Nothing, SymbolicT}
                    if p === nothing
                        throw_no_derivative && throw(DerivativeNotDefinedError(expr, i))
                        return (Differential(var)(expr), Differential(conj(var))(expr))
                    end
                    _iszero(p) && continue
                    !_iszero(g_z) && push!(dz_terms, _isone(g_z) ? p : p * g_z)
                    !_iszero(g_zbar) && push!(dzbar_terms, _isone(g_zbar) ? p : p * g_zbar)
                end
                dz = isempty(dz_terms) ? COMMON_ZERO : SymbolicUtils.add_worker(VartypeT, dz_terms)
                dzbar = isempty(dzbar_terms) ? COMMON_ZERO : SymbolicUtils.add_worker(VartypeT, dzbar_terms)
                return (dz, dzbar)
            end
        end
        _ => (COMMON_ZERO, COMMON_ZERO)
    end
end

"""
    Symbolics.wirtinger_derivative(expr, var; simplify = false, throw_no_derivative = true)

Compute the Wirtinger (CR-calculus) derivative pair `(∂expr/∂var, ∂expr/∂conj(var))` of `expr`
with respect to `var`.

For a complex variable ``z = x + i y``, the Wirtinger derivatives are defined as

```math
\\frac{\\partial f}{\\partial z} = \\frac{1}{2}\\left(\\frac{\\partial f}{\\partial x} - i \\frac{\\partial f}{\\partial y}\\right), \\qquad
\\frac{\\partial f}{\\partial \\bar{z}} = \\frac{1}{2}\\left(\\frac{\\partial f}{\\partial x} + i \\frac{\\partial f}{\\partial y}\\right),
```

satisfying the total differential identity ``df = (\\partial f/\\partial z)\\,dz + (\\partial f/\\partial \\bar{z})\\,d\\bar{z}``.

When `var` is real-valued (`symtype(var) <: Real`), returns `(∂expr/∂var, 0)`, preserving
the total differential identity across mixed real and complex variable lists.

If `expr` is an array of expressions, returns a pair of arrays of matching shape.

# Keyword Arguments

- `simplify::Bool = false`: Whether to apply `SymbolicUtils.simplify` to each derivative.
- `throw_no_derivative::Bool = true`: Whether to throw `DerivativeNotDefinedError`
  when an operation with no registered derivative depends on `var`.

# Examples

```julia
julia> using Symbolics

julia> @variables z::Complex x::Real;

julia> Symbolics.wirtinger_derivative(abs2(z), z)
(conj(z), z)

julia> Symbolics.wirtinger_derivative(x^2, x)
(2x, 0)
```
"""
function wirtinger_derivative(O, var; simplify::Bool = false, throw_no_derivative::Bool = true)
    v = _unwrap_wirtinger_var(var)
    cache = IdDict{SymbolicT, Tuple{SymbolicT, SymbolicT}}()
    if O isa AbstractArray
        dzs = Array{SymbolicT}(undef, size(O))
        dzbars = Array{SymbolicT}(undef, size(O))
        for (k, o) in enumerate(O)
            dz, dzbar = _wirtinger_diff(_diff_raw(o), v, cache; throw_no_derivative)
            dzs[k] = _maybe_simplify(dz, simplify)
            dzbars[k] = _maybe_simplify(dzbar, simplify)
        end
        return (_wrap_diff_result(dzs), _wrap_diff_result(dzbars))
    else
        dz, dzbar = _wirtinger_diff(_diff_raw(O), v, cache; throw_no_derivative)
        return (wrap(_maybe_simplify(dz, simplify)), wrap(_maybe_simplify(dzbar, simplify)))
    end
end
function wirtinger_derivative(f::Function, var; simplify::Bool = false, throw_no_derivative::Bool = true)
    _unwrap_wirtinger_var(var)
    return wirtinger_derivative(f(var), var; simplify, throw_no_derivative)
end

function _wirtinger_gradient_raw(
        raw::SymbolicT, vars_s::Vector{SymbolicT};
        simplify::Bool = false, throw_no_derivative::Bool = true,
    )::Tuple{Vector{SymbolicT}, Vector{SymbolicT}}
    varset = _wirtinger_varset(raw)
    n = length(vars_s)
    dzs = fill(COMMON_ZERO, n)
    dzbars = fill(COMMON_ZERO, n)
    for j in eachindex(vars_s)
        v = vars_s[j]
        (v in varset || (is_scalar_indexed(v) && (arguments(v)[1] in varset))) || continue
        cache = IdDict{SymbolicT, Tuple{SymbolicT, SymbolicT}}()
        dz, dzbar = _wirtinger_diff(raw, v, cache; throw_no_derivative)
        dzs[j] = _maybe_simplify(dz, simplify)
        dzbars[j] = _maybe_simplify(dzbar, simplify)
    end
    return (dzs, dzbars)
end

"""
    Symbolics.wirtinger_gradient(expr, vars; simplify = false, throw_no_derivative = true)

Compute the Wirtinger gradient pair `(∇_z, ∇_zbar)` of scalar expression `expr` with respect
to the vector of variables `vars`, where `∇_z[j] = ∂expr/∂vars[j]` and
`∇_zbar[j] = ∂expr/∂conj(vars[j])`.

For real-valued entries `vars[j]`, `∇_z[j]` is the ordinary partial derivative and
`∇_zbar[j]` is `0`.

# Keyword Arguments

- `simplify::Bool = false`: Whether to apply `SymbolicUtils.simplify` to each entry.
- `throw_no_derivative::Bool = true`: Whether to throw `DerivativeNotDefinedError`
  when an operation with no registered derivative depends on a variable in `vars`.

# Examples

```julia
julia> using Symbolics

julia> @variables α::Complex ω::Real g::Complex;

julia> H = ω * abs2(α) + g * conj(α) + conj(g) * α;

julia> gz, gzbar = Symbolics.wirtinger_gradient(H, [α]);
```
"""
function wirtinger_gradient(O, vars::AbstractVector; simplify::Bool = false, throw_no_derivative::Bool = true)
    raw = _diff_raw(O)
    vars_s = SymbolicT[_unwrap_wirtinger_var(v) for v in vec(Symbolics.scalarize(vars))]
    dzs, dzbars = _wirtinger_gradient_raw(raw, vars_s; simplify, throw_no_derivative)
    return (_wrap_diff_result(dzs), _wrap_diff_result(dzbars))
end

"""
    Symbolics.wirtinger_jacobian(ops, vars; simplify = false, throw_no_derivative = true)

Compute the Wirtinger Jacobian pair `(J_z, J_zbar)` of the vector of expressions `ops` with
respect to the vector of variables `vars`, where `J_z[i, j] = ∂ops[i]/∂vars[j]` and
`J_zbar[i, j] = ∂ops[i]/∂conj(vars[j])`.

This satisfies the first-order differential relation
``d\\,\\mathrm{ops} = J_z\\,d\\,\\mathrm{vars} + J_{\\bar{z}}\\,d\\,\\overline{\\mathrm{vars}}``
for complex and mixed real/complex variable vectors.

# Keyword Arguments

- `simplify::Bool = false`: Whether to apply `SymbolicUtils.simplify` to each entry.
- `scalarize = Val(true)`: Whether to scalarize `ops` and `vars` (low-level `SymbolicT` method).
- `throw_no_derivative::Bool = true`: Whether to throw `DerivativeNotDefinedError`
  when an operation with no registered derivative depends on a variable in `vars`.
"""
function wirtinger_jacobian(
        ops::AbstractVector, vars::AbstractVector{SymbolicT};
        simplify::Bool = false, scalarize::Union{Val{true}, Val{false}} = Val(true),
        throw_no_derivative::Bool = true,
    )
    if scalarize isa Val{true}
        ops = Symbolics.scalarize(ops)
        vars = Symbolics.scalarize(vars)
    end
    ops isa AbstractVector{SymbolicT} || (ops = map(_diff_raw, ops))
    op_varsets = map(_wirtinger_varset, ops)
    J_z = fill(COMMON_ZERO, length(ops), length(vars))
    J_zbar = fill(COMMON_ZERO, length(ops), length(vars))
    # Outer loop over variables shares one memoization cache per column across all rows.
    for j in eachindex(vars)
        v = _unwrap_wirtinger_var(vars[j])
        cache = IdDict{SymbolicT, Tuple{SymbolicT, SymbolicT}}()
        for i in eachindex(ops)
            (
                v in op_varsets[i] ||
                    (is_scalar_indexed(v) && (arguments(v)[1] in op_varsets[i]))
            ) || continue
            dz, dzbar = _wirtinger_diff(ops[i], v, cache; throw_no_derivative)
            J_z[i, j] = _maybe_simplify(dz, simplify)
            J_zbar[i, j] = _maybe_simplify(dzbar, simplify)
        end
    end
    return (J_z, J_zbar)
end

function wirtinger_jacobian(ops, vars; simplify::Bool = false, throw_no_derivative::Bool = true)
    ops_s = SymbolicT[_diff_raw(o) for o in vec(Symbolics.scalarize(ops))]
    vars_s = SymbolicT[_unwrap_wirtinger_var(v) for v in vec(Symbolics.scalarize(vars))]
    J_z, J_zbar = wirtinger_jacobian(ops_s, vars_s; simplify, scalarize = Val(false), throw_no_derivative)
    return (_wrap_diff_result(J_z), _wrap_diff_result(J_zbar))
end

function _wrap_sparse_diff_result(
        I::Vector{Int}, J::Vector{Int}, V::Vector{SymbolicT}, m::Int, n::Int
    )
    return sparse(I, J, _wrap_diff_result(V), m, n)
end

"""
    Symbolics.sparse_wirtinger_jacobian(ops, vars; simplify = false, throw_no_derivative = true)

Compute the sparse Wirtinger Jacobian pair `(J_z, J_zbar)` of the vector of expressions `ops`
with respect to the vector of variables `vars`, returning two `SparseMatrixCSC` matrices with
`J_z[i, j] = ∂ops[i]/∂vars[j]` and `J_zbar[i, j] = ∂ops[i]/∂conj(vars[j])`.

Zero entries are never stored and dense `length(ops) × length(vars)` matrices are never
allocated. Shares one memoization cache per variable column across all rows in `ops`.

# Keyword Arguments

- `simplify::Bool = false`: Whether to apply `SymbolicUtils.simplify` to each entry before
  filtering zeros.
- `throw_no_derivative::Bool = true`: Whether to throw `DerivativeNotDefinedError`
  when an operation with no registered derivative depends on a variable in `vars`.

# Examples

```julia
julia> using Symbolics

julia> @variables z::Complex w::Complex;

julia> J_z, J_zbar = Symbolics.sparse_wirtinger_jacobian([abs2(z), z * conj(w)], [z, w]);
```
"""
function sparse_wirtinger_jacobian(ops, vars; simplify::Bool = false, throw_no_derivative::Bool = true)
    ops_s = SymbolicT[_diff_raw(o) for o in vec(Symbolics.scalarize(ops))]
    vars_s = SymbolicT[_unwrap_wirtinger_var(v) for v in vec(Symbolics.scalarize(vars))]
    m, n = length(ops_s), length(vars_s)
    op_varsets = map(_wirtinger_varset, ops_s)
    Iz = Int[]
    Jz = Int[]
    Vz = SymbolicT[]
    Izbar = Int[]
    Jzbar = Int[]
    Vzbar = SymbolicT[]
    for j in eachindex(vars_s)
        v = vars_s[j]
        cache = IdDict{SymbolicT, Tuple{SymbolicT, SymbolicT}}()
        for i in eachindex(ops_s)
            (
                v in op_varsets[i] ||
                    (is_scalar_indexed(v) && (arguments(v)[1] in op_varsets[i]))
            ) || continue
            dz, dzbar = _wirtinger_diff(ops_s[i], v, cache; throw_no_derivative)
            dz = _maybe_simplify(dz, simplify)
            if !_iszero(dz)
                push!(Iz, i)
                push!(Jz, j)
                push!(Vz, dz)
            end
            dzbar = _maybe_simplify(dzbar, simplify)
            if !_iszero(dzbar)
                push!(Izbar, i)
                push!(Jzbar, j)
                push!(Vzbar, dzbar)
            end
        end
    end
    return (
        _wrap_sparse_diff_result(Iz, Jz, Vz, m, n),
        _wrap_sparse_diff_result(Izbar, Jzbar, Vzbar, m, n),
    )
end

"""
    Symbolics.wirtinger_hessian(expr, vars; simplify = false, throw_no_derivative = true)

Compute the four-block Wirtinger Hessian tuple `(H_zz, H_zzbar, H_zbarz, H_zbarzbar)` of
scalar expression `expr` with respect to the vector of variables `vars`, where:

- `H_zz[i, j] = ∂²expr / (∂vars[j] ∂vars[i])`
- `H_zzbar[i, j] = ∂²expr / (∂conj(vars[j]) ∂vars[i])`
- `H_zbarz[i, j] = ∂²expr / (∂vars[j] ∂conj(vars[i]))`
- `H_zbarzbar[i, j] = ∂²expr / (∂conj(vars[j]) ∂conj(vars[i]))`

Together with `(g_z, g_zbar) = Symbolics.wirtinger_gradient(expr, vars)`, these blocks
satisfy the second-order Taylor expansion for real or complex `expr` and mixed real/complex
`vars`:

```math
f(v + dv) - f(v) \\approx g_z^T dv + g_{\\bar{z}}^T \\overline{dv}
  + \\frac{1}{2}\\left(
      dv^T H_{zz} dv
    + dv^T H_{z\\bar{z}} \\overline{dv}
    + \\overline{dv}^T H_{\\bar{z}z} dv
    + \\overline{dv}^T H_{\\bar{z}\\bar{z}} \\overline{dv}
  \\right).
```

For real-valued `expr`, `H_zbarz == transpose(H_zzbar)` (with `H_zzbar` Hermitian) and
`H_zbarzbar == conj(H_zz)`. For real-valued `vars[k]`, row `k` of `H_zbarz` and `H_zbarzbar`
and column `k` of `H_zzbar` and `H_zbarzbar` are identically zero.

# Keyword Arguments

- `simplify::Bool = false`: Whether to apply `SymbolicUtils.simplify` to each Hessian entry.
- `throw_no_derivative::Bool = true`: Whether to throw `DerivativeNotDefinedError`
  when an operation with no registered derivative depends on a variable in `vars`.

# Examples

```julia
julia> using Symbolics

julia> @variables α::Complex ω::Real U::Real;

julia> H = ω * abs2(α) + (1 // 2) * U * abs2(α)^2;

julia> H_zz, H_zzbar, H_zbarz, H_zbarzbar = Symbolics.wirtinger_hessian(H, [α]; simplify = true);
```
"""
function wirtinger_hessian(O, vars; simplify::Bool = false, throw_no_derivative::Bool = true)
    O isa AbstractArray && throw(ArgumentError("Cannot compute Wirtinger Hessian of an array expression."))
    raw = _diff_raw(O)
    !isempty(shape(raw)) && throw(ArgumentError("Cannot compute Wirtinger Hessian of a non-scalar expression."))
    vars_s = SymbolicT[_unwrap_wirtinger_var(v) for v in vec(Symbolics.scalarize(vars))]
    gz, gzbar = _wirtinger_gradient_raw(raw, vars_s; simplify = false, throw_no_derivative)
    H_zz, H_zzbar = wirtinger_jacobian(gz, vars_s; simplify, scalarize = Val(false), throw_no_derivative)
    H_zbarz, H_zbarzbar = wirtinger_jacobian(gzbar, vars_s; simplify, scalarize = Val(false), throw_no_derivative)
    return (
        _wrap_diff_result(H_zz),
        _wrap_diff_result(H_zzbar),
        _wrap_diff_result(H_zbarz),
        _wrap_diff_result(H_zbarzbar),
    )
end
