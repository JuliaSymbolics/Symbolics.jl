abstract type AbstractFactorableSubgraph end
abstract type DominatorSubgraph <: AbstractFactorableSubgraph end
abstract type PostDominatorSubgraph <: AbstractFactorableSubgraph end

# `mutable` so edges have object identity: two edges between the same vertices
# represent different path sets (e.g. a factored subgraph edge alongside a
# preexisting edge) and must be distinguishable, like FastDifferentiation's `PathEdge`
mutable struct Edge{T <: Integer}
    edge_value::SymbolicT
    top_vertex::T
    bott_vertex::T
    reachable_vars::BitVector
    reachable_roots::BitVector
end

edge_value(edge::Edge) = edge.edge_value
top_vertex(edge::Edge) = edge.top_vertex
bott_vertex(edge::Edge) = edge.bott_vertex
reachable_vars(edge::Edge) = edge.reachable_vars
reachable_roots(edge::Edge) = edge.reachable_roots
vertices(edge::Edge) = (top_vertex(edge), bott_vertex(edge))

const _DStarSelect = Union{typeof(ifelse), typeof(ifelse_eager), typeof(ifelse_branching)}
const _IfelseGuardResult = Union{Nothing, Tuple{_DStarSelect, SymbolicT, Bool}}
const _GuardStripResult = Union{Nothing, Tuple{_DStarSelect, SymbolicT, Bool, SymbolicT}}
const _ActiveGuardResult = Union{Nothing, Tuple{_DStarSelect, SymbolicT}}

# scratch buffers reused across graph traversals (subgraph reachability walks,
# factor-base bypass checks, shared-path detection, subgraph edge collection,
# guard analysis/folding, and bottom-up path products) to avoid allocating per
# call. Buffers are grown lazily to `length(dg.symbols)`.
struct DGScratch{T <: Integer}
    seen::Vector{BitVector} # two reachability seen-sets (forward and backward walks are live simultaneously)
    stack::Vector{T} # DFS stack
    pairs::Set{Tuple{Int, Int}} # has_shared_path pair set
    counts::Dict{T, T} # populate_subgraph_edges! in-degree counts
    vterms::Dict{T, Vector{SymbolicT}} # populate_subgraph_edges! per-node sum terms
    strip_cache::IdDict{SymbolicT, _GuardStripResult}
    fold_cache::IdDict{SymbolicT, SymbolicT}
    prod_cache::IdDict{Tuple{SymbolicT, SymbolicT}, SymbolicT}
    active_cache::IdDict{SymbolicT, _ActiveGuardResult}
    has_deriv_cache::IdDict{SymbolicT, Bool}
end

DGScratch{T}() where {T} = DGScratch{T}(
    BitVector[BitVector(), BitVector(), BitVector()], T[],
    Set{Tuple{Int, Int}}(), Dict{T, T}(), Dict{T, Vector{SymbolicT}}(),
    IdDict{SymbolicT, _GuardStripResult}(),
    IdDict{SymbolicT, SymbolicT}(),
    IdDict{Tuple{SymbolicT, SymbolicT}, SymbolicT}(),
    IdDict{SymbolicT, _ActiveGuardResult}(),
    IdDict{SymbolicT, Bool}()
)

# grow `buf` to at least `n` bits and reset it to all false
function _seen_buf!(buf::BitVector, n::Integer)
    length(buf) < n && resize!(buf, n)
    fill!(buf, false)
    return buf
end

"""
    $TYPEDEF

Representation of a derivative as a DAG. Nodes represent the expression tree, and edges represent partial derivatives.

Used for the D* AD algorithm.

Postorder numbers refer to the indices of nodes in the graph, where the lowest numbers are variables and the highest are roots.
"""
struct DerivativeGraph{T <: Integer}
    symbols::Vector{SymbolicT} # postorder number -> symbolic expression
    definitions::IdDict{SymbolicT, T} # symbolic expression -> postorder number
    resolved_differentials::Dict{SymbolicT, SymbolicT}
    resolved_primals::Dict{SymbolicT, SymbolicT}
    roots::Vector{SymbolicT} # root index -> root symbolic expression
    vars::Vector{SymbolicT} # variable index -> variable symbolic expression
    var_to_idxs::Dict{SymbolicT, Vector{Int}}
    var_definitions::Dict{SymbolicT, T}
    var_idx_to_postorder::Dict{Int, T}
    postorder_to_var_idx::Dict{T, T}
    root_idx_to_postorder::Dict{Int, T}
    postorder_to_root_idxs::Dict{T, Vector{Int}}
    parent_edges::Dict{T, Vector{Edge{T}}} # node -> parent edges
    child_edges::Dict{T, Vector{Edge{T}}} # node -> child edges
    dirty_roots::BitVector # roots touched by factoring a subgraph that need to have doms/pdoms recomputed
    dirty_vars::BitVector # variables touched by factoring a subgraph that need to have doms/pdoms recomputed
    scratch::DGScratch{T} # reusable traversal buffers
end

"""
    DerivativeGraph(roots::AbstractVector{SymbolicT}, vars::AbstractVector{SymbolicT}, idx_type::Type=Int32) -> DerivativeGraph

Creates and populates a `DerivativeGraph`.

# Arguments

- `roots::AbstractVector{SymbolicT}`: Expressions to take the derivative of
- `vars::AbstractVector{SymbolicT}`: Variables to take the derivative with respect to
- `idx_type::Type`: Integer type used to store indices in the graph
    (**Default**: `Int32`)
"""
function DerivativeGraph(roots::AbstractVector{SymbolicT}, vars::AbstractVector{SymbolicT}, idx_type::Type = Int32)
    var_to_idxs = Dict{SymbolicT, Vector{Int}}()
    sizehint!(var_to_idxs, length(vars))
    for (i, v) in enumerate(vars)
        push!(get!(Vector{Int}, var_to_idxs, v), i)
    end
    var_definitions = Dict{SymbolicT, idx_type}()
    sizehint!(var_definitions, length(var_to_idxs))
    var_idx_to_postorder = Dict{Int, idx_type}()
    sizehint!(var_idx_to_postorder, length(vars))
    postorder_to_var_idx = Dict{idx_type, idx_type}()
    sizehint!(postorder_to_var_idx, length(var_to_idxs))
    root_idx_to_postorder = Dict{Int, idx_type}()
    sizehint!(root_idx_to_postorder, length(roots))
    postorder_to_root_idxs = Dict{idx_type, Vector{Int}}()
    sizehint!(postorder_to_root_idxs, length(roots))

    dg = DerivativeGraph{idx_type}(
        SymbolicT[],
        IdDict{SymbolicT, idx_type}(),
        Dict{SymbolicT, SymbolicT}(),
        Dict{SymbolicT, SymbolicT}(),
        roots,
        vars,
        var_to_idxs,
        var_definitions,
        var_idx_to_postorder,
        postorder_to_var_idx,
        root_idx_to_postorder,
        postorder_to_root_idxs,
        Dict{idx_type, Vector{Edge{idx_type}}}(),
        Dict{idx_type, Vector{Edge{idx_type}}}(),
        trues(length(roots)),
        trues(length(vars)),
        DGScratch{idx_type}()
    )

    populate_dergraph!(dg)

    return dg
end

Base.eachindex(dg::DerivativeGraph{T}) where {T} = T(1):T(length(dg.symbols))
Base.length(dg::DerivativeGraph) = length(dg.symbols)

root_postorders(dg::DerivativeGraph) = dg.root_idx_to_postorder

# these return references to the internal data structures, not for external use
parent_edges(dg::DerivativeGraph{T}, node::T) where {T} = dg.parent_edges[node]
child_edges(dg::DerivativeGraph{T}, node::T) where {T} = dg.child_edges[node]

function hasedge(dg::DerivativeGraph{T}, edge::Edge{T}) where {T}
    is_child_edge = edge in child_edges(dg, top_vertex(edge))
    is_parent_edge = edge in parent_edges(dg, bott_vertex(edge))

    @assert is_child_edge == is_parent_edge "edge is only in one of the child/parent edge lists"

    return is_child_edge && is_parent_edge
end

function propagate_var_reachability(dg::DerivativeGraph{T}, node::T) where {T}
    _parent_edges = parent_edges(dg, node)
    isempty(_parent_edges) && return nothing

    new_reachability = reachable_vars(dg, node) # computes reachable_vars from union of child edge reachabilities

    # shrink parent reachabilities
    for edge in _parent_edges
        old_reachability = copy(edge.reachable_vars)
        edge.reachable_vars .&= new_reachability
        if edge.reachable_vars != old_reachability
            dg.dirty_vars .|= old_reachability .& .~edge.reachable_vars
            propagate_var_reachability(dg, top_vertex(edge))
        end
    end
    return
end
propagate_var_reachability(dg::DerivativeGraph{T}, edge::Edge{T}) where {T} = propagate_var_reachability(dg, edge.top_vertex)

function propagate_root_reachability(dg::DerivativeGraph{T}, node::T) where {T}
    _child_edges = child_edges(dg, node)
    isempty(_child_edges) && return nothing

    new_reachability = reachable_roots(dg, node) # computes reachable_roots from union of parent edge reachabilities

    # shrink child reachabilities
    for edge in _child_edges
        old_reachability = copy(edge.reachable_roots)
        edge.reachable_roots .&= new_reachability
        if edge.reachable_roots != old_reachability
            dg.dirty_roots .|= old_reachability .& .~edge.reachable_roots
            propagate_root_reachability(dg, bott_vertex(edge))
        end
    end
    return
end

propagate_root_reachability(dg::DerivativeGraph{T}, edge::Edge{T}) where {T} = propagate_root_reachability(dg, edge.bott_vertex)

function rem_edge!(dg::DerivativeGraph{T}, edge::Edge{T}) where {T}
    @assert hasedge(dg, edge) "edge is not in the graph"

    # removing this edge can only affect doms/pdoms for its roots+vars, so mark them as dirty for recomputation
    dg.dirty_roots .|= edge.reachable_roots
    dg.dirty_vars .|= edge.reachable_vars

    top_vert, bott_vert = vertices(edge)
    top_child_edges = child_edges(dg, top_vert)
    bott_parent_edges = parent_edges(dg, bott_vert)
    deleteat!(top_child_edges, findfirst(isequal(edge), top_child_edges))
    deleteat!(bott_parent_edges, findfirst(isequal(edge), bott_parent_edges))

    return nothing
end

function add_edge!(dg::DerivativeGraph{T}, edge::Edge{T}) where {T}
    top_vertex, bott_vertex = vertices(edge)

    # parallel edges between the same vertices are allowed: they are distinct
    # objects covering disjoint sets of paths, so never merge them
    push!(dg.child_edges[top_vertex], edge)
    push!(dg.parent_edges[bott_vertex], edge)

    # adding an edge can only affect doms/pdoms for its roots+vars, so mark them as dirty for recomputation
    dg.dirty_roots .|= edge.reachable_roots
    dg.dirty_vars .|= edge.reachable_vars

    return nothing
end

function reachable_roots(dg::DerivativeGraph{T}, node::T) where {T}
    edges = dg.parent_edges[node]
    roots_mask = falses(length(dg.roots))
    for edge in edges
        roots_mask .|= reachable_roots(edge)
    end

    root_idxs = get(dg.postorder_to_root_idxs, node, nothing)
    root_idxs !== nothing && (roots_mask[root_idxs] .= true)

    return roots_mask
end

function reachable_vars(dg::DerivativeGraph{T}, node::T) where {T}
    edges = dg.child_edges[node]
    vars_mask = falses(length(dg.vars))
    for edge in edges
        vars_mask .|= reachable_vars(edge)
    end

    if haskey(dg.postorder_to_var_idx, node)
        vars_mask[dg.postorder_to_var_idx[node]] = 1
    end

    return vars_mask
end

# a literal integer index, as opposed to a symbolic index or a range
_is_scalar_literal(idx::SymbolicT) =
    SymbolicUtils.isconst(idx) && unwrap_const(idx) isa Integer

# handles terms with >2 arguments (e.g. multiplication of 3+ things)
function nary_derivative_idx(expr::SymbolicT, arg_idx::Integer)
    return @match expr begin
        BSImpl.AddMul(; coeff, dict, variant) => begin
            if variant == SymbolicUtils.AddMulVariant.ADD
                return COMMON_ONE
            else
                # `arguments` materializes `dict` entries in order, preceded by
                # `coeff` when it isn't 1; drop this argument's dict entry and
                # rebuild via the fast `Mul` ctor rather than re-canonicalizing
                # all factors through `mul_worker`
                args = parent(arguments(expr))
                key_pos = arg_idx - (length(args) - length(dict))
                newdict = copy(dict)
                for (i, k) in enumerate(keys(dict))
                    i == key_pos && (delete!(newdict, k); break)
                end
                T = symtype(expr)
                if !_is_real_symtype(expr) && !isempty(newdict) && !_iszero(coeff) &&
                        !(_isone(coeff) && length(newdict) == 1)
                    T = symtype(coeff)
                    for (k, v) in newdict
                        Tk = _isone(v) ? symtype(k) : SymbolicUtils.promote_symtype(^, symtype(k), symtype(v))
                        T = SymbolicUtils.promote_symtype(*, T, Tk)
                    end
                end
                return SymbolicUtils.Mul{VartypeT}(coeff, newdict; type = T, shape = shape(expr))
            end
        end
        BSImpl.Term(; f, args) && if f isa BasicSymbolic{VartypeT} end => begin
            # called symbolic functions / dependent variables: the partial covers
            # every position holding this argument, summing registered rules if
            # all of them have one, else `Differential(arg)(expr)`
            arg = args[arg_idx]
            partials = Union{Nothing, SymbolicT}[
                derivative_idx(expr, i)
                    for i in eachindex(args) if isequal(args[i], arg)
            ]
            any(isnothing, partials) && return Differential(arg)(expr)
            return SymbolicUtils.add_worker(VartypeT, SymbolicT[partials...])
        end
        BSImpl.Term(; f, args) && if f === ifelse || f === ifelse_eager || f === ifelse_branching end => begin
            return _dstar_branch(_DStarBranch(f, arg_idx == 2), args[1], COMMON_ONE)
        end
        BSImpl.Term(; f, args) && if f === getindex end => begin
            # for `getindex(fcall, idx...)` nodes `populate_dergraph!` made the
            # call's scalar arguments the children, so `arg_idx` indexes the
            # call's args; the partial is the call's registered (array-valued)
            # derivative indexed at `idx`, like `executediff`'s getindex branch
            if iscall(args[1]) && SymbolicUtils.is_array_shape(shape(args[1])) &&
                    all(_is_scalar_literal, @view args[2:end])
                idx = SymbolicUtils.StableIndex(@views args[2:end])
                if operation(args[1]) isa BasicSymbolic{VartypeT}
                    inner_args = arguments(args[1])
                    arg = inner_args[arg_idx]
                    partials = Union{Nothing, SymbolicT}[
                        derivative_idx(args[1], i)
                            for i in eachindex(inner_args) if isequal(inner_args[i], arg)
                    ]
                    any(isnothing, partials) && return Differential(arg)(expr)
                    return SymbolicUtils.add_worker(VartypeT, SymbolicT[p[idx] for p in partials])
                end
                der = derivative_idx(args[1], arg_idx)
                isnothing(der) && throw(DerivativeNotDefinedError(args[1], arg_idx))
                return der[idx]
            end
            der = derivative_idx(expr, arg_idx)
            isnothing(der) && throw(DerivativeNotDefinedError(expr, arg_idx))
            return der
        end
        _ => begin
            der = derivative_idx(expr, arg_idx)
            isnothing(der) && throw(DerivativeNotDefinedError(expr, arg_idx))
            return der
        end
    end
end

# Array-valued term heads that have no per-argument derivative rules but expand
# to ordinary scalar expressions, mirroring `executediff`'s preprocessing in
# `src/diff.jl`: `norm(v)` -> `sqrt(sum(abs2, v))`, `dot(a, b)` and scalar
# `ArrayOp`s (mapreduce-style) -> their eager scalarization.
function _expand_array_term(
        ex,
        resolved_differentials::Union{Nothing, Dict{SymbolicT, SymbolicT}} = nothing,
        resolved_primals::Union{Nothing, Dict{SymbolicT, SymbolicT}} = nothing,
        has_deriv_cache::IdDict{SymbolicT, Bool} = IdDict{SymbolicT, Bool}()
    )
    ex isa SymbolicT || return nothing
    lowered = _lower_adjoint_product(ex)
    lowered === nothing || return lowered
    return @match ex begin
        BSImpl.Term(; f, args, shape) && if f === (*) && length(args) == 2 end => begin
            if SymbolicUtils.is_array_shape(shape) && length(shape) == 1 && length(only(shape)) == 1 &&
                    iscall(args[1]) && operation(args[1]) === SymbolicUtils.array_literal &&
                    iscall(args[2]) && operation(args[2]) === SymbolicUtils.array_literal
                sh1 = SymbolicUtils.shape(args[1])
                sh2 = SymbolicUtils.shape(args[2])
                if length(sh1) == 2 && length(sh1[1]) == 1 && length(sh2) == 1 &&
                        length(sh1[2]) == length(sh2[1])
                    args1 = arguments(args[1])
                    args2 = arguments(args[2])
                    prods = SArgsT()
                    sizehint!(prods, length(args1) - 1)
                    for i in 2:length(args1)
                        push!(prods, args1[i] * args2[i])
                    end
                    return SymbolicUtils.add_worker(VartypeT, prods)
                end
            end
            return nothing
        end
        BSImpl.Term(; f, args) && if f === getindex && length(args) >= 2 && iscall(args[1]) end => begin
            arr = args[1]
            arr_op = operation(arr)
            if arr_op === ifelse || arr_op === ifelse_eager || arr_op === ifelse_branching
                cond, iftrue, iffalse = arguments(arr)
                idxs = map(unwrap_const, @view args[2:end])
                return _dstar_select(arr_op, cond, unwrap(iftrue[idxs...]), unwrap(iffalse[idxs...]))
            elseif arr_op === SymbolicUtils.array_literal && all(_is_scalar_literal, @view args[2:end])
                slice, _ = indexed_literal_slice(arr, @view args[2:end])
                slice isa SymbolicT && return slice
            elseif arr_op isa LazyVectorOperator && all(_is_scalar_literal, @view args[2:end])
                expansions = resolved_differentials === nothing ? Dict{SymbolicT, SymbolicT}() : resolved_differentials
                primals = resolved_primals === nothing ? IdDict{SymbolicT, SymbolicT}() : resolved_primals
                resolved = _resolve_dstar_primals(arr, nothing, expansions, primals, has_deriv_cache)
                if !isequal(resolved, arr)
                    idxs = map(unwrap_const, @view args[2:end])
                    val = SymbolicUtils.isconst(resolved) ? unwrap_const(resolved) : resolved
                    if val isa AbstractArray
                        return unwrap(val[idxs...])::SymbolicT
                    end
                    return unwrap(resolved[idxs...])::SymbolicT
                end
            end
            return nothing
        end
        BSImpl.Term(; f, args) && if f === LinearAlgebra.norm end => begin
            add_buffer = SArgsT()
            arr = args[1]
            for i in SymbolicUtils.stable_eachindex(arr)
                push!(add_buffer, abs2(arr[i]))
            end
            return sqrt(SymbolicUtils.add_worker(VartypeT, add_buffer))
        end
        BSImpl.Term(; f, args) && if f === LinearAlgebra.dot end => begin
            return LinearAlgebra.dot(
                collect(args[1])::Vector{SymbolicT}, collect(args[2])::Vector{SymbolicT}
            )
        end
        BSImpl.ArrayOp(; output_idx) && if isempty(output_idx) end => begin
            return SymbolicUtils.scalarize(ex)::SymbolicT
        end
        _ => nothing
    end
end

function populate_dergraph!(dg::DerivativeGraph)
    for (root_idx, root) in enumerate(dg.roots)
        post_idx = _populate_dispatch(dg, root, root_idx)
        isnothing(post_idx) && continue
        dg.root_idx_to_postorder[root_idx] = post_idx
        push!(get!(Vector{Int}, dg.postorder_to_root_idxs, post_idx), root_idx)
    end
    return
end

# three-way dispatch: plain vars are leaves; dependent variables — called
# symbolic functions like `x(t)` that are also in `vars` — get a var node that
# still expands through its call arguments (matching `jacobian`, where
# `d(x(t))/dt` stays `xˍt` even when `x(t)` is a differentiated variable);
# other calls in `vars` (`Differential`, `Integral`, `getindex`, ...) go
# through the regular dispatch, which registers them as vars while still
# wiring their normal edges (the dual role `jacobian` applies, e.g.
# `d(sin(x))/dx == cos(x)` even when `sin(x)` is a differentiated variable)
function _populate_dispatch(dg::DerivativeGraph{T}, term::SymbolicT, root_idx::Integer) where {T}
    if haskey(dg.var_to_idxs, term)
        existing = get(dg.var_definitions, term, zero(T))
        if existing != zero(T)
            dg.definitions[term] = existing
            return populate_root_reachabilities!(dg, existing, root_idx)
        end
        iscall(term) || return populate_dergraph_var!(dg, term, root_idx)
        operation(term) isa BasicSymbolic{VartypeT} &&
            return populate_dergraph_depvar!(dg, term, root_idx)
    end
    return populate_dergraph!(dg, term, root_idx)
end

function populate_dergraph_depvar!(dg::DerivativeGraph{T}, var::SymbolicT, root_idx::Integer) where {T}
    haskey(dg.definitions, var) && return populate_root_reachabilities!(dg, dg.definitions[var], root_idx)
    return _populate_node!(dg, var, root_idx)
end

@inline function _is_nonholomorphic_call(f, expr::SymbolicT)
    (f === conj || f === real || f === imag || f === angle) && return true
    args = arguments(expr)
    (f === hypot || _is_real_only_diffrule(f, length(args))) && return any(!_is_real_symtype, args)
    return false
end

function populate_dergraph!(dg::DerivativeGraph{T}, expr::SymbolicT, root_idx::Integer) where {T}
    haskey(dg.definitions, expr) && return populate_root_reachabilities!(dg, dg.definitions[expr], root_idx)

    # `norm`/`dot`/scalar `ArrayOp` terms expand to ordinary scalar
    # expressions; the expansion's subgraph computes the same value, so the
    # node for `expr` is simply the expansion's root
    expanded = _expand_array_term(expr, dg.resolved_differentials, dg.resolved_primals, dg.scratch.has_deriv_cache)
    isleaf = false
    if expanded !== nothing
        post_idx = _populate_dispatch(dg, expanded, root_idx)
        if post_idx !== nothing
            haskey(dg.var_to_idxs, expr) && return _populate_var_alias!(dg, expr, post_idx, root_idx)
            dg.definitions[expr] = post_idx
            return post_idx
        end
        # degenerate expansion (e.g. a constant); treat `expr` as a leaf
        isleaf = true
    end

    !iscall(expr) && return nothing

    op = operation(expr)
    if op isa Differential
        return _populate_differential!(dg, expr, root_idx)
    end
    if op isa LazyVectorOperator
        return _populate_lazy_vector_op!(dg, expr, root_idx)
    end
    if op === getindex && length(arguments(expr)) >= 2 &&
            iscall(arguments(expr)[1]) && operation(arguments(expr)[1]) === SymbolicUtils.array_literal
        return _populate_operator_leaf!(dg, expr, root_idx)
    end
    if op isa Integral || op isa SymbolicUtils.Operator || _is_nonholomorphic_call(op, expr)
        return _populate_operator_leaf!(dg, expr, root_idx)
    end

    return _populate_node!(dg, expr, root_idx; isleaf)
end

function _new_node!(dg::DerivativeGraph{T}, expr::SymbolicT) where {T}
    push!(dg.symbols, expr)
    post_idx::T = length(dg.symbols)
    dg.definitions[expr] = post_idx
    dg.child_edges[post_idx] = Edge{T}[]
    dg.parent_edges[post_idx] = Edge{T}[]
    return post_idx
end

# A requested variable that expands to another node keeps its own node, joined to
# the expansion by a unit edge: its column stops here, other columns pass through
function _populate_var_alias!(
        dg::DerivativeGraph{T}, expr::SymbolicT,
        expanded_post::T, root_idx::Integer
    ) where {T}
    post_idx = _new_node!(dg, expr)
    _register_var!(dg, expr, post_idx)
    roots = falses(length(dg.roots))
    roots[root_idx] = 1
    edge = Edge{T}(COMMON_ONE, post_idx, expanded_post, reachable_vars(dg, expanded_post), roots)
    push!(dg.child_edges[post_idx], edge)
    push!(dg.parent_edges[expanded_post], edge)
    return post_idx
end

# `Differential` terms: resolvable ones (e.g. `Differential(y)(x^2 + y)`) are
# populated as their `expand_derivatives` output's subgraph. Residuals —
# differentials of opaque subexpressions like `Differential(y)(u(x,y))` or
# nested `Differential(x)(Differential(y)(u))` — still depend on the inner
# expression's dependencies: `executediff` commutes the outer `Differential`
# onto the inner's derivative (diff.jl). The node's children are therefore the
# inner expression's children plus the differential's own variable `f.x` (a
# residual's derivative w.r.t. `f.x` is `f(expr)` even when `f.x` does not
# occur under `inner`). Edge values reuse `executediff` on the atom itself so
# the same-iv wrap and opaque fallbacks match the ordinary differentiator.
function _populate_differential!(dg::DerivativeGraph{T}, expr::SymbolicT, root_idx::Integer) where {T}
    is_var = haskey(dg.var_to_idxs, expr)
    expanded = _expand_dstar_differential(expr, dg.resolved_differentials, dg.scratch.has_deriv_cache)
    if !isequal(expanded, expr)
        expanded_post = _populate_dispatch(dg, expanded, root_idx)
        if !isnothing(expanded_post)
            is_var && return _populate_var_alias!(dg, expr, expanded_post, root_idx)
            dg.definitions[expr] = expanded_post
            return expanded_post
        end
        # expansion collapsed to a constant/leaf (e.g. `D(y)(x)` with `x`
        # independent of `y`): the node has no children
        leaf_post = _new_node!(dg, expr)
        is_var && _register_var!(dg, expr, leaf_post)
        return leaf_post
    end

    f = operation(expr)
    inner = only(arguments(expr))
    child_posts = T[]
    if haskey(dg.var_to_idxs, inner) || iscall(inner)
        inner_post = _populate_dispatch(dg, inner, root_idx)
        if !isnothing(inner_post)
            append!(child_posts, (edge.bott_vertex for edge in dg.child_edges[inner_post]))
        end
    end
    if haskey(dg.var_to_idxs, f.x)
        fx_post = _populate_dispatch(dg, f.x, root_idx)
        isnothing(fx_post) || fx_post in child_posts || push!(child_posts, fx_post)
    end

    post_idx = _new_node!(dg, expr)
    is_var && _register_var!(dg, expr, post_idx)

    for child_post in child_posts
        mask = reachable_vars(dg, child_post)
        any(mask) || continue
        partial = executediff(Differential(dg.symbols[child_post]), expr)
        roots = falses(length(dg.roots))
        roots[root_idx] = 1
        edge = Edge{T}(partial, post_idx, child_post, mask, roots)
        push!(dg.child_edges[post_idx], edge)
        push!(dg.parent_edges[child_post], edge)
    end

    return post_idx
end

function _populate_lazy_vector_op!(dg::DerivativeGraph{T}, expr::SymbolicT, root_idx::Integer) where {T}
    is_var = haskey(dg.var_to_idxs, expr)
    expanded = _resolve_dstar_primals(expr, nothing, dg.resolved_differentials, dg.resolved_primals, dg.scratch.has_deriv_cache)
    if !isequal(expanded, expr)
        expanded_post = _populate_dispatch(dg, expanded, root_idx)
        if !isnothing(expanded_post)
            is_var && return _populate_var_alias!(dg, expr, expanded_post, root_idx)
            dg.definitions[expr] = expanded_post
            return expanded_post
        end
        leaf_post = _new_node!(dg, expr)
        is_var && _register_var!(dg, expr, leaf_post)
        return leaf_post
    end
    return _populate_operator_leaf!(dg, expr, root_idx)
end

# `Operator` applications (`Integral`, user-defined `Operator`s): the
# derivative of such a term is not a local per-argument partial — e.g. the
# Leibniz rule for `Integral` differentiates bounds and wraps the integrand's
# derivative in a new `Integral` — so the node gets a shortcut edge straight
# to each var leaf it depends on, carrying the whole `executediff` partial
# for that variable (`occursin_info` and `executediff` are the same oracles
# `derivative` uses: they know about endpoint recursion and bound-variable
# shadowing). The edge's var mask is just that one variable — the value is
# the *total* derivative w.r.t. that atom, so paths must terminate at the
# var node; letting them continue through a depvar's children would
# double-count the mediated term already included in `executediff`'s result.
# `executediff` differentiates generic `Operator`s to zero, which simply
# produces no edges — the same leaf behavior as before.
function _populate_operator_leaf!(
        dg::DerivativeGraph{T}, expr::SymbolicT,
        root_idx::Integer
    ) where {T}
    deps = Tuple{Int, T, SymbolicT}[]
    for (var_idx, var) in enumerate(dg.vars)
        isequal(var, expr) && continue
        occursin_info(var, expr) || continue
        partial = executediff(Differential(var), expr)
        _iszero_derivative(partial) && continue
        var_post = _populate_dispatch(dg, var, root_idx)
        isnothing(var_post) && continue
        push!(deps, (var_idx, var_post, partial))
    end

    post_idx = _new_node!(dg, expr)
    haskey(dg.var_to_idxs, expr) && _register_var!(dg, expr, post_idx)

    for (var_idx, var_post, partial) in deps
        vars = falses(length(dg.vars))
        vars[var_idx] = 1
        roots = falses(length(dg.roots))
        roots[root_idx] = 1
        edge = Edge{T}(partial, post_idx, var_post, vars, roots)
        push!(dg.child_edges[post_idx], edge)
        push!(dg.parent_edges[var_post], edge)
    end

    return post_idx
end

function _populate_node!(
        dg::DerivativeGraph{T}, expr::SymbolicT,
        root_idx::Integer; isleaf::Bool = false
    ) where {T}
    args = parent(arguments(expr))
    op = operation(expr)
    # `getindex(fcall, idx...)` on an array-valued call (e.g. a function
    # registered with `@register_array_symbolic`): the node's children are the
    # call's scalar arguments, and `nary_derivative_idx` indexes the call's
    # registered partials at `idx`. Element `getindex` on a plain array `Sym`
    # (`x[1]`) is left alone — it is a leaf or a var.
    is_indexed_call = op === getindex && length(args) >= 2 && iscall(args[1]) &&
        SymbolicUtils.is_array_shape(shape(args[1])) &&
        all(_is_scalar_literal, @view args[2:end])
    called_fn = op isa BasicSymbolic || (is_indexed_call && operation(args[1]) isa BasicSymbolic)
    if is_indexed_call
        args = parent(arguments(args[1]))
    end
    arg_idx_to_post_idx = Vector{T}(undef, length(args))
    # `ifelse` conditions are treated as piecewise-constant, matching
    # `expand_derivatives` (`D(ifelse(c,a,b)) == ifelse(c,D(a),D(b))`). The
    # condition is excluded from the graph entirely so non-differentiable
    # subterms (comparisons) are never traversed.
    cond_idx = op === ifelse || op === ifelse_eager || op === ifelse_branching ? 1 : 0
    for arg_idx in reverse(eachindex(args))
        arg = args[arg_idx]
        if isleaf || arg_idx == cond_idx
            arg_idx_to_post_idx[arg_idx] = T(-1)
        elseif haskey(dg.var_to_idxs, arg) || iscall(arg)
            arg_idx_to_post_idx[arg_idx] = _populate_dispatch(dg, arg, root_idx)
        else
            arg_idx_to_post_idx[arg_idx] = T(-1)
        end
    end

    post_idx = _new_node!(dg, expr)
    haskey(dg.var_to_idxs, expr) && _register_var!(dg, expr, post_idx)

    # add new edges; partial derivatives of identical arguments are summed into a
    # single edge (the total derivative w.r.t. that argument)
    partial_ders = Dict{T, SymbolicT}()
    reachable_masks = Dict{T, BitVector}()
    # a called function's partial already covers repeated arguments
    seen_args = Set{SymbolicT}()
    for (arg_idx, arg_post_idx) in enumerate(arg_idx_to_post_idx)
        arg_post_idx == T(-1) && continue
        arg_reachable_vars = get!(() -> reachable_vars(dg, arg_post_idx), reachable_masks, arg_post_idx)
        if any(arg_reachable_vars)
            if called_fn
                args[arg_idx] in seen_args && continue
                push!(seen_args, args[arg_idx])
            end
            existing = get(partial_ders, arg_post_idx, nothing)
            partial_ders[arg_post_idx] = isnothing(existing) ? nary_derivative_idx(expr, arg_idx) : existing + nary_derivative_idx(expr, arg_idx)
        else
            # the edge can never reach a var, so its value can never pass a
            # mask check and is never read; don't bother computing the partial
            partial_ders[arg_post_idx] = COMMON_ZERO
        end
    end
    for (arg_post_idx, partial_der) in partial_ders
        # figure out reachable vars from child edges
        arg_reachable_vars = reachable_masks[arg_post_idx]
        # new edge, so only reachable by the given root
        arg_reachable_roots = falses(length(dg.roots))
        arg_reachable_roots[root_idx] = 1
        new_edge = Edge{T}(partial_der, post_idx, arg_post_idx, arg_reachable_vars, arg_reachable_roots)
        push!(dg.child_edges[post_idx], new_edge)
        push!(dg.parent_edges[arg_post_idx], new_edge)
    end

    return post_idx
end

function populate_root_reachabilities!(dg::DerivativeGraph{T}, node::T, root_idx::Integer) where {T}
    for child_edge in dg.child_edges[node]
        if !child_edge.reachable_roots[root_idx]
            child_edge.reachable_roots[root_idx] = 1
            populate_root_reachabilities!(dg, child_edge.bott_vertex, root_idx)
        end
    end

    return node
end

# registers `expr`'s node as the graph node for every matching entry in
# `dg.vars` (a var may appear multiple times)
function _register_var!(dg::DerivativeGraph{T}, expr::SymbolicT, post_idx::T) where {T}
    var_idxs = dg.var_to_idxs[expr]
    for var_idx in var_idxs
        dg.var_idx_to_postorder[var_idx] = post_idx
    end
    dg.postorder_to_var_idx[post_idx] = first(var_idxs)
    dg.var_definitions[expr] = post_idx
    return nothing
end

function populate_dergraph_var!(dg::DerivativeGraph{T}, var::SymbolicT, root_idx::Integer) where {T}
    haskey(dg.definitions, var) && return populate_root_reachabilities!(dg, dg.definitions[var], root_idx)

    canon = dg.vars[first(dg.var_to_idxs[var])]
    post_idx = _new_node!(dg, canon)
    dg.definitions[var] = post_idx
    _register_var!(dg, canon, post_idx)

    return post_idx
end

# Follows the algorithm described in this paper: https://www.cs.tufts.edu/comp/150FP/archive/keith-cooper/dom14.pdf
function get_dominators(dg::DerivativeGraph{T}, root::Integer) where {T}
    doms = Vector{Union{Nothing, T}}(undef, length(dg))
    fill!(doms, nothing)
    for ri in values(root_postorders(dg))
        doms[ri] = ri
    end
    # roots whose expressions aren't calls have no postorder entry
    haskey(dg.root_idx_to_postorder, root) || return doms

    # nodes reachable from `root`, computed once up front rather than via
    # is_root_reachable inside the fixpoint loop
    reach = _seen_buf!(dg.scratch.seen[3], length(dg.symbols))
    stack = empty!(dg.scratch.stack)
    root_node = dg.root_idx_to_postorder[root]
    reach[root_node] = true
    push!(stack, root_node)
    while !isempty(stack)
        node = pop!(stack)
        for e in child_edges(dg, node)
            reachable_roots(e)[root] || continue
            b = bott_vertex(e)
            reach[b] && continue
            reach[b] = true
            push!(stack, b)
        end
    end

    # moves two nodes up the graph until they meet
    function get_common_parent(a::T, b::T)::Union{Nothing, T}
        # move a and b up the graph through their immediate dominators until they meet
        (isnothing(doms[a]) || isnothing(doms[b])) && return nothing
        while a != b
            !(a < b && a != doms[a]) && !(b < a && b != doms[b]) && return nothing
            while !isnothing(a) && a < b && a != doms[a]
                a = doms[a]
            end
            isnothing(a) && return nothing
            while !isnothing(b) && b < a && b != doms[b]
                b = doms[b]
            end
            isnothing(b) && return nothing
        end
        return a
    end

    changed = true
    while changed
        changed = false
        for node in reverse(eachindex(dg))
            # skip over nodes not reachable from root
            if !reach[node]
                doms[node] = nothing
                continue
            end

            # intersect over parents reachable from root, without allocating
            new_idom::Union{Nothing, T} = nothing
            first_parent = true
            for e in parent_edges(dg, node)
                reachable_roots(e)[root] || continue
                parent = top_vertex(e)
                if first_parent
                    new_idom = parent
                    first_parent = false
                else
                    new_idom = get_common_parent(parent, new_idom)
                    isnothing(new_idom) && break
                end
            end

            if first_parent
                doms[node] = node
                continue
            end

            if doms[node] != new_idom
                doms[node] = new_idom
                changed = true
            end
        end
    end


    return doms
end

function get_postdominators(dg::DerivativeGraph{T}, var::Integer) where {T}
    pdoms = fill!(Vector{Union{Nothing, T}}(undef, length(dg)), nothing)
    for vi in values(dg.var_idx_to_postorder)
        pdoms[vi] = vi
    end

    # nodes that can reach `var`, computed once up front rather than via
    # is_var_reachable inside the fixpoint loop
    reach = _seen_buf!(dg.scratch.seen[3], length(dg.symbols))
    stack = empty!(dg.scratch.stack)
    var_node = dg.var_idx_to_postorder[var]
    reach[var_node] = true
    push!(stack, var_node)
    while !isempty(stack)
        node = pop!(stack)
        for e in parent_edges(dg, node)
            reachable_vars(e)[var] || continue
            t = top_vertex(e)
            reach[t] && continue
            reach[t] = true
            push!(stack, t)
        end
    end

    function get_common_child(a::T, b::T)::Union{Nothing, T}
        # move a and b up the graph through their immediate dominators until they meet
        (isnothing(pdoms[a]) || isnothing(pdoms[b])) && return nothing
        while a != b
            !(a > b && a != pdoms[a]) && !(b > a && b != pdoms[b]) && return nothing
            while !isnothing(a) && a > b && a != pdoms[a]
                a = pdoms[a]
            end
            isnothing(a) && return nothing
            while !isnothing(b) && b > a && b != pdoms[b]
                b = pdoms[b]
            end
            isnothing(b) && return nothing
        end
        return a
    end

    changed = true
    while changed
        changed = false
        for node in eachindex(dg)
            if !reach[node]
                pdoms[node] = nothing
                continue
            end

            # intersect over children that can reach var, without allocating
            new_pidom::Union{Nothing, T} = nothing
            first_child = true
            for e in child_edges(dg, node)
                reachable_vars(e)[var] || continue
                child = bott_vertex(e)
                if first_child
                    new_pidom = child
                    first_child = false
                else
                    new_pidom = get_common_child(child, new_pidom)
                    isnothing(new_pidom) && break
                end
            end

            if first_child
                pdoms[node] = node
                continue
            end

            if pdoms[node] != new_pidom
                pdoms[node] = new_pidom
                changed = true
            end
        end
    end


    return pdoms
end

# represents a subgraph of a DerivativeGraph, defined by either a dominator or postdominator node. can be factored into a single edge
mutable struct FactorableSubgraph{T <: Integer, S <: AbstractFactorableSubgraph}
    subgraph_value::SymbolicT
    top_vertex::T
    bott_vertex::T
    reachable_vars::BitVector
    reachable_roots::BitVector
    dominance_mask::BitVector
    edges::DataStructures.OrderedSet{Edge{T}}
    dg::DerivativeGraph{T}
    times_used::Int

    function FactorableSubgraph{T, DominatorSubgraph}(top_vertex::T, bott_vertex::T, reachable_vars::BitVector, reachable_roots::BitVector, dominance_mask::BitVector, dg::DerivativeGraph{T}) where {T <: Integer}
        return new{T, DominatorSubgraph}(COMMON_ZERO, top_vertex, bott_vertex, reachable_vars, reachable_roots, dominance_mask, DataStructures.OrderedSet{Edge{T}}(), dg, sum(dominance_mask) * sum(reachable_vars))
    end

    function FactorableSubgraph{T, PostDominatorSubgraph}(top_vertex::T, bott_vertex::T, reachable_vars::BitVector, reachable_roots::BitVector, dominance_mask::BitVector, dg::DerivativeGraph{T}) where {T <: Integer}
        return new{T, PostDominatorSubgraph}(COMMON_ZERO, top_vertex, bott_vertex, reachable_vars, reachable_roots, dominance_mask, DataStructures.OrderedSet{Edge{T}}(), dg, sum(dominance_mask) * sum(reachable_roots))
    end
end

Base.show(io::IO, sub::FactorableSubgraph{T, S}) where {T, S} = print(io, "$S($(sub.top_vertex), $(sub.bott_vertex))")

Base.:(==)(::FactorableSubgraph{T, DominatorSubgraph}, ::FactorableSubgraph{T, PostDominatorSubgraph}) where {T} = false
Base.:(==)(::FactorableSubgraph{T, PostDominatorSubgraph}, ::FactorableSubgraph{T, DominatorSubgraph}) where {T} = false

Base.:(==)(a::FactorableSubgraph{T, S}, b::FactorableSubgraph{T, S}) where {T, S} = a.top_vertex == b.top_vertex && a.bott_vertex == b.bott_vertex
Base.hash(e::FactorableSubgraph{T, DominatorSubgraph}, h::UInt) where {T} = hash((e.top_vertex, e.bott_vertex, 0), h)
Base.hash(e::FactorableSubgraph{T, PostDominatorSubgraph}, h::UInt) where {T} = hash((e.top_vertex, e.bott_vertex, 1), h)

# the following functions allow functions to treat Dominator and PostDominator subgraphs the same by using forward and backward instead of up and down the graph
# forward is in the direction of dominated to dominating or postdominated to postdominating. i.e. from the factor base to the factor node
forward_edges(dg::DerivativeGraph{T}, ::FactorableSubgraph{T, DominatorSubgraph}, edge::Edge{T}) where {T} = parent_edges(dg, edge.top_vertex)
forward_edges(dg::DerivativeGraph{T}, ::FactorableSubgraph{T, PostDominatorSubgraph}, edge::Edge{T}) where {T} = child_edges(dg, edge.bott_vertex)
forward_edges(dg::DerivativeGraph{T}, ::FactorableSubgraph{T, DominatorSubgraph}, node::T) where {T} = parent_edges(dg, node)
forward_edges(dg::DerivativeGraph{T}, ::FactorableSubgraph{T, PostDominatorSubgraph}, node::T) where {T} = child_edges(dg, node)

backward_edges(dg::DerivativeGraph{T}, ::FactorableSubgraph{T, DominatorSubgraph}, edge::Edge{T}) where {T} = child_edges(dg, edge.bott_vertex)
backward_edges(dg::DerivativeGraph{T}, ::FactorableSubgraph{T, PostDominatorSubgraph}, edge::Edge{T}) where {T} = parent_edges(dg, edge.top_vertex)
backward_edges(dg::DerivativeGraph{T}, ::FactorableSubgraph{T, DominatorSubgraph}, node::T) where {T} = child_edges(dg, node)
backward_edges(dg::DerivativeGraph{T}, ::FactorableSubgraph{T, PostDominatorSubgraph}, node::T) where {T} = parent_edges(dg, node)

forward_vertex(::FactorableSubgraph{T, DominatorSubgraph}, edge::Edge{T}) where {T} = edge.top_vertex
forward_vertex(::FactorableSubgraph{T, PostDominatorSubgraph}, edge::Edge{T}) where {T} = edge.bott_vertex
backward_vertex(::FactorableSubgraph{T, DominatorSubgraph}, edge::Edge{T}) where {T} = edge.bott_vertex
backward_vertex(::FactorableSubgraph{T, PostDominatorSubgraph}, edge::Edge{T}) where {T} = edge.top_vertex
forward_vertex(sub::FactorableSubgraph{T, DominatorSubgraph}) where {T} = sub.top_vertex
forward_vertex(sub::FactorableSubgraph{T, PostDominatorSubgraph}) where {T} = sub.bott_vertex
backward_vertex(sub::FactorableSubgraph{T, DominatorSubgraph}) where {T} = sub.bott_vertex
backward_vertex(sub::FactorableSubgraph{T, PostDominatorSubgraph}) where {T} = sub.top_vertex

# analogous to forward; dominance is the root masks for dominator subgraphs and variable masks for postdominator subgraphs (validated in get_factorable_subgraphs)
# analogous to backward; nondominance is the var reachability for dominator subgraphs and root reachability for postdominator subgraphs
# not the same thing as dominator/postdominator but related
dominance_mask(::FactorableSubgraph{T, DominatorSubgraph}, edge::Edge{T}) where {T} = reachable_roots(edge)
dominance_mask(::FactorableSubgraph{T, PostDominatorSubgraph}, edge::Edge{T}) where {T} = reachable_vars(edge)

nondominance_mask(::FactorableSubgraph{T, DominatorSubgraph}, edge::Edge{T}) where {T} = reachable_vars(edge)
nondominance_mask(::FactorableSubgraph{T, PostDominatorSubgraph}, edge::Edge{T}) where {T} = reachable_roots(edge)
nondominance_mask(sub::FactorableSubgraph{T, DominatorSubgraph}) where {T} = sub.reachable_vars
nondominance_mask(sub::FactorableSubgraph{T, PostDominatorSubgraph}) where {T} = sub.reachable_roots

# copies correct masks for constructing a new subgraph edge
sub_edge_reachable_roots(sub::FactorableSubgraph{T, DominatorSubgraph}) where {T} = copy(sub.dominance_mask)
sub_edge_reachable_roots(sub::FactorableSubgraph{T, PostDominatorSubgraph}) where {T} = copy(nondominance_mask(sub))
sub_edge_reachable_vars(sub::FactorableSubgraph{T, DominatorSubgraph}) where {T} = copy(nondominance_mask(sub))
sub_edge_reachable_vars(sub::FactorableSubgraph{T, PostDominatorSubgraph}) where {T} = copy(sub.dominance_mask)

# When factoring a subgraph, an edge whose reachability extends outside the
# subgraph in the dominance direction must keep serving those outside paths.
# `outside_edge` creates a parallel edge carrying `dom_extra` (the dominance
# reachability outside the subgraph) together with the edge's full
# nondominance reachability; the original edge is then narrowed to the
# in-subgraph dominance part and the outside nondominance part. This is the
# analogue of FastDifferentiation's `add_non_dom_edges!`/`reset_edge_masks!`.
outside_edge(sub::FactorableSubgraph{T, DominatorSubgraph}, edge::Edge{T}, dom_extra::BitVector) where {T} =
    Edge{T}(edge.edge_value, edge.top_vertex, edge.bott_vertex, copy(edge.reachable_vars), dom_extra)
outside_edge(sub::FactorableSubgraph{T, PostDominatorSubgraph}, edge::Edge{T}, dom_extra::BitVector) where {T} =
    Edge{T}(edge.edge_value, edge.top_vertex, edge.bott_vertex, dom_extra, copy(edge.reachable_roots))

subgraph_edges(sub::FactorableSubgraph) = sub.edges

# all nodes reachable from `start` along edges accepted by `follow` (in-subgraph
# edges by default); `forward` chooses the factor-base-to-factor-node direction
function _subgraph_reachable(
        dg::DerivativeGraph{T}, sub::FactorableSubgraph, start::T,
        forward::Bool, follow::F = test_edge
    ) where {T, F}
    seen = _seen_buf!(dg.scratch.seen[forward ? 1 : 2], length(dg.symbols))
    seen[start] = true
    stack = empty!(dg.scratch.stack)
    push!(stack, start)
    while !isempty(stack)
        node = pop!(stack)
        for e in (forward ? forward_edges(dg, sub, node) : backward_edges(dg, sub, node))
            follow(sub, e) || continue
            next = forward ? forward_vertex(sub, e) : backward_vertex(sub, e)
            seen[next] && continue
            seen[next] = true
            push!(stack, next)
        end
    end
    return seen
end

# accumulate `sum` into `node`'s path-product terms and propagate their total
# forward once every in-subgraph backward edge has contributed (cf.
# FastDifferentiation's `_evaluate_branching_subgraph`). Terms are collected per
# node and summed once with `add_worker` rather than building an intermediate
# `Add` per contributing edge.
function _vertex_sum!(dg::DerivativeGraph{T}, sub::FactorableSubgraph, sum::SymbolicT, node::T, counts::Dict{T, T}, vertex_terms::Dict{T, Vector{SymbolicT}}) where {T}
    push!(get!(() -> SymbolicT[], vertex_terms, node), sum)
    (counts[node] -= 1) == 0 || return
    total = _dstar_path_sum(vertex_terms[node], dg.scratch)
    for e in forward_edges(dg, sub, node)
        e in sub.edges || continue
        product = sub isa FactorableSubgraph{T, DominatorSubgraph} ?
            _dstar_path_product(e.edge_value, total, dg.scratch) : _dstar_path_product(total, e.edge_value, dg.scratch)
        _vertex_sum!(dg, sub, product, forward_vertex(sub, e), counts, vertex_terms)
    end
    return
end

# NOT called in the constructor of `FactorableSubgraph`. Instead, delayed until right before factoring to account for changes to the `DerivativeGraph` from previous factoring
# collects all edges on in-subgraph paths between the factor base and factor
# node, and computes the subgraph's value as the sum of all such path products
# via a vertex-sum DP (correct whether or not in-subgraph paths rejoin)
function populate_subgraph_edges!(dg::DerivativeGraph{T}, sub::FactorableSubgraph) where {T}
    empty!(sub.edges)
    fwd_ok = _subgraph_reachable(dg, sub, backward_vertex(sub), true)
    bwd_ok = _subgraph_reachable(dg, sub, forward_vertex(sub), false)
    for node in T.(findall(fwd_ok))
        for e in forward_edges(dg, sub, node)
            test_edge(sub, e) && bwd_ok[forward_vertex(sub, e)] && push!(sub.edges, e)
        end
    end

    counts = empty!(dg.scratch.counts)
    for e in sub.edges
        node = forward_vertex(sub, e)
        counts[node] = get(counts, node, zero(T)) + one(T)
    end
    counts[backward_vertex(sub)] = one(T)
    vertex_terms = empty!(dg.scratch.vterms)
    _vertex_sum!(dg, sub, COMMON_ONE, backward_vertex(sub), counts, vertex_terms)
    sub.subgraph_value = haskey(vertex_terms, forward_vertex(sub)) ?
        _dstar_path_sum(vertex_terms[forward_vertex(sub)], dg.scratch) : COMMON_ZERO
    return nothing
end

# the number of times a subgraph is used by all possible partial derivatives
subgraph_count(sub::FactorableSubgraph) = sub.times_used

"""
    get_factorable_subgraphs(dg::DerivativeGraph{T};
        dom_cache=Dict{Int, Vector{Union{Nothing,T}}}(),
        pdom_cache=Dict{Int, Vector{Union{Nothing,T}}}()) where {T} -> BinaryHeap

Generates a heap of factorable subgraphs ordered with `FactorOrder` (smallest + most used are factored first).

`dom_cache`/`pdom_cache` map root/var index -> the `get_dominators`/`get_postdominators` result for that
root/var. When supplied (and reused across repeated calls, e.g. from `factor_subgraphs!`), a root/var's
dominators are only recomputed if `dg.dirty_roots`/`dg.dirty_vars` marks it as changed since it was last
cached
"""
function get_factorable_subgraphs(
        dg::DerivativeGraph{T};
        dom_cache::Dict{Int, Vector{Union{Nothing, T}}} = Dict{Int, Vector{Union{Nothing, T}}}(),
        pdom_cache::Dict{Int, Vector{Union{Nothing, T}}} = Dict{Int, Vector{Union{Nothing, T}}}()
    ) where {T}
    subs = DataStructures.BinaryHeap{Union{FactorableSubgraph{T, DominatorSubgraph}, FactorableSubgraph{T, PostDominatorSubgraph}}, FactorOrder}()
    dom_pairs = Dict{Tuple{T, T}, BitVector}() # maps (dominated, dominating) pairs to the bitmask of all roots that reach the pair
    for root in keys(dg.root_idx_to_postorder)
        # only recompute doms if root is dirty
        (dg.dirty_roots[root] || !haskey(dom_cache, root)) && (dom_cache[root] = get_dominators(dg, root))

        doms = dom_cache[root]
        for (dominated, dominating) in pairs(doms)
            # check dominated node is a factor base (2+ parents)
            isnothing(dominating) && continue
            count(e -> reachable_roots(e)[root], parent_edges(dg, T(dominated))) > 1 || continue

            dom_pair = (dominated, dominating)
            if !haskey(dom_pairs, dom_pair)
                dom_pairs[dom_pair] = falses(length(dg.roots))
            end
            dom_pairs[dom_pair][root] = 1
        end
    end

    # create subgraphs for each pair
    for ((dominated, dominating), root_mask) in dom_pairs
        reachable_vars_mask = reachable_vars(dg, T(dominated))
        reachable_roots_mask = reachable_roots(dg, dominating)
        push!(subs, FactorableSubgraph{T, DominatorSubgraph}(dominating, T(dominated), reachable_vars_mask, reachable_roots_mask, root_mask, dg))
    end

    # repeat the same process, but for postdominators and variables
    pdom_pairs = empty!(dom_pairs)
    for var in keys(dg.var_idx_to_postorder)
        # only recompute pdoms if var is dirty
        (dg.dirty_vars[var] || !haskey(pdom_cache, var)) && (pdom_cache[var] = get_postdominators(dg, var))

        pdoms = pdom_cache[var]
        for (postdominated, postdominating) in pairs(pdoms)
            # check postdominated node is a factor base (2+ children)
            isnothing(postdominating) && continue
            count(e -> reachable_vars(e)[var], child_edges(dg, T(postdominated))) > 1 || continue

            pdom_pair = (postdominated, postdominating)
            if !haskey(pdom_pairs, pdom_pair)
                pdom_pairs[pdom_pair] = falses(length(dg.vars))
            end
            pdom_pairs[pdom_pair][var] = 1
        end
    end

    for ((postdominated, postdominating), var_mask) in pdom_pairs
        reachable_vars_mask = reachable_vars(dg, postdominating)
        reachable_roots_mask = reachable_roots(dg, T(postdominated))
        push!(subs, FactorableSubgraph{T, PostDominatorSubgraph}(T(postdominated), postdominating, reachable_vars_mask, reachable_roots_mask, var_mask, dg))
    end

    # dom_cache/pdom_cache are now up to date with all roots/vars that were dirty coming in
    fill!(dg.dirty_roots, false)
    fill!(dg.dirty_vars, false)

    return subs
end

# nondominance-direction reachability of `edge` along paths that bypass the factor
# base: for a dominator subgraph, the vars reachable from the edge's lower
# endpoint without passing through the dominated node (the paper's `b pdom e.1`
# test); for a postdominator subgraph, the roots reachable from the edge's upper
# endpoint without passing through the postdominated node (`b dom e.2`)
function bypass_mask(dg::DerivativeGraph{T}, sub::FactorableSubgraph{T, DominatorSubgraph}, edge::Edge{T}) where {T}
    reach = falses(length(dg.vars))
    seen = _seen_buf!(dg.scratch.seen[1], length(dg.symbols))
    stack = empty!(dg.scratch.stack)
    push!(stack, edge.bott_vertex)
    while !isempty(stack)
        node = pop!(stack)
        (node == sub.bott_vertex || seen[node]) && continue
        seen[node] = true
        var_idx = get(dg.postorder_to_var_idx, node, nothing)
        var_idx !== nothing && (reach[var_idx] = true)
        for child_edge in child_edges(dg, node)
            push!(stack, child_edge.bott_vertex)
        end
    end
    return reach
end

function bypass_mask(dg::DerivativeGraph{T}, sub::FactorableSubgraph{T, PostDominatorSubgraph}, edge::Edge{T}) where {T}
    reach = falses(length(dg.roots))
    seen = _seen_buf!(dg.scratch.seen[1], length(dg.symbols))
    stack = empty!(dg.scratch.stack)
    push!(stack, edge.top_vertex)
    while !isempty(stack)
        node = pop!(stack)
        (node == sub.top_vertex || seen[node]) && continue
        seen[node] = true
        root_idxs = get(dg.postorder_to_root_idxs, node, nothing)
        root_idxs !== nothing && (reach[root_idxs] .= true)
        for parent_edge in parent_edges(dg, node)
            push!(stack, parent_edge.top_vertex)
        end
    end
    return reach
end

# `a ⊆ b` for equal-length BitVectors, without allocating (broadcast `.<=`
# materializes a temporary BitVector and `test_edge` is called in inner loops)
@inline function _mask_subset(a::BitVector, b::BitVector)
    i = findfirst(a)
    while i !== nothing
        b[i] || return false
        i = findnext(a, i + 1)
    end
    return true
end

# an edge is on a valid path within `sub` iff its reachability covers all of the
# subgraph's dominance and nondominance masks. Every in-subgraph edge must serve
# the full (dominance x nondominance) pair set, or the single factored edge could
# not represent the subgraph's value for all of the pairs it claims.
test_edge(sub::FactorableSubgraph, edge::Edge) =
    _mask_subset(sub.dominance_mask, dominance_mask(sub, edge)) &&
    _mask_subset(nondominance_mask(sub), nondominance_mask(sub, edge))

# the unique valid next edge on an in-subgraph path from `edge` toward the factor
# node, or `nothing` if the path ends or branches
function next_valid_edge(dg::DerivativeGraph, sub::FactorableSubgraph, edge::Edge)
    next = nothing
    for e in forward_edges(dg, sub, edge)
        test_edge(sub, e) || continue
        next === nothing || return nothing
        next = e
    end
    return next
end

# whether `start_edge` lies on an unbroken, unbranched in-subgraph path from the
# factor base to the factor node
function isa_connected_path(dg::DerivativeGraph, sub::FactorableSubgraph, start_edge::Edge)
    test_edge(sub, start_edge) || return false
    edge = start_edge
    while forward_vertex(sub, edge) != forward_vertex(sub)
        edge = next_valid_edge(dg, sub, edge)
        edge === nothing && return false
    end
    return true
end

# whether any two of `edges` share a single (dominance, nondominance) pair.
# Parallel edges with disjoint coverage are one path split across edge objects,
# not distinct paths, and must not be treated as a factorable branch.
function has_shared_path(sub::FactorableSubgraph, edges::Vector{Edge{T}}) where {T}
    seen = empty!(sub.dg.scratch.pairs)
    sub_nondom = nondominance_mask(sub)
    for e in edges
        dom_mask = dominance_mask(sub, e)
        nondom_mask = nondominance_mask(sub, e)
        d = findfirst(dom_mask)
        while d !== nothing
            if sub.dominance_mask[d]
                n = findfirst(nondom_mask)
                while n !== nothing
                    if sub_nondom[n]
                        (d, n) in seen && return true
                        push!(seen, (d, n))
                    end
                    n = findnext(nondom_mask, n + 1)
                end
            end
            d = findnext(dom_mask, d + 1)
        end
    end
    return false
end

# whether `sub` is still a factorable subgraph: prior factoring may have deleted
# or narrowed its edges (cf. FastDifferentiation's `subgraph_exists`)
function subgraph_exists(dg::DerivativeGraph, sub::FactorableSubgraph)
    fwd = forward_edges(dg, sub, backward_vertex(sub))
    bwd = backward_edges(dg, sub, forward_vertex(sub))
    (has_shared_path(sub, fwd) && count(e -> test_edge(sub, e), bwd) >= 2) || return false
    return count(e -> isa_connected_path(dg, sub, e), fwd) >= 2 && is_complete_subgraph(dg, sub)
end

function _masks_overlap(a::BitVector, b::BitVector)
    i = findfirst(a)
    while i !== nothing
        b[i] && return true
        i = findnext(a, i + 1)
    end
    return false
end

# whether `edge` carries any (dominance, nondominance) pair of `sub`
_serves_pair(sub::FactorableSubgraph, edge::Edge) =
    _masks_overlap(dominance_mask(sub, edge), sub.dominance_mask) &&
    _masks_overlap(nondominance_mask(sub, edge), nondominance_mask(sub))

# Whether every path segment between the subgraph's endpoints that carries one of
# its pairs consists of in-subgraph edges. Earlier factorings can leave a segment
# carrying only some of the pairs; the factored edge would drop it.
function is_complete_subgraph(dg::DerivativeGraph, sub::FactorableSubgraph)
    # edges go from higher to lower postorder numbers, bounding the walks
    lo, hi = minmax(backward_vertex(sub), forward_vertex(sub))
    between(sub, e) = lo <= e.bott_vertex && e.top_vertex <= hi && _serves_pair(sub, e)
    from_base = _subgraph_reachable(dg, sub, backward_vertex(sub), true, between)
    to_factor = _subgraph_reachable(dg, sub, forward_vertex(sub), false, between)
    for node in lo:hi
        from_base[node] || continue
        for e in forward_edges(dg, sub, node)
            between(sub, e) && to_factor[forward_vertex(sub, e)] &&
                !test_edge(sub, e) && return false
        end
    end
    return true
end

# factors a subgraph from dg, replacing it with a single edge (keeping original edges when necessary)
function factor_subgraph!(dg::DerivativeGraph{T}, sub::FactorableSubgraph) where {T}
    # check that the factor and factor base nodes are still a factor and factor base
    subgraph_exists(dg, sub) || return false

    populate_subgraph_edges!(dg, sub)
    sub_edges = subgraph_edges(sub)

    for edge in sub_edges
        # for comparison to determine dirty roots+vars
        old_roots = copy(edge.reachable_roots)
        old_vars = copy(edge.reachable_vars)

        # dominance-direction reachability outside the subgraph is split off onto a
        # parallel edge (cf. FastDifferentiation's `add_non_dom_edges!`)
        dom_extra = dominance_mask(sub, edge) .& .~sub.dominance_mask
        any(dom_extra) && add_edge!(dg, outside_edge(sub, edge, dom_extra))

        # the original edge keeps its in-subgraph dominance reachability and only
        # the nondominance reachability of paths that bypass the factor base or
        # leave the subgraph entirely (cf. FastDifferentiation's `reset_edge_masks!`)
        dominance_mask(sub, edge) .&= sub.dominance_mask
        nondominance_mask(sub, edge) .&= bypass_mask(dg, sub, edge) .| .~nondominance_mask(sub)

        # once either mask is empty the edge is completely absorbed by the subgraph edge
        (!any(edge.reachable_roots) || !any(edge.reachable_vars)) && rem_edge!(dg, edge)

        dg.dirty_roots .|= old_roots .!= edge.reachable_roots
        dg.dirty_vars .|= old_vars .!= edge.reachable_vars
    end

    # add new subgraph edge, using the dominance_mask for roots/vars as applicable
    sub_edge = Edge{T}(sub.subgraph_value, sub.top_vertex, sub.bott_vertex, sub_edge_reachable_vars(sub), sub_edge_reachable_roots(sub))
    add_edge!(dg, sub_edge)

    # propagate changes to reachability only after fully factoring subgraph
    propagate_root_reachability(dg, sub_edge)
    propagate_var_reachability(dg, sub_edge)

    for edge in sub_edges
        propagate_root_reachability(dg, edge)
        propagate_var_reachability(dg, edge)
    end
    return true
end

# ordering subgraphs should be factored in
struct FactorOrder <: Base.Order.Ordering
end

Base.Order.lt(::FactorOrder, a, b) = factor_order(a, b)
Base.isless(::FactorOrder, a, b) = factor_order(a, b)

function factor_order(a::FactorableSubgraph, b::FactorableSubgraph)
    a_diff = abs(a.top_vertex - a.bott_vertex)
    b_diff = abs(b.top_vertex - b.bott_vertex)

    # factor the smaller subgraph first (guarantees that if a ⊂ b then a is factored first)
    # then, factor the more used subgraph first

    return a_diff < b_diff || (a_diff == b_diff && subgraph_count(a) > subgraph_count(b))
end

# Factor all subgraphs in the `DerivativeGraph`. This is the key step in the D* algorithm.
# Each heap of candidate subgraphs is drained completely (cf. FastDifferentiation's
# single-pass `factor!`): `subgraph_exists` validates proposals lazily against the
# current edges, so stale proposals are skipped. A proposal's masks remain valid while
# stale because factoring preserves the graph's (root, var) pair set. The heap is only
# recomputed after a full drain that made progress, to pick up candidates created or
# resurrected by earlier factorings.
function factor_subgraphs!(dg::DerivativeGraph{T}) where {T}
    dom_cache = Dict{Int, Vector{Union{Nothing, T}}}()
    pdom_cache = Dict{Int, Vector{Union{Nothing, T}}}()
    subs = get_factorable_subgraphs(dg; dom_cache, pdom_cache)
    rejected = Set{Tuple{T, T, DataType, BitVector}}()
    factored = Set{Tuple{T, T, DataType, BitVector}}()

    while !isempty(subs)
        made_progress = false
        while !isempty(subs)
            # factor the first subgraph according to `FactorOrder`
            sub = pop!(subs)

            # an identical proposal was already factored or rejected: any remaining
            # parallel edges cover disjoint (root, var) pairs, so re-factoring
            # cannot make progress
            signature = (sub.top_vertex, sub.bott_vertex, typeof(sub), copy(sub.dominance_mask))
            (signature in factored || signature in rejected) && continue
            if factor_subgraph!(dg, sub)
                push!(factored, signature)
                made_progress = true
            else
                push!(rejected, signature)
            end
        end
        made_progress || break
        subs = get_factorable_subgraphs(dg; dom_cache, pdom_cache)
    end
    return
end

# evaluate the derivative of root w.r.t. var using a fully factored DerivativeGraph
function evaluate_path(dg::DerivativeGraph{T}, root::Integer, var::Integer, cache::Vector{Dict{Tuple{Int, Edge{T}}, SymbolicT}}) where {T}
    haskey(dg.root_idx_to_postorder, root) || return COMMON_ZERO
    haskey(dg.var_idx_to_postorder, var) || return COMMON_ZERO
    root_postorder = dg.root_idx_to_postorder[root]
    var_postorder = dg.var_idx_to_postorder[var]

    root_postorder == var_postorder && return COMMON_ONE

    # sum the products of all paths from root to var (the factored graph is a
    # sum-of-products representation; parallel edges are distinct summands)
    terms = SymbolicT[]
    for e in dg.child_edges[root_postorder]
        (reachable_roots(e)[root] && reachable_vars(e)[var]) || continue
        push!(terms, evaluate_path(dg, e, root, var, cache))
    end
    return _dstar_path_sum(terms, dg.scratch)
end

function evaluate_path(dg::DerivativeGraph{T}, edge::Edge{T}, root::Integer, var::Integer, cache::Vector{Dict{Tuple{Int, Edge{T}}, SymbolicT}}) where {T}
    edge.bott_vertex == dg.var_idx_to_postorder[var] && return edge.edge_value # reached var
    # Factoring can retain downstream edges for only a subset of the current edge's roots.
    key = (Int(root), edge)
    haskey(cache[var], key) && return cache[var][key]

    terms = SymbolicT[]
    for e in dg.child_edges[edge.bott_vertex]
        (reachable_roots(e)[root] && reachable_vars(e)[var]) || continue
        push!(terms, evaluate_path(dg, e, root, var, cache))
    end
    downstream = _dstar_path_sum(terms, dg.scratch)
    result = _dstar_path_product(edge.edge_value, downstream, dg.scratch; fold_safe = true)
    cache[var][key] = result

    return result
end

# A conditional edge encloses the guards and arithmetic below it on the path.
struct _DStarBranch{F <: _DStarSelect}
    select::F
    is_then::Bool
end

const _DStarBranchOp = Union{
    _DStarBranch{typeof(ifelse)},
    _DStarBranch{typeof(ifelse_eager)},
    _DStarBranch{typeof(ifelse_branching)},
}

function _dstar_select(select::_DStarSelect, condition::SymbolicT, then_branch::SymbolicT, else_branch::SymbolicT)::SymbolicT
    select === ifelse && return ifelse(condition, then_branch, else_branch)
    select === ifelse_eager && return ifelse_eager(condition, then_branch, else_branch)
    return ifelse_branching(condition, then_branch, else_branch)
end

function _dstar_branch(op::_DStarBranch, condition::SymbolicT, branch::SymbolicT)
    _iszero(branch) && return branch
    return BSImpl.Term{VartypeT}(op, SArgsT((condition, branch)); type = symtype(branch), shape = shape(branch))
end

_is_dstar_branch(ex) = iscall(ex) && operation(ex) isa _DStarBranch

const _DStarBranchParts = Union{Nothing, Tuple{_DStarBranchOp, SymbolicT, SymbolicT}}

function _dstar_branch_parts(ex::SymbolicT)::_DStarBranchParts
    if _is_dstar_branch(ex)
        condition, branch = arguments(ex)
        return (operation(ex)::_DStarBranchOp, condition, branch)
    end
    return @match ex begin
        BSImpl.AddMul(; coeff, dict, variant) && if variant == SymbolicUtils.AddMulVariant.MUL && length(dict) == 1 end => begin
            term, power = first(dict)
            power == 1 && _is_dstar_branch(term) || return nothing
            condition, branch = arguments(term)
            scaled::SymbolicT = coeff * branch
            return (operation(term)::_DStarBranchOp, condition, scaled)
        end
        _ => nothing
    end
end

function _dstar_reaches_unconditionally(ex::SymbolicT)::Bool
    recursive_hasoperator(_DStarBranch, ex) || return !_iszero(ex)
    return @match ex begin
        BSImpl.AddMul(; coeff, dict, variant) && if variant == SymbolicUtils.AddMulVariant.ADD end => begin
            !_iszero(coeff) || any(_dstar_reaches_unconditionally, keys(dict))
        end
        _ => false
    end
end

function _dstar_has_add_branches(ex::SymbolicT)::Bool
    return @match ex begin
        BSImpl.AddMul(; dict, variant) && if variant == SymbolicUtils.AddMulVariant.ADD end => any(_is_dstar_branch, keys(dict))
        _ => false
    end
end

function _promote_dstar_select(a::_DStarSelect, b::_DStarSelect)::_DStarSelect
    a === b && return a
    (a === ifelse_branching || b === ifelse_branching) && return ifelse_branching
    (a === ifelse || b === ifelse) && return ifelse
    return ifelse_eager
end

_dstar_active_guard(ex::SymbolicT)::_ActiveGuardResult =
    _dstar_active_guard(ex, IdDict{SymbolicT, _ActiveGuardResult}())

function _dstar_active_guard(
        ex::SymbolicT, active_cache::IdDict{SymbolicT, _ActiveGuardResult}
    )::_ActiveGuardResult
    cached = get(active_cache, ex, missing)
    cached === missing || return cached
    res = _dstar_active_guard_uncached(ex, active_cache)
    active_cache[ex] = res
    return res
end

function _dstar_active_guard_uncached(
        ex::SymbolicT, active_cache::IdDict{SymbolicT, _ActiveGuardResult}
    )::_ActiveGuardResult
    parts = _dstar_branch_parts(ex)
    if parts !== nothing
        op, cond, branch = parts
        if _dstar_reaches_unconditionally(branch)
            return (op.select, op.is_then ? cond : !cond)
        end
        sub = _dstar_active_guard(branch, active_cache)
        sub === nothing && return nothing
        sub_sel, sub_pred = sub
        sel = _promote_dstar_select(op.select, sub_sel)
        pred = op.is_then ?
            _dstar_select(op.select, cond, sub_pred, SConst(false)) :
            _dstar_select(op.select, cond, SConst(false), sub_pred)
        return (sel, pred)
    end
    return @match ex begin
        BSImpl.AddMul(; coeff, dict, variant) && if variant == SymbolicUtils.AddMulVariant.ADD && _iszero(coeff) && !isempty(dict) end => begin
            sel = nothing
            conds = SymbolicT[]
            seen = Set{SymbolicT}()
            for k in keys(dict)
                sub = _dstar_active_guard(k, active_cache)
                sub === nothing && return nothing
                k_sel, arm_cond = sub
                sel = sel === nothing ? k_sel : _promote_dstar_select(sel, k_sel)
                if !(arm_cond in seen)
                    push!(seen, arm_cond)
                    push!(conds, arm_cond)
                end
            end
            sel === nothing && return nothing
            active_cond = length(conds) == 1 ? only(conds) : foldl(|, conds)
            return (sel, active_cond::SymbolicT)
        end
        _ => nothing
    end
end

function _dstar_path_sum(terms, scratch::Union{Nothing, DGScratch} = nothing)
    isempty(terms) && return COMMON_ZERO
    length(terms) == 1 && return only(terms)
    any(_is_dstar_branch, terms) || return SymbolicUtils.add_worker(VartypeT, terms)

    unpaired = Dict{Tuple{_DStarSelect, SymbolicT, Bool}, Int}()
    merged = SymbolicT[]
    for term in terms
        if _is_dstar_branch(term)
            op = operation(term)::_DStarBranchOp
            condition, branch = arguments(term)
            # Both arms must unconditionally reach the continuation; fold any
            # optional guarded addends inside an arm before embedding it in
            # `select` so no raw `_DStarBranch` escapes inside a call node.
            if _dstar_reaches_unconditionally(branch)
                key = (op.select, condition, !op.is_then)
                idx = pop!(unpaired, key, 0)
                if idx != 0
                    other = arguments(merged[idx])[2]
                    branch_folded = recursive_hasoperator(_DStarBranch, branch) ?
                        (scratch === nothing ? _fold_ifelse_guards(branch) : _fold_ifelse_guards(branch, scratch.fold_cache, scratch.strip_cache)) : branch
                    other_folded = recursive_hasoperator(_DStarBranch, other) ?
                        (scratch === nothing ? _fold_ifelse_guards(other) : _fold_ifelse_guards(other, scratch.fold_cache, scratch.strip_cache)) : other
                    then_arm, else_arm = op.is_then ? (branch_folded, other_folded) : (other_folded, branch_folded)
                    merged[idx] = _dstar_select(op.select, condition, then_arm, else_arm)
                    continue
                end
                unpaired[(op.select, condition, op.is_then)] = length(merged) + 1
            end
        end
        push!(merged, term)
    end
    return SymbolicUtils.add_worker(VartypeT, merged)
end

function _map_dstar_branches(f, ex, scratch::Union{Nothing, DGScratch} = nothing)
    parts = _dstar_branch_parts(ex)
    if parts !== nothing
        op, condition, branch = parts
        return _dstar_branch(op, condition, f(branch))
    end
    return @match ex begin
        BSImpl.AddMul(; coeff, dict, variant) && if variant == SymbolicUtils.AddMulVariant.ADD && any(_is_dstar_branch, keys(dict)) end => begin
            terms = SymbolicT[_dstar_path_product(SConst(v), f(k), scratch) for (k, v) in dict]
            _iszero(coeff) || push!(terms, f(SConst(coeff)))
            return _dstar_path_sum(terms, scratch)
        end
        _ => nothing
    end
end

function _dstar_path_product(outer::SymbolicT, inner::SymbolicT, scratch::Union{Nothing, DGScratch} = nothing; fold_safe::Bool = false)::SymbolicT
    _isone(outer) && return inner
    _isone(inner) && return outer
    _iszero(outer) && return outer
    _iszero(inner) && return inner
    if fold_safe && scratch !== nothing
        key = (outer, inner)
        cached = get(scratch.prod_cache, key, nothing)
        cached !== nothing && return cached
        res = _dstar_path_product_uncached(outer, inner, scratch, true)
        scratch.prod_cache[key] = res
        return res
    end
    return _dstar_path_product_uncached(outer, inner, scratch, false)
end

function _dstar_path_product_uncached(outer::SymbolicT, inner::SymbolicT, scratch::Union{Nothing, DGScratch}, fold_safe::Bool)::SymbolicT
    if fold_safe && scratch !== nothing
        outer_parts = _dstar_branch_parts(outer)
        if outer_parts !== nothing
            op, condition, branch = outer_parts
            return _dstar_branch(op, condition, _dstar_path_product(branch, inner, scratch; fold_safe = true))
        end
        if _dstar_has_add_branches(outer)
            if _dstar_reaches_unconditionally(outer)
                outer_f = _fold_ifelse_guards(outer, scratch.fold_cache, scratch.strip_cache)
                return _dstar_path_product(outer_f, inner, scratch; fold_safe = true)
            end
            ag = _dstar_active_guard(outer, scratch.active_cache)
            if ag !== nothing
                sel, active_cond = ag
                outer_f = _fold_ifelse_guards(outer, scratch.fold_cache, scratch.strip_cache)
                return _dstar_branch(_DStarBranch(sel, true), active_cond, _dstar_path_product(outer_f, inner, scratch; fold_safe = true))
            end
        else
            inner_parts = _dstar_branch_parts(inner)
            if inner_parts !== nothing
                op, condition, branch = inner_parts
                return _dstar_branch(op, condition, _dstar_path_product(outer, branch, scratch; fold_safe = true))
            end
            if _dstar_has_add_branches(inner)
                if _dstar_reaches_unconditionally(inner)
                    inner_f = _fold_ifelse_guards(inner, scratch.fold_cache, scratch.strip_cache)
                    return outer * inner_f
                end
                ag = _dstar_active_guard(inner, scratch.active_cache)
                if ag !== nothing
                    sel, active_cond = ag
                    inner_f = _fold_ifelse_guards(inner, scratch.fold_cache, scratch.strip_cache)
                    return _dstar_branch(_DStarBranch(sel, true), active_cond, outer * inner_f)
                end
            end
        end
    end
    guarded = _map_dstar_branches(branch -> _dstar_path_product(branch, inner, scratch; fold_safe), outer, scratch)
    guarded === nothing || return guarded
    guarded = _map_dstar_branches(branch -> _dstar_path_product(outer, branch, scratch; fold_safe), inner, scratch)
    return guarded === nothing ? outer * inner : guarded
end

# A positive integer power of a zero-or-one branch guard is the same guard.
function _ifelse_guard(ex::SymbolicT)::_IfelseGuardResult
    iscall(ex) || return nothing
    f = operation(ex)
    if f === (^)
        base, exponent = SymbolicUtils.arguments(ex)
        p = unwrap_const(exponent)
        p isa Integer && p > 0 || return nothing
        return _ifelse_guard(base)
    end
    if f === ifelse || f === ifelse_eager || f === ifelse_branching
        args = SymbolicUtils.arguments(ex)
        _isone(args[2]) && _iszero(args[3]) && return (f, args[1], true)
        _iszero(args[2]) && _isone(args[3]) && return (f, args[1], false)
    end
    return nothing
end

# A guard common to a quotient's numerator summands must enclose the
# denominator too, so the quotient is evaluated only in the selected branch.
function _strip_ifelse_guard(ex::SymbolicT, strip_cache::IdDict{SymbolicT, _GuardStripResult})::_GuardStripResult
    cached = get(strip_cache, ex, missing)
    cached === missing || return cached
    res = _strip_ifelse_guard_uncached(ex, strip_cache)
    strip_cache[ex] = res
    return res
end

function _strip_ifelse_guard_uncached(ex::SymbolicT, strip_cache::IdDict{SymbolicT, _GuardStripResult})::_GuardStripResult
    parts = _dstar_branch_parts(ex)
    if parts !== nothing
        op, condition, branch = parts
        return (op.select, condition, op.is_then, branch)
    end
    g = _ifelse_guard(ex)
    g === nothing || return (g..., COMMON_ONE)
    return @match ex begin
        BSImpl.AddMul(; coeff, dict, variant) && if variant == SymbolicUtils.AddMulVariant.MUL end => begin
            for (k, p) in dict
                p isa Integer && p > 0 || continue
                g = _ifelse_guard(k)
                g === nothing && continue
                rest = copy(dict)
                delete!(rest, k)
                return (g..., SymbolicUtils.Mul{VartypeT}(coeff, rest; type = symtype(ex), shape = shape(ex)))
            end
            return nothing
        end
        BSImpl.AddMul(; coeff, dict, variant) && if variant == SymbolicUtils.AddMulVariant.ADD end => begin
            _iszero(coeff) && !isempty(dict) || return nothing
            candidate = _strip_ifelse_guard(first(keys(dict)), strip_cache)
            candidate === nothing && return nothing
            f, c, is_then, _ = candidate
            common_guard = (f, c, is_then)
            terms = SymbolicT[]
            for (k, v) in dict
                r = _strip_ifelse_guard(k, strip_cache)
                r === nothing && return nothing
                isequal((r[1], r[2], r[3]), common_guard) || return nothing
                push!(terms, v * r[4])
            end
            return (common_guard..., SymbolicUtils.add_worker(VartypeT, terms))
        end
        BSImpl.Div(; num, den, simplified) => begin
            r = _strip_ifelse_guard(num, strip_cache)
            r === nothing && return nothing
            f, c, is_then, stripped = r
            return (f, c, is_then, SymbolicUtils.Div{VartypeT}(stripped, den, simplified; type = symtype(ex), shape = shape(ex)))
        end
        _ => nothing
    end
end

_fold_ifelse_guards(ex::SymbolicT)::SymbolicT =
    _fold_ifelse_guards(ex, IdDict{SymbolicT, SymbolicT}(), IdDict{SymbolicT, _GuardStripResult}())

function _fold_ifelse_guards(
        ex::SymbolicT,
        fold_cache::IdDict{SymbolicT, SymbolicT},
        strip_cache::IdDict{SymbolicT, _GuardStripResult}
    )::SymbolicT
    cached = get(fold_cache, ex, nothing)
    cached !== nothing && return cached
    res = _fold_ifelse_guards_uncached(ex, fold_cache, strip_cache)
    fold_cache[ex] = res
    return res
end

function _fold_ifelse_guards_uncached(
        ex::SymbolicT,
        fold_cache::IdDict{SymbolicT, SymbolicT},
        strip_cache::IdDict{SymbolicT, _GuardStripResult}
    )::SymbolicT
    r = _strip_ifelse_guard(ex, strip_cache)
    if r !== nothing
        f, c, is_then, rest = r
        folded = _fold_ifelse_guards(rest, fold_cache, strip_cache)
        return is_then ? _dstar_select(f, c, folded, COMMON_ZERO) : _dstar_select(f, c, COMMON_ZERO, folded)
    end
    return @match ex begin
        BSImpl.AddMul(; coeff, dict, variant) => begin
            newdict = empty(dict)
            changed = false
            for (k, v) in dict
                k2 = _fold_ifelse_guards(k, fold_cache, strip_cache)
                changed |= k2 !== k
                # distinct dict keys can fold to the same key (e.g. an Add
                # holding both `ifelse(c,x,0)` and `x*ifelse(c,1,0)`):
                # accumulate so the folded coefficient isn't dropped
                newdict[k2] = haskey(newdict, k2) ? newdict[k2] + v : v
            end
            changed || return ex
            if variant == SymbolicUtils.AddMulVariant.ADD
                # f(c,A,0)+f(c,0,B) selects exactly one of A,B — merge into
                # f(c,A,B) to match the `ifelse(c, Da, Db)` form in one pass.
                unpaired = Dict{Tuple{_DStarSelect, SymbolicT, Bool}, SymbolicT}()
                extra::Union{Nothing, Dict{Tuple{_DStarSelect, SymbolicT, Bool}, Vector{SymbolicT}}} = nothing
                pairs::Union{Nothing, Vector{Tuple{SymbolicT, SymbolicT, SymbolicT}}} = nothing
                for (k, v) in newdict
                    (iszero(v) || !iscall(k)) && continue
                    f = operation(k)
                    (f === ifelse || f === ifelse_eager || f === ifelse_branching) || continue
                    fsel = f::_DStarSelect
                    args = SymbolicUtils.arguments(k)
                    z2 = _iszero(args[2])
                    z3 = _iszero(args[3])
                    z2 == z3 && continue
                    is_then = z3
                    cond = args[1]
                    opp_key = (fsel, cond, !is_then)
                    other_k = get(unpaired, opp_key, nothing)
                    if other_k !== nothing
                        if extra !== nothing
                            bucket = get(extra, opp_key, nothing)
                            if bucket !== nothing && !isempty(bucket)
                                unpaired[opp_key] = pop!(bucket)
                            else
                                delete!(unpaired, opp_key)
                            end
                        else
                            delete!(unpaired, opp_key)
                        end
                        other_v = newdict[other_k]
                        other_args = SymbolicUtils.arguments(other_k)
                        # v*f(c,A,0)+v2*f(c,0,B) = f(c,v*A,v2*B)
                        merged = is_then ?
                            _dstar_select(fsel, cond, v * args[2], other_v * other_args[3]) :
                            _dstar_select(fsel, cond, other_v * other_args[2], v * args[3])
                        pairs === nothing && (pairs = Tuple{SymbolicT, SymbolicT, SymbolicT}[])
                        push!(pairs, (k, other_k, merged))
                    else
                        self_key = (fsel, cond, is_then)
                        if !haskey(unpaired, self_key)
                            unpaired[self_key] = k
                        else
                            extra === nothing && (extra = Dict{Tuple{_DStarSelect, SymbolicT, Bool}, Vector{SymbolicT}}())
                            push!(get!(Vector{SymbolicT}, extra, self_key), k)
                        end
                    end
                end
                if pairs !== nothing
                    for (k1, k2, merged) in pairs
                        delete!(newdict, k1)
                        delete!(newdict, k2)
                        newdict[merged] = haskey(newdict, merged) ? newdict[merged] + 1 : 1
                    end
                end
                isempty(newdict) && return SConst(coeff)
                return SymbolicUtils.Add{VartypeT}(coeff, newdict; type = symtype(ex), shape = shape(ex))
            end
            return SymbolicUtils.Mul{VartypeT}(coeff, newdict; type = symtype(ex), shape = shape(ex))
        end
        BSImpl.Div(; num, den, simplified) => begin
            n2 = _fold_ifelse_guards(num, fold_cache, strip_cache)
            d2 = _fold_ifelse_guards(den, fold_cache, strip_cache)
            (n2 === num && d2 === den) && return ex
            return SymbolicUtils.Div{VartypeT}(n2, d2, simplified; type = symtype(ex), shape = shape(ex))
        end
        _ => ex
    end
end

function _has_deriv_dag(ex::SymbolicT, cache::IdDict{SymbolicT, Bool})::Bool
    iscall(ex) || return false
    return get!(cache, ex) do
        @match ex begin
            BSImpl.AddMul(; dict) => any(k -> _has_deriv_dag(k, cache), keys(dict))
            BSImpl.Div(; num, den) => _has_deriv_dag(num, cache) || _has_deriv_dag(den, cache)
            BSImpl.Term(; f, args) => begin
                (f isa Differential || f isa LazyVectorOperator) && return true
                return any(a -> _has_deriv_dag(a, cache), args)
            end
            _ => begin
                op = operation(ex)
                (op isa Differential || op isa LazyVectorOperator) && return true
                return any(a -> _has_deriv_dag(a, cache), arguments(ex))
            end
        end
    end
end

function _expand_dstar_child(
        op::Differential, child, expansions, has_deriv_cache::IdDict{SymbolicT, Bool}
    )
    child isa SymbolicT && !SymbolicUtils.isconst(child) || return COMMON_ZERO
    return _expand_dstar_differential(op(child), expansions, has_deriv_cache; primals_resolved = true)
end

function _expand_dstar_differential(
        expr, expansions, has_deriv_cache::IdDict{SymbolicT, Bool} = IdDict{SymbolicT, Bool}();
        primals_resolved::Bool = false
    )
    return get!(expansions, expr) do
        op = operation(expr)
        inner = only(arguments(expr))
        isequal(inner, op.x) && return executediff(op, inner)
        if isinteger(op.order) && floor(Int, op.order) > 1
            order = floor(Int, op.order)
            step = Differential(op.x)
            cur = inner
            for k in 1:order
                if SymbolicUtils.isconst(cur)
                    return COMMON_ZERO
                elseif iscall(cur) && operation(cur) isa Differential && isequal(operation(cur).x, op.x)
                    return Differential(op.x, operation(cur).order + (order - k + 1))(only(arguments(cur)))
                end
                cur = _expand_dstar_differential(
                    step(cur), expansions, has_deriv_cache;
                    primals_resolved = (k > 1 || primals_resolved)
                )
            end
            return cur
        end
        resolved_inner = if !primals_resolved && _has_deriv_dag(inner, has_deriv_cache)
            _resolve_dstar_primals(inner, op.x, expansions, IdDict{SymbolicT, SymbolicT}(), has_deriv_cache)
        else
            inner
        end
        isequal(resolved_inner, op.x) && return executediff(op, resolved_inner)
        fallback = resolved_inner === inner ? expr : op(resolved_inner)
        if iscall(resolved_inner) && operation(resolved_inner) isa BasicSymbolic
            args = arguments(resolved_inner)
            # A formal partial binds the argument, even if it can be expanded.
            # Nested differentials were resolved above, so a known call rule
            # inside the argument (e.g. a power in a guard) stays expanded in
            # the residual the same way it does elsewhere.
            if any(i -> isequal(args[i], op.x) && isnothing(derivative_idx(resolved_inner, i)), eachindex(args))
                return fallback
            end
        end
        if isinteger(op.order) && floor(Int, op.order) == 1 &&
                symtype(resolved_inner) <: Number &&
                !SymbolicUtils.is_array_shape(shape(resolved_inner))
            @match resolved_inner begin
                BSImpl.Const() => return COMMON_ZERO
                BSImpl.Sym() => return differential_zero(resolved_inner)
                BSImpl.AddMul(; variant) => begin
                    if variant == SymbolicUtils.AddMulVariant.ADD
                        summed_args = SymbolicUtils.ArgsT{VartypeT}()
                        for iarg in arguments(resolved_inner)
                            t2 = _expand_dstar_child(op, iarg, expansions, has_deriv_cache)
                            _iszero_derivative(t2) && continue
                            push!(summed_args, t2)
                        end
                        return SymbolicUtils.add_worker(VartypeT, summed_args)
                    else
                        inner_args = copy(parent(arguments(resolved_inner)))
                        summed_args = SymbolicUtils.ArgsT{VartypeT}()
                        for (i, iarg) in enumerate(inner_args)
                            t2 = _expand_dstar_child(op, iarg, expansions, has_deriv_cache)
                            _iszero_derivative(t2) && continue
                            inner_args[i] = t2
                            push!(summed_args, SymbolicUtils.mul_worker(VartypeT, inner_args))
                            inner_args[i] = iarg
                        end
                        return SymbolicUtils.add_worker(VartypeT, summed_args)
                    end
                end
                BSImpl.Div(; num, den) => begin
                    dnum = _expand_dstar_child(op, num, expansions, has_deriv_cache)
                    dden = _expand_dstar_child(op, den, expansions, has_deriv_cache)
                    _iszero_derivative(dnum) && _iszero_derivative(dden) && return COMMON_ZERO
                    _iszero_derivative(dden) && return dnum / den
                    return dnum / den - num * dden / den^2
                end
                BSImpl.Term(; f, args) => begin
                    if f === (^) && length(args) == 2 && SymbolicUtils.isconst(args[2])
                        base, exp = args
                        dbase = _expand_dstar_child(op, base, expansions, has_deriv_cache)
                        _iszero_derivative(dbase) && return COMMON_ZERO
                        return SymbolicUtils.mul_worker(
                            VartypeT,
                            (exp, (base^Const{VartypeT}(exp - 1))::BasicSymbolic{VartypeT}, dbase)
                        )
                    elseif f === ifelse || f === ifelse_eager || f === ifelse_branching
                        dtrue = _expand_dstar_child(op, args[2], expansions, has_deriv_cache)
                        dfalse = _expand_dstar_child(op, args[3], expansions, has_deriv_cache)
                        _iszero_derivative(dtrue) && _iszero_derivative(dfalse) && return COMMON_ZERO
                        return _dstar_select(f, args[1], dtrue, dfalse)
                    elseif !(
                            f isa BasicSymbolic || f isa Differential || f isa Integral ||
                                f isa NormalDerivative || f isa SymbolicUtils.Operator ||
                                f === getindex || f === SymbolicUtils.array_literal ||
                                _is_nonholomorphic_call(f, resolved_inner) ||
                                is_symstruct_projection(resolved_inner)
                        ) && !any(a -> SymbolicUtils.is_array_shape(shape(a)), args)
                        summed_args = SymbolicUtils.ArgsT{VartypeT}()
                        has_all_partials = true
                        for (i, iarg) in enumerate(args)
                            t2 = _expand_dstar_child(op, iarg, expansions, has_deriv_cache)
                            _iszero_derivative(t2) && continue
                            t = derivative_idx(resolved_inner, i)::Union{Nothing, SymbolicT}
                            if t === nothing
                                has_all_partials = false
                                continue
                            end
                            push!(summed_args, _isone(t2) ? t : t * t2)
                        end
                        has_all_partials || return fallback
                        return SymbolicUtils.add_worker(VartypeT, summed_args)
                    end
                    nothing
                end
                _ => nothing
            end
        end
        return executediff(op, resolved_inner)
    end
end

function _resolve_dstar_primals(
        expr::SymbolicT, target, expansions, resolved,
        has_deriv_cache::IdDict{SymbolicT, Bool} = IdDict{SymbolicT, Bool}()
    )::SymbolicT
    iscall(expr) && !isequal(expr, target) || return expr
    return get!(resolved, expr) do
        op = operation(expr)
        if op isa Differential
            expanded = _expand_dstar_differential(expr, expansions, has_deriv_cache)
            isequal(expanded, expr) && return expr
            resolved[expr] = expr
            return _resolve_dstar_primals(expanded, target, expansions, resolved, has_deriv_cache)
        end
        if op isa LazyVectorOperator
            resolved[expr] = expr
            arg = _resolve_dstar_primals(only(arguments(expr)), target, expansions, resolved, has_deriv_cache)
            res = _expanded_der_op(op)(arg)
            return if res isa AbstractVector
                SConst(SymbolicT[_resolve_dstar_primals(r, target, expansions, resolved, has_deriv_cache) for r in res])
            else
                _resolve_dstar_primals(res, target, expansions, resolved, has_deriv_cache)
            end
        end

        args = arguments(expr)
        new_args = map(args) do arg
            return _resolve_dstar_primals(arg, target, expansions, resolved, has_deriv_cache)
        end
        all(i -> new_args[i] === args[i], eachindex(args)) && return expr
        return op === SymbolicUtils.array_literal ?
            maketerm(SymbolicT, op, new_args, metadata(expr); type = symtype(expr)) :
            maketerm(SymbolicT, op, new_args, metadata(expr))
    end
end

"""
$(SIGNATURES)

Computes the Jacobian of `roots` w.r.t. `vars` using the D* automatic differentiation algorithm using the `DerivativeGraph` data structure.

(see [this paper](https://www.microsoft.com/en-us/research/wp-content/uploads/2016/02/main-65.pdf) for more details on the algorithm)

Mostly the same usage as [`jacobian`](@ref), but can be faster on large expressions with heavy shared subexpressions. Supports complex expressions (`CNum` and `Complex{Num}`): holomorphic operations use full D* subgraph factoring, while non-holomorphic projections (`conj`, `real`, `imag`, `abs`, `abs2`, `angle`, `hypot`) and real-only rules on complex arguments delegate as operator leaves to `executediff` (without inner DAG sharing beneath those leaves), matching [`jacobian`](@ref) and [`expand_derivatives`](@ref). `Integral` terms are supported through [`expand_derivatives`](@ref) semantics (Leibniz rule for bounds and integrand).

# Arguments

- `roots::AbstractVector`: Vector of expressions to differentiate or array-type symbolic expression (e.g. function registered with `@register_array_symbolic`)
- `vars::AbstractVector`: Vector of variables to differentiate w.r.t. or single array-type variable (e.g. `@variables x[1:4]`)
- `simplify::Bool=false`: Whether to simplify the resulting expressions using
    [`SymbolicUtils.simplify`](https://symbolicutils.juliasymbolics.org/api/#SymbolicUtils.simplify).
"""
function dstar_jacobian(roots::AbstractVector, vars::AbstractVector{SymbolicT}; simplify::Bool = false)
    roots isa Arr && (roots = scalarize(unwrap(roots)))
    # numeric literals become constants, which differentiate to zero rows
    roots isa AbstractVector{SymbolicT} || (roots = SymbolicT[_diff_raw(r) for r in roots])

    # deduplicate roots; a duplicate root would populate the graph with an
    # identical subgraph and can cause redundant factoring proposals
    unique_roots = similar(roots, 0)
    root_map = Vector{Int}(undef, length(roots))
    seen = Dict{SymbolicT, Int}()
    for (root_idx, root) in enumerate(roots)
        unique_idx = get(seen, root, 0)
        if unique_idx == 0
            push!(unique_roots, root)
            unique_idx = length(unique_roots)
            seen[root] = unique_idx
        end
        root_map[root_idx] = unique_idx
    end

    # deduplicate vars the same way; a duplicate var maps several var indices to
    # the same node, and only one gets its reachability bit propagated
    unique_vars = similar(vars, 0)
    var_map = Vector{Int}(undef, length(vars))
    empty!(seen)
    for (var_idx, var) in enumerate(vars)
        unique_idx = get(seen, var, 0)
        if unique_idx == 0
            push!(unique_vars, var)
            unique_idx = length(unique_vars)
            seen[var] = unique_idx
        end
        var_map[var_idx] = unique_idx
    end

    dg = DerivativeGraph(unique_roots, unique_vars)
    factor_subgraphs!(dg)

    result = Matrix{SymbolicT}(undef, length(unique_roots), length(unique_vars))
    idx_type = keytype(dg.child_edges)
    cache = [Dict{Tuple{Int, Edge{idx_type}}, SymbolicT}() for _ in eachindex(unique_vars)]

    has_ifelse = any(dg.symbols) do s
        iscall(s) || return false
        o = operation(s)
        o === ifelse || o === ifelse_eager || o === ifelse_branching
    end

    resolved_primals = IdDict{SymbolicT, SymbolicT}()
    for (var, target) in enumerate(unique_vars)
        resolved = iscall(target) ? IdDict{SymbolicT, SymbolicT}() : resolved_primals
        for root in eachindex(unique_roots)
            r = evaluate_path(dg, root, var, cache)
            r = has_ifelse ? _fold_ifelse_guards(r, dg.scratch.fold_cache, dg.scratch.strip_cache) : r
            if _has_deriv_dag(r, dg.scratch.has_deriv_cache)
                r = _resolve_dstar_primals(r, target, dg.resolved_differentials, resolved, dg.scratch.has_deriv_cache)
            end
            result[root, var] = r
        end
    end
    simplify && (result = SymbolicUtils.simplify.(result))

    return result[root_map, var_map]
end

function dstar_jacobian(roots, vars; simplify::Bool = false)
    roots, vars = _normalize_jacobian_args(roots, vars)
    _res = dstar_jacobian(roots, vars; simplify)
    return _wrap_diff_result(_res)
end

"""
$(SIGNATURES)

Computes the derivative of `root` w.r.t. `var` using the D* differentiation algorithm.

Mostly the same usage as [`derivative`](@ref), but can be faster on large expressions with heavy shared subexpressions. Supports complex expressions (`CNum` and `Complex{Num}`): holomorphic operations use full D* subgraph factoring, while non-holomorphic projections (`conj`, `real`, `imag`, `abs`, `abs2`, `angle`, `hypot`) and real-only rules on complex arguments delegate as operator leaves to `executediff` (without inner DAG sharing beneath those leaves), matching [`derivative`](@ref) and [`expand_derivatives`](@ref). `Integral` terms are supported through [`expand_derivatives`](@ref) semantics (Leibniz rule for bounds and integrand).

Wrapper for the scalar case of `dstar_jacobian`. See [`dstar_jacobian`](@ref) for more information.

# Arguments
- `root`: Expression to differentiate
- `var`: Variable to differentiate w.r.t.
- `simplify::Bool=false`: Whether to simplify the resulting expression using
    [`SymbolicUtils.simplify`](https://symbolicutils.juliasymbolics.org/api/#SymbolicUtils.simplify).
"""
function dstar_derivative(root::Real, var::Num; simplify::Bool = false)
    res = only(dstar_jacobian(SymbolicT[_diff_raw(root)], SymbolicT[unwrap(var)]; simplify))
    return Num(res, Val(false))
end

function dstar_derivative(root::Number, var::Union{SymbolicScalar, SymbolicT}; simplify::Bool = false)
    res = only(dstar_jacobian(SymbolicT[_diff_raw(root)], SymbolicT[unwrap(var)]; simplify))
    return _is_real_symtype(res) ? Num(res, Val(false)) : CNum(res, Val(false))
end

function dstar_derivative(root::SymbolicT, var::Union{SymbolicScalar, SymbolicT}; simplify::Bool = false)
    res = only(dstar_jacobian(SymbolicT[root], SymbolicT[unwrap(var)]; simplify))
    return wrap(res)
end
