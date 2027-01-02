abstract type AbstractFactorableSubgraph end
abstract type DominatorSubgraph <: AbstractFactorableSubgraph end
abstract type PostDominatorSubgraph <: AbstractFactorableSubgraph end

# Sorted, deduplicated sparse set of root/variable indices. On sparse PDEs,
# each edge reaches O(1) roots and variables, so this keeps edge masks O(|E|)
# instead of O(|E| * (|R| + |V|)) for dense BitVectors.
struct _ReachMask
    idxs::Vector{Int32}
end

_ReachMask() = _ReachMask(Int32[])
_ReachMask(i::Integer) = _ReachMask(Int32[Int32(i)])

Base.isempty(m::_ReachMask) = isempty(m.idxs)
Base.length(m::_ReachMask) = length(m.idxs)
Base.copy(m::_ReachMask) = _ReachMask(copy(m.idxs))
Base.:(==)(a::_ReachMask, b::_ReachMask) = a.idxs == b.idxs
Base.hash(m::_ReachMask, h::UInt) = hash(m.idxs, h)
Base.eltype(::Type{_ReachMask}) = Int32
Base.iterate(m::_ReachMask) = iterate(m.idxs)
Base.iterate(m::_ReachMask, st) = iterate(m.idxs, st)

@inline function _mask_has(m::_ReachMask, idx::Integer)::Bool
    v = m.idxs
    n = length(v)
    n == 0 && return false
    x = Int32(idx)
    @inbounds lo = v[1]
    @inbounds hi = v[n]
    (x < lo || x > hi) && return false
    Int(hi) - Int(lo) == n - 1 && return true
    if n <= 12
        @inbounds for i in 1:n
            vi = v[i]
            vi == x && return true
            vi > x && return false
        end
        return false
    end
    pos = searchsortedfirst(v, x)
    return pos <= n && @inbounds(v[pos]) == x
end

@inline function _mask_push!(m::_ReachMask, idx::Integer)::Bool
    v = m.idxs
    x = Int32(idx)
    if isempty(v) || @inbounds(v[end]) < x
        push!(v, x)
        return true
    end
    pos = searchsortedfirst(v, x)
    if pos <= length(v) && @inbounds(v[pos]) == x
        return false
    end
    insert!(v, pos, x)
    return true
end

# `a ⊆ b` for sorted index masks, zero allocations.
@inline function _mask_subset(a::_ReachMask, b::_ReachMask)::Bool
    va = a.idxs
    vb = b.idxs
    na, nb = length(va), length(vb)
    na > nb && return false
    na == 0 && return true
    ib = 1
    @inbounds for ia in 1:na
        xa = va[ia]
        while ib <= nb && vb[ib] < xa
            ib += 1
        end
        (ib <= nb && vb[ib] == xa) || return false
        ib += 1
    end
    return true
end

@inline function _masks_overlap(a::_ReachMask, b::_ReachMask)::Bool
    va = a.idxs
    vb = b.idxs
    na, nb = length(va), length(vb)
    (na == 0 || nb == 0) && return false
    ia = 1
    ib = 1
    @inbounds while ia <= na && ib <= nb
        xa = va[ia]
        xb = vb[ib]
        if xa == xb
            return true
        elseif xa < xb
            ia += 1
        else
            ib += 1
        end
    end
    return false
end

function _mask_diff(a::_ReachMask, b::_ReachMask)::_ReachMask
    va = a.idxs
    vb = b.idxs
    na, nb = length(va), length(vb)
    (na == 0 || nb == 0) && return copy(a)
    out = Int32[]
    ib = 1
    @inbounds for ia in 1:na
        x = va[ia]
        while ib <= nb && vb[ib] < x
            ib += 1
        end
        (ib <= nb && vb[ib] == x) || push!(out, x)
    end
    return _ReachMask(out)
end

function _mask_intersect!(
        dst::_ReachMask, keep::_ReachMask, dirty::Union{Nothing, BitVector} = nothing
    )::Bool
    vd = dst.idxs
    vk = keep.idxs
    nd, nk = length(vd), length(vk)
    nd == 0 && return false
    if nk == 0
        if dirty !== nothing
            @inbounds for x in vd
                dirty[x] = true
            end
        end
        empty!(vd)
        return true
    end
    w = 0
    ik = 1
    changed = false
    @inbounds for r in 1:nd
        x = vd[r]
        while ik <= nk && vk[ik] < x
            ik += 1
        end
        if ik <= nk && vk[ik] == x
            w += 1
            vd[w] = x
            ik += 1
        else
            dirty !== nothing && (dirty[x] = true)
            changed = true
        end
    end
    changed && resize!(vd, w)
    return changed
end

# Keep `x ∈ dst` iff `x ∈ bypass || x ∉ sub_mask`; mark dropped indices in `dirty`.
function _mask_keep_bypass_or_outside!(
        dst::_ReachMask, bypass::_ReachMask, sub_mask::_ReachMask, dirty::BitVector
    )::Bool
    d = dst.idxs
    b = bypass.idxs
    s = sub_mask.idxs
    nd, nb, ns = length(d), length(b), length(s)
    (nd == 0 || ns == 0) && return false
    w = 0
    ib = 1
    is_ = 1
    changed = false
    @inbounds for r in 1:nd
        x = d[r]
        while is_ <= ns && s[is_] < x
            is_ += 1
        end
        if !(is_ <= ns && s[is_] == x)
            w += 1
            d[w] = x
        else
            while ib <= nb && b[ib] < x
                ib += 1
            end
            if ib <= nb && b[ib] == x
                w += 1
                d[w] = x
            else
                dirty[x] = true
                changed = true
            end
        end
    end
    changed && resize!(d, w)
    return changed
end

@inline function _mark_dirty!(dirty::BitVector, mask::_ReachMask)
    @inbounds for x in mask.idxs
        dirty[x] = true
    end
    return nothing
end

# `mutable` so edges have object identity: two edges between the same vertices
# represent different path sets (e.g. a factored subgraph edge alongside a
# preexisting edge) and must be distinguishable, like FastDifferentiation's `PathEdge`
mutable struct Edge{T <: Integer}
    edge_value::SymbolicT
    top_vertex::T
    bott_vertex::T
    reachable_vars::_ReachMask
    reachable_roots::_ReachMask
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
# call. Generation-stamped seen buffers reset in O(1) time.
mutable struct DGScratch{T <: Integer}
    seen_gen_1::Vector{Int}
    seen_gen_2::Vector{Int}
    gen1::Int
    gen2::Int
    dom_buf::Vector{T}
    reach_buf::Vector{T}
    fwd_nodes::Vector{T}
    mask_buf::Vector{Int32}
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
    Int[], Int[], 0, 0, T[], T[], T[], Int32[], T[],
    Set{Tuple{Int, Int}}(), Dict{T, T}(), Dict{T, Vector{SymbolicT}}(),
    IdDict{SymbolicT, _GuardStripResult}(),
    IdDict{SymbolicT, SymbolicT}(),
    IdDict{Tuple{SymbolicT, SymbolicT}, SymbolicT}(),
    IdDict{SymbolicT, _ActiveGuardResult}(),
    IdDict{SymbolicT, Bool}()
)

function _next_gen1!(s::DGScratch, n::Integer)::Tuple{Vector{Int}, Int}
    buf = s.seen_gen_1
    old = length(buf)
    if old < n
        resize!(buf, n)
        @inbounds fill!(view(buf, (old + 1):n), 0)
    end
    g = s.gen1 + 1
    if g == typemax(Int)
        fill!(buf, 0)
        g = 1
    end
    s.gen1 = g
    return buf, g
end

function _next_gen2!(s::DGScratch, n::Integer)::Tuple{Vector{Int}, Int}
    buf = s.seen_gen_2
    old = length(buf)
    if old < n
        resize!(buf, n)
        @inbounds fill!(view(buf, (old + 1):n), 0)
    end
    g = s.gen2 + 1
    if g == typemax(Int)
        fill!(buf, 0)
        g = 1
    end
    s.gen2 = g
    return buf, g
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
        if _mask_intersect!(edge.reachable_vars, new_reachability, dg.dirty_vars)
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
        if _mask_intersect!(edge.reachable_roots, new_reachability, dg.dirty_roots)
            propagate_root_reachability(dg, bott_vertex(edge))
        end
    end
    return
end

propagate_root_reachability(dg::DerivativeGraph{T}, edge::Edge{T}) where {T} = propagate_root_reachability(dg, edge.bott_vertex)

function rem_edge!(dg::DerivativeGraph{T}, edge::Edge{T}) where {T}
    @assert hasedge(dg, edge) "edge is not in the graph"

    # removing this edge can only affect doms/pdoms for its roots+vars, so mark them as dirty for recomputation
    _mark_dirty!(dg.dirty_roots, edge.reachable_roots)
    _mark_dirty!(dg.dirty_vars, edge.reachable_vars)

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
    _mark_dirty!(dg.dirty_roots, edge.reachable_roots)
    _mark_dirty!(dg.dirty_vars, edge.reachable_vars)

    return nothing
end

function reachable_roots(dg::DerivativeGraph{T}, node::T)::_ReachMask where {T}
    edges = dg.parent_edges[node]
    root_idxs = get(dg.postorder_to_root_idxs, node, nothing)
    if isempty(edges)
        root_idxs === nothing && return _ReachMask()
        length(root_idxs) == 1 && return _ReachMask(first(root_idxs))
        buf = Int32[Int32(r) for r in root_idxs]
        sort!(buf)
        return _ReachMask(buf)
    end
    if length(edges) == 1 && root_idxs === nothing
        return copy(edges[1].reachable_roots)
    end
    buf = empty!(dg.scratch.mask_buf)
    for edge in edges
        append!(buf, edge.reachable_roots.idxs)
    end
    if root_idxs !== nothing
        for r in root_idxs
            push!(buf, Int32(r))
        end
    end
    sort!(buf)
    unique!(buf)
    return _ReachMask(copy(buf))
end

function reachable_vars(dg::DerivativeGraph{T}, node::T)::_ReachMask where {T}
    edges = dg.child_edges[node]
    var_idx = get(dg.postorder_to_var_idx, node, nothing)
    if isempty(edges)
        var_idx === nothing && return _ReachMask()
        return _ReachMask(var_idx)
    end
    if length(edges) == 1 && var_idx === nothing
        return copy(edges[1].reachable_vars)
    end
    buf = empty!(dg.scratch.mask_buf)
    for edge in edges
        append!(buf, edge.reachable_vars.idxs)
    end
    var_idx !== nothing && push!(buf, Int32(var_idx))
    sort!(buf)
    unique!(buf)
    return _ReachMask(copy(buf))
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
                return SymbolicUtils.Mul{VartypeT}(coeff, newdict; type = symtype(expr), shape = shape(expr))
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
                    a1 = SymbolicT[a for a in @view arguments(args[1])[2:end]]
                    a2 = SymbolicT[a for a in @view arguments(args[2])[2:end]]
                    return LinearAlgebra.dot(a1, a2)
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

    if operation(expr) isa Differential
        return _populate_differential!(dg, expr, root_idx)
    end
    if operation(expr) isa LazyVectorOperator
        return _populate_lazy_vector_op!(dg, expr, root_idx)
    end
    if operation(expr) === getindex && length(arguments(expr)) >= 2 &&
            iscall(arguments(expr)[1]) && operation(arguments(expr)[1]) === SymbolicUtils.array_literal
        return _populate_operator_leaf!(dg, expr, root_idx)
    end
    if operation(expr) isa Integral || operation(expr) isa SymbolicUtils.Operator
        return _populate_operator_leaf!(dg, expr, root_idx)
    end

    # A hooked call has no local per-argument partials; use its declared derivative.
    if has_hooks() && has_specialized_hook(expr) &&
            any(v -> !isnothing(declared_derivative(Differential(v), expr)), dg.vars)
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
    roots = _ReachMask(root_idx)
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
        isempty(mask) && continue
        partial = executediff(Differential(dg.symbols[child_post]), expr)
        edge = Edge{T}(partial, post_idx, child_post, mask, _ReachMask(root_idx))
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
    is_var = haskey(dg.var_to_idxs, expr)
    post_idx = _new_node!(dg, expr)
    is_var && _register_var!(dg, expr, post_idx)

    for (var_idx, var) in enumerate(dg.vars)
        derivative_depends_on(Differential(var), expr) || continue
        var_post = _populate_dispatch(dg, var, root_idx)
        isnothing(var_post) && continue
        partial = executediff(Differential(var), expr)
        _iszero(partial) && continue
        edge = Edge{T}(partial, post_idx, var_post, _ReachMask(var_idx), _ReachMask(root_idx))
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
    reachable_masks = Dict{T, _ReachMask}()
    # a called function's partial already covers repeated arguments
    seen_args = Set{SymbolicT}()
    for (arg_idx, arg_post_idx) in enumerate(arg_idx_to_post_idx)
        arg_post_idx == T(-1) && continue
        arg_reachable_vars = get!(() -> reachable_vars(dg, arg_post_idx), reachable_masks, arg_post_idx)
        if !isempty(arg_reachable_vars)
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
        new_edge = Edge{T}(partial_der, post_idx, arg_post_idx, arg_reachable_vars, _ReachMask(root_idx))
        push!(dg.child_edges[post_idx], new_edge)
        push!(dg.parent_edges[arg_post_idx], new_edge)
    end

    return post_idx
end

function populate_root_reachabilities!(dg::DerivativeGraph{T}, node::T, root_idx::Integer) where {T}
    for child_edge in dg.child_edges[node]
        if _mask_push!(child_edge.reachable_roots, root_idx)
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
# Returns only `(dominated, dominating)` pairs where `dominated` has 2+ parents
# carrying `root`. Only reachable vertices are scheduled. Each pass scans their
# incident edges and checks the corresponding reachability masks.
function get_dominators(dg::DerivativeGraph{T}, root::Integer)::Vector{Tuple{T, T}} where {T}
    pairs_out = Tuple{T, T}[]
    root_node = get(dg.root_idx_to_postorder, root, zero(T))
    root_node == zero(T) && return pairs_out

    n = length(dg.symbols)
    seen, gen = _next_gen1!(dg.scratch, n)
    reachable = empty!(dg.scratch.reach_buf)
    stack = empty!(dg.scratch.stack)
    seen[root_node] = gen
    push!(stack, root_node)
    push!(reachable, root_node)
    while !isempty(stack)
        node = pop!(stack)
        for e in child_edges(dg, node)
            _mask_has(e.reachable_roots, root) || continue
            b = e.bott_vertex
            seen[b] == gen && continue
            seen[b] = gen
            push!(stack, b)
            push!(reachable, b)
        end
    end

    sort!(reachable; rev = true)
    doms = dg.scratch.dom_buf
    length(doms) < n && resize!(doms, n)
    @inbounds for node in reachable
        doms[node] = zero(T)
    end
    @inbounds doms[root_node] = root_node

    function get_common_parent(a::T, b::T)::T
        @inbounds (doms[a] == zero(T) || doms[b] == zero(T)) && return zero(T)
        @inbounds while a != b
            !(a < b && a != doms[a]) && !(b < a && b != doms[b]) && return zero(T)
            while a < b && a != doms[a]
                a = doms[a]
                a == zero(T) && return zero(T)
            end
            while b < a && b != doms[b]
                b = doms[b]
                b == zero(T) && return zero(T)
            end
        end
        return a
    end

    changed = true
    while changed
        changed = false
        for node in reachable
            node == root_node && continue
            new_idom = zero(T)
            first_parent = true
            for e in parent_edges(dg, node)
                _mask_has(e.reachable_roots, root) || continue
                parent = top_vertex(e)
                seen[parent] == gen || continue
                if first_parent
                    new_idom = parent
                    first_parent = false
                else
                    new_idom = get_common_parent(parent, new_idom)
                    new_idom == zero(T) && break
                end
            end
            if first_parent
                @inbounds doms[node] = node
                continue
            end
            if @inbounds(doms[node]) != new_idom
                @inbounds doms[node] = new_idom
                changed = true
            end
        end
    end

    for node in reachable
        dom = @inbounds doms[node]
        (dom == zero(T) || dom == node) && continue
        n_par = 0
        for e in parent_edges(dg, node)
            if _mask_has(e.reachable_roots, root)
                n_par += 1
                n_par > 1 && break
            end
        end
        n_par > 1 && push!(pairs_out, (node, dom))
    end

    return pairs_out
end

# Returns only `(postdominated, postdominating)` pairs where `postdominated` has
# 2+ children reaching `var`. Only reachable vertices are scheduled. Each pass
# scans their incident edges and checks the corresponding reachability masks.
function get_postdominators(dg::DerivativeGraph{T}, var::Integer)::Vector{Tuple{T, T}} where {T}
    pairs_out = Tuple{T, T}[]
    var_node = get(dg.var_idx_to_postorder, var, zero(T))
    var_node == zero(T) && return pairs_out

    n = length(dg.symbols)
    seen, gen = _next_gen1!(dg.scratch, n)
    reachable = empty!(dg.scratch.reach_buf)
    stack = empty!(dg.scratch.stack)
    seen[var_node] = gen
    push!(stack, var_node)
    push!(reachable, var_node)
    while !isempty(stack)
        node = pop!(stack)
        for e in parent_edges(dg, node)
            _mask_has(e.reachable_vars, var) || continue
            t = e.top_vertex
            seen[t] == gen && continue
            seen[t] = gen
            push!(stack, t)
            push!(reachable, t)
        end
    end

    sort!(reachable)
    pdoms = dg.scratch.dom_buf
    length(pdoms) < n && resize!(pdoms, n)
    @inbounds for node in reachable
        pdoms[node] = zero(T)
    end
    @inbounds pdoms[var_node] = var_node

    function get_common_child(a::T, b::T)::T
        @inbounds (pdoms[a] == zero(T) || pdoms[b] == zero(T)) && return zero(T)
        @inbounds while a != b
            !(a > b && a != pdoms[a]) && !(b > a && b != pdoms[b]) && return zero(T)
            while a > b && a != pdoms[a]
                a = pdoms[a]
                a == zero(T) && return zero(T)
            end
            while b > a && b != pdoms[b]
                b = pdoms[b]
                b == zero(T) && return zero(T)
            end
        end
        return a
    end

    changed = true
    while changed
        changed = false
        for node in reachable
            node == var_node && continue
            new_pidom = zero(T)
            first_child = true
            for e in child_edges(dg, node)
                _mask_has(e.reachable_vars, var) || continue
                child = bott_vertex(e)
                seen[child] == gen || continue
                if first_child
                    new_pidom = child
                    first_child = false
                else
                    new_pidom = get_common_child(child, new_pidom)
                    new_pidom == zero(T) && break
                end
            end
            if first_child
                @inbounds pdoms[node] = node
                continue
            end
            if @inbounds(pdoms[node]) != new_pidom
                @inbounds pdoms[node] = new_pidom
                changed = true
            end
        end
    end

    for node in reachable
        pdom = @inbounds pdoms[node]
        (pdom == zero(T) || pdom == node) && continue
        n_ch = 0
        for e in child_edges(dg, node)
            if _mask_has(e.reachable_vars, var)
                n_ch += 1
                n_ch > 1 && break
            end
        end
        n_ch > 1 && push!(pairs_out, (node, pdom))
    end

    return pairs_out
end

# represents a subgraph of a DerivativeGraph, defined by either a dominator or postdominator node. can be factored into a single edge
mutable struct FactorableSubgraph{T <: Integer, S <: AbstractFactorableSubgraph}
    subgraph_value::SymbolicT
    top_vertex::T
    bott_vertex::T
    reachable_vars::_ReachMask
    reachable_roots::_ReachMask
    dominance_mask::_ReachMask
    edges::DataStructures.OrderedSet{Edge{T}}
    dg::DerivativeGraph{T}
    times_used::Int

    function FactorableSubgraph{T, DominatorSubgraph}(top_vertex::T, bott_vertex::T, reachable_vars::_ReachMask, reachable_roots::_ReachMask, dominance_mask::_ReachMask, dg::DerivativeGraph{T}) where {T <: Integer}
        return new{T, DominatorSubgraph}(COMMON_ZERO, top_vertex, bott_vertex, reachable_vars, reachable_roots, dominance_mask, DataStructures.OrderedSet{Edge{T}}(), dg, length(dominance_mask) * length(reachable_vars))
    end

    function FactorableSubgraph{T, PostDominatorSubgraph}(top_vertex::T, bott_vertex::T, reachable_vars::_ReachMask, reachable_roots::_ReachMask, dominance_mask::_ReachMask, dg::DerivativeGraph{T}) where {T <: Integer}
        return new{T, PostDominatorSubgraph}(COMMON_ZERO, top_vertex, bott_vertex, reachable_vars, reachable_roots, dominance_mask, DataStructures.OrderedSet{Edge{T}}(), dg, length(dominance_mask) * length(reachable_roots))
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
outside_edge(sub::FactorableSubgraph{T, DominatorSubgraph}, edge::Edge{T}, dom_extra::_ReachMask) where {T} =
    Edge{T}(edge.edge_value, edge.top_vertex, edge.bott_vertex, copy(edge.reachable_vars), dom_extra)
outside_edge(sub::FactorableSubgraph{T, PostDominatorSubgraph}, edge::Edge{T}, dom_extra::_ReachMask) where {T} =
    Edge{T}(edge.edge_value, edge.top_vertex, edge.bott_vertex, dom_extra, copy(edge.reachable_roots))

subgraph_edges(sub::FactorableSubgraph) = sub.edges

# all nodes reachable from `start` along edges accepted by `follow` (in-subgraph
# edges by default); `forward` chooses the factor-base-to-factor-node direction
function _subgraph_reachable(
        dg::DerivativeGraph{T}, sub::FactorableSubgraph, start::T,
        forward::Bool, follow::F = test_edge
    ) where {T, F}
    n = length(dg.symbols)
    seen, gen = forward ? _next_gen1!(dg.scratch, n) : _next_gen2!(dg.scratch, n)
    nodes = forward ? empty!(dg.scratch.fwd_nodes) : nothing
    seen[start] = gen
    stack = empty!(dg.scratch.stack)
    push!(stack, start)
    nodes !== nothing && push!(nodes, start)
    while !isempty(stack)
        node = pop!(stack)
        for e in (forward ? forward_edges(dg, sub, node) : backward_edges(dg, sub, node))
            follow(sub, e) || continue
            next = forward ? forward_vertex(sub, e) : backward_vertex(sub, e)
            seen[next] == gen && continue
            seen[next] = gen
            push!(stack, next)
            nodes !== nothing && push!(nodes, next)
        end
    end
    return seen, gen, nodes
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
    _, _, fwd_nodes = _subgraph_reachable(dg, sub, backward_vertex(sub), true)
    bwd_seen, bwd_gen, _ = _subgraph_reachable(dg, sub, forward_vertex(sub), false)
    for node in fwd_nodes
        for e in forward_edges(dg, sub, node)
            test_edge(sub, e) && bwd_seen[forward_vertex(sub, e)] == bwd_gen && push!(sub.edges, e)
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
        dom_cache=Dict{Int, Vector{Tuple{T, T}}}(),
        pdom_cache=Dict{Int, Vector{Tuple{T, T}}}()) where {T} -> BinaryHeap

Generates a heap of factorable subgraphs ordered with `FactorOrder` (smallest + most used are factored first).

`dom_cache`/`pdom_cache` map root/var index -> the `get_dominators`/`get_postdominators` result for that
root/var. When supplied (and reused across repeated calls, e.g. from `factor_subgraphs!`), a root/var's
dominators are only recomputed if `dg.dirty_roots`/`dg.dirty_vars` marks it as changed since it was last
cached
"""
function get_factorable_subgraphs(
        dg::DerivativeGraph{T};
        dom_cache::Dict{Int, Vector{Tuple{T, T}}} = Dict{Int, Vector{Tuple{T, T}}}(),
        pdom_cache::Dict{Int, Vector{Tuple{T, T}}} = Dict{Int, Vector{Tuple{T, T}}}()
    ) where {T}
    subs = DataStructures.BinaryHeap{Union{FactorableSubgraph{T, DominatorSubgraph}, FactorableSubgraph{T, PostDominatorSubgraph}}, FactorOrder}()
    dom_pairs = Dict{Tuple{T, T}, _ReachMask}() # maps (dominated, dominating) pairs to sorted roots reaching the pair
    for root in 1:length(dg.roots)
        haskey(dg.root_idx_to_postorder, root) || continue
        # only recompute doms if root is dirty
        (dg.dirty_roots[root] || !haskey(dom_cache, root)) && (dom_cache[root] = get_dominators(dg, root))

        for dom_pair in dom_cache[root]
            mask = get!(_ReachMask, dom_pairs, dom_pair)
            push!(mask.idxs, Int32(root))
        end
    end

    # create subgraphs for each pair
    for ((dominated, dominating), root_mask) in dom_pairs
        reachable_vars_mask = reachable_vars(dg, dominated)
        reachable_roots_mask = reachable_roots(dg, dominating)
        push!(subs, FactorableSubgraph{T, DominatorSubgraph}(dominating, dominated, reachable_vars_mask, reachable_roots_mask, root_mask, dg))
    end

    # repeat the same process, but for postdominators and variables
    pdom_pairs = empty!(dom_pairs)
    for var in 1:length(dg.vars)
        haskey(dg.var_idx_to_postorder, var) || continue
        # only recompute pdoms if var is dirty
        (dg.dirty_vars[var] || !haskey(pdom_cache, var)) && (pdom_cache[var] = get_postdominators(dg, var))

        for pdom_pair in pdom_cache[var]
            mask = get!(_ReachMask, pdom_pairs, pdom_pair)
            push!(mask.idxs, Int32(var))
        end
    end

    for ((postdominated, postdominating), var_mask) in pdom_pairs
        reachable_vars_mask = reachable_vars(dg, postdominating)
        reachable_roots_mask = reachable_roots(dg, postdominated)
        push!(subs, FactorableSubgraph{T, PostDominatorSubgraph}(postdominated, postdominating, reachable_vars_mask, reachable_roots_mask, var_mask, dg))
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
function bypass_mask(dg::DerivativeGraph{T}, sub::FactorableSubgraph{T, DominatorSubgraph}, edge::Edge{T})::_ReachMask where {T}
    seen, gen = _next_gen1!(dg.scratch, length(dg.symbols))
    stack = empty!(dg.scratch.stack)
    buf = empty!(dg.scratch.mask_buf)
    push!(stack, edge.bott_vertex)
    while !isempty(stack)
        node = pop!(stack)
        (node == sub.bott_vertex || seen[node] == gen) && continue
        seen[node] = gen
        var_idx = get(dg.postorder_to_var_idx, node, nothing)
        var_idx !== nothing && push!(buf, Int32(var_idx))
        for child_edge in child_edges(dg, node)
            push!(stack, child_edge.bott_vertex)
        end
    end
    isempty(buf) && return _ReachMask()
    length(buf) == 1 && return _ReachMask(buf[1])
    sort!(buf)
    unique!(buf)
    return _ReachMask(copy(buf))
end

function bypass_mask(dg::DerivativeGraph{T}, sub::FactorableSubgraph{T, PostDominatorSubgraph}, edge::Edge{T})::_ReachMask where {T}
    seen, gen = _next_gen1!(dg.scratch, length(dg.symbols))
    stack = empty!(dg.scratch.stack)
    buf = empty!(dg.scratch.mask_buf)
    push!(stack, edge.top_vertex)
    while !isempty(stack)
        node = pop!(stack)
        (node == sub.top_vertex || seen[node] == gen) && continue
        seen[node] = gen
        root_idxs = get(dg.postorder_to_root_idxs, node, nothing)
        if root_idxs !== nothing
            for r in root_idxs
                push!(buf, Int32(r))
            end
        end
        for parent_edge in parent_edges(dg, node)
            push!(stack, parent_edge.top_vertex)
        end
    end
    isempty(buf) && return _ReachMask()
    length(buf) == 1 && return _ReachMask(buf[1])
    sort!(buf)
    unique!(buf)
    return _ReachMask(copy(buf))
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
    sub_dom = sub.dominance_mask
    sub_nondom = nondominance_mask(sub)
    for e in edges
        dom_mask = dominance_mask(sub, e)
        nondom_mask = nondominance_mask(sub, e)
        for d in dom_mask
            _mask_has(sub_dom, d) || continue
            for n in nondom_mask
                _mask_has(sub_nondom, n) || continue
                pair = (Int(d), Int(n))
                pair in seen && return true
                push!(seen, pair)
            end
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
    _, _, fwd_nodes = _subgraph_reachable(dg, sub, backward_vertex(sub), true, between)
    bwd_seen, bwd_gen, _ = _subgraph_reachable(dg, sub, forward_vertex(sub), false, between)
    for node in fwd_nodes
        for e in forward_edges(dg, sub, node)
            between(sub, e) && bwd_seen[forward_vertex(sub, e)] == bwd_gen &&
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
    dom_dirty = sub isa FactorableSubgraph{T, DominatorSubgraph} ? dg.dirty_roots : dg.dirty_vars
    nondom_dirty = sub isa FactorableSubgraph{T, DominatorSubgraph} ? dg.dirty_vars : dg.dirty_roots

    for edge in sub_edges
        # dominance-direction reachability outside the subgraph is split off onto a
        # parallel edge (cf. FastDifferentiation's `add_non_dom_edges!`)
        dom_extra = _mask_diff(dominance_mask(sub, edge), sub.dominance_mask)
        isempty(dom_extra) || add_edge!(dg, outside_edge(sub, edge, dom_extra))

        # the original edge keeps its in-subgraph dominance reachability and only
        # the nondominance reachability of paths that bypass the factor base or
        # leave the subgraph entirely (cf. FastDifferentiation's `reset_edge_masks!`)
        _mask_intersect!(dominance_mask(sub, edge), sub.dominance_mask, dom_dirty)
        _mask_keep_bypass_or_outside!(
            nondominance_mask(sub, edge), bypass_mask(dg, sub, edge),
            nondominance_mask(sub), nondom_dirty
        )

        # once either mask is empty the edge is completely absorbed by the subgraph edge
        (isempty(edge.reachable_roots) || isempty(edge.reachable_vars)) && rem_edge!(dg, edge)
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
    dom_cache = Dict{Int, Vector{Tuple{T, T}}}()
    pdom_cache = Dict{Int, Vector{Tuple{T, T}}}()
    subs = get_factorable_subgraphs(dg; dom_cache, pdom_cache)
    rejected = Set{Tuple{T, T, DataType, _ReachMask}}()
    factored = Set{Tuple{T, T, DataType, _ReachMask}}()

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

@inline function _edge_reaches(e::Edge, root::Integer, var::Integer)::Bool
    if length(e.reachable_vars) <= length(e.reachable_roots)
        return _mask_has(e.reachable_vars, var) && _mask_has(e.reachable_roots, root)
    else
        return _mask_has(e.reachable_roots, root) && _mask_has(e.reachable_vars, var)
    end
end

# evaluate the derivative of root w.r.t. var using a fully factored DerivativeGraph
function evaluate_path(dg::DerivativeGraph{T}, root::Integer, var::Integer, cache::Dict{Tuple{Int, Edge{T}}, SymbolicT}) where {T}
    haskey(dg.root_idx_to_postorder, root) || return COMMON_ZERO
    haskey(dg.var_idx_to_postorder, var) || return COMMON_ZERO
    root_postorder = dg.root_idx_to_postorder[root]
    var_postorder = dg.var_idx_to_postorder[var]

    root_postorder == var_postorder && return COMMON_ONE

    return _sum_reachable_paths(dg, dg.child_edges[root_postorder], root, var, cache)
end

function evaluate_path(dg::DerivativeGraph{T}, edge::Edge{T}, root::Integer, var::Integer, cache::Dict{Tuple{Int, Edge{T}}, SymbolicT}) where {T}
    edge.bott_vertex == dg.var_idx_to_postorder[var] && return edge.edge_value # reached var
    # Factoring can retain downstream edges for only a subset of the current edge's roots.
    key = (Int(root), edge)
    haskey(cache, key) && return cache[key]

    downstream = _sum_reachable_paths(dg, dg.child_edges[edge.bott_vertex], root, var, cache)
    result = _dstar_path_product(edge.edge_value, downstream, dg.scratch; fold_safe = true)
    cache[key] = result

    return result
end

function _sum_reachable_paths(
        dg::DerivativeGraph{T}, edges::Vector{Edge{T}}, root::Integer, var::Integer,
        cache::Dict{Tuple{Int, Edge{T}}, SymbolicT}
    )::SymbolicT where {T}
    # Parallel edges are distinct summands, even when they share endpoints.
    first_term = nothing
    terms = nothing
    for edge in edges
        _edge_reaches(edge, root, var) || continue
        term = evaluate_path(dg, edge, root, var, cache)
        if first_term === nothing
            first_term = term
        elseif terms === nothing
            terms = SymbolicT[first_term, term]
        else
            push!(terms, term)
        end
    end
    terms === nothing || return _dstar_path_sum(terms, dg.scratch)
    return first_term === nothing ? COMMON_ZERO : first_term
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
        return maketerm(SymbolicT, op, new_args, metadata(expr); type = symtype(expr))
    end
end

function _dstar_build_graph(roots::AbstractVector, vars::AbstractVector{SymbolicT})
    roots isa Arr && (roots = scalarize(unwrap(roots)))
    # numeric literals become constants, which differentiate to zero rows
    roots isa AbstractVector{SymbolicT} || (roots = SymbolicT[SConst(unwrap(r)) for r in roots])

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
    has_ifelse = any(dg.symbols) do s
        iscall(s) || return false
        o = operation(s)
        o === ifelse || o === ifelse_eager || o === ifelse_branching
    end
    return dg, unique_roots, unique_vars, root_map, var_map, has_ifelse, length(roots), length(vars)
end

function _dstar_foreach_entry(
        f::F, dg::DerivativeGraph{T}, unique_vars::AbstractVector{SymbolicT},
        has_ifelse::Bool, simplify::Bool
    ) where {F, T}
    cache = Dict{Tuple{Int, Edge{T}}, SymbolicT}()
    resolved_primals = IdDict{SymbolicT, SymbolicT}()
    for (var, target) in enumerate(unique_vars)
        var_post = get(dg.var_idx_to_postorder, var, zero(T))
        var_post == zero(T) && continue
        roots_for_var = reachable_roots(dg, var_post)
        isempty(roots_for_var) && continue
        empty!(cache)
        resolved = iscall(target) ? IdDict{SymbolicT, SymbolicT}() : resolved_primals
        for root_i32 in roots_for_var
            root = Int(root_i32)
            r = evaluate_path(dg, root, var, cache)
            r = has_ifelse ? _fold_ifelse_guards(r, dg.scratch.fold_cache, dg.scratch.strip_cache) : r
            if _has_deriv_dag(r, dg.scratch.has_deriv_cache)
                r = _resolve_dstar_primals(r, target, dg.resolved_differentials, resolved, dg.scratch.has_deriv_cache)
            end
            simplify && (r = SymbolicUtils.simplify(r))
            f(root, var, r)
        end
    end
    return nothing
end

"""
$(SIGNATURES)

Computes the Jacobian of `roots` w.r.t. `vars` using the D* automatic differentiation algorithm using the `DerivativeGraph` data structure.

(see [this paper](https://www.microsoft.com/en-us/research/wp-content/uploads/2016/02/main-65.pdf) for more details on the algorithm)

Mostly the same usage as [`jacobian`](@ref), but can be faster on large expressions with heavy shared subexpressions. Complex expressions are not supported. `Integral` terms are supported through [`expand_derivatives`](@ref) semantics (Leibniz rule for bounds and integrand).

# Arguments

- `roots::AbstractVector`: Vector of expressions to differentiate or array-type symbolic expression (e.g. function registered with `@register_array_symbolic`)
- `vars::AbstractVector`: Vector of variables to differentiate w.r.t. or single array-type variable (e.g. `@variables x[1:4]`)
- `simplify::Bool=false`: Whether to simplify the resulting expressions using
    [`SymbolicUtils.simplify`](https://symbolicutils.juliasymbolics.org/api/#SymbolicUtils.simplify).
"""
function dstar_jacobian(roots::AbstractVector, vars::AbstractVector{SymbolicT}; simplify::Bool = false)
    dg, unique_roots, unique_vars, root_map, var_map, has_ifelse, _, _ = _dstar_build_graph(roots, vars)

    result = fill(COMMON_ZERO, length(unique_roots), length(unique_vars))
    _dstar_foreach_entry(dg, unique_vars, has_ifelse, simplify) do root, var, r
        result[root, var] = r
        return nothing
    end

    return result[root_map, var_map]
end

function dstar_jacobian(roots, vars; simplify::Bool = false)
    roots, vars = _normalize_jacobian_args(roots, vars)
    _res = dstar_jacobian(roots, vars; simplify)
    res = similar(_res, Num)
    map!(Num, res, _res)
    return res
end

"""
$(SIGNATURES)

Computes the sparse Jacobian of `roots` w.r.t. `vars` using the D* automatic differentiation algorithm and returns a `SparseMatrixCSC`.

Only `(root, var)` entries reachable in the `DerivativeGraph` are evaluated, and exact-zero entries (including entries that simplify to zero when `simplify = true`) are omitted from the stored nonzeros. Complex expressions are not supported. `Integral` terms are supported through [`expand_derivatives`](@ref) semantics (Leibniz rule for bounds and integrand).

# Arguments

- `roots::AbstractVector`: Vector of expressions to differentiate or array-type symbolic expression
- `vars::AbstractVector`: Vector of variables to differentiate w.r.t. or single array-type variable
- `simplify::Bool=false`: Whether to simplify each nonzero entry using
    [`SymbolicUtils.simplify`](https://symbolicutils.juliasymbolics.org/api/#SymbolicUtils.simplify).
"""
function dstar_sparsejacobian(roots::AbstractVector, vars::AbstractVector{SymbolicT}; simplify::Bool = false)
    dg, unique_roots, unique_vars, root_map, var_map, has_ifelse, nroots, nvars = _dstar_build_graph(roots, vars)

    uniq_to_orig_roots = [Int[] for _ in eachindex(unique_roots)]
    for (orig, uniq) in enumerate(root_map)
        push!(uniq_to_orig_roots[uniq], orig)
    end
    uniq_to_orig_vars = [Int[] for _ in eachindex(unique_vars)]
    for (orig, uniq) in enumerate(var_map)
        push!(uniq_to_orig_vars[uniq], orig)
    end

    I = Int[]
    J = Int[]
    V = SymbolicT[]
    _dstar_foreach_entry(dg, unique_vars, has_ifelse, simplify) do root, var, r
        _iszero_derivative(r) && return nothing
        for ov in uniq_to_orig_vars[var], or in uniq_to_orig_roots[root]
            push!(I, or)
            push!(J, ov)
            push!(V, r)
        end
        return nothing
    end

    return SparseArrays.sparse(I, J, V, nroots, nvars)
end

function dstar_sparsejacobian(roots, vars; simplify::Bool = false)
    roots, vars = _normalize_jacobian_args(roots, vars)
    _res = dstar_sparsejacobian(roots, vars; simplify)
    return SparseMatrixCSC(_res.m, _res.n, _res.colptr, _res.rowval, Num.(_res.nzval))
end

"""
$(SIGNATURES)

Computes the derivative of `root` w.r.t. `var` using the D* differentiation algorithm.

Mostly the same usage as [`derivative`](@ref), but can be faster on large expressions with heavy shared subexpressions. Complex expressions are not supported. `Integral` terms are supported through [`expand_derivatives`](@ref) semantics (Leibniz rule for bounds and integrand).

Wrapper for R1->R1 case of `dstar_jacobian`. See [`dstar_jacobian`](@ref) for more information.

# Arguments
- `root`: Expression to differentiate
- `var`: Variable to differentiate w.r.t.
- `simplify::Bool=false`: Whether to simplify the resulting expression using
    [`SymbolicUtils.simplify`](https://symbolicutils.juliasymbolics.org/api/#SymbolicUtils.simplify).
"""
dstar_derivative(root::Union{Real, SymbolicT}, var::Union{Num, SymbolicT}; simplify::Bool = false) =
    Num(only(dstar_jacobian(unwrap.([root]), unwrap.([var]); simplify)))
