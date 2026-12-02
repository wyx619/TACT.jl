using Random
using IntervalSets

"""
    DisjointConstraintError

Raised when the unlocked edges of a clade imply a disjoint set of valid graft
ages. Mirrors upstream `tact.exceptions.DisjointConstraintError`.
"""
struct DisjointConstraintError <: TactError
    msg::String
end
Base.showerror(io::IO, e::DisjointConstraintError) = print(io, e.msg)

"""
    descendant_nodes(tree, node; include_self=false) -> Vector{Int32}

All nodes strictly below `node` (optionally including `node` itself), in
preorder. Used by graft/lock operations, which walk the edges of a subtree.
"""
function descendant_nodes(tree::CompactTree, node::Int32; include_self::Bool=false)
    children = tree.children
    result = Int32[]
    sizehint!(result, 16)
    stack = Int32[]
    @inbounds for c in children[Int(node)]
        push!(stack, c)
    end
    while !isempty(stack)
        n = pop!(stack)
        push!(result, n)
        @inbounds for c in children[Int(n)]
            push!(stack, c)
        end
    end
    include_self && pushfirst!(result, node)
    return result
end

"""
    get_leaf_ids(tree, node) -> Vector{Int32}

Tip node ids below `node` (including `node` when it is itself a tip). Internal
nodes are not collected, so the result is usually much smaller than the subtree.
"""
function get_leaf_ids(tree::CompactTree, node::Int32)
    is_tip = tree.is_tip
    children = tree.children
    @inbounds is_tip[Int(node)] && return Int32[node]
    result = Int32[]
    stack = Int32[]
    @inbounds for c in children[Int(node)]
        push!(stack, c)
    end
    while !isempty(stack)
        n = pop!(stack)
        @inbounds if is_tip[Int(n)]
            push!(result, n)
        else
            for c in children[Int(n)]
                push!(stack, c)
            end
        end
    end
    return result
end

# Number of tips below `node` (`length(get_leaf_ids(...))`), using `stack`.
function _count_leaves(tree::CompactTree, node::Int32, stack::Vector{Int32})
    is_tip = tree.is_tip
    children = tree.children
    @inbounds is_tip[Int(node)] && return 1
    empty!(stack)
    count = 0
    @inbounds for c in children[Int(node)]
        push!(stack, c)
    end
    while !isempty(stack)
        n = pop!(stack)
        @inbounds if is_tip[Int(n)]
            count += 1
        else
            for c in children[Int(n)]
                push!(stack, c)
            end
        end
    end
    return count
end

"""
    get_tip_labels(tree, node) -> Set{String}

Tip labels below `node`.
"""
get_tip_labels(tree::CompactTree, node::Int32) =
    Set(tree.node_labels[Int(i)] for i in get_leaf_ids(tree, node))

# Steps from the root to `node`; allocation-free.
function _node_depth(tree::CompactTree, node::Int32)
    parent = tree.parent_of_node
    d = 0
    n = node
    @inbounds while n != 0
        d += 1
        n = parent[Int(n)]
    end
    return d - 1  # the root contributes no edge
end

# Deepest common ancestor of two nodes, climbing the deeper one first.
function _lca_pair(tree::CompactTree, a::Int32, b::Int32)
    parent = tree.parent_of_node
    da = _node_depth(tree, a)
    db = _node_depth(tree, b)
    @inbounds while da > db
        a = parent[Int(a)]
        da -= 1
    end
    @inbounds while db > da
        b = parent[Int(b)]
        db -= 1
    end
    @inbounds while a != b
        a = parent[Int(a)]
        b = parent[Int(b)]
    end
    return a
end

"""
    mrca(tree, tip_ids) -> Int32

Deepest common ancestor of a set of node ids, computed by pairwise climbing.
Replaces DendroPy's `mrca(leafset_bitmask=...)`.
"""
function mrca(tree::CompactTree, tip_ids)
    it = iterate(tip_ids)
    it === nothing && throw(ArgumentError("mrca: empty tip set"))
    node, state = it
    current = Int32(node)
    while true
        nxt = iterate(tip_ids, state)
        nxt === nothing && break
        current = _lca_pair(tree, current, Int32(nxt[1]))
        state = nxt[2]
    end
    return current
end

"""
    is_monophyletic(tree, node, labels) -> Bool

Whether every tip below `node` is contained in `labels`.
"""
function is_monophyletic(tree::CompactTree, node::Int32, labels)
    target = labels isa Set{String} ? labels : Set{String}(String.(labels))
    is_tip = tree.is_tip
    node_labels = tree.node_labels
    children = tree.children
    @inbounds is_tip[Int(node)] &&
        return node_labels[Int(node)] in target
    stack = Int32[]
    @inbounds for c in children[Int(node)]
        push!(stack, c)
    end
    while !isempty(stack)
        n = pop!(stack)
        @inbounds if is_tip[Int(n)]
            node_labels[Int(n)] in target || return false
        else
            for c in children[Int(n)]
                push!(stack, c)
            end
        end
    end
    return true
end

"""
    get_monophyletic_node(tree, labels) -> Union{Int32, Nothing}

MRCA node of `labels` if it forms a monophyletic group, otherwise `nothing`.
"""
function get_monophyletic_node(tree::CompactTree, labels)
    ids = Int32[]
    for label in labels
        id = tip_id(tree, label)
        id === nothing && return nothing
        push!(ids, id)
    end
    isempty(ids) && return nothing
    node = mrca(tree, ids)
    return is_monophyletic(tree, node, labels) ? node : nothing
end

"""
    get_ages(tree, node; include_root=false) -> Vector{Float64}

Ages of all internal nodes in the subtree rooted at `node`, descending,
**including `node` itself** when it is internal. This mirrors upstream
`get_ages`: DendroPy's `ageorder_iter(include_leaves=False)` includes the seed
node, so the crown age of the clade is always the first (oldest) element.

Upstream's `include_root=True` appends `node`'s age a second time (that flag is
only used by the `check`/TOML-config commands); we reproduce it here for
fidelity. Feeds `optim_bd` / `optim_yule` and `get_new_times`.
"""
function get_ages(tree::CompactTree, node::Int32; include_root::Bool=false)
    ages = Float64[]
    sizehint!(ages, 16)
    return _get_ages!(ages, Int32[], tree, node; include_root=include_root)
end

# `get_ages` writing into caller-owned `ages` and `stack` buffers; `scratch`
# is optional sort workspace.
function _get_ages!(ages::Vector{Float64}, stack::Vector{Int32}, tree::CompactTree,
                    node::Int32; include_root::Bool=false,
                    scratch::Union{Nothing, Vector{Float64}}=nothing)
    is_tip = tree.is_tip
    children = tree.children
    age = tree.age
    empty!(ages)
    empty!(stack)
    @inbounds is_tip[Int(node)] || push!(ages, age[Int(node)])
    @inbounds for c in children[Int(node)]
        push!(stack, c)
    end
    while !isempty(stack)
        n = pop!(stack)
        @inbounds if is_tip[Int(n)]
            continue
        else
            push!(ages, age[Int(n)])
            for c in children[Int(n)]
                push!(stack, c)
            end
        end
    end
    include_root && push!(ages, tree.age[Int(node)])
    sort!(ages; rev=true, scratch=scratch)
    return ages
end

# Collect the same internal ages as `_get_ages!` while counting tips in the
# same walk. The buffers belong to the caller and are cleared on every call.
function _ages_and_leaf_count!(ages::Vector{Float64}, stack::Vector{Int32},
                               tree::CompactTree, node::Int32;
                               scratch::Union{Nothing, Vector{Float64}}=nothing)
    empty!(ages)
    empty!(stack)
    push!(stack, node)
    count = 0
    while !isempty(stack)
        n = pop!(stack)
        @inbounds if tree.is_tip[Int(n)]
            count += 1
        else
            push!(ages, tree.age[Int(n)])
            for child in tree.children[Int(n)]
                push!(stack, child)
            end
        end
    end
    sort!(ages; rev=true, scratch=scratch)
    return count
end

"""
    is_binary(tree, node) -> Bool

Whether every internal node at or below `node` has exactly two children.
"""
function is_binary(tree::CompactTree, node::Int32)
    is_tip = tree.is_tip
    children = tree.children
    @inbounds is_tip[Int(node)] && return true
    @inbounds length(children[Int(node)]) == 2 || return false
    stack = Int32[]
    @inbounds for c in children[Int(node)]
        push!(stack, c)
    end
    while !isempty(stack)
        n = pop!(stack)
        @inbounds if !is_tip[Int(n)]
            length(children[Int(n)]) == 2 || return false
            for c in children[Int(n)]
                push!(stack, c)
            end
        end
    end
    return true
end

"""
    get_short_branches(tree, node; threshold=0.001) -> Vector{Int32}

Ids of edges below `node` whose length is at most `threshold`.
"""
function get_short_branches(tree::CompactTree, node::Int32; threshold::Float64=0.001)
    result = Int32[]
    children = tree.children
    edge_of_child = tree.edge_of_child
    edge_length = tree.edge_length
    stack = Int32[]
    @inbounds for c in children[Int(node)]
        push!(stack, c)
    end
    while !isempty(stack)
        n = pop!(stack)
        @inbounds begin
            e = edge_of_child[Int(n)]
            e != 0 && edge_length[Int(e)] <= threshold && push!(result, e)
            for c in children[Int(n)]
                push!(stack, c)
            end
        end
    end
    return result
end

"""
    get_age_intervals(tree, node) -> Union{Nothing, ClosedInterval{Float64}}

Union of the age intervals `[child.age, parent.age]` over unlocked edges below
`node`. Returns `nothing` when every edge is locked. Throws
`DisjointConstraintError` when the union is not a single continuous interval,
matching upstream `portion.Interval.atomic`.
"""
function get_age_intervals(tree::CompactTree, node::Int32)
    found, lo, hi = _age_bounds!(Tuple{Float64, Float64}[], Int32[], tree, node)
    return found ? ClosedInterval(lo, hi) : nothing
end

# Shared by `get_age_intervals` and `get_min_age`, using caller-owned buffers
# (`scratch` is optional sort workspace). Returns `(found, lo, hi)`; `found` is
# false when every edge is locked.
function _age_bounds!(ranges::Vector{Tuple{Float64, Float64}}, stack::Vector{Int32},
                      tree::CompactTree, node::Int32;
                      scratch::Union{Nothing, Vector{Tuple{Float64, Float64}}}=nothing)
    children = tree.children
    edge_of_child = tree.edge_of_child
    edge_locked = tree.edge_locked
    child_of_edge = tree.child_of_edge
    parent_of_edge = tree.parent_of_edge
    age = tree.age
    empty!(ranges)
    empty!(stack)
    @inbounds for c in children[Int(node)]
        push!(stack, c)
    end
    while !isempty(stack)
        n = pop!(stack)
        @inbounds begin
            e = edge_of_child[Int(n)]
            if e != 0 && !edge_locked[Int(e)]
                lo = age[Int(child_of_edge[Int(e)])]
                hi = age[Int(parent_of_edge[Int(e)])]
                lo <= hi && push!(ranges, (lo, hi))
            end
            for c in children[Int(n)]
                push!(stack, c)
            end
        end
    end
    isempty(ranges) && return (false, 0.0, 0.0)
    sort!(ranges; by=first, scratch=scratch)
    lo, hi = ranges[1]
    @inbounds for k in 2:length(ranges)
        l, h = ranges[k]
        l <= hi || throw(DisjointConstraintError(
            "Constraint on node $node implies disjoint age interval"))
        hi = max(hi, h)
    end
    return (true, lo, hi)
end

"""
    get_min_age(tree, node) -> Float64

Lower bound of the allowable graft ages in a clade, or 0 when the interval is
empty. Throws `DisjointConstraintError` for disjoint constraints.
"""
get_min_age(tree::CompactTree, node::Int32) =
    _get_min_age!(Tuple{Float64, Float64}[], Int32[], tree, node)

function _get_min_age!(ranges::Vector{Tuple{Float64, Float64}}, stack::Vector{Int32},
                       tree::CompactTree, node::Int32;
                       scratch::Union{Nothing, Vector{Tuple{Float64, Float64}}}=nothing)
    found, lo, _ = _age_bounds!(ranges, stack, tree, node; scratch=scratch)
    return found ? lo : 0.0
end

"""
    lock_clade!(tree, node; stem=false, locked=true)

Mark the edges below `node` as locked (or unlocked with `locked=false`), so
later grafts cannot attach there. With `stem=true`, also toggle `node`'s own
parent edge. This is the upstream `lock_clade` / `unlock_clade` pair.
"""
function lock_clade!(tree::CompactTree, node::Int32; stem::Bool=false, locked::Bool=true)
    children = tree.children
    edge_of_child = tree.edge_of_child
    edge_locked = tree.edge_locked
    stack = Int32[]
    @inbounds for c in children[Int(node)]
        push!(stack, c)
    end
    while !isempty(stack)
        n = pop!(stack)
        @inbounds begin
            e = edge_of_child[Int(n)]
            e != 0 && (edge_locked[Int(e)] = locked)
            for c in children[Int(n)]
                push!(stack, c)
            end
        end
    end
    if stem
        @inbounds begin
            e = edge_of_child[Int(node)]
            e != 0 && (edge_locked[Int(e)] = locked)
        end
    end
    return tree
end

"""
    unlock_clade!(tree, node; stem=false)

Clear the locked flags below `node`.
"""
unlock_clade!(tree::CompactTree, node::Int32; stem::Bool=false) =
    lock_clade!(tree, node; stem=stem, locked=false)

"""
    is_fully_locked(tree, node) -> Bool

Whether every edge below `node` is locked.
"""
function is_fully_locked(tree::CompactTree, node::Int32)
    children = tree.children
    edge_of_child = tree.edge_of_child
    edge_locked = tree.edge_locked
    stack = Int32[]
    @inbounds for c in children[Int(node)]
        push!(stack, c)
    end
    while !isempty(stack)
        n = pop!(stack)
        @inbounds begin
            e = edge_of_child[Int(n)]
            e != 0 && !edge_locked[Int(e)] && return false
            for c in children[Int(n)]
                push!(stack, c)
            end
        end
    end
    return true
end

"""
    graft!(tree, recipient, graft_age, leaf_label; stem=false, rng) -> Int32

Insert a new internal node at `graft_age` carrying one new leaf `leaf_label`,
on a randomly chosen eligible edge inside `recipient`'s subtree. An eligible
edge has `child.age <= graft_age <= parent.age` and is not locked; with
`stem=true` the clade's stem edge is also a candidate.

All CompactTree arrays (nodes, children, edges, `edge_locked`,
`edge_of_child`) are updated in place and derived indices are refreshed with
`recompute_index!`. Returns the (possibly new) crown of the clade: the graft
node itself when it was attached above `recipient`, otherwise `recipient`.
"""
function graft!(tree::CompactTree, recipient::Int32, graft_age::Float64,
                leaf_label::AbstractString; stem::Bool=false,
                rng::AbstractRNG=Random.default_rng(), creation_method::String="")
    return _graft!(tree, recipient, graft_age, leaf_label, Int32[], Int32[];
                   stem=stem, rng=rng, creation_method=creation_method)
end

# Upper endpoint of any unlocked edge strictly below node. Use actual edge
# endpoints: a node's own age need not bound its descendants' ages.
function _refresh_graft_upper!(upper::Vector{Float64}, tree::CompactTree, node::Int32)
    oldest = -Inf
    @inbounds for child in tree.children[node]
        edge = tree.edge_of_child[child]
        if edge != 0 && !tree.edge_locked[edge]
            endpoint = tree.age[tree.parent_of_edge[edge]]
            endpoint > oldest && (oldest = endpoint)
        end
        descendant_upper = upper[child]
        descendant_upper > oldest && (oldest = descendant_upper)
    end
    @inbounds upper[node] = oldest
    return nothing
end

function _build_graft_upper!(upper::Vector{Float64}, tree::CompactTree,
                             recipient::Int32, order::Vector{Int32})
    empty!(order)
    push!(order, recipient)
    i = 1
    while i <= length(order)
        append!(order, tree.children[order[i]])
        i += 1
    end
    for node in Iterators.reverse(order)
        _refresh_graft_upper!(upper, tree, node)
    end
    return nothing
end

function _graft!(tree::CompactTree, recipient::Int32, graft_age::Float64,
                 leaf_label::AbstractString, eligible::Vector{Int32}, stack::Vector{Int32};
                 stem::Bool=false, rng::AbstractRNG=Random.default_rng(),
                 creation_method::String="", upper::Union{Nothing, Vector{Float64}}=nothing)
    children = tree.children
    edge_of_child = tree.edge_of_child
    edge_locked = tree.edge_locked
    child_of_edge = tree.child_of_edge
    parent_of_edge = tree.parent_of_edge
    age = tree.age

    empty!(eligible)
    empty!(stack)
    @inbounds for c in children[Int(recipient)]
        push!(stack, c)
    end
    @inbounds while !isempty(stack)
        n = pop!(stack)
        e = edge_of_child[Int(n)]
        if e != 0 && !edge_locked[Int(e)]
            c = child_of_edge[Int(e)]
            p = parent_of_edge[Int(e)]
            age[Int(c)] <= graft_age <= age[Int(p)] && push!(eligible, e)
        end
        if upper === nothing || !(upper[n] < graft_age)
            for c in children[Int(n)]
                push!(stack, c)
            end
        end
    end
    stem_edge = edge_of_child[Int(recipient)]
    if stem && stem_edge != 0 && @inbounds(!edge_locked[Int(stem_edge)])
        @inbounds begin
            c = child_of_edge[Int(stem_edge)]
            p = parent_of_edge[Int(stem_edge)]
            age[Int(c)] <= graft_age <= age[Int(p)] && push!(eligible, stem_edge)
        end
    end
    isempty(eligible) && throw(ArgumentError(
        "could not place node at age $graft_age in clade $recipient"))

    chosen = rand(rng, eligible)
    focal = tree.child_of_edge[Int(chosen)]
    seed = tree.parent_of_edge[Int(chosen)]
    attached_above = stem && chosen == stem_edge

    g = Int32(tree.nnodes + 1)
    l = Int32(tree.nnodes + 2)
    seed_age = @inbounds tree.age[Int(seed)]
    push!(tree.parent_of_node, seed, g)
    push!(tree.children, Int32[l, focal], Int32[])
    push!(tree.is_tip, false, true)
    push!(tree.node_labels, "", String(leaf_label))
    push!(tree.node_creation_method, creation_method, creation_method)
    push!(tree.node_edge_length, seed_age - graft_age, graft_age)
    push!(tree.dist_from_root, 0.0, 0.0)
    push!(tree.age, graft_age, 0.0)
    push!(tree.edge_of_child, Int32(0), Int32(0))
    tree.nnodes += 2
    tree.ntips += 1

    # Rewire: focal moves from seed to the graft node.
    kids = tree.children[Int(seed)]
    deleteat!(kids, findfirst(==(focal), kids))
    push!(kids, g)
    tree.parent_of_node[Int(focal)] = g
    tree.node_edge_length[Int(focal)] = graft_age - tree.age[Int(focal)]

    tree.parent_of_edge[Int(chosen)] = g
    tree.edge_length[Int(chosen)] = graft_age - tree.age[Int(focal)]

    e1 = Int32(tree.nedges + 1)
    e2 = Int32(tree.nedges + 2)
    push!(tree.parent_of_edge, seed, g)
    push!(tree.child_of_edge, g, l)
    push!(tree.edge_length, seed_age - graft_age, graft_age)
    push!(tree.edge_locked, false, false)
    tree.edge_of_child[Int(g)] = e1
    tree.edge_of_child[Int(l)] = e2
    tree.nedges += 2

    _append_derived!(tree, Int(g), 2, Int(seed))
    if upper !== nothing
        upper[l] = -Inf
        _refresh_graft_upper!(upper, tree, g)
        # Stem grafts expand the indexed subtree to g. Its parent is outside
        # that subtree, and the stem itself is checked against live ages.
        if !attached_above
            while true
                _refresh_graft_upper!(upper, tree, seed)
                seed == recipient && break
                seed = tree.parent_of_node[seed]
            end
        end
    end
    return attached_above ? g : recipient
end

"""
    fill_new_taxa!(tree, node, species, times; stem=false, rng) -> Int32

Graft one new species per simulated branching time, pairing sorted species
with descending times (upstream `fill_new_taxa`). Returns the clade crown.
"""
function fill_new_taxa!(tree::CompactTree, node::Int32, species, times;
                         stem::Bool=false, rng::AbstractRNG=Random.default_rng())
    return _fill_new_taxa!(tree, node, species, times, Int32[], Int32[]; stem=stem, rng=rng)
end

function _fill_new_taxa!(tree::CompactTree, node::Int32, species, times,
                          eligible::Vector{Int32}, stack::Vector{Int32};
                          stem::Bool=false, rng::AbstractRNG=Random.default_rng(),
                          upper_buffer::Vector{Float64}=Float64[])
    spp = sort(String.(species))
    ts = sort(collect(Float64, times); rev=true)
    length(spp) == length(ts) || throw(ArgumentError(
        "species/times length mismatch: $(length(spp)) vs $(length(ts))"))
    # Small batches do not amortize the initial walk over the subtree.
    upper = if length(spp) >= 20
        resize!(upper_buffer, tree.nnodes + 2length(spp))
        _build_graft_upper!(upper_buffer, tree, node, stack)
        upper_buffer
    else
        nothing
    end
    for (sp, t) in zip(spp, ts)
        node = _graft!(tree, node, t, sp, eligible, stack;
                        stem=stem, rng=rng, creation_method="fill_new_taxa", upper=upper)
    end
    return node
end
