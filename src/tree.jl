using Random
using IntervalSets

"""
    DisjointConstraintError

Raised when the unlocked edges of a clade imply a disjoint set of valid graft
ages. Mirrors upstream `tact.exceptions.DisjointConstraintError`.
"""
struct DisjointConstraintError <: Exception
    msg::String
end
Base.showerror(io::IO, e::DisjointConstraintError) = print(io, e.msg)

"""
    descendant_nodes(tree, node; include_self=false) -> Vector{Int32}

All nodes strictly below `node` (optionally including `node` itself), in
preorder. Used by graft/lock operations, which walk the edges of a subtree.
"""
function descendant_nodes(tree::CompactTree, node::Int32; include_self::Bool=false)
    result = Int32[]
    stack = copy(tree.children[Int(node)])
    while !isempty(stack)
        n = pop!(stack)
        push!(result, n)
        append!(stack, tree.children[Int(n)])
    end
    include_self && pushfirst!(result, node)
    return result
end

"""
    get_leaf_ids(tree, node) -> Vector{Int32}

Tip node ids below `node` (including `node` when it is itself a tip).
"""
get_leaf_ids(tree::CompactTree, node::Int32) =
    [d for d in descendant_nodes(tree, node; include_self=true) if tree.is_tip[Int(d)]]

"""
    get_tip_labels(tree, node) -> Set{String}

Tip labels below `node`.
"""
get_tip_labels(tree::CompactTree, node::Int32) =
    Set(tree.node_labels[Int(i)] for i in get_leaf_ids(tree, node))

"""
    mrca(tree, tip_ids) -> Int32

Deepest common ancestor of a set of tip ids, found by intersecting their
root paths. Replaces DendroPy's `mrca(leafset_bitmask=...)`.
"""
function mrca(tree::CompactTree, tip_ids)
    isempty(tip_ids) && throw(ArgumentError("mrca: empty tip set"))
    path = Int32[]
    n = Int32(first(tip_ids))
    while n != 0
        push!(path, n)
        n = tree.parent_of_node[Int(n)]
    end
    common = Set(path)
    for id in Iterators.drop(tip_ids, 1)
        seen = Set{Int32}()
        n = Int32(id)
        while n != 0
            push!(seen, n)
            n = tree.parent_of_node[Int(n)]
        end
        intersect!(common, seen)
    end
    for n in path
        n in common && return n
    end
    return tree.root
end

"""
    is_monophyletic(tree, node, labels) -> Bool

Whether every tip below `node` is contained in `labels`.
"""
function is_monophyletic(tree::CompactTree, node::Int32, labels)
    target = Set(String.(labels))
    return issubset(get_tip_labels(tree, node), target)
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
    for d in descendant_nodes(tree, node; include_self=true)
        tree.is_tip[Int(d)] || push!(ages, tree.age[Int(d)])
    end
    include_root && push!(ages, tree.age[Int(node)])
    sort!(ages; rev=true)
    return ages
end

"""
    is_binary(tree, node) -> Bool

Whether every internal node at or below `node` has exactly two children.
"""
function is_binary(tree::CompactTree, node::Int32)
    for d in descendant_nodes(tree, node; include_self=true)
        tree.is_tip[Int(d)] && continue
        length(tree.children[Int(d)]) == 2 || return false
    end
    return true
end

"""
    get_short_branches(tree, node; threshold=0.001) -> Vector{Int32}

Ids of edges below `node` whose length is at most `threshold`.
"""
function get_short_branches(tree::CompactTree, node::Int32; threshold::Float64=0.001)
    result = Int32[]
    for d in descendant_nodes(tree, node)
        e = tree.edge_of_child[Int(d)]
        e == 0 && continue
        tree.edge_length[Int(e)] <= threshold && push!(result, e)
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
    ranges = Tuple{Float64, Float64}[]
    for d in descendant_nodes(tree, node)
        e = tree.edge_of_child[Int(d)]
        e == 0 && continue
        tree.edge_locked[Int(e)] && continue
        c = tree.child_of_edge[Int(e)]
        p = tree.parent_of_edge[Int(e)]
        lo, hi = tree.age[Int(c)], tree.age[Int(p)]
        lo <= hi && push!(ranges, (lo, hi))
    end
    isempty(ranges) && return nothing
    sort!(ranges; by=first)
    lo, hi = ranges[1]
    for (l, h) in Iterators.drop(ranges, 1)
        l <= hi || throw(DisjointConstraintError(
            "Constraint on node $node implies disjoint age interval"))
        hi = max(hi, h)
    end
    return ClosedInterval(lo, hi)
end

"""
    get_min_age(tree, node) -> Float64

Lower bound of the allowable graft ages in a clade, or 0 when the interval is
empty. Throws `DisjointConstraintError` for disjoint constraints.
"""
function get_min_age(tree::CompactTree, node::Int32)
    iv = get_age_intervals(tree, node)
    return iv === nothing ? 0.0 : leftendpoint(iv)
end

"""
    lock_clade!(tree, node; stem=false, locked=true)

Mark the edges below `node` as locked (or unlocked with `locked=false`), so
later grafts cannot attach there. With `stem=true`, also toggle `node`'s own
parent edge. This is the upstream `lock_clade` / `unlock_clade` pair.
"""
function lock_clade!(tree::CompactTree, node::Int32; stem::Bool=false, locked::Bool=true)
    for d in descendant_nodes(tree, node)
        e = tree.edge_of_child[Int(d)]
        e == 0 || (tree.edge_locked[Int(e)] = locked)
    end
    if stem
        e = tree.edge_of_child[Int(node)]
        e == 0 || (tree.edge_locked[Int(e)] = locked)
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
    for d in descendant_nodes(tree, node)
        e = tree.edge_of_child[Int(d)]
        e == 0 && continue
        tree.edge_locked[Int(e)] || return false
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
    candidates = Int32[]
    for d in descendant_nodes(tree, recipient)
        e = tree.edge_of_child[Int(d)]
        e == 0 || push!(candidates, e)
    end
    stem_edge = tree.edge_of_child[Int(recipient)]
    if stem && stem_edge != 0
        push!(candidates, stem_edge)
    end

    eligible = Int32[]
    for e in candidates
        tree.edge_locked[Int(e)] && continue
        c = tree.child_of_edge[Int(e)]
        p = tree.parent_of_edge[Int(e)]
        if tree.age[Int(c)] <= graft_age <= tree.age[Int(p)]
            push!(eligible, e)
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
    push!(tree.parent_of_node, seed, g)
    push!(tree.children, Int32[l, focal], Int32[])
    push!(tree.is_tip, false, true)
    push!(tree.node_labels, "", String(leaf_label))
    push!(tree.node_creation_method, creation_method, creation_method)
    push!(tree.node_edge_length, tree.age[Int(seed)] - graft_age, graft_age)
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
    push!(tree.edge_length, tree.age[Int(seed)] - graft_age, graft_age)
    push!(tree.edge_locked, false, false)
    tree.edge_of_child[Int(g)] = e1
    tree.edge_of_child[Int(l)] = e2
    tree.nedges += 2

    recompute_index!(tree; update_tip_index=false)
    tree.tipname_to_id[name_key(leaf_label)] = l
    return attached_above ? g : recipient
end

"""
    fill_new_taxa!(tree, node, species, times; stem=false, rng) -> Int32

Graft one new species per simulated branching time, pairing sorted species
with descending times (upstream `fill_new_taxa`). Returns the clade crown.
"""
function fill_new_taxa!(tree::CompactTree, node::Int32, species, times;
                        stem::Bool=false, rng::AbstractRNG=Random.default_rng())
    spp = sort(String.(species))
    ts = sort(collect(Float64, times); rev=true)
    length(spp) == length(ts) || throw(ArgumentError(
        "species/times length mismatch: $(length(spp)) vs $(length(ts))"))
    for (sp, t) in zip(spp, ts)
        node = graft!(tree, node, t, sp; stem=stem, rng=rng, creation_method="fill_new_taxa")
    end
    return node
end
