using Random

# ---------------------------------------------------------------------------
# Rate table
# ---------------------------------------------------------------------------

"""
    Rate

Birth rate, death rate, crown capture probability and the provenance string
estimated for one taxonomic rank. Mirrors upstream `Rates` value tuples.
"""
struct Rate
    birth::Float64
    death::Float64
    ccp::Float64
    source::String
end

"""
    Rates

Rate estimates keyed by taxon label. A `Dict` alone does not preserve insertion
order, but upstream writes `.rates.csv` in preorder of the taxonomy tree, so
`order` records the keys as they are inserted.

`Rates` supports `rates[taxon]` and `haskey(rates, taxon)`.
"""
mutable struct Rates
    by_taxon::Dict{String, Rate}
    order::Vector{String}
end
Rates() = Rates(Dict{String, Rate}(), String[])

Base.getindex(r::Rates, taxon::AbstractString) = r.by_taxon[String(taxon)]
Base.haskey(r::Rates, taxon::AbstractString) = haskey(r.by_taxon, String(taxon))
Base.length(r::Rates) = length(r.by_taxon)

"""
    record!(rates, taxon, rate) -> Rates

Store a rate estimate for `taxon`, remembering insertion order.
"""
function record!(r::Rates, taxon::AbstractString, rate::Rate)
    key = String(taxon)
    haskey(r.by_taxon, key) || push!(r.order, key)
    r.by_taxon[key] = rate
    return r
end

"""
    get_birth_death_rates(tree, node, sampfrac; yule=false, include_root=false)
        -> (birth, death)

Maximum-likelihood birth/death rates for the clade rooted at `node`, using its
internal branching times (upstream `get_birth_death_rates`). A Yule pure-birth
model forces the death rate to zero. `include_root=true` appends `node`'s own
age to the vector, which upstream uses when the clade is a singleton.

The `check` and `config` commands always pass `include_root=true`; the main
`run_precalcs` path uses the default.
"""
function get_birth_death_rates(tree::CompactTree, node::Int32, sampfrac::Float64;
                               yule::Bool=false, include_root::Bool=false)
    ages = get_ages(tree, node; include_root=include_root)
    isempty(ages) && throw(ArgumentError(
        "get_birth_death_rates: clade has no internal branching times"))
    return yule ? optim_yule(ages, sampfrac) : optim_bd(ages, sampfrac)
end

"""
    run_precalcs(taxonomy, backbone; min_ccp=0.8, yule=false,
                 cores=Threads.nthreads()) -> Rates

Estimate birth and death rates for every labelled taxonomic rank **before** any
species are added. The root of the backbone supplies default rates for ranks
whose parent was not sampled. Mirrors upstream `run_precalcs` + `process_node`.

Ranks too small or with a low crown capture probability inherit the parent's
rates and record why in `Rate.source`.

Whether a rank is estimated or inherits depends only on the trees, so the
estimates run first, at most `min(cores, Threads.nthreads())` at a time, and
the table is then assembled in taxonomy preorder. The result does not depend on
`cores` or the number of Julia threads.
"""
function run_precalcs(taxonomy::CompactTree, backbone::CompactTree;
                      min_ccp::Float64=0.8, yule::Bool=false,
                      cores::Integer=Threads.nthreads())
    cores >= 1 || throw(ArgumentError("cores must be >= 1"))
    backbone_tips = Set(backbone.tip_labels)
    all_possible_tips = Set(taxonomy.tip_labels)

    # Default rates: MRCA of the backbone tips that also occur in the taxonomy.
    shared = collect(intersect(backbone_tips, all_possible_tips))
    root_node = backbone.root
    if !isempty(shared)
        ids = Int32[]
        for s in shared
            id = tip_id(backbone, s)
            id === nothing || push!(ids, id)
        end
        isempty(ids) || (root_node = mrca(backbone, ids))
    end
    n_root_tips = length(get_leaf_ids(backbone, root_node))
    root_sampfrac = n_root_tips / max(length(all_possible_tips), 1)
    root_ages = get_ages(backbone, root_node)
    isempty(root_ages) && throw(ArgumentError(
        "get_birth_death_rates: clade has no internal branching times"))

    plans = _RankPlan[]
    for node in taxonomy.preorder
        node == taxonomy.root && continue
        taxonomy.is_tip[Int(node)] && continue
        plan = _plan_rank(taxonomy, backbone, backbone_tips, node, min_ccp)
        plan === nothing || push!(plans, plan)
    end

    # Task 1 is the backbone default; the rest are the estimated ranks.
    tasks = [(root_ages, root_sampfrac)]
    task_of = zeros(Int, length(plans))
    for (k, p) in enumerate(plans)
        isempty(p.reason) || continue
        push!(tasks, (p.ages, p.sampfrac))
        task_of[k] = length(tasks)
    end
    estimates = _estimate_all(tasks, yule, cores)

    rates = Rates()
    root_birth, root_death = estimates[1]
    for (k, p) in enumerate(plans)
        if isempty(p.reason)
            b, d = estimates[task_of[k]]
            record!(rates, p.taxon, Rate(b, d, p.ccp, "computed"))
            continue
        end
        parent_node = taxonomy.parent_of_node[Int(p.node)]
        parent_label = parent_node == 0 ? "" : taxonomy.node_labels[Int(parent_node)]
        if !isempty(parent_label) && haskey(rates, parent_label)
            pr = rates[parent_label]
            birth, death, parent = pr.birth, pr.death, parent_label
        else
            birth, death, parent = root_birth, root_death, "ROOT"
        end
        record!(rates, p.taxon,
                Rate(birth, death, p.ccp, "from $(written_name(parent)) ($(p.reason))"))
    end
    return rates
end

# What `run_precalcs` does with one labelled rank. `reason` is empty for a rank
# whose rates are estimated from `ages`; otherwise the rank inherits its
# parent's rates for that reason.
struct _RankPlan
    node::Int32
    taxon::String
    reason::String
    ccp::Float64
    ages::Vector{Float64}
    sampfrac::Float64
end

_inherit(node, taxon, reason, ccp=0.0) =
    _RankPlan(node, taxon, reason, ccp, Float64[], 0.0)

"""
    _plan_rank(taxonomy, backbone, backbone_tips, taxon_node, min_ccp)
        -> Union{_RankPlan, Nothing}

Decide from the trees alone whether one labelled internal taxonomy node is
estimated or skipped (unsampled / not monophyletic / too small / low crown
capture). Returns `nothing` for nodes that get no row.
"""
function _plan_rank(taxonomy::CompactTree, backbone::CompactTree,
                    backbone_tips::Set{String}, taxon_node::Int32, min_ccp::Float64)
    taxon = taxonomy.node_labels[Int(taxon_node)]
    isempty(taxon) && return nothing

    species = get_tip_labels(taxonomy, taxon_node)
    extant_species = intersect(species, backbone_tips)
    isempty(extant_species) && return _inherit(taxon_node, taxon, "unsampled")

    ids = Int32[]
    for s in extant_species
        id = tip_id(backbone, s)
        id === nothing || push!(ids, id)
    end
    isempty(ids) && return nothing
    mrca_node = mrca(backbone, ids)
    mrca_tips = get_tip_labels(backbone, mrca_node)
    issubset(mrca_tips, species) || return _inherit(taxon_node, taxon, "not monophyletic")

    extant = length(mrca_tips)
    total = length(species)
    extant > total && return _inherit(taxon_node, taxon, "extant exceeds total")
    ccp = crown_capture_probability(total, extant)
    for (cond, reason) in ((total == 1, "singleton"),
                           (total == 2, "cherry"),
                           (ccp < min_ccp, "crown capture probability"))
        cond && return _inherit(taxon_node, taxon, reason, ccp)
    end

    ages = get_ages(backbone, mrca_node)
    isempty(ages) && throw(ArgumentError(
        "get_birth_death_rates: clade has no internal branching times"))
    return _RankPlan(taxon_node, taxon, "", ccp, ages, extant / total)
end

# Run every `(ages, sampfrac)` estimate on the bounded scheduler. Larger age
# vectors are claimed first. A failure rethrows the error of the earliest task,
# which is the one a sequential run would have raised.
function _estimate_all(tasks::Vector{Tuple{Vector{Float64}, Float64}}, yule::Bool,
                       cores::Integer)
    n = length(tasks)
    results = Vector{Tuple{Float64, Float64}}(undef, n)
    errors = Vector{Any}(nothing, n)
    claim = sortperm([length(t[1]) for t in tasks]; rev=true)
    _run_replicates!(n, cores) do j
        i = claim[j]
        ages, sampfrac = tasks[i]
        try
            results[i] = yule ? optim_yule(ages, sampfrac) : optim_bd(ages, sampfrac)
        catch err
            errors[i] = err
        end
    end
    for err in errors
        err === nothing || throw(err)
    end
    return results
end

"""
    get_new_branching_times(rng, rates, backbone, backbone_node, taxonomy,
                            taxonomy_node; told=nothing, tyoung=0.0,
                            min_ccp=0.8, num_new_times=nothing) -> Vector{Float64}

Simulate the branching times needed to add species from one taxonomic rank.
When the crown capture probability is below `min_ccp` the upper bound is raised
to the parent node's age, so new species attach to the stem rather than the
crown. An explicit `rng` keeps results independent of global RNG state.
"""
function get_new_branching_times(rng::AbstractRNG, rates::Rates, backbone::CompactTree,
                                 backbone_node::Int32, taxonomy::CompactTree,
                                 taxonomy_node::Int32;
                                 told=nothing, tyoung::Float64=0.0,
                                 min_ccp::Float64=0.8, num_new_times=nothing)
    return _new_branching_times(_PlacementBuffers(), rng, rates, backbone, backbone_node,
                                taxonomy, taxonomy_node; told=told, tyoung=tyoung,
                                min_ccp=min_ccp, num_new_times=num_new_times)
end

# Work buffers for one `add_missing_taxa` run. Each run owns its buffers; they
# are never shared between tasks.
struct _PlacementBuffers
    stack::Vector{Int32}
    eligible::Vector{Int32}
    ages::Vector{Float64}
    ages_scratch::Vector{Float64}
    ranges::Vector{Tuple{Float64, Float64}}
    ranges_scratch::Vector{Tuple{Float64, Float64}}
    times::_TimesBuffers
end
_PlacementBuffers() = _PlacementBuffers(Int32[], Int32[], Float64[], Float64[],
                                        Tuple{Float64, Float64}[], Tuple{Float64, Float64}[],
                                        _TimesBuffers())

_min_age!(buf::_PlacementBuffers, tree::CompactTree, node::Int32) =
    _get_min_age!(buf.ranges, buf.stack, tree, node; scratch=buf.ranges_scratch)

function _new_branching_times(buf::_PlacementBuffers, rng::AbstractRNG, rates::Rates,
                              backbone::CompactTree, backbone_node::Int32,
                              taxonomy::CompactTree, taxonomy_node::Int32;
                              told=nothing, tyoung::Float64=0.0,
                              min_ccp::Float64=0.8, num_new_times=nothing)
    taxon = taxonomy.node_labels[Int(taxonomy_node)]
    rate = rates[taxon]
    birth, death, ccp = rate.birth, rate.death, rate.ccp

    if ccp < min_ccp
        parent = backbone.parent_of_node[Int(backbone_node)]
        told = parent == 0 ? backbone.age[Int(backbone_node)] : backbone.age[Int(parent)]
    end

    n_extant = _ages_and_leaf_count!(buf.ages, buf.stack, backbone, backbone_node;
                                      scratch=buf.ages_scratch)
    # When the caller provides the count, traversing the entire taxonomy
    # subtree to calculate it is unnecessary (notably for unsampled clades).
    missing = num_new_times === nothing ?
              _count_leaves(taxonomy, taxonomy_node, buf.stack) - n_extant :
              Int(num_new_times)
    ages = buf.ages

    if n_extant == 1 && told === nothing
        parent = backbone.parent_of_node[Int(backbone_node)]
        told = parent == 0 ? backbone.age[Int(backbone_node)] : backbone.age[Int(parent)]
    end
    if told === nothing
        told = isempty(ages) ? 0.0 : maximum(ages)
    end
    return _get_new_times!(buf.times, rng, ages, birth, death, missing, told, tyoung)
end

# ---------------------------------------------------------------------------
# Building and grafting a whole unsampled clade
# ---------------------------------------------------------------------------

"""
    _local_clade(rng, ages, species) -> (parent, node_age, label, children, crown)

Construct a random binary clade for `species` from simulated branching times,
as a small local tree (node 1 is the stem/graft node). `ages` is sorted
descending: `ages[1]` is the stem age, `ages[2]` the crown age and the rest are
successively younger internal nodes. Species are shuffled and attached as
zero-age leaves until every internal node has two children.

This is the Julia equivalent of upstream `create_clade`, expressed as plain
local arrays so it can be spliced into a `CompactTree` without constructing a
second, disconnected tree.
"""
function _local_clade(rng::AbstractRNG, ages::Vector{Float64}, species::Vector{String})
    n = length(species)
    parent = Int32[0]
    node_age = Float64[ages[1]]
    label = String[""]
    children = Vector{Int32}[Int32[]]
    crown = Int32(0)

    function add_node(p::Int32, a::Float64, lab::AbstractString)
        push!(parent, p)
        push!(node_age, a)
        push!(label, String(lab))
        push!(children, Int32[])
        id = Int32(length(parent))
        push!(children[Int(p)], id)
        return id
    end

    if n == 1
        add_node(Int32(1), 0.0, species[1])
    else
        crown = add_node(Int32(1), ages[2], "")
        for a in ages[3:end]
            valid = Int32[]
            for i in 2:length(parent)
                if length(children[i]) < 2 && node_age[i] > a
                    push!(valid, Int32(i))
                end
            end
            isempty(valid) && throw(ArgumentError(
                "create_clade: no eligible internal node for age $a"))
            add_node(rand(rng, valid), a, "")
        end

        pool = copy(species)
        Random.shuffle!(rng, pool)
        # Preorder over the internal nodes present before leaves are attached.
        order = Int32[]
        stack = Int32[1]
        while !isempty(stack)
            x = pop!(stack)
            push!(order, x)
            for c in Iterators.reverse(children[Int(x)])
                push!(stack, c)
            end
        end
        for i in order
            i == 1 && continue
            node_age[Int(i)] > 0 || continue
            while length(children[Int(i)]) < 2 && !isempty(pool)
                add_node(i, 0.0, pop!(pool))
            end
        end
    end
    return parent, node_age, label, children, crown
end

"""
    graft_clade!(tree, recipient, times, species; stem=false, rng) -> Int32

Build a new monophyletic clade for `species` from `times` and graft it into
`recipient`'s subtree **in place**, maintaining every `CompactTree` invariant.

An eligible edge satisfies `child.age <= graft_age <= parent.age`, is not
locked, and (with `stem=true`) may be the clade's stem edge. The graft node
becomes a child of the chosen edge's parent; the detached focal node is
reattached below it, and the rest of the clade is appended with edge lengths
derived from the simulated ages. Edges below the new clade's crown are locked,
mirroring upstream `create_clade` + `graft_node`.

Returns the (possibly new) crown of the clade: the graft node itself when it
was attached above `recipient`, otherwise `recipient`.
"""
function graft_clade!(tree::CompactTree, recipient::Int32, times, species;
                      stem::Bool=false, rng::AbstractRNG=Random.default_rng())
    spp = sort(String.(species))
    ages = sort(collect(Float64, times); rev=true)
    n = length(spp)
    length(ages) == n || throw(ArgumentError(
        "times/species length mismatch: $(length(ages)) vs $n"))
    n >= 1 || throw(ArgumentError("cannot build an empty clade"))
    graft_age = ages[1]

    # Locate an eligible edge at the graft age (same rule and order as graft!).
    children_main = tree.children
    edge_of_child = tree.edge_of_child
    edge_locked = tree.edge_locked
    child_of_edge = tree.child_of_edge
    parent_of_edge = tree.parent_of_edge
    age_main = tree.age
    eligible = Int32[]
    scan = Int32[]
    @inbounds for c in children_main[Int(recipient)]
        push!(scan, c)
    end
    @inbounds while !isempty(scan)
        desc = pop!(scan)
        e = edge_of_child[Int(desc)]
        if e != 0 && !edge_locked[Int(e)]
            lo = age_main[Int(child_of_edge[Int(e)])]
            hi = age_main[Int(parent_of_edge[Int(e)])]
            lo <= graft_age <= hi && push!(eligible, e)
        end
        for c in children_main[Int(desc)]
            push!(scan, c)
        end
    end
    stem_edge = edge_of_child[Int(recipient)]
    if stem && stem_edge != 0 && @inbounds(!edge_locked[Int(stem_edge)])
        @inbounds begin
            lo = age_main[Int(child_of_edge[Int(stem_edge)])]
            hi = age_main[Int(parent_of_edge[Int(stem_edge)])]
            lo <= graft_age <= hi && push!(eligible, stem_edge)
        end
    end
    isempty(eligible) && throw(ArgumentError(
        "could not place clade at age $graft_age in node $recipient"))
    chosen = rand(rng, eligible)
    focal = tree.child_of_edge[Int(chosen)]
    seed = tree.parent_of_edge[Int(chosen)]
    seed_age = tree.age[Int(seed)]
    focal_age = tree.age[Int(focal)]
    attached_above = stem && chosen == stem_edge

    parent, node_age, label, children, crown = _local_clade(rng, ages, spp)
    m = length(parent)

    # Which local edges are locked: those whose parent is the crown or below it.
    in_crown = falses(m)
    if crown != 0
        stack = Int32[crown]
        @inbounds while !isempty(stack)
            x = pop!(stack)
            in_crown[Int(x)] = true
            for c in children[Int(x)]
                push!(stack, c)
            end
        end
    end
    local_locked = falses(m)
    @inbounds for i in 2:m
        local_locked[i] = in_crown[Int(parent[i])]
    end

    # Map every local node to a fresh main-tree node id, then append them all.
    first_new_node = tree.nnodes + 1
    main = Vector{Int32}(undef, m)
    for i in 1:m
        main[i] = Int32(tree.nnodes + i)
    end
    g = main[1]

    for i in 1:m
        if i == 1
            pn = seed
            ch = Int32[main[c] for c in children[1]]
            push!(ch, focal)
            bl = seed_age - graft_age
            lab = ""
            tip = false
            elocked = false
        else
            pn = main[Int(parent[i])]
            ch = Int32[main[c] for c in children[Int(i)]]
            bl = node_age[Int(parent[i])] - node_age[i]
            lab = label[i]
            tip = isempty(ch)
            elocked = local_locked[i]
        end
        bl >= 0 || throw(ArgumentError("negative branch length while grafting clade"))
        push!(tree.parent_of_node, pn)
        push!(tree.children, ch)
        push!(tree.is_tip, tip)
        push!(tree.node_labels, lab)
        push!(tree.node_creation_method, "create_clade")
        push!(tree.node_edge_length, bl)
        push!(tree.dist_from_root, 0.0)
        push!(tree.age, 0.0)
        push!(tree.edge_of_child, Int32(0))
        eid = Int32(tree.nedges + 1)
        push!(tree.parent_of_edge, pn)
        push!(tree.child_of_edge, main[i])
        push!(tree.edge_length, bl)
        push!(tree.edge_locked, elocked)
        tree.edge_of_child[Int(main[i])] = eid
        tree.nedges += 1
    end
    tree.nnodes += m
    tree.ntips += n

    # Detach the focal node from the seed and reattach it below the graft node.
    kids = tree.children[Int(seed)]
    deleteat!(kids, findfirst(==(focal), kids))
    push!(kids, g)
    tree.parent_of_node[Int(focal)] = g
    tree.node_edge_length[Int(focal)] = graft_age - focal_age
    tree.parent_of_edge[Int(chosen)] = g
    tree.child_of_edge[Int(chosen)] = focal
    tree.edge_length[Int(chosen)] = graft_age - focal_age
    tree.edge_of_child[Int(focal)] = chosen

    _append_derived!(tree, Int(g), m, Int(seed))
    return attached_above ? g : recipient
end

"""
    ladderize!(tree; ascending=true) -> CompactTree

Reorder children by the number of tips they subtend, so generated trees have a
stable, human-readable shape. Cosmetic only; mirrors DendroPy `ladderize`.
"""
function ladderize!(tree::CompactTree; ascending::Bool=true)
    # Grafts leave the traversal orders stale; rebuild them before counting.
    tree.traversal_dirty && recompute_index!(tree; update_tip_index=false)
    counts = zeros(Int, tree.nnodes)
    is_tip = tree.is_tip
    children = tree.children
    @inbounds for node in tree.postorder
        i = Int(node)
        if is_tip[i]
            counts[i] = 1
        else
            s = 0
            for c in children[i]
                s += counts[Int(c)]
            end
            counts[i] = s
        end
    end
    @inbounds for i in 1:tree.nnodes
        kids = children[i]
        length(kids) > 1 &&
            sort!(kids; by=c -> counts[Int(c)], rev=!ascending, alg=MergeSort)
    end
    # Labels never change while ladderizing, and the tip index is maintained
    # incrementally by grafts, so only the traversal orders need refreshing.
    recompute_index!(tree; update_tip_index=false)
    return tree
end

# The full reporting layer (PlacementReport, replicate aggregation, CSV
# writers, summaries and warnings) lives in report.jl, included before this
# file so that add_missing_taxa can accept a PlacementReport.

# ---------------------------------------------------------------------------
# Main placement loop
# ---------------------------------------------------------------------------

"""
    add_missing_taxa(tree, taxonomy, rates, min_ccp, report; rng) -> CompactTree

Add every species in `taxonomy` that is missing from `tree`, mutating it in
place. Pass a `deepcopy` of the backbone to keep the original.

Internal taxonomy ranks are visited in postorder. Ranks with no sampled
species are queued as full clades and generated at the lowest rank that does
have sampled, monophyletic descendants; the remaining species are "sprayed" one
by one onto eligible edges. Clades are locked once filled. Mirrors upstream
`add_missing_taxa`.
"""
function add_missing_taxa(tree::CompactTree, taxonomy::CompactTree, rates::Rates,
                          min_ccp::Float64, report::PlacementReport;
                          rng::AbstractRNG=Random.default_rng())
    taxon_order = unique(vcat(taxonomy.tip_labels, tree.taxon_order, tree.tip_labels))
    return _add_missing_taxa!(tree, taxonomy, _TaxonomyIndex(taxonomy), taxon_order,
                              rates, min_ccp, report, rng)
end

# Taxonomy data that does not change between replicates. Built once by
# `make_replicates` and only read afterwards, so tasks can share it.
struct _TaxonomyIndex
    label_to_node::Dict{String, Int32}
    # Tip labels below each labelled internal node (`get_tip_labels`); empty
    # for other nodes.
    species::Vector{Set{String}}
    # Sorted, unique labels of the labelled internal nodes strictly below each
    # labelled internal node.
    descendant_labels::Vector{Vector{String}}
end

function _TaxonomyIndex(taxonomy::CompactTree)
    n = taxonomy.nnodes
    label_to_node = Dict{String, Int32}()
    for node in 1:n
        taxonomy.is_tip[node] && continue
        lab = taxonomy.node_labels[node]
        isempty(lab) && continue
        haskey(label_to_node, lab) || (label_to_node[lab] = Int32(node))
    end
    no_species = Set{String}()
    no_labels = String[]
    species = fill(no_species, n)
    descendant_labels = fill(no_labels, n)
    for node in 1:n
        (taxonomy.is_tip[node] || isempty(taxonomy.node_labels[node])) && continue
        id = Int32(node)
        species[node] = get_tip_labels(taxonomy, id)
        labels = String[taxonomy.node_labels[Int(d)] for d in descendant_nodes(taxonomy, id)
                        if !taxonomy.is_tip[Int(d)] && !isempty(taxonomy.node_labels[Int(d)])]
        isempty(labels) || (descendant_labels[node] = unique!(sort!(labels)))
    end
    return _TaxonomyIndex(label_to_node, species, descendant_labels)
end

function _add_missing_taxa!(tree::CompactTree, taxonomy::CompactTree, index::_TaxonomyIndex,
                            taxon_order::Vector{String}, rates::Rates, min_ccp::Float64,
                            report::PlacementReport, rng::AbstractRNG)
    tree.taxon_order = taxon_order
    tree_tips = Set(tree.tip_labels)
    full_clades = Set{String}()
    buf = _PlacementBuffers()
    graft_upper = Float64[]
    label_to_node = index.label_to_node
    initially_binary = is_binary(tree, tree.root)

    # Each added species adds two nodes and two edges; reserve them up front.
    # Capacity only: contents and later results are unchanged.
    n_new = count(s -> !(s in tree_tips), taxonomy.tip_labels)
    nodes = length(tree.parent_of_node) + 2n_new
    edges = length(tree.parent_of_edge) + 2n_new
    for v in (tree.parent_of_node, tree.children, tree.is_tip, tree.node_labels,
              tree.node_creation_method, tree.node_edge_length, tree.dist_from_root,
              tree.age, tree.edge_of_child)
        sizehint!(v, nodes)
    end
    for v in (tree.parent_of_edge, tree.child_of_edge, tree.edge_length, tree.edge_locked)
        sizehint!(v, edges)
    end
    sizehint!(tree.tip_ids, length(tree.tip_ids) + n_new)
    sizehint!(tree.tip_labels, length(tree.tip_labels) + n_new)

    for taxon_node in taxonomy.postorder_internal
        taxon_node == taxonomy.root && continue
        taxon = taxonomy.node_labels[Int(taxon_node)]
        isempty(taxon) && continue

        species = index.species[Int(taxon_node)]
        extant_species = intersect(species, tree_tips)
        ccp = rates[taxon].ccp

        # Only ranks already queued as full clades can match; descendant
        # labels are already sorted and unique.
        clades_to_generate = if isempty(full_clades)
            String[]
        else
            String[c for c in index.descendant_labels[Int(taxon_node)] if c in full_clades]
        end

        if isempty(extant_species)
            push!(full_clades, taxon)
            continue
        end

        node = get_monophyletic_node(tree, extant_species)
        if node === nothing
            ids = Int32[]
            for s in extant_species
                id = tip_id(tree, s)
                id === nothing || push!(ids, id)
            end
            mrca_node = isempty(ids) ? tree.root : mrca(tree, ids)
            taxon_not_monophyletic!(report, taxon,
                                    get_tip_labels(tree, mrca_node), species)
            continue
        end

        if extant_species == species || issubset(species, tree_tips)
            lock_clade!(tree, node)
            continue
        end

        clade_ranks = [(c, _node_depth(taxonomy, label_to_node[c]))
                       for c in clades_to_generate]
        Random.shuffle!(rng, clade_ranks)
        sort!(clade_ranks; by=x -> x[2], rev=true, alg=MergeSort)

        for (clade, _) in clade_ranks
            full_node = label_to_node[clade]
            full_node_species = index.species[Int(full_node)]
            if issubset(full_node_species, tree_tips)
                delete!(full_clades, clade)
                continue
            end

            times = _new_branching_times(buf, rng, rates, tree, node, taxonomy, taxon_node;
                                         tyoung=0.0, min_ccp=min_ccp,
                                         num_new_times=length(full_node_species))
            parent = tree.parent_of_node[Int(node)]
            parent_age = parent == 0 ? tree.age[Int(node)] : tree.age[Int(parent)]
            if is_fully_locked(tree, node)
                times2 = _new_branching_times(buf, rng, rates, tree, node, taxonomy, taxon_node;
                                              min_ccp=min_ccp, told=parent_age,
                                              tyoung=tree.age[Int(node)], num_new_times=1)
                sort!(times)
                pop!(times)                 # drop the oldest
                push!(times, times2[1])
            else
                min_age = _min_age!(buf, tree, node)
                if min_age > 0 && maximum(times) < min_age
                    times2 = _new_branching_times(buf, rng, rates, tree, node, taxonomy,
                                                  taxon_node; tyoung=min_age,
                                                  min_ccp=min_ccp, num_new_times=1)
                    sort!(times)
                    pop!(times)
                    push!(times, times2[1])
                end
            end

            stem = is_fully_locked(tree, node) || ccp < min_ccp
            first_new = tree.nnodes + 1
            node = graft_clade!(tree, node, times, full_node_species; stem=stem, rng=rng)
            placed!(report, full_node_species, taxon; new_clade=clade)
            union!(tree_tips, full_node_species)
            delete!(full_clades, clade)
            # Splitting an edge preserves the child counts of existing nodes.
            binary = if initially_binary
                all(i -> tree.is_tip[i] || length(tree.children[i]) == 2, first_new:tree.nnodes)
            else
                is_binary(tree, node)
            end
            binary || throw(ArgumentError("Tree is not binary!"))
        end

        # The loop never reads `extant_species`, so recompute it once here
        # rather than after every generated clade.
        extant_species = intersect(species, tree_tips)

        if extant_species == species
            lock_clade!(tree, node)
            continue
        end
        if length(extant_species) == length(species)
            throw(ArgumentError("$taxon: enough species are present but mismatched"))
        end

        # Taxon spray: add the remaining species one at a time.
        node = get_monophyletic_node(tree, extant_species)
        node === nothing && throw(ArgumentError(
            "$taxon is no longer monophyletic after adding clades"))
        times = _new_branching_times(buf, rng, rates, tree, node, taxonomy, taxon_node;
                                     tyoung=_min_age!(buf, tree, node),
                                     min_ccp=min_ccp)
        new_species = String[s for s in species if !(s in tree_tips)]
        sort!(new_species)
        node = _fill_new_taxa!(tree, node, new_species, times, buf.eligible, buf.stack;
                               stem=ccp < min_ccp, rng=rng, upper_buffer=graft_upper)
        placed!(report, new_species, taxon)
        union!(tree_tips, species)
        lock_clade!(tree, node)
        initially_binary || is_binary(tree, node) || throw(ArgumentError("Tree is not binary!"))
    end

    is_binary(tree, tree.root) || throw(ArgumentError("Tree is not binary!"))
    # Grafts left the traversal orders stale; hand back a fully refreshed tree.
    tree.traversal_dirty && recompute_index!(tree; update_tip_index=false)
    return tree
end

"""
    make_replicate(backbone, taxonomy, rates, min_ccp, seed)
        -> (CompactTree, PlacementReport)

Produce one completed tree from a `deepcopy` of `backbone`, using an RNG seeded
by `seed` so the result depends only on its arguments. The backbone is not
modified. For several trees use `make_replicates`, which derives an independent
seed per replicate.
"""
function make_replicate(backbone::CompactTree, taxonomy::CompactTree, rates::Rates,
                        min_ccp::Float64, seed::Integer)
    return _make_replicate(_ReplicateShared(backbone, taxonomy), backbone, taxonomy,
                           rates, min_ccp, seed)
end

# Replicate-invariant inputs, built once per `make_replicates` call and only
# read by the workers. Mutable pieces are copied for each replicate.
struct _ReplicateShared
    index::_TaxonomyIndex
    taxon_order::Vector{String}
    report::PlacementReport
end

function _ReplicateShared(backbone::CompactTree, taxonomy::CompactTree)
    # Tip labels in node order, exactly as `recompute_index!` lists them on
    # the replicate's copy of the backbone.
    tips = String[backbone.node_labels[i] for i in 1:backbone.nnodes if backbone.is_tip[i]]
    taxon_order = unique(vcat(taxonomy.tip_labels, backbone.taxon_order, tips))
    return _ReplicateShared(_TaxonomyIndex(taxonomy), taxon_order,
                            PlacementReport(taxonomy, backbone.tip_labels))
end

function _make_replicate(shared::_ReplicateShared, backbone::CompactTree,
                         taxonomy::CompactTree, rates::Rates, min_ccp::Float64,
                         seed::Integer)
    rng = MersenneTwister(seed)
    tree = deepcopy(backbone)
    recompute_index!(tree)
    report = _empty_copy(shared.report)
    _add_missing_taxa!(tree, taxonomy, shared.index, copy(shared.taxon_order), rates,
                       min_ccp, report, rng)
    ladderize!(tree)
    return tree, report
end

"""
    replicate_seed(seed, i) -> UInt32

Deterministic seed for replicate `i` (0-based) derived from `(seed, i)` by
splitmix64 mixing: a golden-ratio increment separates the streams and the
standard finalizer spreads the bits. This deliberately does **not** reproduce
NumPy's `SeedSequence` (plan §6.2/§9): the behavioural requirement is only that
each replicate receives an independent, reproducible seed that depends solely on
`(seed, i)`, not on call order, thread count or scheduling.
"""
function replicate_seed(seed::Integer, i::Integer)
    x = (reinterpret(UInt64, Int64(seed)) ⊻ 0x9e3779b97f4a7c15) +
        reinterpret(UInt64, Int64(i)) * 0x9e3779b97f4a7c15
    z = x
    z = (z ⊻ (z >> 30)) * 0xbf58476d1ce4e5b9
    z = (z ⊻ (z >> 27)) * 0x94d049bb133111eb
    z = z ⊻ (z >> 31)
    return UInt32(z & 0xffffffff)
end

# Each worker claims one index at a time. No producer task or bounded channel
# is needed, so an exception in a worker cannot strand a blocked producer.
function _run_replicates!(work, replicates::Integer, cores::Integer)
    replicates >= 1 || throw(ArgumentError("replicates must be >= 1"))
    cores >= 1 || throw(ArgumentError("cores must be >= 1"))
    nworkers = min(cores, Threads.nthreads(), replicates)
    next_index = Threads.Atomic{Int}(1)
    if nworkers == 1
        _claim_and_run(work, next_index, replicates)
    else
        @sync for _ in 1:nworkers
            Threads.@spawn _claim_and_run(work, next_index, replicates)
        end
    end
    return nothing
end

# The worker loop is a named function rather than the spawned closure, so the
# single-threaded path compiles it too and the package image (built on one
# thread) covers the threaded path as well.
function _claim_and_run(work, next_index::Threads.Atomic{Int}, n::Integer)
    while true
        i = Threads.atomic_add!(next_index, 1)
        i > n && break
        work(i)
    end
    return nothing
end

"""
    make_replicates(backbone, taxonomy, rates, min_ccp, seed, replicates;
                    cores=Threads.nthreads())
        -> (Vector{CompactTree}, Vector{PlacementReport})

Produce `replicates` completed trees, in replicate order (upstream
`make_replicates`). Replicate `i` (0-based) is seeded with
`replicate_seed(seed, i)`, so the trees depend only on `(seed, i)` — never on
`cores`, the number of Julia threads, or scheduling; results are written into
preallocated vectors in submission order.

At most `min(cores, Threads.nthreads(), replicates)` replicates run concurrently.
Julia's thread pool is shared with other tasks; this does not reserve cores.
The process-wide BLAS thread setting is not changed. Applications can set it
to one when appropriate to avoid nested parallelism.
"""
function make_replicates(backbone::CompactTree, taxonomy::CompactTree, rates::Rates,
                         min_ccp::Float64, seed::Integer, replicates::Integer;
                         cores::Integer=Threads.nthreads())
    replicates >= 1 || throw(ArgumentError("replicates must be >= 1"))
    cores >= 1 || throw(ArgumentError("cores must be >= 1"))
    trees = Vector{CompactTree}(undef, replicates)
    reports = Vector{PlacementReport}(undef, replicates)
    shared = _ReplicateShared(backbone, taxonomy)
    work = i -> _make_replicate(shared, backbone, taxonomy, rates, min_ccp,
                                replicate_seed(seed, i - 1))
    _run_replicates!(replicates, cores) do i
        trees[i], reports[i] = work(i)
    end
    return trees, reports
end
