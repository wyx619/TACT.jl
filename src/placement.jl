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
    get_birth_death_rates(tree, node, sampfrac; yule=false) -> (birth, death)

Maximum-likelihood birth/death rates for the clade rooted at `node`, using its
internal branching times (upstream `get_birth_death_rates`). A Yule pure-birth
model forces the death rate to zero.
"""
function get_birth_death_rates(tree::CompactTree, node::Int32, sampfrac::Float64;
                               yule::Bool=false)
    ages = get_ages(tree, node)
    isempty(ages) && throw(ArgumentError(
        "get_birth_death_rates: clade has no internal branching times"))
    return yule ? optim_yule(ages, sampfrac) : optim_bd(ages, sampfrac)
end

"""
    run_precalcs(taxonomy, backbone; min_ccp=0.8, yule=false) -> Rates

Estimate birth and death rates for every labelled taxonomic rank **before** any
species are added. The root of the backbone supplies default rates for ranks
whose parent was not sampled. Mirrors upstream `run_precalcs` + `process_node`.

Ranks too small or with a low crown capture probability inherit the parent's
rates and record why in `Rate.source`.
"""
function run_precalcs(taxonomy::CompactTree, backbone::CompactTree;
                      min_ccp::Float64=0.8, yule::Bool=false)
    rates = Rates()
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
    root_birth, root_death = get_birth_death_rates(backbone, root_node, root_sampfrac;
                                                   yule=yule)

    for node in taxonomy.preorder
        node == taxonomy.root && continue
        taxonomy.is_tip[Int(node)] && continue
        _process_node!(rates, taxonomy, backbone, backbone_tips, node,
                       min_ccp, root_birth, root_death; yule=yule)
    end
    return rates
end

"""
    _process_node!(rates, taxonomy, backbone, backbone_tips, taxon_node, ...)

Estimate the rates for one labelled internal taxonomy node. A rank is skipped
(unsampled / not monophyletic / too small / low crown capture) by recording the
parent's rates together with an explanatory `source` string.
"""
function _process_node!(rates::Rates, taxonomy::CompactTree, backbone::CompactTree,
                        backbone_tips::Set{String}, taxon_node::Int32,
                        min_ccp::Float64, default_birth::Float64, default_death::Float64;
                        yule::Bool=false)
    taxon = taxonomy.node_labels[Int(taxon_node)]
    isempty(taxon) && return rates

    parent_node = taxonomy.parent_of_node[Int(taxon_node)]
    parent_label = parent_node == 0 ? "" : taxonomy.node_labels[Int(parent_node)]
    if !isempty(parent_label) && haskey(rates, parent_label)
        pr = rates[parent_label]
        birth, death = pr.birth, pr.death
        parent = parent_label
    else
        birth, death = default_birth, default_death
        parent = "ROOT"
    end

    species = get_tip_labels(taxonomy, taxon_node)
    extant_species = intersect(species, backbone_tips)
    if isempty(extant_species)
        record!(rates, taxon,
                Rate(birth, death, 0.0, "from $(written_name(parent)) (unsampled)"))
        return rates
    end

    ids = Int32[]
    for s in extant_species
        id = tip_id(backbone, s)
        id === nothing || push!(ids, id)
    end
    isempty(ids) && return rates
    mrca_node = mrca(backbone, ids)
    mrca_tips = get_tip_labels(backbone, mrca_node)
    if !issubset(mrca_tips, species)
        record!(rates, taxon,
                Rate(birth, death, 0.0, "from $(written_name(parent)) (not monophyletic)"))
        return rates
    end

    extant = length(mrca_tips)
    total = length(species)
    if extant > total
        record!(rates, taxon,
                Rate(birth, death, 0.0, "from $(written_name(parent)) (extant exceeds total)"))
        return rates
    end
    ccp = crown_capture_probability(total, extant)
    for (cond, reason) in ((total == 1, "singleton"),
                           (total == 2, "cherry"),
                           (ccp < min_ccp, "crown capture probability"))
        if cond
            record!(rates, taxon,
                    Rate(birth, death, ccp, "from $(written_name(parent)) ($reason)"))
            return rates
        end
    end

    sampfrac = extant / total
    b, d = get_birth_death_rates(backbone, mrca_node, sampfrac; yule=yule)
    record!(rates, taxon, Rate(b, d, ccp, "computed"))
    return rates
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
    taxon = taxonomy.node_labels[Int(taxonomy_node)]
    rate = rates[taxon]
    birth, death, ccp = rate.birth, rate.death, rate.ccp

    if ccp < min_ccp
        parent = backbone.parent_of_node[Int(backbone_node)]
        told = parent == 0 ? backbone.age[Int(backbone_node)] : backbone.age[Int(parent)]
    end

    n_extant = length(get_leaf_ids(backbone, backbone_node))
    n_total = length(get_leaf_ids(taxonomy, taxonomy_node))
    missing = num_new_times === nothing ? n_total - n_extant : Int(num_new_times)
    ages = get_ages(backbone, backbone_node)

    if n_extant == 1 && told === nothing
        parent = backbone.parent_of_node[Int(backbone_node)]
        told = parent == 0 ? backbone.age[Int(backbone_node)] : backbone.age[Int(parent)]
    end
    if told === nothing
        told = isempty(ages) ? 0.0 : maximum(ages)
    end
    return get_new_times(rng, ages, birth, death, missing; told=told, tyoung=tyoung)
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

    # Locate an eligible edge at the graft age (same rule as graft!).
    candidates = Int32[]
    for d in descendant_nodes(tree, recipient)
        e = tree.edge_of_child[Int(d)]
        e == 0 || push!(candidates, e)
    end
    stem_edge = tree.edge_of_child[Int(recipient)]
    stem && stem_edge != 0 && push!(candidates, stem_edge)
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
    crown_subtree = Set{Int32}()
    if crown != 0
        stack = Int32[crown]
        while !isempty(stack)
            x = pop!(stack)
            push!(crown_subtree, x)
            append!(stack, children[Int(x)])
        end
    end
    local_locked = falses(m)
    for i in 2:m
        local_locked[i] = parent[i] in crown_subtree
    end

    # Map every local node to a fresh main-tree node id, then append them all.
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

    recompute_index!(tree)
    return attached_above ? g : recipient
end

"""
    ladderize!(tree; ascending=true) -> CompactTree

Reorder children by the number of tips they subtend, so generated trees have a
stable, human-readable shape. Cosmetic only; mirrors DendroPy `ladderize`.
"""
function ladderize!(tree::CompactTree; ascending::Bool=true)
    counts = zeros(Int, tree.nnodes)
    for node in tree.postorder
        if tree.is_tip[Int(node)]
            counts[Int(node)] = 1
        else
            counts[Int(node)] = sum(counts[Int(c)] for c in tree.children[Int(node)])
        end
    end
    for i in 1:tree.nnodes
        sort!(tree.children[i]; by=c -> counts[Int(c)], rev=!ascending, alg=MergeSort)
    end
    recompute_index!(tree)
    return tree
end

# ---------------------------------------------------------------------------
# Lightweight placement report and CSV output
# ---------------------------------------------------------------------------

"""Columns of `.placements.csv`, identical to upstream `report.FIELDS`."""
const PLACEMENT_FIELDS = ("species", "expected_taxon", "placed_taxon", "ranks_up",
                          "new_clade", "skipped_taxa", "n_intruders", "intruders")
"""Maximum number of intruder names written per row."""
const MAX_INTRUDERS = 5

"""
    PlacementReport

In-memory record of where each added species was placed. The full reporting
layer (replicate aggregation, warnings, summaries) belongs to stage 4; this
stage keeps just the row buffer and the taxonomy index needed to compute each
species' expected rank.
"""
mutable struct PlacementReport
    backbone_tips::Set{String}
    rows::Vector{Vector{Any}}
    added::Int
    not_monophyletic::Dict{String, Vector{String}}
    fallbacks::Dict{String, Vector{Any}}
    expected::Dict{String, String}
    parents::Dict{String, Union{String, Nothing}}
end

"""
    PlacementReport(taxonomy, backbone_tips) -> PlacementReport

Index the taxonomy to find, for each species missing from the backbone, the
lowest labelled rank containing it that also has sampled species.
"""
function PlacementReport(taxonomy::CompactTree, backbone_tips)
    r = PlacementReport(Set(String.(backbone_tips)), Vector{Vector{Any}}(), 0,
                        Dict{String, Vector{String}}(), Dict{String, Vector{Any}}(),
                        Dict{String, String}(), Dict{String, Union{String, Nothing}}())
    _index_taxonomy!(r, taxonomy)
    return r
end

"""
    _index_taxonomy!(report, taxonomy)

Populate the expected-rank and labelled-parent maps used by `placed!`.
"""
function _index_taxonomy!(r::PlacementReport, taxonomy::CompactTree)
    sampled = Dict{Int32, Bool}()
    for node in taxonomy.postorder
        if taxonomy.is_tip[Int(node)]
            sampled[node] = taxonomy.node_labels[Int(node)] in r.backbone_tips
        else
            sampled[node] = any(sampled[c] for c in taxonomy.children[Int(node)])
        end
    end
    for node in 1:taxonomy.nnodes
        taxonomy.is_tip[node] && continue
        lab = taxonomy.node_labels[node]
        isempty(lab) && continue
        p = taxonomy.parent_of_node[node]
        while p != 0 && isempty(taxonomy.node_labels[Int(p)])
            p = taxonomy.parent_of_node[Int(p)]
        end
        r.parents[lab] = p == 0 ? nothing : taxonomy.node_labels[Int(p)]
    end
    for leaf in taxonomy.tip_ids
        get(sampled, leaf, false) && continue
        p = taxonomy.parent_of_node[Int(leaf)]
        while p != 0 &&
              !( !isempty(taxonomy.node_labels[Int(p)]) && get(sampled, p, false) )
            p = taxonomy.parent_of_node[Int(p)]
        end
        if p != 0
            r.expected[taxonomy.node_labels[Int(leaf)]] = taxonomy.node_labels[Int(p)]
        end
    end
    return r
end

"""
    taxon_not_monophyletic!(report, taxon, mrca_tips, species) -> Vector{String}

Record a rank that was skipped because it is not monophyletic, and return the
sorted backbone tips below its MRCA that do not belong to it.
"""
function taxon_not_monophyletic!(r::PlacementReport, taxon::AbstractString,
                                 mrca_tips, species)
    intruders = sort(collect(setdiff(Set(String.(mrca_tips)) ∩ r.backbone_tips,
                                      Set(String.(species)))))
    r.not_monophyletic[String(taxon)] = intruders
    return intruders
end

"""
    placed!(report, species, taxon; new_clade=nothing) -> PlacementReport

Record species just added to `taxon`. Each row lists the expected rank, how
many ranks up the species actually landed, and any ranks skipped because they
were not monophyletic.
"""
function placed!(r::PlacementReport, species, taxon; new_clade=nothing)
    target = String(taxon)
    for name in sort(String.(species))
        expected = get(r.expected, name, target)
        skipped = String[]
        ranks_up = 0
        current::Union{String, Nothing} = expected
        while current != target
            current === nothing && throw(ArgumentError(
                "$name was placed in $target, which does not contain its expected taxon $expected"))
            haskey(r.not_monophyletic, current) && push!(skipped, current)
            current = get(r.parents, current, nothing)
            ranks_up += 1
        end
        intruders = isempty(skipped) ? String[] : get(r.not_monophyletic, expected, String[])
        row = Any[
            written_name(name),
            written_name(expected),
            written_name(target),
            ranks_up,
            written_name(new_clade === nothing ? "" : String(new_clade)),
            join(written_name.(skipped), ";"),
            length(intruders),
            join(written_name.(intruders[1:min(length(intruders), MAX_INTRUDERS)]), ";"),
        ]
        push!(r.rows, row)
        r.added += 1
        if !isempty(skipped)
            entry = get!(r.fallbacks, expected, Any[0, target, ranks_up])
            entry[1] += 1
        end
    end
    return r
end

"""Escape one CSV field, quoting it when it contains a delimiter or quote."""
function _csv_field(x)
    s = string(x)
    return occursin(r"[,\"\r\n]", s) ? "\"" * replace(s, "\"" => "\"\"") * "\"" : s
end

function _write_csv(path::AbstractString, header, rows)
    open(path, "w") do io
        println(io, join(header, ","))
        for row in rows
            println(io, join((_csv_field(x) for x in row), ","))
        end
    end
    return path
end

"""
    write_rates(path, rates) -> String

Write `.rates.csv` in taxonomy preorder with the upstream column order
`taxon,birth,death,ccp,source`.
"""
function write_rates(path::AbstractString, rates::Rates)
    rows = Vector{Vector{Any}}()
    for taxon in rates.order
        rt = rates[taxon]
        push!(rows, Any[written_name(taxon), rt.birth, rt.death, rt.ccp, rt.source])
    end
    return _write_csv(path, ("taxon", "birth", "death", "ccp", "source"), rows)
end

"""
    write_placements(path, report) -> String

Write the accumulated placement rows to `.placements.csv`.
"""
function write_placements(path::AbstractString, r::PlacementReport)
    return _write_csv(path, PLACEMENT_FIELDS, r.rows)
end

"""
    report_summary(report) -> String

One-line summary of how many species were added and how many were placed in a
higher rank than expected.
"""
function report_summary(r::PlacementReport)
    r.added == 0 && return "No species were added."
    n_fallback = isempty(r.fallbacks) ? 0 : sum(e[1] for e in values(r.fallbacks))
    if n_fallback == 0
        return "Added $(r.added) species, all to the lowest taxon with species in the backbone."
    end
    pct = round(Int, 100 * n_fallback / r.added)
    return "Added $(r.added) species; $n_fallback ($pct%) were placed in a higher taxon " *
           "because the lowest taxon with species in the backbone is not monophyletic there."
end

# ---------------------------------------------------------------------------
# Main placement loop
# ---------------------------------------------------------------------------

"""Number of edges on the path from the root to `node` (upstream `level()`)."""
function _node_depth(tree::CompactTree, node::Int32)
    d = 0
    p = tree.parent_of_node[Int(node)]
    while p != 0
        d += 1
        p = tree.parent_of_node[Int(p)]
    end
    return d
end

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
    tree_tips = Set(tree.tip_labels)
    all_possible_tips = Set(taxonomy.tip_labels)
    full_clades = Set{String}()

    label_to_node = Dict{String, Int32}()
    for node in 1:taxonomy.nnodes
        taxonomy.is_tip[node] && continue
        lab = taxonomy.node_labels[node]
        isempty(lab) && continue
        haskey(label_to_node, lab) || (label_to_node[lab] = Int32(node))
    end

    for taxon_node in taxonomy.postorder_internal
        taxon_node == taxonomy.root && continue
        taxon = taxonomy.node_labels[Int(taxon_node)]
        isempty(taxon) && continue

        species = get_tip_labels(taxonomy, taxon_node)
        extant_species = intersect(species, tree_tips)
        ccp = rates[taxon].ccp

        descendant_labels = Set(taxonomy.node_labels[Int(d)]
                                for d in descendant_nodes(taxonomy, taxon_node)
                                if !taxonomy.is_tip[Int(d)] &&
                                   !isempty(taxonomy.node_labels[Int(d)]))
        clades_to_generate = intersect(full_clades, descendant_labels)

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
                       for c in sort(collect(clades_to_generate))]
        Random.shuffle!(rng, clade_ranks)
        sort!(clade_ranks; by=x -> x[2], rev=true, alg=MergeSort)

        for (clade, _) in clade_ranks
            full_node = label_to_node[clade]
            full_node_species = get_tip_labels(taxonomy, full_node)
            if issubset(full_node_species, tree_tips)
                delete!(full_clades, clade)
                continue
            end

            times = get_new_branching_times(rng, rates, tree, node, taxonomy, taxon_node;
                                            tyoung=0.0, min_ccp=min_ccp,
                                            num_new_times=length(full_node_species))
            parent = tree.parent_of_node[Int(node)]
            parent_age = parent == 0 ? tree.age[Int(node)] : tree.age[Int(parent)]
            if is_fully_locked(tree, node)
                times2 = get_new_branching_times(rng, rates, tree, node, taxonomy, taxon_node;
                                                 min_ccp=min_ccp, told=parent_age,
                                                 tyoung=tree.age[Int(node)], num_new_times=1)
                sort!(times)
                pop!(times)                 # drop the oldest
                push!(times, times2[1])
            else
                min_age = get_min_age(tree, node)
                if min_age > 0 && maximum(times) < min_age
                    times2 = get_new_branching_times(rng, rates, tree, node, taxonomy,
                                                     taxon_node; tyoung=min_age,
                                                     min_ccp=min_ccp, num_new_times=1)
                    sort!(times)
                    pop!(times)
                    push!(times, times2[1])
                end
            end

            stem = is_fully_locked(tree, node) || ccp < min_ccp
            node = graft_clade!(tree, node, times, full_node_species; stem=stem, rng=rng)
            placed!(report, full_node_species, taxon; new_clade=clade)
            union!(tree_tips, full_node_species)
            extant_species = intersect(species, tree_tips)
            delete!(full_clades, clade)
            is_binary(tree, node) || throw(ArgumentError("Tree is not binary!"))
        end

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
        times = get_new_branching_times(rng, rates, tree, node, taxonomy, taxon_node;
                                        tyoung=get_min_age(tree, node), min_ccp=min_ccp)
        new_species = sort(collect(setdiff(species, tree_tips)))
        node = fill_new_taxa!(tree, node, new_species, times;
                              stem=ccp < min_ccp, rng=rng)
        placed!(report, new_species, taxon)
        union!(tree_tips, species)
        lock_clade!(tree, node)
        is_binary(tree, node) || throw(ArgumentError("Tree is not binary!"))
    end

    is_binary(tree, tree.root) || throw(ArgumentError("Tree is not binary!"))
    return tree
end

"""
    make_replicate(backbone, taxonomy, rates, min_ccp, seed; min_ccp=0.8)
        -> (CompactTree, PlacementReport)

Produce one completed tree from a `deepcopy` of `backbone`, using an RNG seeded
by `seed` so the result depends only on its arguments. The backbone is not
modified. Parallelism and per-replicate seed derivation are deferred to
stage 5 (`Base.Threads`); `cores` is deliberately not an argument here.
"""
function make_replicate(backbone::CompactTree, taxonomy::CompactTree, rates::Rates,
                        min_ccp::Float64, seed::Integer)
    rng = MersenneTwister(seed)
    tree = deepcopy(backbone)
    recompute_index!(tree)
    report = PlacementReport(taxonomy, backbone.tip_labels)
    add_missing_taxa(tree, taxonomy, rates, min_ccp, report; rng=rng)
    ladderize!(tree)
    return tree, report
end
