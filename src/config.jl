using TOML
using Random

# ---------------------------------------------------------------------------
# Configuration-based placement (upstream `tact/cli_add_toml.py`)
# ---------------------------------------------------------------------------
#
# A `[[tact]]` table describes one group of unsampled species: a name, how many
# to add, and positive/negative MRCA constraints. `do_tact!` locks the clade,
# selectively unlocks the included edges, estimates rates, simulates branching
# times and grafts the new species. Replicates use the shared bounded scheduler.

"""
    TactConstraint

An MRCA constraint: a set of tip labels defining a clade and whether the stem
edge above that clade may also be used. Labels are cleaned with `clean_name` on
construction (upstream `TactConstraint.__post_init__`).
"""
struct TactConstraint
    mrca::Vector{String}
    stem::Bool

    # Inner constructor so every path cleans the labels (an outer constructor
    # with untyped `mrca` would lose to the more specific default one).
    function TactConstraint(mrca, stem::Bool=false)
        return new([clean_name(String(x)) for x in mrca], stem)
    end
end

function _check_config_keys(d::AbstractDict, allowed, context)
    unknown = sort!(string.([k for k in keys(d) if !(k in allowed)]))
    isempty(unknown) || throw(ArgumentError("unknown $context field(s): " * join(unknown, ", ")))
    return nothing
end

function _to_constraint(d::AbstractDict)
    _check_config_keys(d, ("mrca", "stem"), "constraint")
    return TactConstraint(get(d, "mrca", String[]), Bool(get(d, "stem", false)))
end
_to_constraint(c::TactConstraint) = c

"""
    TactItem

One `[[tact]]` entry: the base `name` for generated species, the number of
species `missing` to add, `include`/`exclude` constraints and the
`preserve_generic_monophyly` flag (upstream `TactItem`).

Construction validates the two upstream rules: at least one `include` is
required, and a singleton `include` (one MRCA tip) must set `stem = true`.
"""
struct TactItem
    name::String
    missing::Int
    include::Vector{TactConstraint}
    exclude::Vector{TactConstraint}
    preserve_generic_monophyly::Bool

    # Inner constructor: normalise names and enforce both upstream rules so
    # no call path can produce an invalid item.
    function TactItem(name, missing::Integer, include, exclude;
                      preserve_generic_monophyly::Bool=false)
        nm = clean_name(String(name))
        inc = TactConstraint[_to_constraint(x) for x in include]
        exc = TactConstraint[_to_constraint(x) for x in exclude]
        isempty(inc) && throw(ArgumentError("Need at least one include for $(nm)!"))
        for c in inc
            if length(c.mrca) == 1 && !c.stem
                throw(ArgumentError(
                    "Include specifications for singleton invalid without `stem = true`: $(c.mrca)"))
            end
        end
        return new(nm, Int(missing), inc, exc, preserve_generic_monophyly)
    end
end

"""Build a `TactItem` from one `[[tact]]` TOML table (upstream `from_config`)."""
function TactItem(config::AbstractDict)
    _check_config_keys(config, ("name", "missing", "include", "exclude",
                                "preserve_generic_monophyly"), "tact")
    return TactItem(
        config["name"], config["missing"],
        get(config, "include", Any[]), get(config, "exclude", Any[]);
        preserve_generic_monophyly=Bool(get(config, "preserve_generic_monophyly", false)))
end

"""Base-style string representation, matching upstream `TactItem.__repr__`."""
function Base.show(io::IO, item::TactItem)
    print(io, "TactItem('", item.name, "', missing=", item.missing,
          ", include=", length(item.include), ", exclude=", length(item.exclude), ")")
end

"""
    parse_config(dict) -> Vector{TactItem}
    read_config(path) -> Vector{TactItem}

Parse a parsed TOML dictionary (or a TOML file) into `TactItem`s. The top-level
key is `tact`, an array of tables.
"""
parse_config(dict::AbstractDict) = [TactItem(x) for x in dict["tact"]]
read_config(path::AbstractString) = parse_config(TOML.parsefile(path))

"""
    ensure_mrca(tree, tips; start_node=nothing) -> Int32

Find the MRCA of `tips` by label, restricted to the `start_node` subtree when
given. Throws a descriptive error listing unknown tips, matching upstream
`ensure_mrca` (which exits after logging the missing labels).
"""
function ensure_mrca(tree::CompactTree, tips; start_node=nothing)
    ids = Int32[]
    missing = String[]
    for t in tips
        id = tip_id(tree, String(t))
        if id === nothing
            push!(missing, String(t))
        else
            push!(ids, id)
        end
    end
    if !isempty(missing)
        throw(ArgumentError(
            "Could not find MRCA, these tips were not present in tree: " *
            join(sort(missing), ", ") *
            "; ensure that your tips are properly spelled and present in the tree"))
    end
    isempty(ids) && throw(ArgumentError("Could not find MRCA for an empty tip list"))
    node = mrca(tree, ids)
    if start_node !== nothing
        allowed = Set(descendant_nodes(tree, start_node; include_self=true))
        node in allowed || throw(ArgumentError(
            "MRCA of the constraint is not nested within its parent constraint; " *
            "check that the `include` specifications are properly nested"))
    end
    return node
end

"""
    _preserve_generic_monophyly!(tree, inner)

When an included clade spans several genera, lock each monophyletic genus
subclade so new species cannot break it up. Singleton genera also have their
stem locked (upstream `do_tact`, `preserve_generic_monophyly` branch).
"""
function _preserve_generic_monophyly!(tree::CompactTree, inner::Int32)
    genera = Dict{String, Set{String}}()
    for tip in sort(collect(get_tip_labels(tree, inner)))
        parts = split(tip, r"[_ ]+"; limit=2, keepempty=false)
        genus = isempty(parts) ? tip : parts[1]
        push!(get!(genera, genus, Set{String}()), tip)
    end
    length(genera) <= 1 && return tree
    for species in values(genera)
        ids = Int32[]
        found = true
        for s in species
            id = tip_id(tree, s)
            if id === nothing
                found = false
                break
            end
            push!(ids, id)
        end
        found || continue
        node = mrca(tree, ids)
        if Set(get_tip_labels(tree, node)) == species
            lock_clade!(tree, node; stem=length(species) == 1)
        end
    end
    return tree
end

"""
    do_tact!(tree, item; rng) -> CompactTree

Add `item.missing` species to the clade described by `item`, mutating `tree` in
place. This is the upstream `do_tact`: estimate rates on the MRCA of all
included tips (including the root age for a lone singleton), lock the clade,
re-open included edges, re-lock excluded edges, simulate branching times and
graft each new species `"<name> tact <i>"` onto an eligible stem edge.
For a singleton MRCA, the upstream rate estimator is retained and a warning
identifies the uninformative branching data used to estimate the rates.
"""
function do_tact!(tree::CompactTree, item::TactItem;
                  rng::AbstractRNG=Random.default_rng())
    included_tips = String[]
    for c in item.include
        append!(included_tips, c.mrca)
    end
    mrca_node = ensure_mrca(tree, included_tips)

    extant_tips = length(get_leaf_ids(tree, mrca_node))
    should_include_root = extant_tips == 1 && length(item.include) == 1
    if should_include_root
        @warn "Singleton clade has no branching times; estimated birth/death rates are not identifiable" taxon=item.name
    end
    sampfrac = extant_tips / (extant_tips + item.missing)
    birth, death = get_birth_death_rates(tree, mrca_node, sampfrac;
                                         include_root=should_include_root)

    # Lock everything below the MRCA (including its stem), then reopen includes.
    lock_clade!(tree, mrca_node; stem=true)
    for c in item.include
        inner = ensure_mrca(tree, c.mrca; start_node=mrca_node)
        unlock_clade!(tree, inner; stem=c.stem)
        item.preserve_generic_monophyly && _preserve_generic_monophyly!(tree, inner)
    end
    for c in item.exclude
        lock_clade!(tree, ensure_mrca(tree, c.mrca; start_node=mrca_node); stem=c.stem)
    end

    ages = get_ages(tree, mrca_node; include_root=should_include_root)
    times = get_new_times(rng, ages, birth, death, item.missing;
                          told=maximum(ages), tyoung=get_min_age(tree, mrca_node))
    graft_eligible = Int32[]
    graft_stack = Int32[]
    for (idx, t) in enumerate(times)
        new_name = "$(item.name) tact $(idx - 1)"
        mrca_node = _graft!(tree, mrca_node, t, new_name, graft_eligible, graft_stack;
                            stem=true, rng=rng)
    end
    return tree
end

"""
    sort_items!(backbone, items) -> Vector{TactItem}

Order items by the age of the MRCA of their included tips, ascending and
stably (upstream sorts `to_tact` with `node_age(ensure_mrca(...))`).
"""
function sort_items!(backbone::CompactTree, items::Vector{TactItem})
    function mrca_age(item::TactItem)
        tips = String[]
        for c in item.include
            append!(tips, c.mrca)
        end
        return backbone.age[Int(ensure_mrca(backbone, tips))]
    end
    sort!(items; by=mrca_age, alg=MergeSort)
    return items
end

"""
    do_replicate(backbone, items; seed=nothing, rng) -> CompactTree

Produce one completed tree: deep-copy the backbone, apply every `TactItem` in
order with an explicit `rng`, assert the result is binary and ladderize it
(upstream `do_replicate`). With `seed`, a fresh `MersenneTwister` is derived so
the result depends only on the arguments.
"""
function do_replicate(backbone::CompactTree, items::Vector{TactItem};
                      seed=nothing, rng::AbstractRNG=Random.default_rng())
    local_rng = seed === nothing ? rng : MersenneTwister(seed)
    tree = deepcopy(backbone)
    for item in items
        do_tact!(tree, item; rng=local_rng)
    end
    is_binary(tree, tree.root) || throw(ArgumentError("Tree is not binary!"))
    ladderize!(tree)
    return tree
end

"""
    run_config(backbone, config; replicates=10, seed=nothing, rng,
               cores=Threads.nthreads()) -> Vector{CompactTree}

Run a configuration end to end and return the completed trees. `config` may be
a path to a TOML file, a parsed dictionary, or a `Vector{TactItem}`. Items are
ordered by MRCA age first. Replicate `i` (0-based) is seeded with
`replicate_seed(seed, i)`, so with a `seed` the trees depend only on
`(seed, i)` — never on `cores`, the number of Julia threads, or scheduling.

With a seed, at most `min(cores, Threads.nthreads(), replicates)` replicates
run concurrently. Without a seed, replicates use `rng` sequentially. The
process-wide BLAS thread setting is not changed; applications may configure it
to avoid nested parallelism.
"""
function run_config(backbone::CompactTree, config; replicates::Integer=10,
                    seed=nothing, rng::AbstractRNG=Random.default_rng(),
                    cores::Integer=Threads.nthreads())
    replicates >= 1 || throw(ArgumentError("replicates must be >= 1"))
    cores >= 1 || throw(ArgumentError("cores must be >= 1"))
    items::Vector{TactItem} = if config isa AbstractString
        read_config(config)
    elseif config isa AbstractDict
        parse_config(config)
    elseif config isa Vector{TactItem}
        copy(config)
    else
        TactItem[item for item in config]
    end
    sort_items!(backbone, items)
    trees = Vector{CompactTree}(undef, replicates)
    work = i -> begin
        rep_seed = seed === nothing ? nothing : replicate_seed(seed, i - 1)
        do_replicate(backbone, items; seed=rep_seed, rng=rng)
    end
    _run_replicates!(replicates, seed === nothing ? 1 : cores) do i
        trees[i] = work(i)
    end
    return trees
end

"""
    write_forest(path, trees) -> String

Write one Newick tree per line (the `.newick.tre` layout of the CLI commands).
"""
function write_forest(path::AbstractString, trees::AbstractVector{<:CompactTree})
    open(path, "w") do io
        for tree in trees
            write_newick(io, tree; internal_labels=false)
            println(io)
        end
    end
    return path
end
