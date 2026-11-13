# ---------------------------------------------------------------------------
# Result checking: consistency of a simulated tree with backbone + taxonomy
# ---------------------------------------------------------------------------
#
# Ported from upstream `tact/cli_check_trees.py`. `analyze_taxon` reproduces the
# 11-column row and `check_results` writes the CSV. Upstream parallelises this
# over taxa with multiprocessing; here ranks run on Julia threads.

"""Columns of the check-results CSV (upstream `cli_check_trees.main`)."""
const CHECK_FIELDS = (
    "node", "taxonomy_tips", "backbone_tips", "simulated_tips",
    "backbone_monophyletic", "simulated_monophyletic",
    "backbone_birth", "simulated_birth", "backbone_death", "simulated_death",
    "warnings",
)

"""
    count_newick_trees(text) -> Int

Count trees by their terminating semicolons, ignoring semicolons inside
quoted labels and `[...]` comments (upstream `tree_util.count_newick_trees`).
"""
function count_newick_trees(text::AbstractString)
    bytes = codeunits(String(text))
    n = 0
    total = length(bytes)
    i = 1
    while i <= total
        c = bytes[i]
        if c == UInt8('\'')
            i += 1
            while i <= total
                if bytes[i] == UInt8('\'')
                    if i < total && bytes[i + 1] == UInt8('\'')
                        i += 2
                    else
                        i += 1
                        break
                    end
                else
                    i += 1
                end
            end
        elseif c == UInt8('[')
            i += 1
            while i <= total && bytes[i] != UInt8(']')
                i += 1
            end
            i += 1
        else
            c == UInt8(';') && (n += 1)
            i += 1
        end
    end
    return n
end

"""
    analyze_taxon(taxonomy, backbone, simulated, taxon_node, bb_tips, st_tips)
        -> Union{Vector{Any}, Nothing}

Perform the per-taxon consistency checks of upstream `analyze_taxon` and
return one 11-column CSV row, or `nothing` for an unlabelled rank.

For each labelled rank, the backbone and simulated MRCAs of its sampled species
are compared: tip counts, monophyly flags, and birth/death rates estimated with
`include_root=true`. `warnings` joins any of the three upstream warning strings.
"""
function analyze_taxon(taxonomy::CompactTree, backbone::CompactTree,
                       simulated::CompactTree, taxon_node::Int32,
                       bb_tips::Set{String}, st_tips::Set{String})
    taxon = taxonomy.node_labels[Int(taxon_node)]
    isempty(taxon) && return nothing
    species = get_tip_labels(taxonomy, taxon_node)
    n_species = length(species)
    notes = String[]

    # Backbone side.
    bb_species = intersect(species, bb_tips)
    bb_mrca = isempty(bb_species) ? nothing : get_monophyletic_node(backbone, bb_species)
    bb_ntax = nothing
    bb_birth = nothing
    bb_death = nothing
    if bb_mrca !== nothing
        bb_ntax = length(get_leaf_ids(backbone, bb_mrca))
        sampfrac = min(bb_ntax / n_species, 1.0)
        bb_birth, bb_death = get_birth_death_rates(backbone, bb_mrca, sampfrac;
                                                   include_root=true)
        bb_ntax > n_species &&
            push!(notes, "BACKBONE clade has more tips than the taxonomy suggests")
    elseif isempty(bb_species)
        bb_ntax = 0
    end

    # Simulated side.
    st_mrca = get_monophyletic_node(simulated, intersect(species, st_tips))
    st_ntax = nothing
    st_birth = nothing
    st_death = nothing
    if st_mrca !== nothing
        st_ntax = length(get_leaf_ids(simulated, st_mrca))
        sampfrac = min(st_ntax / n_species, 1.0)
        st_birth, st_death = get_birth_death_rates(simulated, st_mrca, sampfrac;
                                                   include_root=true)
        st_ntax > n_species &&
            push!(notes, "SIMULATED clade has more tips than the taxonomy suggests")
    end

    # Upstream: `bool(bb_mrca) != bool(st_mrca) and bb_mrca is not None`.
    if bb_mrca !== nothing && st_mrca === nothing
        push!(notes, "BACKBONE and SIMULATED trees differ in monophyly for this taxa")
    end

    return Any[
        written_name(taxon), n_species, bb_ntax, st_ntax,
        bb_mrca !== nothing, st_mrca !== nothing,
        bb_birth, st_birth, bb_death, st_death,
        join(notes, ", "),
    ]
end

"""
    check_results(simulated, backbone, taxonomy; output=nothing,
                  cores=Threads.nthreads()) -> Vector{Vector{Any}}

Check every labelled internal rank of `taxonomy` against the `backbone` and a
`simulated` tree, returning the data rows (without the header). When `output`
is a path or an `IO`, the CSV (header `CHECK_FIELDS` + rows) is written there.

Tip labels are aligned to the taxonomy spelling with `adopt_names!` before the
checks, as upstream does via its taxon namespace. With a multi-tree simulated
file only the first tree is checked (upstream warns and does the same).

Ranks are checked independently, at most `min(cores, Threads.nthreads())` at a
time, and the rows are returned in taxonomy preorder. The result does not
depend on `cores` or the number of Julia threads.
"""
function check_results(simulated::CompactTree, backbone::CompactTree,
                       taxonomy::CompactTree; output=nothing,
                       cores::Integer=Threads.nthreads())
    cores >= 1 || throw(ArgumentError("cores must be >= 1"))
    bb = deepcopy(backbone)
    st = deepcopy(simulated)
    tax = deepcopy(taxonomy)
    adopt_names!(bb, tax)
    adopt_names!(st, tax)
    bb_tips = Set(bb.tip_labels)
    st_tips = Set(st.tip_labels)

    nodes = Int32[node for node in tax.preorder
                  if node != tax.root && !tax.is_tip[Int(node)]]
    results = Vector{Union{Nothing, Vector{Any}}}(nothing, length(nodes))
    # A failure rethrows the error of the earliest rank, which is the one a
    # sequential run would have raised.
    errors = Vector{Any}(nothing, length(nodes))
    isempty(nodes) || _run_replicates!(length(nodes), cores) do i
        try
            results[i] = analyze_taxon(tax, bb, st, nodes[i], bb_tips, st_tips)
        catch err
            errors[i] = err
        end
    end
    for err in errors
        err === nothing || throw(err)
    end
    rows = Vector{Vector{Any}}()
    for row in results
        row === nothing || push!(rows, row)
    end

    output !== nothing && _write_csv(output, CHECK_FIELDS, rows)
    return rows
end

"""Read one Newick tree from a path for checking, normalising its labels."""
function _check_read_tree(path::AbstractString; first_only::Bool=false)
    text = replace(String(read(path)), "\uFEFF" => "")
    trees = parse_newick_many(text)
    if !first_only && length(trees) > 1
        throw(ArgumentError("Expected one Newick tree in $path, found $(length(trees))"))
    end
    tree = first(trees)
    clean_tree_names!(tree; keep=[ROOT])
    return tree
end

"""
    check_results(simulated_path, backbone_path, taxonomy_path; output=nothing,
                  cores=Threads.nthreads())

Path-based convenience wrapper. A simulated file containing several trees is
accepted but only its first tree is checked; a message is emitted when that
happens (upstream behaviour).
"""
function check_results(simulated_path::AbstractString, backbone_path::AbstractString,
                       taxonomy_path::AbstractString; output=nothing,
                       cores::Integer=Threads.nthreads())
    text = replace(String(read(simulated_path)), "\uFEFF" => "")
    ntrees = count_newick_trees(text)
    ntrees > 1 && @info "simulated file has $ntrees trees; checking only the first one"
    st = _check_read_tree(simulated_path; first_only=true)
    bb = _check_read_tree(backbone_path)
    tax = _check_read_tree(taxonomy_path)
    return check_results(st, bb, tax; output=output, cores=cores)
end
