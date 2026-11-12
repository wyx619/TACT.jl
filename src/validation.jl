"""Message used when a NEXUS file is supplied where Newick is expected."""
const NEXUS_TREE = "this is a Nexus file! Use a Newick tree instead"

"""
    is_nexus(text) -> Bool

Whether `text` starts with a `#NEXUS` marker (ignoring leading whitespace).
"""
function is_nexus(text::AbstractString)
    s = String(strip(text))
    return length(s) >= 6 && uppercase(s[1:6]) == "#NEXUS"
end

"""
    fmt_spellings(spellings) -> String

Join spellings as `A, B and C`.
"""
fmt_spellings(spellings) = join(spellings[1:end-1], ", ") * " and " * spellings[end]

"""
    fmt_bullets(items) -> String

List `items` one per line, up to `MAX_PROBLEMS`, then count the remainder.
"""
function fmt_bullets(items)
    lines = ["* $item" for item in items[1:min(end, MAX_PROBLEMS)]]
    length(items) > MAX_PROBLEMS &&
        push!(lines, "* ... and $(length(items) - MAX_PROBLEMS) more")
    return join(lines, "\n")
end

"""
    read_newick(text) -> CompactTree

Validate and parse a Newick string. Rejects NEXUS files, empty input and text
without a trailing semicolon, then normalises labels and reports names spelled
more than one way. `parse_newick` already collapses separators, so residual
clash detection covers labels that remain distinct after cleaning.
"""
function read_newick(text::AbstractString)
    is_nexus(text) && throw(ArgumentError(NEXUS_TREE))
    s = String(strip(text))
    isempty(s) && throw(ArgumentError("the file is empty"))
    endswith(rstrip(s), ';') ||
        throw(ArgumentError("this is not a Newick tree: it does not end with a semicolon"))
    tree = parse_newick(s)
    tip_clashes, node_clashes = clean_tree_names!(tree; keep=[ROOT])
    problems = ["tips " * fmt_spellings(g) for g in tip_clashes]
    append!(problems, ["taxa " * fmt_spellings(g) for g in node_clashes])
    isempty(problems) || throw(ArgumentError(
        "$(length(problems)) name$(length(problems) == 1 ? " is" : "s are") spelled more than one way, " *
        "differing only in spaces, underscores or case:\n" * fmt_bullets(problems)))
    return tree
end

"""
    check_binary(tree)

Throw when any internal node of `tree` has other than two children.
"""
function check_binary(tree::CompactTree)
    bad = [i for i in 1:tree.nnodes if !tree.is_tip[i] && length(tree.children[i]) != 2]
    if !isempty(bad)
        n = length(bad)
        throw(ArgumentError("the tree is not binary; $n node$(n == 1 ? " has" : "s have") " *
                            "other than two branches below $(n == 1 ? "it" : "them")"))
    end
    return tree
end

"""
    check_branch_lengths(tree)

Throw when any non-root branch has no length; TACT needs a dated tree.
"""
function check_branch_lengths(tree::CompactTree)
    bad = [i for i in 1:tree.nnodes if i != tree.root && isnan(tree.node_edge_length[i])]
    if !isempty(bad)
        throw(ArgumentError("$(length(bad)) of $(tree.nedges) branches have no length; " *
                            "TACT needs a dated tree"))
    end
    return tree
end

"""
    check_ultrametric(tree; rtol=1e-6)

Throw when tip root-distances differ by more than the relative tolerance.
"""
function check_ultrametric(tree::CompactTree; rtol::Float64=1e-6)
    # A graft marks derived state stale; refresh before reading root distances.
    tree.traversal_dirty && recompute_index!(tree; update_tip_index=false)
    isempty(tree.tip_ids) && return tree
    d = [tree.dist_from_root[Int(i)] for i in tree.tip_ids]
    lo, hi = extrema(d)
    if !isapprox(lo, hi; rtol=rtol)
        throw(ArgumentError("the tree is not ultrametric: tips are between $lo and $hi from the root"))
    end
    return tree
end

"""
    node_depths(tree) -> Dict{Int32, Int}

Number of labelled ancestors on the path from the root to each tip.
"""
function node_depths(tree::CompactTree)
    result = Dict{Int32, Int}()
    for tip in tree.tip_ids
        count = 0
        node = tip
        while node != 0
            if node != tree.root && !isempty(tree.node_labels[Int(node)])
                count += 1
            end
            node = tree.parent_of_node[Int(node)]
        end
        result[tip] = count
    end
    return result
end

"""
    validate_tree_node_depths(tree)

Throw when tips do not all have the same number of ranked clades in their
ancestor chain.
"""
function validate_tree_node_depths(tree::CompactTree)
    depths = node_depths(tree)
    stats = Dict{Int, Int}()
    for v in values(depths)
        stats[v] = get(stats, v, 0) + 1
    end
    if length(stats) > 1
        lines = ["* $(stats[k]) tips have $k ranked ancestors" for k in sort(collect(keys(stats)))]
        throw(ArgumentError("The tips of your taxonomy tree do not have equal numbers of ranked clades " *
                            "in their ancestor chain:\n" * join(lines, "\n")))
    end
    return tree
end

"""
    validate_taxonomy_tree(path; fill_empty=false) -> CompactTree

Load a taxonomy given either as a Newick tree or a taxonomy CSV. The format is
sniffed from the first non-space character (`(` or `[` means Newick), then the
result is checked for equal ranked-ancestor counts across tips.
"""
function validate_taxonomy_tree(path::AbstractString; fill_empty::Bool=false)
    isfile(path) || throw(ArgumentError("Taxonomy file does not exist: $path"))
    text = replace(String(read(path, String)), "\uFEFF" => "")
    is_nexus(text) &&
        throw(ArgumentError("this is a Nexus file; give a Newick tree or a CSV file instead"))
    stripped = lstrip(text)
    if !isempty(stripped) && first(stripped) in ('(', '[')
        fill_empty && throw(ArgumentError("--fill-empty only applies to a taxonomy CSV, not a tree"))
        tree = read_newick(text)
    else
        tax = read_taxonomy(path; fill_empty=fill_empty)
        tree = read_newick(to_newick(tax))
    end
    return validate_tree_node_depths(tree)
end

"""
    validate_backbone(backbone, taxonomy; outgroups=String[], rtol=1e-6)

Equivalent of upstream `BackboneCommand`: align backbone tip names to the
taxonomy, ensure every tip is known (or declared an outgroup), then check
binary, branch lengths and ultrametricity. Returns the tree and the map of
rewritten labels.
"""
function validate_backbone(backbone::CompactTree, taxonomy::CompactTree;
                           outgroups=String[], rtol::Float64=1e-6)
    og = Set(name_key.(outgroups))
    missing, respelled = adopt_names!(backbone, taxonomy)
    unknown = [m for m in missing if !(name_key(m) in og)]
    isempty(unknown) || throw(ArgumentError(
        "$(length(unknown)) tip$(length(unknown) == 1 ? " is" : "s are") not in the taxonomy:\n" *
        fmt_bullets(unknown)))
    check_binary(backbone)
    check_branch_lengths(backbone)
    check_ultrametric(backbone; rtol=rtol)
    return backbone, respelled
end
