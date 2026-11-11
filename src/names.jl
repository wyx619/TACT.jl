"""
    clean_name(name) -> String

Alias of `normalize_label`: collapse whitespace/underscore runs to single
spaces. Names are displayed with spaces and written to files with underscores.
"""
clean_name(name::AbstractString) = normalize_label(name)

"""
    written_name(name) -> String

Render a cleaned name with underscores, for output written to files.
"""
written_name(name::AbstractString) = replace(String(name), " " => "_")

"""
    spelling_clashes(names) -> Vector{Vector{String}}

Group the distinct spellings that share a `name_key`, keeping only groups with
more than one spelling. Group order follows first appearance.
"""
function spelling_clashes(names)
    groups = Dict{String, Vector{String}}()
    order = String[]
    for name in names
        key = name_key(name)
        if !haskey(groups, key)
            groups[key] = String[]
            push!(order, key)
        end
        s = String(name)
        s in groups[key] || push!(groups[key], s)
    end
    return [groups[k] for k in order if length(groups[k]) > 1]
end

"""
    clean_tree_names!(tree; keep=String[]) -> (tip_clashes, node_clashes)

Clean tip and internal labels of `tree` in place, except internal labels in
`keep` (e.g. the taxonomic `ROOT`). Returns the spelling-clash groups found
before cleaning. Derived indices are refreshed afterwards.
"""
function clean_tree_names!(tree::CompactTree; keep=String[])
    keepset = Set(String.(keep))
    tips = [tree.node_labels[Int(i)] for i in tree.tip_ids]
    internal = [tree.node_labels[i] for i in 1:tree.nnodes
                if !tree.is_tip[i] && !isempty(tree.node_labels[i]) &&
                   !(tree.node_labels[i] in keepset)]
    tip_clashes = spelling_clashes(tips)
    node_clashes = spelling_clashes(internal)
    for i in 1:tree.nnodes
        label = tree.node_labels[i]
        if tree.is_tip[i] || !(label in keepset)
            tree.node_labels[i] = clean_name(label)
        end
    end
    recompute_index!(tree)
    return tip_clashes, node_clashes
end

"""
    adopt_names!(tree, reference) -> (missing, respelled)

Align the tip labels of `tree` to the spellings used in `reference` (typically
the taxonomy tree), matching by `name_key`. Returns labels with no match and a
map of rewritten labels. CompactTree has no separate taxon namespace, so
unmatched tips are reported but never inserted as new nodes.
"""
function adopt_names!(tree::CompactTree, reference::CompactTree)
    index = Dict(name_key(l) => l for l in reference.tip_labels)
    missing = String[]
    respelled = Dict{String, String}()
    for i in tree.tip_ids
        label = tree.node_labels[Int(i)]
        target = get(index, name_key(label), nothing)
        if target === nothing
            push!(missing, label)
        elseif target != label
            respelled[label] = target
            tree.node_labels[Int(i)] = target
        end
    end
    isempty(respelled) || recompute_index!(tree)
    return missing, respelled
end
