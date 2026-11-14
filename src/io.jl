using NewickTree

"""
    CompactTree

Array-based, mutation-friendly phylogenetic tree used by all TACT kernels.

Unlike the read-only compact caches used by likelihood engines, this structure
is meant to be modified in place: `tact_add_taxa` repeatedly grafts new nodes
onto a backbone, locks edges, and refreshes node ages. All node- and
edge-indexed arrays are dense, 1-based vectors that grow with `push!`; the
counters `nnodes`, `nedges` and `ntips` describe the active prefix.

# Invariants

* Nodes are numbered `1:nnodes`; `root` is the id of the root node.
* `parent_of_node[i]` is `0` for the root; `children[i]` lists direct children.
* `node_edge_length[i]` is the length of the edge from `parent_of_node[i]` to
  `i`. `NaN` means the length is absent (taxonomy trees carry no branch
  lengths). The root's value is always `0`.
* `edge_*` arrays are indexed by edge id, and `edge_of_child[i]` maps a node to
  the id of its parent edge (`0` for the root). Edge ids are stable: a graft
  appends new edges and rewires existing ones in place, never renumbers them,
  so `edge_locked` survives topology changes.
* `edge_locked[e]` implements upstream `lock_clade`: locking a clade means
  setting `edge_locked[edge_of_child[d]] = true` for every proper descendant
  `d` of the clade (plus the clade node itself when `stem=true`).
* `dist_from_root`, `age`, traversals, tip ids and `tipname_to_id` are derived
  quantities. Call `recompute_index!` after any topology or branch-length edit.
"""
mutable struct CompactTree
    ntips::Int
    nnodes::Int
    nedges::Int
    root::Int32

    # Node-indexed state (core topology; maintained by edit operations).
    parent_of_node::Vector{Int32}
    children::Vector{Vector{Int32}}
    is_tip::BitVector
    node_labels::Vector{String}
    node_edge_length::Vector{Float64}
    node_creation_method::Vector{String}
    taxon_order::Vector{String}

    # Edge-indexed state (core topology; stable ids).
    parent_of_edge::Vector{Int32}
    child_of_edge::Vector{Int32}
    edge_length::Vector{Float64}
    edge_locked::BitVector
    edge_of_child::Vector{Int32}

    # Derived state (rebuilt by recompute_index!).
    dist_from_root::Vector{Float64}
    age::Vector{Float64}
    tree_height::Float64
    preorder::Vector{Int32}
    postorder::Vector{Int32}
    postorder_internal::Vector{Int32}
    tip_ids::Vector{Int32}
    tipname_to_id::Dict{String, Int32}
    tip_labels::Vector{String}
    # Exact-spelling lookup, filled alongside `tipname_to_id`. Most callers pass
    # labels that are already spelled exactly like the tree's, which avoids
    # recomputing `name_key` on every query.
    tip_label_to_id::Dict{String, Int32}
    # Grafts update ages, root distances and tip lookups in place; the traversal
    # orders (`preorder`/`postorder`/`postorder_internal`) are left stale and
    # rebuilt by `recompute_index!`.
    traversal_dirty::Bool
end

# Separator runs in taxon labels: whitespace, underscores and the
# non-breaking spaces that spreadsheet exports frequently contain.
const _LABEL_SEPARATORS = r"[\s_\u00a0]+"

"""
    normalize_label(label) -> String

Collapse separator runs to single spaces and trim, mirroring the upstream
`clean_name` helper. Quoted Newick labels arrive here already unquoted.
"""
function normalize_label(label::AbstractString)
    s = String(label)
    # Fast path: most labels contain no separators at all, so the regex replace
    # (and the resulting allocation) can be skipped entirely.
    for c in s
        if c == ' ' || c == '_' || c == '\t' || c == '\n' || c == '\r' ||
           c == '\u00a0'
            return String(strip(replace(s, _LABEL_SEPARATORS => " ")))
        end
    end
    return s
end

"""
    name_key(label) -> String

Case-insensitive key shared by every spelling of a taxon label. Mirrors the
upstream `name_key`; used for `tipname_to_id` lookups.
"""
function name_key(label::AbstractString)
    s = normalize_label(label)
    # `lowercase` allocates only when something actually changes.
    low = lowercase(s)
    return low
end

@inline _is_ws(c::UInt8) = c == 0x20 || c == 0x09 || c == 0x0a || c == 0x0d

@inline function _is_delim(c::UInt8)
    return c == UInt8('(') || c == UInt8(')') || c == UInt8(',') ||
           c == UInt8(':') || c == UInt8(';')
end

"""
    _skip_ws_comments(bytes, i, n) -> Int

Advance past whitespace and `[...]` Newick comments. Comments may contain
any character except `]`, including semicolons and parentheses.
"""
function _skip_ws_comments(bytes, i::Int, n::Int)
    while i <= n
        c = bytes[i]
        if _is_ws(c)
            i += 1
        elseif c == UInt8('[')
            i += 1
            while i <= n && bytes[i] != UInt8(']')
                i += 1
            end
            i > n && throw(ArgumentError("Unterminated Newick comment"))
            i += 1
        else
            break
        end
    end
    return i
end

"""
    _read_label(bytes, i, n) -> (String, Int)

Read one label. Single-quoted labels may contain reserved characters; a
doubled quote `''` represents one literal quote. Unquoted labels stop at a
Newick delimiter or at the start of a comment.
"""
function _read_label(bytes, i::Int, n::Int)
    i > n && return "", i
    if bytes[i] == UInt8('\'')
        buf = IOBuffer()
        i += 1
        closed = false
        while i <= n
            c = bytes[i]
            if c == UInt8('\'')
                if i < n && bytes[i + 1] == UInt8('\'')
                    write(buf, UInt8('\''))
                    i += 2
                else
                    i += 1
                    closed = true
                    break
                end
            else
                write(buf, c)
                i += 1
            end
        end
        closed || throw(ArgumentError("Unterminated quoted Newick label"))
        return String(take!(buf)), i
    end
    start = i
    while i <= n && !_is_delim(bytes[i]) && bytes[i] != UInt8('[')
        i += 1
    end
    stop = i - 1
    while stop >= start && _is_ws(bytes[stop])
        stop -= 1
    end
    return start <= stop ? String(bytes[start:stop]) : "", i
end

"""
    _read_branch_length(bytes, i, n) -> (Float64, Int)

Read a `:length` token. Returns `NaN` when no branch length is present, which
lets taxonomy trees (topology-only Newick) parse successfully.
"""
function _read_branch_length(bytes, i::Int, n::Int)
    i = _skip_ws_comments(bytes, i, n)
    (i > n || bytes[i] != UInt8(':')) && return NaN, i
    i = _skip_ws_comments(bytes, i + 1, n)
    start = i
    while i <= n && !_is_delim(bytes[i]) && !_is_ws(bytes[i]) && bytes[i] != UInt8('[')
        i += 1
    end
    start <= i - 1 || throw(ArgumentError("Malformed Newick branch length"))
    raw = String(bytes[start:i - 1])
    value = tryparse(Float64, raw)
    value === nothing && throw(ArgumentError("Malformed Newick branch length: $raw"))
    return value, i
end

"""
    _internal_label(label) -> String

Numeric internal labels are bootstrap/support values and are discarded;
string labels (taxonomic ranks) are kept. This resolves the ambiguity that
plain `NewickTree` parsing leaves between `name` and `support`.
"""
function _internal_label(label::AbstractString)
    isempty(label) && return ""
    return tryparse(Float64, label) === nothing ? String(label) : ""
end

"""
    _build_compact_tree(root, parent_of_node, children, is_tip, node_labels,
                        node_edge_length) -> CompactTree

Assemble a `CompactTree` from parsed node arrays, build the edge index, and
refresh all derived arrays.
"""
function _build_compact_tree(
    root::Int32,
    parent_of_node::Vector{Int32},
    children::Vector{Vector{Int32}},
    is_tip::BitVector,
    node_labels::Vector{String},
    node_edge_length::Vector{Float64},
)
    nnodes = length(parent_of_node)
    nnodes > 0 || throw(ArgumentError("Empty tree"))
    node_edge_length[Int(root)] = 0.0

    parent_of_edge = Int32[]
    child_of_edge = Int32[]
    edge_length = Float64[]
    edge_locked = BitVector()
    edge_of_child = zeros(Int32, nnodes)

    for parent in 1:nnodes
        isempty(children[parent]) && !is_tip[parent] &&
            throw(ArgumentError("Internal node without children: $parent"))
        for child in children[parent]
            push!(parent_of_edge, Int32(parent))
            push!(child_of_edge, child)
            push!(edge_length, node_edge_length[Int(child)])
            push!(edge_locked, false)
            edge_of_child[Int(child)] = Int32(length(parent_of_edge))
        end
    end

    tree = CompactTree(
        count(is_tip), nnodes, length(parent_of_edge), root,
        parent_of_node, children, is_tip, node_labels, node_edge_length,
        fill("", nnodes), String[],
        parent_of_edge, child_of_edge, edge_length, edge_locked, edge_of_child,
        Float64[], Float64[], 0.0,
        Int32[], Int32[], Int32[], Int32[],
        Dict{String, Int32}(), String[], Dict{String, Int32}(), false,
    )
    recompute_index!(tree)
    return tree
end

"""
    recompute_index!(tree) -> CompactTree

Refresh every derived array after an in-place topology or branch-length edit:
`dist_from_root`, `age`, `tree_height`, preorder/postorder traversals, tip ids
and the name lookup. Node ids are not assumed to be in preorder, so grafted
nodes (which receive larger ids) are handled correctly.

`update_tip_index=false` skips rebuilding `tipname_to_id`; graft operations use
it and then add only the one new tip, since existing labels never change.
"""
function recompute_index!(tree::CompactTree; update_tip_index::Bool=true)
    n = tree.nnodes
    children = tree.children
    edge_len = tree.node_edge_length
    is_tip = tree.is_tip
    node_labels = tree.node_labels

    # Reuse the tree's own derived arrays as scratch buffers: repeated grafts
    # then trigger no allocation at all.
    dist = tree.dist_from_root
    resize!(dist, n)
    fill!(dist, 0.0)
    pre = empty!(tree.preorder)
    post = empty!(tree.postorder)
    post_internal = empty!(tree.postorder_internal)
    sizehint!(pre, n)
    sizehint!(post, n)
    sizehint!(post_internal, n)
    # Positive ids enter a node, negative ids leave it; avoids tuple stacks.
    walk = Int32[]
    push!(walk, tree.root)
    while !isempty(walk)
        v = pop!(walk)
        if v > 0
            i = Int(v)
            push!(pre, v)
            push!(walk, -v)
            di = dist[i]
            @inbounds for k in length(children[i]):-1:1
                child = children[i][k]
                j = Int(child)
                bl = edge_len[j]
                dist[j] = di + (isnan(bl) ? 0.0 : bl)
                push!(walk, child)
            end
        else
            node = -v
            push!(post, node)
            @inbounds is_tip[Int(node)] || push!(post_internal, node)
        end
    end
    length(pre) == n ||
        throw(ArgumentError("CompactTree has nodes unreachable from the root"))

    # Dated trees can differ slightly from ultrametricity. Match the upstream
    # maximum-descendant-age convention without changing the input lengths:
    # tips have age zero and an internal age is the longest path to a tip.
    ages = tree.age
    resize!(ages, n)
    fill!(ages, 0.0)
    @inbounds for node in post_internal
        i = Int(node)
        best = 0.0
        for c in children[i]
            j = Int(c)
            bl = edge_len[j]
            candidate = ages[j] + (isnan(bl) ? 0.0 : bl)
            candidate > best && (best = candidate)
        end
        ages[i] = best
    end
    tree.tree_height = ages[Int(tree.root)]

    tips = empty!(tree.tip_ids)
    sizehint!(tips, tree.ntips)
    @inbounds for i in 1:n
        is_tip[i] && push!(tips, Int32(i))
    end
    labels = empty!(tree.tip_labels)
    sizehint!(labels, length(tips))
    @inbounds for k in eachindex(tips)
        push!(labels, node_labels[Int(tips[k])])
    end
    if update_tip_index
        index = tree.tipname_to_id
        exact = tree.tip_label_to_id
        empty!(index)
        empty!(exact)
        sizehint!(index, length(tips))
        sizehint!(exact, length(tips))
        @inbounds for k in eachindex(tips)
            label = labels[k]
            index[name_key(label)] = tips[k]
            exact[label] = tips[k]
        end
    end
    tree.traversal_dirty = false
    return tree
end

"""
    _append_derived!(tree, first_new, count, seed_node)

Update derived state for the `count` nodes appended by a graft, without a full
rebuild.

Ages are recomputed with exactly the same bottom-up rule as `recompute_index!`
(`max(child.age + child.edge_length)`), so appended nodes agree bit-for-bit
with a full rebuild even when the tree is not ultrametric. Because the local
nodes are appended parents-first, one reverse pass suffices; their children are
either later appended nodes or existing ones whose ages are already correct.

`dist_from_root` is *not* maintained: a graft rewrites the focal edge length
from node ages (upstream `graft_node`), which can stretch that branch on a
non-ultrametric tree and changes root distances in the focal subtree. Root
distances and traversal orders are marked stale for `recompute_index!`;
`ladderize!`, `add_missing_taxa` and `check_ultrametric` refresh them first.
"""
function _append_derived!(tree::CompactTree, first_new::Integer, count::Integer,
                          seed_node::Integer)
    age = tree.age
    is_tip = tree.is_tip
    children = tree.children
    edge_len = tree.node_edge_length
    base = Int(first_new)
    m = Int(count)
    @inbounds for i in m:-1:1
        id = base + i - 1
        if is_tip[id]
            age[id] = 0.0
        else
            best = 0.0
            for c in children[id]
                j = Int(c)
                bl = edge_len[j]
                v = age[j] + (isnan(bl) ? 0.0 : bl)
                v > best && (best = v)
            end
            age[id] = best
        end
    end
    @inbounds for i in 1:m
        id = base + i - 1
        is_tip[id] || continue
        tid = Int32(id)
        push!(tree.tip_ids, tid)
        label = tree.node_labels[id]
        push!(tree.tip_labels, label)
        tree.tipname_to_id[name_key(label)] = tid
        tree.tip_label_to_id[label] = tid
    end
    # The split rewrote the focal edge from node ages, so the ancestors between
    # `seed` and the root must be re-maximised to stay bit-identical to a full
    # rebuild. The chain is short (tree depth), so this is cheap.
    parent_of_node = tree.parent_of_node
    @inbounds begin
        cur = Int(seed_node)
        while cur != 0
            if !is_tip[cur]
                best = 0.0
                for c in children[cur]
                    j = Int(c)
                    bl = edge_len[j]
                    v = age[j] + (isnan(bl) ? 0.0 : bl)
                    v > best && (best = v)
                end
                age[cur] = best
            end
            cur = Int(parent_of_node[cur])
        end
        tree.tree_height = age[Int(tree.root)]
    end
    tree.traversal_dirty = true
    return tree
end

"""
    _parse_one_tree(bytes, i, n) -> (CompactTree, Int)

Parse one Newick tree starting at byte `i`, stopping after its terminating
semicolon. Uses an explicit stack so deeply ladderized trees do not overflow
the call stack.
"""
function _parse_one_tree(bytes, i::Int, n::Int)
    parent_of_node = Int32[]
    children = Vector{Vector{Int32}}()
    is_tip = BitVector()
    node_labels = String[]
    node_edge_length = Float64[]
    stack = Int32[]
    root = Int32(0)

    while i <= n
        i = _skip_ws_comments(bytes, i, n)
        i > n && throw(ArgumentError("Malformed Newick tree: missing semicolon"))
        c = bytes[i]

        if c == UInt8('(')
            idx = Int32(length(parent_of_node) + 1)
            push!(parent_of_node, isempty(stack) ? Int32(0) : stack[end])
            push!(children, Int32[])
            push!(is_tip, false)
            push!(node_labels, "")
            push!(node_edge_length, NaN)
            root == 0 && (root = idx)
            isempty(stack) || push!(children[Int(stack[end])], idx)
            push!(stack, idx)
            i += 1

        elseif c == UInt8(',')
            isempty(stack) && throw(ArgumentError("Malformed Newick tree: unexpected comma"))
            i += 1

        elseif c == UInt8(')')
            isempty(stack) && throw(ArgumentError("Malformed Newick tree: unbalanced parentheses"))
            idx = pop!(stack)
            i += 1
            label, i = _read_label(bytes, i, n)
            node_labels[Int(idx)] = _internal_label(String(label))
            bl, i = _read_branch_length(bytes, i, n)
            node_edge_length[Int(idx)] = bl

        elseif c == UInt8(':')
            throw(ArgumentError("Malformed Newick tree: unexpected branch length"))

        elseif c == UInt8(';')
            root == 0 && throw(ArgumentError("Malformed Newick tree: missing root"))
            isempty(stack) || throw(ArgumentError("Malformed Newick tree: unbalanced parentheses"))
            tree = _build_compact_tree(root, parent_of_node, children, is_tip,
                                       node_labels, node_edge_length)
            return tree, i + 1

        else
            label, next_i = _read_label(bytes, i, n)
            isempty(label) && throw(ArgumentError("Malformed Newick tree: empty tip label"))
            idx = Int32(length(parent_of_node) + 1)
            push!(parent_of_node, isempty(stack) ? Int32(0) : stack[end])
            push!(children, Int32[])
            push!(is_tip, true)
            push!(node_labels, String(label))
            push!(node_edge_length, NaN)
            root == 0 && (root = idx)
            isempty(stack) || push!(children[Int(stack[end])], idx)
            bl, next_i = _read_branch_length(bytes, next_i, n)
            node_edge_length[Int(idx)] = bl
            i = next_i
        end
    end
    throw(ArgumentError("Malformed Newick tree: missing semicolon"))
end

"""
    _parse_newick_trees(text) -> Vector{CompactTree}

Tokenize `text` into all Newick trees it contains. Quoted labels, bracket
comments, internal labels and optional branch lengths are supported.
"""
function _parse_newick_trees(text::AbstractString)
    bytes = codeunits(String(text))
    n = length(bytes)
    trees = CompactTree[]
    i = 1
    while true
        i = _skip_ws_comments(bytes, i, n)
        i > n && break
        tree, i = _parse_one_tree(bytes, i, n)
        push!(trees, tree)
    end
    isempty(trees) && throw(ArgumentError("No Newick trees found"))
    return trees
end

"""
    parse_newick(text) -> CompactTree

Parse exactly one Newick tree from a string. Throws if more than one tree is
present; use `parse_newick_many` for replicate output. Labels are kept
verbatim after unquoting; call `read_newick` (or `clean_tree_names!`) to
normalise them, matching the upstream parse-then-clean split.
"""
function parse_newick(text::AbstractString)
    trees = _parse_newick_trees(text)
    length(trees) == 1 || throw(ArgumentError(
        "Expected one Newick tree, found $(length(trees)); use parse_newick_many"))
    return trees[1]
end

"""
    parse_newick_many(text) -> Vector{CompactTree}

Parse every Newick tree in `text`. Trees are separated by semicolons and may
span multiple lines, as in the multi-replicate output of `tact_add_taxa`.
"""
parse_newick_many(text::AbstractString) = _parse_newick_trees(text)

"""
    _read_newick_text(path) -> String

Read a Newick file as text, drop a leading UTF-8 BOM, and trim surrounding
whitespace. Reading before parsing avoids path-encoding ambiguities.
"""
function _read_newick_text(path::AbstractString)
    isfile(path) || throw(ArgumentError("Tree file does not exist: $path"))
    text = replace(String(read(path, String)), "\uFEFF" => "")
    return String(strip(text))
end

"""
    read_tree(path) -> CompactTree

Read a single Newick tree from `path`. Throws when the file holds more than
one tree; use `read_trees` for replicate files.
"""
function read_tree(path::AbstractString)
    trees = _parse_newick_trees(_read_newick_text(path))
    length(trees) == 1 || throw(ArgumentError(
        "Expected one Newick tree in $path, found $(length(trees)); use read_trees"))
    return trees[1]
end

"""
    read_trees(path) -> Vector{CompactTree}

Read every Newick tree from `path`, one per line or separated by semicolons.
"""
read_trees(path::AbstractString) = _parse_newick_trees(_read_newick_text(path))

"""
    serialize_tree(node::NewickTree.Node) -> CompactTree

Convert a tree already parsed by `NewickTree` into `CompactTree`. This is the
ingest boundary for callers that hold a `NewickTree.Node`. Numeric support
values become empty labels; string labels are preserved.
"""
function serialize_tree(node::N) where {N <: NewickTree.Node}
    root_node = node
    while !NewickTree.isroot(root_node)
        root_node = root_node.parent
    end

    parent_of_node = Int32[]
    children = Vector{Vector{Int32}}()
    is_tip = BitVector()
    node_labels = String[]
    node_edge_length = Float64[]

    stack = Tuple{N, Int32}[(root_node, Int32(0))]
    while !isempty(stack)
        n, parent_idx = pop!(stack)
        idx = Int32(length(parent_of_node) + 1)
        push!(parent_of_node, parent_idx)
        push!(children, Int32[])
        push!(node_edge_length, NewickTree.isroot(n) ? 0.0 : Float64(NewickTree.distance(n)))
        push!(node_labels, _internal_label(String(NewickTree.name(n))))
        parent_idx == 0 || push!(children[Int(parent_idx)], idx)
        kids = isdefined(n, :children) ? n.children : N[]
        push!(is_tip, isempty(kids))
        for child in Iterators.reverse(kids)
            push!(stack, (child, idx))
        end
    end
    return _build_compact_tree(Int32(1), parent_of_node, children, is_tip,
                               node_labels, node_edge_length)
end

"""
    _newick_label(label; quote_underscores=false) -> String

Format a label for Newick output: spaces become underscores, and labels
containing reserved characters are single-quoted with doubled quotes.

Two quoting regimes exist upstream and `quote_underscores` selects between
them. Upstream writes finished trees through DendroPy's writer, which quotes
only `( ) [ ] ' : ; , "` — a bare underscore is legal, so
`write_newick`/`write_nexus` default to that. The taxonomy tree writer
(`to_newick`, upstream `tact_build_taxonomic_tree`) uses the stricter
`cli_taxonomy.quote`, which also quotes underscores — pass
`quote_underscores=true` to reproduce that (it is why the taxonomic root
comes out as `'__TAXONOMIC_ROOT__'`).
"""
function _newick_label(label::AbstractString; quote_underscores::Bool=false)
    s = String(label)
    # Most labels are already safe; avoid regex and replacement allocations.
    # Unusual labels still use the original quoting and escaping rules below.
    needs_formatting = false
    for c in s
        if c == ' ' || c == '(' || c == ')' || c == '[' || c == ']' ||
           c == '\'' || c == ':' || c == ';' || c == ',' || c == '"' ||
           c == '\t' || c == '\r' || c == '\n' || (quote_underscores && c == '_')
            needs_formatting = true
            break
        end
    end
    needs_formatting || return s
    pattern = quote_underscores ? r"[()\[\]':;,_\"\t\r\n]" : r"[()\[\]':;,\"\t\r\n]"
    if occursin(pattern, s)
        return "'" * replace(s, "'" => "''") * "'"
    end
    return replace(s, " " => "_")
end

"""
    _branch_length_string(tree, node) -> String

Return the `:length` suffix for a node, or `""` when absent or at the root.
"""
function _branch_length_string(tree::CompactTree, node::Int32)
    node == tree.root && return ""
    bl = tree.node_edge_length[Int(node)]
    return isnan(bl) ? "" : ":" * string(bl)
end

"""
    write_newick(tree; internal_labels=true, quote_underscores=false) -> String

Serialize a `CompactTree` to a Newick string. An explicit event stack is used
instead of recursion so that deeply ladderized trees do not overflow the
stack. Set `internal_labels=false` to omit taxonomic rank labels, and
`quote_underscores=true` for the stricter taxonomy-tree quoting (upstream
`cli_taxonomy.quote`, which also quotes underscores; see `_newick_label`).
"""
function write_newick(tree::CompactTree; internal_labels::Bool=true,
                      quote_underscores::Bool=false, annotations::Bool=false)
    io = IOBuffer()
    write_newick(io, tree; internal_labels=internal_labels,
                 quote_underscores=quote_underscores, annotations=annotations)
    return String(take!(io))
end

"""Write a Newick tree directly to an `IO` without a trailing newline."""
function write_newick(io::IO, tree::CompactTree; internal_labels::Bool=true,
                      quote_underscores::Bool=false, annotations::Bool=false)
    # Positive events enter nodes, negative events close internal nodes, zero
    # emits a comma. This keeps the stack concrete even for deep trees.
    events = Int32[]
    push!(events, tree.root)
    while !isempty(events)
        ev = pop!(events)
        if ev > 0
            node = ev
            if tree.is_tip[Int(node)]
                print(io, _newick_label(tree.node_labels[Int(node)];
                                        quote_underscores=quote_underscores))
                _write_branch_length(io, tree, node)
                if annotations && !isempty(tree.node_creation_method[Int(node)])
                    print(io, "[&creation_method=", tree.node_creation_method[Int(node)], "]")
                end
            else
                kids = tree.children[Int(node)]
                print(io, '(')
                push!(events, -node)
                for j in length(kids):-1:1
                    push!(events, kids[j])
                    j > 1 && push!(events, Int32(0))
                end
            end
        elseif ev == 0
            print(io, ',')
        else
            node = -ev
            print(io, ')')
            internal_labels && print(io, _newick_label(tree.node_labels[Int(node)];
                                                       quote_underscores=quote_underscores))
            _write_branch_length(io, tree, node)
            if annotations && !isempty(tree.node_creation_method[Int(node)])
                print(io, "[&creation_method=", tree.node_creation_method[Int(node)], "]")
            end
        end
    end
    print(io, ";")
    return io
end

function _write_branch_length(io::IO, tree::CompactTree, node::Int32)
    node == tree.root && return nothing
    bl = tree.node_edge_length[Int(node)]
    isnan(bl) || print(io, ':', bl)
    return nothing
end

"""
    write_newick(path, tree; internal_labels=true, quote_underscores=false)

Write a single Newick tree to `path`.
"""
function write_newick(path::AbstractString, tree::CompactTree; internal_labels::Bool=true,
                      quote_underscores::Bool=false)
    open(path, "w") do io
        write_newick(io, tree; internal_labels=internal_labels,
                     quote_underscores=quote_underscores)
        println(io)
    end
end

"""
    write_nexus(trees) -> String

Serialize one or more trees into a NEXUS file matching the layout of upstream
DendroPy output: a `#NEXUS` header, a TAXA block with the authoritative label
list, and a TREES block (`TREE 1 = [&R] ...`, one line per tree). A
TRANSLATE block is not emitted — upstream does not write one either, so tip
labels appear in full inside the tree strings.

Labels follow the stored taxon namespace order, then any remaining tips in
registration order. Node creation annotations are included when available.
"""
function write_nexus(trees::Union{CompactTree, AbstractVector{<:CompactTree}})
    io = IOBuffer()
    write_nexus(io, trees)
    return String(take!(io))
end

"""Write one or more trees in NEXUS format directly to an `IO`."""
function write_nexus(io::IO, trees::Union{CompactTree, AbstractVector{<:CompactTree}})
    list = trees isa CompactTree ? [trees] : trees
    all_labels = String[]
    for tree in list
        append!(all_labels, tree.taxon_order)
        append!(all_labels, tree.tip_labels)
    end
    labels = unique(all_labels)
    println(io, "#NEXUS")
    println(io)
    println(io, "BEGIN TAXA;")
    println(io, "    DIMENSIONS NTAX=", length(labels), ";")
    println(io, "    TAXLABELS")
    for label in labels
        println(io, "        ", _newick_label(label))
    end
    println(io, "    ;")
    println(io, "END;")
    println(io)
    println(io, "BEGIN TREES;")
    for (k, tree) in enumerate(list)
        print(io, "    TREE ", k, " = [&R] ")
        write_newick(io, tree; annotations=true)
        println(io)
    end
    println(io, "END;")
    println(io)
    return io
end

"""
    tip_id(tree, name) -> Union{Int32, Nothing}

Look up a tip node id by label. An exact-spelling hit is checked first (the
common case inside placement, where labels come from the tree itself); otherwise
the case/space-insensitive `name_key` is used. Returns `nothing` when the label
is not a tip of this tree.
"""
function tip_id(tree::CompactTree, name::AbstractString)
    exact = get(tree.tip_label_to_id, String(name), nothing)
    exact !== nothing && return exact
    return get(tree.tipname_to_id, name_key(name), nothing)
end
