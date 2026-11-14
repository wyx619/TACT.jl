# ---------------------------------------------------------------------------
# Placement report: CSV rows, taxonomy index, replicate aggregation, summaries
# ---------------------------------------------------------------------------
#
# Ported from upstream `tact/report.py`. Unlike the Python version this layer
# keeps all rows in memory (no streaming file handle); `write_placements` emits
# the CSV at the end. That is a Julia-idiomatic mechanism change, not an
# algorithmic one: column order, cell values and summary text are unchanged.

"""Columns of `.placements.csv`, identical to upstream `report.FIELDS`."""
const PLACEMENT_FIELDS = ("species", "expected_taxon", "placed_taxon", "ranks_up",
                          "new_clade", "skipped_taxa", "n_intruders", "intruders")

"""Maximum number of intruder names written per row."""
const MAX_INTRUDERS = 5

"""Maximum number of taxa listed in the summary."""
const MAX_SUMMARY_TAXA = 10

"""Columns of the `.rates.csv` file (upstream `cli_add_taxa.main`)."""
const RATES_FIELDS = ("taxon", "birth", "death", "ccp", "source")

"""
    fmt_species_list(spp) -> String

Name the first two species and count the rest, exactly as upstream
`report.fmt_species_list`. `"a"`, `"a and b"`, `"a, b and 1 other"`,
`"a, b and N others"`.
"""
function fmt_species_list(spp)
    s = collect(String, spp)
    n = length(s)
    if n == 3
        return "$(s[1]), $(s[2]) and 1 other"
    elseif n > 3
        return "$(s[1]), $(s[2]) and $(n - 2) others"
    end
    return join(s, " and ")
end

"""
    Placements

In-memory placement record for one replicate. Kept deliberately small so it can
be returned from a worker and merged with `add_replicate!` (upstream
`report.Placements`).
"""
mutable struct Placements
    rows::Vector{Vector{Any}}
    added::Int
    not_monophyletic::Dict{String, Vector{String}}
    fallbacks::Dict{String, Vector{Any}}
end

Placements() = Placements(Vector{Vector{Any}}(), 0,
                          Dict{String, Vector{String}}(), Dict{String, Vector{Any}}())

"""
    PlacementReport

Records where each added species was placed and summarises the run.

A species is expected in the lowest labelled taxon containing it that also has
species in the backbone. When that taxon is not monophyletic in the backbone,
missing species are instead added to the first ancestor that is; `skipped_taxa`
and `intruders` record that fallback.

Fields mirror upstream `PlacementReport` plus a `replicates` flag: when true,
`write_placements` prefixes each row with a `replicate` column (upstream writes
`("replicate", *FIELDS)`), and `trees` counts how many replicates were merged.
"""
mutable struct PlacementReport
    path::Union{Nothing, String}
    backbone_tips::Set{String}
    rows::Vector{Vector{Any}}
    added::Int
    not_monophyletic::Dict{String, Vector{String}}
    fallbacks::Dict{String, Vector{Any}}
    expected::Dict{String, String}
    parents::Dict{String, Union{String, Nothing}}
    trees::Int
    replicates::Bool
end

"""
    PlacementReport(taxonomy, backbone_tips; path=nothing, replicates=false)

Index `taxonomy` to find, for each species missing from the backbone, the
lowest labelled rank containing it that also has sampled species. `path` is
recorded for the summary line; `replicates=true` switches CSV output to the
multi-replicate column layout.
"""
function PlacementReport(taxonomy::CompactTree, backbone_tips;
                         path=nothing, replicates::Bool=false)
    return _make_report(path, taxonomy, backbone_tips, replicates)
end

"""
    PlacementReport(path, taxonomy, backbone_tips; replicates=false)

Upstream-style constructor with the output path first. `path` may be `nothing`
to keep the rows in memory.
"""
function PlacementReport(path::Union{Nothing, AbstractString}, taxonomy::CompactTree,
                         backbone_tips; replicates::Bool=false)
    return _make_report(path, taxonomy, backbone_tips, replicates)
end

function _make_report(path, taxonomy::CompactTree, backbone_tips, replicates::Bool)
    r = PlacementReport(
        path === nothing ? nothing : String(path),
        Set(String.(backbone_tips)),
        Vector{Vector{Any}}(), 0,
        Dict{String, Vector{String}}(), Dict{String, Vector{Any}}(),
        Dict{String, String}(), Dict{String, Union{String, Nothing}}(),
        replicates ? 0 : 1, replicates)
    _index_taxonomy!(r, taxonomy)
    return r
end

# A report with `r`'s taxonomy index and no rows, as `_make_report` would build
# from the same inputs. The index collections are copied, so reports made from
# one template never share mutable state.
function _empty_copy(r::PlacementReport)
    return PlacementReport(r.path, copy(r.backbone_tips), Vector{Vector{Any}}(), 0,
                           Dict{String, Vector{String}}(), Dict{String, Vector{Any}}(),
                           copy(r.expected), copy(r.parents), r.replicates ? 0 : 1,
                           r.replicates)
end

"""
    Placements(report) -> Placements

Extract the per-replicate record from a report, so it can be merged into an
aggregate report with `add_replicate!`.
"""
function Placements(r::PlacementReport)
    return Placements(deepcopy(r.rows), r.added,
                      copy(r.not_monophyletic), deepcopy(r.fallbacks))
end

"""
    _index_taxonomy!(report, taxonomy)

Populate `expected` (species -> lowest sampled labelled rank) and `parents`
(labelled rank -> nearest labelled parent), matching upstream
`PlacementReport._index_taxonomy`.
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

Record a rank skipped because it is not monophyletic, and return the sorted
backbone tips below its MRCA that do not belong to it (upstream
`PlacementReport.taxon_not_monophyletic`).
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
were not monophyletic (upstream `PlacementReport.placed`).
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

"""
    add_replicate!(report, replicate, placements) -> PlacementReport

Merge one replicate's `Placements` (or `PlacementReport`) into an aggregate
report. Rows are prefixed with the replicate number, which is numbered from 1
as upstream does; summary counts are accumulated over all replicates (upstream
`PlacementReport.add_replicate`).
"""
function _add_replicate!(r::PlacementReport, replicate::Integer, p; rows=p.rows)
    for row in rows
        out = Vector{Any}(undef, length(row) + 1)
        out[1] = replicate
        copyto!(out, 2, row, 1, length(row))
        push!(r.rows, out)
    end
    r.trees += 1
    r.added += p.added
    merge!(r.not_monophyletic, p.not_monophyletic)
    for (expected, entry) in p.fallbacks
        count, taxon, ranks_up = entry
        acc = get!(r.fallbacks, expected, Any[0, taxon, ranks_up])
        acc[1] += count
    end
    return r
end

add_replicate!(r::PlacementReport, replicate::Integer, p::Placements) =
    _add_replicate!(r, replicate, p)

function add_replicate!(r::PlacementReport, replicate::Integer, p::PlacementReport)
    # Standard rows contain strings and isbits values. For arbitrary mutable
    # values supplied by a caller, preserve Placements(p)'s deep-copy semantics.
    safe = all(row -> all(x -> x isa String || isbits(x) || x === nothing, row), p.rows)
    rows = safe ? p.rows : deepcopy(p.rows)
    return _add_replicate!(r, replicate, p; rows=rows)
end

"""
    report_summary(report) -> String

Full multi-line summary: how many species were added, how many were placed in
a higher taxon than expected, and the most affected taxa (upstream
`PlacementReport.summary`). With several replicates the counts are averages
per tree.
"""
function report_summary(r::PlacementReport)
    trees = max(r.trees, 1)

    function per_tree(count::Int)
        mean = count / trees
        return isinteger(mean) ? string(round(Int, mean)) : string(round(mean; digits=1))
    end

    n_fallback = isempty(r.fallbacks) ? 0 : sum(e[1] for e in values(r.fallbacks))
    lines = String[]
    if trees > 1
        added = "Added $(per_tree(r.added)) species to each of $trees trees"
    else
        added = "Added $(r.added) species"
    end

    if r.added == 0
        push!(lines, "No species were added.")
    elseif n_fallback == 0
        push!(lines, "$added, all to the lowest taxon with species in the backbone.")
    else
        on_average = trees > 1 ? "on average " : ""
        pct = "$(round(Int, 100 * n_fallback / r.added))%"
        push!(lines,
              "$added; $(on_average)$(per_tree(n_fallback)) ($pct) were placed in a " *
              "higher taxon because the lowest taxon with species in the backbone is " *
              "not monophyletic there.")
        ranked = sort(collect(r.fallbacks); by = kv -> (-kv[2][1], kv[1]), alg=MergeSort)
        push!(lines, trees == 1 ? "Most affected:" : "Most affected (species per tree):")
        for (expected, entry) in first(ranked, min(MAX_SUMMARY_TAXA, length(ranked)))
            count, taxon, ranks_up = entry
            intruders = get(r.not_monophyletic, expected, String[])
            ranks = "$(ranks_up) rank$(ranks_up == 1 ? "" : "s") up"
            broken_by = isempty(intruders) ? "" : "; broken up by $(fmt_species_list(intruders))"
            push!(lines, "  $expected: $(per_tree(count)) species placed in $taxon ($ranks$broken_by)")
        end
        if length(ranked) > MAX_SUMMARY_TAXA
            push!(lines, "  and $(length(ranked) - MAX_SUMMARY_TAXA) more taxa")
        end
    end
    push!(lines, "Placement of each added species: $(r.path === nothing ? "None" : r.path)")
    return join(lines, "\n")
end

# ---------------------------------------------------------------------------
# CSV output
# ---------------------------------------------------------------------------

"""Escape one CSV field. `nothing` becomes empty; bools use Python spelling."""
_csv_field(::Nothing) = ""
_csv_field(b::Bool) = b ? "True" : "False"
function _csv_field(x)
    s = string(x)
    return occursin(r"[,\"\r\n]", s) ? "\"" * replace(s, "\"" => "\"\"") * "\"" : s
end

function _write_csv(io::IO, header, rows)
    println(io, join(header, ","))
    for row in rows
        println(io, join((_csv_field(x) for x in row), ","))
    end
    return io
end

function _write_csv(path::AbstractString, header, rows)
    open(path, "w") do io
        _write_csv(io, header, rows)
    end
    return path
end

"""
    write_rates(path, rates) -> String

Write `.rates.csv` in taxonomy preorder with the upstream column order
`taxon,birth,death,ccp,source`.
"""
function write_rates(path::AbstractString, rates)
    rows = Vector{Vector{Any}}()
    for taxon in rates.order
        rt = rates[taxon]
        push!(rows, Any[written_name(taxon), rt.birth, rt.death, rt.ccp, rt.source])
    end
    return _write_csv(path, RATES_FIELDS, rows)
end

"""
    write_placements(path, report) -> String

Write the accumulated placement rows to `.placements.csv`. When the report was
created with `replicates=true`, rows are prefixed by replicate number and the
header gains a `replicate` column.
"""
function write_placements(path::AbstractString, r::PlacementReport)
    header = r.replicates ? ("replicate", PLACEMENT_FIELDS...) : PLACEMENT_FIELDS
    r.path === nothing && (r.path = String(path))
    return _write_csv(path, header, r.rows)
end
