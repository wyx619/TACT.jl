"""Single root above the highest rank, so the tree has one root even when the
first column contains several names."""
const ROOT = "__TAXONOMIC_ROOT__"

"""Number of problems listed in an error message; the rest are counted."""
const MAX_PROBLEMS = 20

"""
    TaxonomyError(problems)

Raised when a taxonomy CSV cannot be turned into a tree. Every problem in the
file is collected before the error is thrown; `showerror` lists the first
`MAX_PROBLEMS` and counts the remainder.
"""
struct TaxonomyError <: TactError
    problems::Vector{String}
end

function Base.showerror(io::IO, e::TaxonomyError)
    n = length(e.problems)
    print(io, "Found ", n, " problem", n == 1 ? "" : "s", " in the taxonomy:")
    for p in e.problems[1:min(n, MAX_PROBLEMS)]
        print(io, "\n* ", p)
    end
    if n > MAX_PROBLEMS
        print(io, "\n* ... and ", n - MAX_PROBLEMS, " more")
    end
end

"""
    Clade

A taxon and the taxa directly below it, keyed by name. A species is stored as
`nothing` rather than a `Clade`.
"""
mutable struct Clade
    children::Dict{String, Union{Clade, Nothing}}
end
Clade() = Clade(Dict{String, Union{Clade, Nothing}}())

"""
    Taxonomy

A parsed taxonomy CSV: rank column names, the root clade, rank-name renames,
the number of placeholder cells filled, and rank names spelled more than once.
"""
struct Taxonomy
    ranks::Vector{String}
    root::Clade
    renamed::Dict{Tuple{String, String}, String}
    filled::Int
    respelled::Dict{String, Vector{Tuple{String, Int}}}
end

"""
    _split_csv_line(line) -> Vector{String}

Split one CSV line, honouring double-quoted fields with doubled-quote escapes.
"""
function _split_csv_line(line::AbstractString)
    # Unquoted rows need no CSV unescaping; retain the full parser for quotes.
    occursin('"', line) || return String.(split(line, ','; keepempty=true))
    cells = String[]
    buf = IOBuffer()
    in_quotes = false
    i = firstindex(line)
    while i <= lastindex(line)
        c = line[i]
        if in_quotes
            if c == '"'
                j = nextind(line, i)
                if j <= lastindex(line) && line[j] == '"'
                    write(buf, '"')
                    i = nextind(line, j)
                else
                    in_quotes = false
                    i = j
                end
            else
                write(buf, c)
                i = nextind(line, i)
            end
        elseif c == '"'
            in_quotes = true
            i = nextind(line, i)
        elseif c == ','
            push!(cells, String(take!(buf)))
            i = nextind(line, i)
        else
            write(buf, c)
            i = nextind(line, i)
        end
    end
    push!(cells, String(take!(buf)))
    return cells
end

"""
    _read_csv_rows(path) -> Vector{Vector{String}}

Read a CSV file as rows of cells, dropping a leading UTF-8 BOM.
"""
function _read_csv_rows(path::AbstractString)
    isfile(path) || throw(ArgumentError("Taxonomy file does not exist: $path"))
    text = replace(String(read(path, String)), "\uFEFF" => "")
    return [_split_csv_line(String(line)) for line in eachline(IOBuffer(text))]
end

"""
    _fill_empty!(ranks, species, rank_names) -> Int

Name each empty rank after the nearest named taxon below it and the rank,
e.g. `Gobius family`. Returns the number of cells filled.
"""
function _fill_empty!(ranks::Vector{String}, species::AbstractString, rank_names::AbstractVector{<:AbstractString})
    names = [ranks; species]
    filled = 0
    for (i, name) in enumerate(ranks)
        isempty(name) || continue
        below = ""
        for j in (i + 1):length(names)
            if !isempty(names[j])
                below = names[j]
                break
            end
        end
        ranks[i] = clean_name(below * " " * rank_names[i])
        filled += 1
    end
    return filled
end

"""
    read_taxonomy(path; fill_empty=false) -> Taxonomy

Read a taxonomy CSV with one row per species; columns run from the most to the
least inclusive rank and the last column is the species name. Rows may be in
any order. Every problem in the file is collected before a `TaxonomyError` is
thrown: wrong cell counts, empty ranks/species, duplicate column names,
species spelled inconsistently, a rank name under two parents, and species
listed twice under different ranks.
"""
function read_taxonomy(path::AbstractString; fill_empty::Bool=false)
    rows = _read_csv_rows(path)
    problems = String[]
    isempty(rows) && throw(TaxonomyError(["line 1: the file is empty"]))

    header = [String(strip(c)) for c in rows[1]]
    length(header) < 2 &&
        push!(problems, "line 1: there must be at least one rank column and a species column")
    duplicated = sort(unique([h for h in header if count(==(h), header) > 1]))
    isempty(duplicated) ||
        push!(problems, "line 1: duplicated column names: " * join(duplicated, ", "))
    isempty(problems) || throw(TaxonomyError(problems))

    rank_names = header[1:end-1]
    n_ranks = length(rank_names)

    # First spelling of each name key, and every distinct spelling with the
    # line where it first appeared. Dict iteration is not ordered in Julia, so
    # keep the spellings in a vector to preserve first-appearance order.
    spellings = Dict{String, Vector{Tuple{String, Int}}}()
    name_keys = Dict{String, String}()
    raw_records = Vector{Tuple{Int, Vector{String}, String}}()
    species_keys = Set{String}()

    for (idx, row) in enumerate(rows[2:end])
        lineno = idx + 1
        cells = [String(strip(c)) for c in row]
        any(!isempty, cells) || continue
        if length(cells) != length(header)
            push!(problems, "line $lineno: expected $(length(header)) cells, found $(length(cells))")
            continue
        end
        ranks = cells[1:end-1]
        species = cells[end]
        if isempty(species)
            push!(problems, "line $lineno: no species name")
            continue
        end
        if !all(!isempty, ranks) && !fill_empty
            empty_names = [rank_names[i] for (i, name) in enumerate(ranks) if isempty(name)]
            push!(problems, "line $lineno: empty " * join(empty_names, ", ") *
                            " for " * clean_name(species) * " (use --fill-empty to fill it in)")
            continue
        end
        for name in cells
            isempty(name) && continue
            key = get!(name_keys, name) do
                name_key(name)
            end
            list = get!(spellings, key) do
                Vector{Tuple{String, Int}}()
            end
            any(t -> t[1] == name, list) || push!(list, (name, lineno))
        end
        push!(species_keys, name_keys[species])
        push!(raw_records, (lineno, ranks, species))
    end

    # Resolve the canonical spelling of each key; report rank names written
    # more than one way (species get their own error instead).
    spelling = Dict{String, String}()
    respelled = Dict{String, Vector{Tuple{String, Int}}}()
    for (key, list) in spellings
        canonical = clean_name(list[1][1])
        spelling[key] = canonical
        if length(list) > 1 && !(key in species_keys)
            respelled[canonical] = list
        end
    end

    # Normalise records and reject species spelled differently on later lines.
    records = Vector{Tuple{Int, Vector{String}, String}}()
    filled = 0
    for (lineno, raw_ranks, raw_species) in raw_records
        key = name_keys[raw_species]
        list = spellings[key]
        first = list[1][1]
        if raw_species != first
            for (s, line) in list
                if s == raw_species && line == lineno
                    push!(problems, "line $lineno: $raw_species is spelled $first on line $(list[1][2]); " *
                                    "spell each species the same way on every line")
                    break
                end
            end
            continue
        end
        ranks = [isempty(name) ? "" : spelling[name_keys[name]] for name in raw_ranks]
        species = spelling[key]
        if !all(!isempty, ranks)
            filled += _fill_empty!(ranks, species, rank_names)
        end
        push!(records, (lineno, ranks, species))
    end

    # Names used at more than one rank are renamed everywhere except their
    # highest rank (or everywhere if a species carries that name), so the
    # choice does not depend on row order.
    levels = Dict{String, Set{Int}}()
    for (_, ranks, species) in records
        for (i, name) in enumerate(ranks)
            isempty(name) && continue
            push!(get!(Set{Int}, levels, name), i - 1)
        end
        push!(get!(Set{Int}, levels, species), n_ranks)
    end
    renamed = Dict{Tuple{String, String}, String}()
    for (name, found_at) in levels
        length(found_at) > 1 || continue
        keep = n_ranks in found_at ? n_ranks : minimum(found_at)
        for i in found_at
            i == keep && continue
            renamed[(name, rank_names[i + 1])] = clean_name(name * " " * rank_names[i + 1])
        end
    end

    # Insert each row from the highest rank down.
    root = Clade()
    parents = [Dict{String, Tuple{String, Int}}() for _ in 1:n_ranks]
    reported = Set{Tuple{Int, String, String}}()
    species_rows = Dict{String, Tuple{Vector{String}, Int}}()
    for (lineno, ranks, species) in records
        ranks = [get(renamed, (name, rank_names[i]), name) for (i, name) in enumerate(ranks)]
        clade = root
        parent = ROOT
        conflict = false
        for (i, name) in enumerate(ranks)
            d = parents[i]
            haskey(d, name) || (d[name] = (parent, lineno))
            first_parent, first_line = d[name]
            if first_parent != parent
                key = (i, name, parent)
                if !(key in reported)
                    push!(reported, key)
                    push!(problems, "line $lineno: $(rank_names[i]) $name is in $parent, " *
                                    "but in $first_parent on line $first_line")
                end
                conflict = true
                break
            end
            if !haskey(clade.children, name)
                clade.children[name] = Clade()
            end
            child = clade.children[name]
            child === nothing && throw(ArgumentError("species name used as a rank: $name"))
            clade = child::Clade
            parent = name
        end
        conflict && continue
        if haskey(species_rows, species)
            seen_ranks, seen_line = species_rows[species]
            seen_ranks != ranks &&
                push!(problems, "line $lineno: $species is also listed on line $seen_line, under different ranks")
            continue
        end
        species_rows[species] = (copy(ranks), lineno)
        clade.children[species] = nothing
    end

    isempty(problems) || throw(TaxonomyError(problems))
    return Taxonomy(rank_names, root, renamed, filled, respelled)
end

"""
    to_newick(taxonomy) -> String

Write the taxonomy as a Newick tree with labelled internal nodes, children in
alphabetical order, under a single `ROOT` node.
"""
function to_newick(tax::Taxonomy)
    function walk(name::AbstractString, clade::Union{Clade, Nothing})
        clade === nothing && return _newick_label(name; quote_underscores=true)
        kids = sort(collect(keys(clade.children)))
        inner = join([walk(k, clade.children[k]) for k in kids], ",")
        return "(" * inner * ")" * _newick_label(name; quote_underscores=true)
    end
    return "(" * walk(ROOT, tax.root) * ");"
end

"""
    build_taxonomic_tree(path; fill_empty=false) -> CompactTree

Read a taxonomy CSV and return the corresponding `CompactTree`.
"""
build_taxonomic_tree(path::AbstractString; fill_empty::Bool=false) =
    parse_newick(to_newick(read_taxonomy(path; fill_empty=fill_empty)))

"""
    taxonomy_changes(taxonomy) -> Vector{String}

Human-readable notes about respelled, renamed and filled cells, mirroring the
upstream `echo_changes` output.
"""
function taxonomy_changes(tax::Taxonomy)
    notes = String[]
    if !isempty(tax.respelled)
        push!(notes, "Note: these names are spelled more than one way, and each is read as the same taxon:")
        for name in sort(collect(keys(tax.respelled)))
            spelled = join(["$s (line $l)" for (s, l) in tax.respelled[name]], ", ")
            push!(notes, "$name: $spelled")
        end
    end
    tax.filled > 0 && push!(notes, "Filled $(tax.filled) empty cells with placeholder taxa.")
    if !isempty(tax.renamed)
        push!(notes, "Note: several rank names were adjusted to ensure uniqueness. These are:")
        for (key, new) in sort(collect(tax.renamed))
            push!(notes, "$(key[1]) => $new")
        end
    end
    return notes
end
