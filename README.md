# TACT.jl

Julia rebuild of [TACT](https://github.com/jonchang/tact) (Taxonomic Addition for
Complete Trees): stochastic polytomy resolution for incomplete phylogenies.

TACT estimates birth–death–sampling rates across an ultrametric backbone
phylogeny and simulates branching times for unsampled taxa, placing them
compatibly using a taxonomy.


## Install

```julia
using Pkg
Pkg.add(url="https://github.com/wyx619/tact.jl")
```

Requires Julia 1.9 or later.

## Quick start

Start Julia with the desired number of threads, for example `julia -t 6`.
The following example uses the bundled Carangaria data; run it from the
repository root or replace the paths with your own input files.

```julia
using tact

# Read and validate the taxonomy and the dated, ultrametric backbone.
tax = validate_taxonomy_tree("examples/Carangaria.csv")
bb = read_newick(read("examples/Carangaria.tre", String))
validate_backbone(bb, tax)

# Estimate birth/death rates once for all replicates.
min_ccp = 0.8   # minimum crown capture probability
seed = 42
cores = 6       # maximum workers; also limited by Julia's thread count
rates = run_precalcs(tax, bb; min_ccp=min_ccp, cores=cores)

# Generate four independently seeded trees and their placement reports.
trees, reports = make_replicates(bb, tax, rates, min_ccp, seed, 4; cores=cores)

# Write the first tree, all trees, rates and first placement report.
write_newick("out.newick.tre", trees[1])
open("out.nexus.tre", "w") do io
    write_nexus(io, trees)       # write directly to IO
end
write_rates("out.rates.csv", rates)
write_placements("out.placements.csv", reports[1])

# Check the first tree against the backbone and taxonomy.
checks = check_results(trees[1], bb, tax; output="out.check.csv", cores=cores)
```

`make_replicate(bb, tax, rates, min_ccp, seed)` produces one tree and report.
`make_replicates` derives an independent seed for each replicate from the
supplied seed and index. For the same inputs and package version, results are
independent of thread count and scheduling; they need not match Python's RNG.
The `cores` keyword defaults to `Threads.nthreads()` for `run_precalcs`,
`make_replicates` and `check_results`.

## Working with outputs

```julia
# Combine all placement reports; the CSV gains a replicate column.
aggregate = PlacementReport(tax, bb.tip_labels; replicates=true)
for (i, report) in enumerate(reports)
    add_replicate!(aggregate, i, report)
end
write_placements("out.all-placements.csv", aggregate)
println(report_summary(aggregate))

# String and IO forms are both available for Newick and NEXUS.
newick = write_newick(trees[1])
nexus = write_nexus(trees)
open("out.trees.newick", "w") do io
    for tree in trees
        write_newick(io, tree)
        println(io)              # one tree per line
    end
end
```

The multi-replicate function returns all trees and reports in memory. Writing
to an `IO` avoids constructing an additional complete output string, but does
not change how replicates are collected. `check_results` checks the tree passed
to it; call it separately for other replicates when needed.

## Main API

| Group | Functions |
|---|---|
| Trees / IO | `read_newick`, `read_trees`, `parse_newick`, `write_newick`, `write_nexus`, `CompactTree`, `recompute_index!` |
| Names | `clean_name`, `name_key`, `written_name`, `adopt_names!`, `spelling_clashes` |
| Taxonomy | `read_taxonomy`, `to_newick`, `build_taxonomic_tree`, `TaxonomyError` |
| Validation | `check_binary`, `check_branch_lengths`, `check_ultrametric`, `validate_backbone`, `validate_taxonomy_tree` |
| Rates | `Rate`, `Rates`, `run_precalcs`, `optim_bd`, `optim_yule`, `lik_constant`, `p0`, `p1`, `crown_capture_probability`, `get_new_times` |
| Placement | `make_replicate`, `make_replicates`, `add_missing_taxa`, `graft!`, `graft_clade!`, `lock_clade!`, `fill_new_taxa!`, `ladderize!` |
| Reports | `PlacementReport`, `report_summary`, `write_rates`, `write_placements` |
| Checks | `check_results`, `analyze_taxon`, `count_newick_trees` |
| Config | `read_config`, `run_config`, `do_tact!`, `write_forest` |



## License

MIT
